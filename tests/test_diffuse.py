"""Physical invariants of the late cross spectral matrix."""
import numpy as np

from auralis.engine.diffuse import covariance, render, square_root
from auralis.engine.hrtf_sofa import load_hrtf
from auralis.engine.late_field import N_COEF, _fibonacci

BASIS = np.array([[1., 0, 0], [0, 0, 1], [0, -1, 0]])


def test_complex_power_and_phase(tmp_path):
    p = tmp_path / "synthetic.npz"
    directions = _fibonacci(96)
    y = directions[:, 1]
    ir = np.stack((1 + .4 * y, 1 - .4 * y), axis=1)
    np.savez(p, fs=32000, ir=ir[..., None], delay=np.stack((4 - y, 4 + y), axis=1),
             az_deg=np.degrees(np.arctan2(y, directions[:, 0])),
             el_deg=np.degrees(np.arcsin(directions[:, 2])))
    head = load_hrtf(p, 32000)
    coef = np.zeros((3, N_COEF))
    coef[:, 0] = 1 / np.sqrt(4 * np.pi)
    coef[1:, 1] = [.4, -.4]
    ll, rr, lr = covariance(coef, BASIS, head, 2048)
    for got, ref in zip((ll, rr, lr), head._diffuse_spectra()[1:]):
        np.testing.assert_allclose(got[0], ref, atol=1e-12)
    assert ll[1, 0] > rr[1, 0] and ll[2, 0] < rr[2, 0]
    assert lr[1, 50].imag > 0 and lr[2, 50].imag < 0
    a, d, b = square_root(ll, rr, lr)
    np.testing.assert_allclose(a * a + abs(b)**2, ll)
    np.testing.assert_allclose(d * d + abs(b)**2, rr)
    np.testing.assert_allclose((a + d) * b, lr, atol=1e-12)
    hist = np.ones((7, 3))
    out = render(hist, coef, BASIS, head, .001, 96, np.random.default_rng(3), None)
    assert out.shape == (2, 96) and np.isfinite(out).all() and out.any()
    bands = np.repeat(coef[None], 7, axis=0)
    same = render(hist, bands, BASIS, head, .001, 96, np.random.default_rng(3), None)
    np.testing.assert_array_equal(same, out)
    bands[2] = coef[1]
    bands[5] = coef[2]
    hist[:] = 0
    hist[[2, 5]] = 1
    signal = render(hist, bands, BASIS, head, .1, 9600, np.random.default_rng(3), None)
    power = abs(np.fft.rfft(signal))**2
    freq = np.fft.rfftfreq(9600, 1 / head.fs)
    for center, ear in ((500, 0), (4000, 1)):
        level = power[:, abs(freq - center) < .15 * center].sum(axis=1)
        assert level[ear] > 1.5 * level[1 - ear]


def test_diffuse_energy_and_identical_ears(tmp_path):
    p = tmp_path / "omni.npz"
    directions = _fibonacci(96)
    np.savez(p, fs=32000, ir=np.ones((96, 2, 1)), delay=np.zeros((96, 2)),
             az_deg=np.degrees(np.arctan2(directions[:, 1], directions[:, 0])),
             el_deg=np.degrees(np.arcsin(directions[:, 2])))
    head = load_hrtf(p, 32000)
    coef = np.zeros((2000, N_COEF))
    coef[:, 0] = 1 / np.sqrt(4 * np.pi)
    from auralis.engine.bands import band_energy_fraction
    hist = np.ones((7, len(coef)))
    out = render(hist, coef, BASIS, head, .001, 64000, np.random.default_rng(42), None)
    np.testing.assert_allclose(out[0], out[1], atol=1e-12)
    target = np.sum(band_energy_fraction(2048, 32000) * hist.sum(axis=1))
    np.testing.assert_allclose(np.sum(out[0] ** 2), target, rtol=.03)


def test_mixed_transition_preserves_early_pressure_and_power():
    from auralis.engine.diffuse import blend
    early = np.zeros((2, 44100))
    early[0] = 1.
    mixed = blend(early, early[::-1], 150., 44100, 343.)
    np.testing.assert_array_equal(mixed[:, :4000], early[:, :4000])
    np.testing.assert_allclose(mixed[:, 8000:], early[::-1, 8000:], atol=1e-14)
    np.testing.assert_allclose((mixed ** 2).sum(axis=0), 1., atol=1e-14)


def test_perceptual_window_is_geometric():
    from auralis.engine.diffuse import crossfade, mixing_window
    from auralis.engine.geometry import make_shoebox
    scene = make_shoebox((6., 5., 4.))
    start, width = mixing_window(scene, 3.43, 343.)
    np.testing.assert_allclose([start, width], [.01 + .051504, 480 / (148 * 343)])
    scene.tri_verts = scene.tri_verts @ np.array([[.6, .8, 0], [-.8, .6, 0], [0, 0, 1]])
    np.testing.assert_allclose(mixing_window(scene, 3.43, 343.), [start, width])
    ears = np.zeros((2, 9600))
    ears[0] = 1.
    high = crossfade(ears, ears[::-1], start, width, 96000)
    low = crossfade(ears[:, ::2], ears[::-1, ::2], start, width, 48000)
    np.testing.assert_array_equal(high[:, ::2], low)
    np.testing.assert_array_equal(high[:, :int(start * 96000)], ears[:, :int(start * 96000)])
    np.testing.assert_allclose(np.sum(high**2, axis=0), 1., atol=1e-14)


def test_perceptual_mixing_keeps_early_samples_and_ambisonics(tmp_path):
    import pytest
    from auralis.engine.geometry import make_shoebox
    from auralis.engine.pipeline import ReceiverDef, SourceDef, bake
    from auralis.engine.project import build_config
    path = tmp_path / "ears.npz"
    directions = _fibonacci(96)
    y = directions[:, 1]
    ears = np.stack((1 + .4 * y, 1 - .4 * y), axis=1)
    np.savez(path, fs=32000, ir=ears[..., None], delay=np.zeros((96, 2)),
             az_deg=np.degrees(np.arctan2(y, directions[:, 0])),
             el_deg=np.degrees(np.arcsin(directions[:, 2])))
    scene = make_shoebox((6., 5., 4.))
    source = SourceDef("source", np.array([1., 2., 1.]))
    receiver = ReceiverDef("receiver", np.array([4., 2., 1.]))
    options = dict(hrtf_path=str(path), engine="python", fdtd=False, n_rays=1500,
                   ism_order=1, ambisonic_order=1, max_time=.2)
    manifest = dict(fs=32000, engine=options)
    ref = bake(scene, source, receiver, build_config(manifest))
    options["hrtf_perceptual_mixing"] = True
    cfg = build_config(manifest)
    mixed = bake(scene, source, receiver, cfg)
    np.testing.assert_array_equal(mixed.ir[:1800], ref.ir[:1800])
    np.testing.assert_array_equal(mixed.ambi, ref.ambi)
    np.testing.assert_array_equal(mixed.hist, ref.hist)
    assert np.isfinite(mixed.ir).all() and not np.array_equal(mixed.ir[2600:], ref.ir[2600:])
    cfg.hrtf_octave_moments = True
    separated = bake(scene, source, receiver, cfg)
    for name in ("ambi", "hist", "dirs4"):
        np.testing.assert_array_equal(getattr(separated, name), getattr(mixed, name))
    np.testing.assert_array_equal(separated.ir[:1800], mixed.ir[:1800])
    assert np.isfinite(separated.ir).all() and not np.array_equal(separated.ir, mixed.ir)
    cfg.hrtf_frame_energy = True
    weighted = bake(scene, source, receiver, cfg)
    for name in ("ambi", "hist", "dirs4"):
        np.testing.assert_array_equal(getattr(weighted, name), getattr(separated, name))
    np.testing.assert_array_equal(weighted.ir[:1800], mixed.ir[:1800])
    assert np.isfinite(weighted.ir).all() and not np.array_equal(weighted.ir, separated.ir)
    cfg.hrtf_sector_scale = 2
    fine = bake(scene, source, receiver, cfg)
    for name in ("ambi", "hist", "dirs4"):
        np.testing.assert_array_equal(getattr(fine, name), getattr(weighted, name))
    np.testing.assert_array_equal(fine.ir[:1800], weighted.ir[:1800])
    assert np.isfinite(fine.ir).all() and not np.array_equal(fine.ir, weighted.ir)
    cfg.hrtf_sector_scale = True
    with pytest.raises(ValueError, match="hrtf_sector_scale"):
        bake(scene, source, receiver, cfg)
    cfg.hrtf_sector_scale = 1
    cfg.hrtf_octave_moments = False
    cfg.hrtf_covariance_mixed = True
    with pytest.raises(ValueError, match="one binaural mixing"):
        bake(scene, source, receiver, cfg)


def test_finer_sectors_reduce_directional_smearing(tmp_path):
    from auralis.engine.late_field import _quadrature, sh_orthonormal
    from numpy.testing import assert_raises

    p = tmp_path / "directional.npz"
    directions = _fibonacci(4096)
    y = directions[:, 1]
    np.savez(p, fs=32000, ir=np.ones((len(y), 2, 1)),
             delay=np.stack((6 - 6 * y, 6 + 6 * y), axis=1),
             az_deg=np.degrees(np.arctan2(y, directions[:, 0])),
             el_deg=np.degrees(np.arcsin(directions[:, 2])))
    head = load_hrtf(p, 32000)
    targets = _fibonacci(32)
    coef = sh_orthonormal(targets)
    coef[:, 9:16] = 0.
    coef[0, 1:] = 0.
    expected = np.exp(2j * np.pi * 12 * targets[1:, 1, None] * np.fft.rfftfreq(64))
    base = covariance(coef, BASIS, head, 64, entropy=True)
    errors = []
    for scale in (1, 2, 4, 1):
        points, weights = _quadrature(scale)
        assert len(points) == 144 * scale**2
        np.testing.assert_allclose(weights.sum(), 4 * np.pi)
        result = covariance(coef, BASIS, head, 64, entropy=True, sector_scale=scale)
        for value, reference, original in zip(result, head._diffuse_spectra(64)[1:], base):
            np.testing.assert_allclose(value[0], reference, atol=1e-12)
            if scale == 1:
                np.testing.assert_array_equal(value, original)
        ll, rr, lr = result
        assert np.all(abs(lr)**2 <= ll * rr + 1e-12)
        errors.append(abs(lr[1:] - expected).mean())
    assert errors[2] < errors[1] < errors[0]
    for invalid in (True, 1., 0, 3, 8):
        with assert_raises(ValueError):
            covariance(coef, BASIS, head, 64, sector_scale=invalid)


def test_fine_entropy_handles_inconsistent_moments():
    from auralis.engine.diffuse import entropy_density
    from auralis.engine.late_field import _quadrature, sh_orthonormal
    pts, weights = _quadrature(4)
    y = sh_orthonormal(pts)
    coef = np.zeros((1, N_COEF))
    coef[0, 0] = 1 / np.sqrt(4 * np.pi)
    coef[0, 1:4] = .1
    # A fourth-degree target outside the convex hull forces a long damped solve.
    coef[0, 19] = 1.
    assert y[:, 19].max() < coef[0, 19]
    density = entropy_density(coef, y, weights)[0]
    assert np.isfinite(density).all() and density.min() >= 0 and density.max() == 1.
    select = np.r_[1:9, 16:25]
    mass = density * weights
    predicted = (mass / mass.sum()) @ y[:, select]
    dual = (coef[0, select] - predicted) * (4 * np.pi * len(y))
    log = y[:, select] @ dual
    np.testing.assert_allclose(density, np.exp(log - log.max()), atol=.01)


def test_entropy_tracks_oblique_arrivals():
    from auralis.engine.diffuse import entropy_density
    from auralis.engine.late_field import _quadrature, moment_coefficients, sh_orthonormal
    from auralis.engine.stochastic import moments4
    directions = _fibonacci(128)
    hist = np.ones((1, len(directions)))
    coef = moment_coefficients(hist, directions, moments4(directions), win=1)
    points, weights = _quadrature()
    y = sh_orthonormal(points)
    density = entropy_density(coef, y, weights)
    assert np.isfinite(density).all() and density.min() >= 0
    mass = density * weights
    predicted = (mass @ points) / mass.sum(axis=1, keepdims=True)
    assert np.linalg.norm(predicted - directions, axis=1).mean() < .04
    coef[:, 9:16] = 1.
    np.testing.assert_array_equal(entropy_density(coef, y, weights), density)


def test_entropy_isotropic_and_opposite_lobes():
    from auralis.engine.diffuse import entropy_density
    from auralis.engine.late_field import _quadrature, sh_orthonormal
    pts, weights = _quadrature()
    y = sh_orthonormal(pts)
    coef = np.zeros((2, N_COEF))
    coef[0, 0] = 1 / np.sqrt(4 * np.pi)
    coef[1] = (y[10] + y[(pts @ pts[10]).argmin()]) / 2
    density = entropy_density(coef, y, weights)
    np.testing.assert_allclose(density[0], density[0, 0])
    mass = weights * density[1]
    mass /= mass.sum()
    np.testing.assert_allclose(mass @ pts, 0., atol=1e-6)
    assert mass @ (pts @ pts[10])**2 > .97


def test_entropy_preserves_ear_delay_and_power_ratio(tmp_path):
    p = tmp_path / "delay.npz"
    directions = _fibonacci(96)
    y = directions[:, 1]
    ears = np.stack((1 + .4 * y, 1 - .4 * y), axis=1)
    np.savez(p, fs=32000, ir=ears[..., None], delay=np.tile([0., 4.], (96, 1)),
             az_deg=np.degrees(np.arctan2(y, directions[:, 0])),
             el_deg=np.degrees(np.arcsin(directions[:, 2])))
    from auralis.engine.late_field import sh_orthonormal
    head = load_hrtf(p, 32000)
    coef = np.tile(sh_orthonormal(np.array([[0., 1., 0.]])), (500, 1))
    coef[:, 9:16] = 0.
    hist = np.ones((7, len(coef)))
    left, right = render(hist, coef, BASIS, head, .001, 16000, np.random.default_rng(42),
                         None, entropy=True)
    assert np.corrcoef(left[:-4], right[4:])[0, 1] > .99
    np.testing.assert_allclose(np.linalg.norm(left) / np.linalg.norm(right), 1.4 / .6, rtol=.08)


def test_frame_weights_match_interpolated_energy():
    from auralis.engine.diffuse import _frame_density, _frame_weights

    for n, spb, count in [(4517, 44.1, 100), (1, 2., 1), (1024, 512., 2), (203, .75, 270)]:
        hop = 512
        centers = np.arange(0, n + hop, hop)
        window = np.sin(np.pi * (np.arange(2 * hop) + .5) / (2 * hop))
        weights = _frame_weights(centers, window, n, spb, count)
        energy = np.random.default_rng(42).random(count)
        envelope = np.interp(np.arange(n), (np.arange(count) + .5) * spb, energy)
        padded = np.pad(envelope, (hop, 2 * hop))
        reference = [padded[i:i + 2 * hop] @ window**2 for i in centers]
        np.testing.assert_allclose(weights @ energy, reference, rtol=1e-12)
        np.testing.assert_allclose(np.sum(weights @ energy), envelope.sum(), rtol=1e-12)
        coef = np.zeros((count, N_COEF))
        coef[:, 0] = 1 / np.sqrt(4 * np.pi)
        silent = _frame_density(coef, np.zeros(count), weights)
        np.testing.assert_array_equal(silent, np.tile(coef[0], (len(centers), 1)))


def test_lateral_burst_between_frame_centers(tmp_path):
    from auralis.engine.late_field import moment_coefficients
    from auralis.engine.stochastic import moments4

    path = tmp_path / "burst.npz"
    directions = _fibonacci(128)
    y = directions[:, 1]
    ears = np.stack((1 + .6 * y, 1 - .6 * y), axis=1)
    np.savez(path, fs=44100, ir=ears[..., None], delay=np.zeros((128, 2)),
             az_deg=np.degrees(np.arctan2(y, directions[:, 0])),
             el_deg=np.degrees(np.arcsin(directions[:, 2])))
    head = load_hrtf(path, 44100)
    hist = np.zeros((7, 110))
    hist[5, 57] = 1.
    dirs = np.zeros((110, 3))
    dirs[57, 1] = 1.
    coef = moment_coefficients(hist, dirs, moments4(dirs))

    def signal(density, weighted):
        return render(hist, density, BASIS, head, .001, 4851, np.random.default_rng(7),
                      None, entropy=True, frame_energy=weighted)

    # With one arrival, every contributing frame should see the same direction.
    reference = signal(np.tile(coef[57], (len(coef), 1)), False)
    assert np.sum(reference[0]**2) > 4 * np.sum(reference[1]**2)
    assert not np.allclose(signal(coef, False), reference)
    np.testing.assert_allclose(signal(coef, True), reference, atol=1e-12)
    bands = np.repeat(coef[None], 7, axis=0)
    np.testing.assert_allclose(signal(bands, True), reference, atol=1e-12)
