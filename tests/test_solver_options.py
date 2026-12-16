"""Wave frame, binaural power and resource ownership checks."""
import numpy as np
import pytest

from auralis.engine import fdtd, pipeline
from auralis.engine.geometry import make_shoebox
from auralis.engine.hrtf_sofa import load_hrtf
from auralis.engine.late_field import N_COEF, binaural_coherence


@pytest.mark.parametrize("angle", [-37, 0, 15, 30, 45, 80])
def test_wall_alignment(angle):
    scene = make_shoebox()
    x = np.deg2rad(angle)
    c, s = np.cos(x), np.sin(x)
    scene.tri_verts = scene.tri_verts @ np.array([[c, s, 0], [-s, c, 0], [0, 0, 1]])
    assert abs(np.sin(2 * (x + fdtd.wall_frame_angle(scene)))) < 1e-10


def test_smooth_head_and_diffuse_energy(tmp_path):
    path = tmp_path / "synthetic.npz"
    az = np.arange(0, 360, 20)
    amp = .3 * np.sin(np.deg2rad(az))
    ir = np.stack([1 + amp, 1 - amp], axis=1)
    np.savez(path, fs=48000, ir=ir[:, :, None], delay=ir, az_deg=az, el_deg=0 * az)
    head = load_hrtf(path, 48000, True)
    assert head is not load_hrtf(path, 48000)
    assert np.array_equal(head._interp(head.units[3])[0], head.ir[3])
    coef = np.zeros((2, N_COEF))
    coef[:, 0] = 1 / np.sqrt(4 * np.pi)
    coef[1, 1] = .08
    rho, power = binaural_coherence(coef, ([1, 0, 0], [0, 0, 1], [0, -1, 0]),
                                    head.band_coherence(), head, return_power=True)
    assert np.allclose(power.mean(axis=0), 1)
    assert np.allclose(power[:, :, 0], 1)
    assert np.all(power[0, :, 1] > power[1, :, 1])
    assert np.all(abs(rho) <= 1)


@pytest.mark.parametrize("order", [1, 2, 3])
def test_reused_scene_is_exact_and_released(monkeypatch, order):
    from auralis.engine import ism

    sc = make_shoebox()
    cfg = pipeline.BakeConfig(n_rays=300, max_time=.12, engine="native", n_threads=1,
                              ism_order=order, diffraction=False, ambisonic_order=1)
    if not pipeline.native_available():
        pytest.skip("native CPU library required")
    s = pipeline.SourceDef("s", [2, 1, 1])
    resources = pipeline.PairResources()
    try:
        for i in [3, 5]:
            r = pipeline.ReceiverDef("r", [i, 2, 1])
            monkeypatch.setattr(ism, "_CONE_THRESHOLD", np.inf)
            monkeypatch.setattr(ism, "_MIRROR_THRESHOLD", np.inf)
            ref = pipeline.bake(sc, s, r, cfg)
            monkeypatch.setattr(ism, "_CONE_THRESHOLD", 0)
            monkeypatch.setattr(ism, "_MIRROR_THRESHOLD", 0)
            actual = pipeline.bake(sc, s, r, cfg, resources=resources)
            for key in ("ir", "ambi", "hist", "hist_total", "dirs"):
                assert np.array_equal(getattr(ref, key), getattr(actual, key))
            np.testing.assert_equal(ref.metrics, actual.metrics)
            if i == 3:
                native = resources.selected[1]
            assert resources.selected[1] is native
        assert len(resources.mirrors.masks) == (3 if order == 3 else 0)
    finally:
        resources.close()
    assert native.handle is None
    assert not resources.mirrors.masks


def test_spectral_coherence_changes_sign_with_frequency():
    from auralis.engine.hrtf import late_tail_binaural
    n = 48000
    left, right = late_tail_binaural(
        np.ones((7, 1000)), np.zeros((1000, 3)), .001, n, n, [0, -1, 0], 343,
        np.random.default_rng(42), rho=np.zeros(7), match="expected",
        coherence=([0, 950, 1050, 24000], [.8, .8, -.8, -.8]))
    l, r = np.fft.rfft(left), np.fft.rfft(right)

    def correlation(a, b):
        x, y = l[a:b], r[a:b]
        return np.vdot(x, y).real / (np.linalg.norm(x) * np.linalg.norm(y))

    assert correlation(150, 850) > .65
    assert correlation(1300, 8000) < -.65


def test_reused_octaves_are_exact():
    from auralis.engine import parameters as p, rirmetrics as rm
    ir, ref = np.random.default_rng(31).normal(size=(2, 13000))
    bands = rm.octave_split(ref, 44100, p.OCTAVES_HZ)
    assert p.iso3382(ref, 44100, bands) == p.iso3382(ref, 44100)
    kwargs = dict(ref_ir=ref, ref_g=list(range(7)), ref_spl=list(range(7)))
    assert p.part_metrics(ir, 44100, **kwargs) == p.part_metrics(
        ir, 44100, ref_energy=(bands ** 2).sum(axis=1), **kwargs)


def test_smooth_spectrum_preserves_power_across_phase_cancellation(tmp_path):
    path = tmp_path / "head.npz"
    az = np.arange(0, 360, 45)
    ir = np.ones((len(az), 2, 1))
    ir[1, 0] = -.5
    np.savez(path, fs=48000, ir=ir, delay=np.zeros_like(ir[:, :, 0]), az_deg=az, el_deg=0 * az)
    head = load_hrtf(path, 48000, True)
    v = head.units[:2].sum(axis=0)
    v /= np.linalg.norm(v)
    response, _ = head._interp(v, 64)
    assert np.all(abs(response[0]) > .7)
    assert np.allclose(response[1], 1)
    np.testing.assert_array_equal(head._interp(head.units[1], 64)[0], np.fft.rfft(ir[1], 64))


def test_nyquist_drive_rejects_unstable_resonance(monkeypatch, capsys):
    from auralis.engine import reflection
    dt, lam = 1e-4, .45
    sections = [(1e6, 1., 1., 200., 2e6)]
    assert fdtd._nyquist_drive([0, 0], sections, dt, lam) > 4
    monkeypatch.setattr(reflection, "fit_wall_table",
                        lambda *a, **k: (0., np.zeros(2), np.ones(2), sections, 0))
    monkeypatch.setattr(reflection, "fit_admittance_complex",
                        lambda *a, **k: (0., np.zeros(2), np.ones(2)))
    out = fdtd.fit_physical_wall(lambda f: np.ones_like(f), 550., dt, lam)
    assert out[3] is None
    assert "Nyquist drive" in capsys.readouterr().out
