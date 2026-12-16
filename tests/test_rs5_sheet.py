"""Verify the screen pressure integral and input checks without BRAS files."""
from hashlib import sha256
from pathlib import Path
import sys

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
import rs5_sheet as sheet


def test_normal_table(tmp_path, monkeypatch):
    file = tmp_path / "panel.csv"
    file.write_text("50,100,200,400,800,1600,3200\n" + ".05,.05,.05,.05,.05,.05,.05\n"*2)
    with pytest.raises(ValueError, match="MDF"):
        sheet.material(file)
    monkeypatch.setattr(sheet, "TABLE_HASH", sha256(file.read_bytes().strip()).hexdigest())
    with sheet.reflection.wall_closure("order2"):
        model = sheet.material(file)
        assert sheet.reflection.current_wall_closure() == "order2"
    dt = sheet.fdtd._LAMBDA4*sheet.DX/sheet.C
    assert sheet.fdtd.wall_passivity(*model, dt)[0] >= 0
    # A flat normal-incidence table sets a real target before the discrete fit.
    f = np.array([50, 100, 200, 400, 800, 1600], float)
    target = np.full(len(f), (1-np.sqrt(.95))/(1+np.sqrt(.95)), complex)
    with sheet.reflection.wall_closure("order4"):
        expected = sheet.reflection.fit_admittance_complex(
            f, target, l_max=.6/dt, dt=dt, lam=sheet.fdtd._LAMBDA4)
        r = sheet.reflection.wall_R_discrete(f, *model, dt, sheet.fdtd._LAMBDA4)
    np.testing.assert_array_equal(np.hstack(model), np.hstack(expected))
    assert np.sqrt(np.mean((1-abs(r)**2-.05)**2)) < .001


@pytest.mark.parametrize("index", range(3))
def test_paired_surface_probes(index, monkeypatch):
    monkeypatch.setattr(sheet, "material", lambda _: None)
    _, mic, r, opts, area = sheet.inputs(index, False, None)
    scene, src, f, forward, size = sheet.inputs(index, True, None)
    assert "src_axis" in forward and "src_axis" not in opts
    np.testing.assert_array_equal(mic, f[index])
    np.testing.assert_array_equal(src, r[30*index])
    np.testing.assert_array_equal(opts["domain_box"], forward["domain_box"])
    assert size == area
    assert area*sheet.PATCHES == pytest.approx((5.36021-.610212)*2.07)
    points, _ = sheet.faces(scene)
    for probes in (f, r):
        np.testing.assert_array_equal(probes[-len(points):], points)
    a, b = np.split(points, 2)
    np.testing.assert_array_equal(a[:, 1:], b[:, 1:])
    np.testing.assert_allclose(a[:, 0], 5.48715-sheet.DX)
    np.testing.assert_allclose(b[:, 0], 5.51215+sheet.DX)
    assert len(np.unique(a[:, 1])) == sheet.NY
    assert len(np.unique(a[:, 2])) == sheet.NZ


def test_two_sided_pulses_and_sheet_scaling():
    # A pulse incident from the front and a receiver on the back have opposite jumps.
    a = np.zeros((1, sheet.PATCHES, 8))
    b = np.zeros((2, sheet.PATCHES, 8))
    a[:, :, 5] = 2.
    b[0, :, 6] = -3.
    b[1, :, 6] = 3.
    area, mass = .0025, 20.
    result = sheet.responses(a, b, area, mass)
    expected = np.zeros((2, 1, 2, 15))
    gain = sheet.PATCHES*area*6*sheet.RHO0/(4*np.pi*mass)
    expected[:, 0, :, 11] = [gain, -gain]
    np.testing.assert_allclose(result, expected, atol=1e-14)
    np.testing.assert_allclose(sheet.responses(a, b, area, 2*mass), result/2)
    np.testing.assert_allclose(sheet.responses(a, b*0, area), 0.)
    with pytest.raises(ValueError, match="mass"):
        sheet.responses(a, b, area, mass=0.)
    with pytest.raises(ValueError, match="matched"):
        sheet.responses(a, b[:, :-2], area)


def test_quadrature_against_explicit_convolution():
    rng = np.random.default_rng(42)
    a = rng.normal(size=(2, sheet.PATCHES, 9))
    b = rng.normal(size=(1, sheet.PATCHES, 9))
    response = sheet.responses(a, b, 1.).mean(axis=0)
    explicit = sum(np.convolve(x, y) for x, y in zip(a[1], b[0]))
    expected = -sheet.RHO0/(4*np.pi*sheet.MASS)*explicit
    np.testing.assert_allclose(response[1, 0], expected, atol=1e-13)
    reciprocal = sheet.responses(b, a, 1.).mean(axis=0)
    np.testing.assert_allclose(response, reciprocal.swapaxes(0, 1), atol=1e-13)


def test_radiation_matches_mass_law():
    pytest.importorskip("scipy.signal")
    n = 32768
    pulse = np.zeros(n)
    pulse[0] = 1.
    h = np.fft.rfft(sheet.radiation(pulse))
    assert abs(h[0]) < 1e-10
    omega = 2*sheet.FS*np.tan(np.pi*np.arange(1, 1500)/n)
    impedance = 1j*omega*sheet.MASS
    loading = 2*sheet.RHO0*sheet.C
    np.testing.assert_allclose(h[1:1500]*loading/impedance, loading/(impedance+loading))
    with pytest.raises(ValueError, match="mass"):
        sheet.radiation(pulse, mass=-1.)


def test_taper_keeps_pre_onset_and_uses_nearer_face():
    t0 = .010
    a = np.zeros((2, sheet.PATCHES, 3))
    a[0, :, 0] = (t0+.002)*sheet.C
    a[1, :, 0] = t0*sheet.C
    jump = np.ones((sheet.PATCHES, 550))
    x = sheet.taper(jump, np.zeros(3), a.reshape(-1, 3))
    time = np.arange(jump.shape[1])/sheet.FS
    np.testing.assert_array_equal(x[:, time < .007], 0.)
    np.testing.assert_array_equal(x[:, time > .009], 1.)
    assert np.all(np.diff(x, axis=1) >= 0.)


def test_loaded_pulses_use_front_minus_back(tmp_path, monkeypatch):
    # A small cache exercises the metadata checks without writing a full wave grid.
    monkeypatch.setattr(sheet, "PATCHES", 2)
    monkeypatch.setattr(sheet, "DURATION", 8/sheet.FS)
    src = np.array([1., 2., 3.])
    probes = np.arange(15.).reshape(5, 3)
    options = dict(domain_box=[[0., 0., 0.], [15., 15., 15.]], pml_cells=10)
    gamma = np.array([.01, 0., 0., 1., 1.])

    def inputs(*args):
        from types import SimpleNamespace
        return SimpleNamespace(mat_gamma=[None, gamma]), src, probes, options, .1

    monkeypatch.setattr(sheet, "inputs", inputs)
    ir = np.arange(40, dtype=float).reshape(5, 8)
    path = tmp_path / "mp1.npz"

    def save():
        np.savez(path, ir=ir, src=src, probes=probes, area=.1, pattern=[], gamma=gamma,
                 fs=sheet.FS, fc=sheet.FC, dx=sheet.DX, box=options["domain_box"], pml=10)

    save()
    direct, jump, area = sheet.load(tmp_path, 0, False, None)
    np.testing.assert_array_equal(direct, ir[:1])
    np.testing.assert_array_equal(jump, ir[1:3]-ir[3:])
    assert area == .1
    gamma[0] += .001
    with pytest.raises(AssertionError):
        sheet.load(tmp_path, 0, False, None)
    ir[1] = 0.
    save()
    with pytest.raises(ValueError, match="pressure"):
        sheet.load(tmp_path, 0, False, None)


def test_pixel_shifts_use_one_fixed_band(monkeypatch):
    import rs5_scores as scores

    black = np.sin(scores.F/70)
    green = np.sin(scores.F/80)
    sim = np.sin(scores.F/90)
    monkeypatch.setattr(scores, "charts", lambda _: [(1, 0, black, green, None)])
    monkeypatch.setattr(scores.edge, "load_sofa5", lambda _: {"LS1-MP1": (0, 0, green)})
    monkeypatch.setattr(scores, "spectrum", lambda x, window: x)
    rows = list(sheet.calibration({("complex_mass", 1, 1): sim}, None, None))
    assert len(rows) == 18
    keep = np.flatnonzero(scores.F >= 100)[:-1]
    plot = next(r for r in rows if r["reference"] == "plot"
                and r["column_shift"] == 1 and r["scale_change"] == -1)
    target = black[keep+1] * (141.4/140.4)
    assert (plot["auralis_r"], plot["auralis_db"]) == scores.metrics(sim[keep], target)
    for row in rows:
        if row["reference"] == "sofa":
            expected = scores.metrics(sim[keep], green[keep])
            assert (row["auralis_r"], row["auralis_db"]) == expected
