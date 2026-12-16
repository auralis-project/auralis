"""Discrete wall absorption and complete paired room comparisons."""

import json
from itertools import product
from unittest.mock import Mock

import numpy as np
import pytest

from benchmarks.bras.rooms import room_wall_scores as scores
from auralis.engine import fdtd
from auralis.engine import wall_fit as wall
from auralis.engine.wave import walls


@pytest.mark.parametrize("bands", [False, True])
def test_constant_wall(bands):
    centers = 125 * 2.0 ** np.arange(6)
    dt = 1 / 20000
    model, _, error = wall.fit(np.full(6, 0.12), centers, 1000, dt, bands)
    assert error < 1e-10
    f = np.geomspace(30, 8000, 100)
    np.testing.assert_allclose(wall.absorption(f, dt, *model), 0.12, atol=1e-9)
    assert fdtd.wall_passivity(*model, dt)[0] > 0


@pytest.mark.parametrize("bands", [False, True])
def test_absorption_peak(bands):
    centers = 62.5 * 2.0 ** np.arange(8)
    alpha = [0.06, 0.08, 0.12, 0.08, 0.06, 0.05, 0.04, 0.03]
    dt = 1 / 20000
    model, baseline, error = wall.fit(alpha, centers, 1000, dt, bands)
    assert error < baseline
    assert fdtd.wall_passivity(*model, dt, n=65536)[0] >= 0
    assert np.all(model[2] * dt <= 0.6)


def test_paired_grid_and_wall_runs(tmp_path, monkeypatch):
    curves = {k: {"bras": np.ones(17), "treble": np.full(17, 3.0)} for k in scores.KEYS}
    monkeypatch.setattr(scores, "read_chart", lambda *a, **k: curves)
    monkeypatch.setattr(scores, "chart_inputs", lambda r: (None, {"materials": ["a"]}, None))
    monkeypatch.setattr(scores, "plane_limit", lambda *a: 100)
    x = np.ones((10, 17, 4))
    x[:5] += 1
    x[5:] -= 1
    thirds = {
        "pairs": scores.PAIRS,
        "hz": scores.FREQ,
        "metrics": scores.KEYS + ["D50"],
        "auralis": x.tolist(),
        "measured": np.ones_like(x).tolist(),
    }
    paths = []
    for seed, smooth, variant in product(
        (1234, 2234, 3234), (True, False), ("base", "dense", "signed", "band")
    ):
        engine = {
            "seed": seed,
            "ism_order": 3,
            "max_planes": 100,
            "eyring_tail": True,
            "fdtd_smooth_apertures": smooth,
        }
        if variant == "dense":
            engine["fdtd_ppw"] = 12
        if variant in ("signed", "band"):
            engine[variant + "_wall_diagnostic"] = [{"baseline": 0.1, "signed": 0.05}]
        summary = {"room": "CR2", "fc": 710, "materials": "table", "engine": engine}
        paths.append(tmp_path / f"{len(paths)}.json")
        paths[-1].write_text(json.dumps({"summary": summary, "thirds": thirds}))
    rows = list(scores.compare("CR2", None, paths))
    assert len(rows) == 144
    for row in rows:
        assert row["auralis"] == 0
        assert row["margin_min"] == 2
        assert row["paired_rmse"] == (1 if row["reference"] == "sofa" else "")
    with pytest.raises(ValueError, match="three seeds"):
        list(scores.compare("CR2", None, paths[:-1]))
    with pytest.raises(ValueError, match="Duplicate"):
        list(scores.compare("CR2", None, paths + paths[:1]))
    thirds["measured"][0][0][0] += 1
    paths[-1].write_text(json.dumps({"summary": summary, "thirds": thirds}))
    with pytest.raises(ValueError, match="Different measurement"):
        list(scores.compare("CR2", None, paths))


def test_signed_option_matches_diagnostic(monkeypatch, capsys):
    from auralis.engine.geometry import make_shoebox

    monkeypatch.setenv("AURALIS_GPU", "0")
    scene = make_shoebox((4, 3, 2.7))
    scene.absorption[:] = [.06, .08, .12, .08, .06, .05, .04]

    def render(**options):
        return fdtd.run_low_band(scene, [1, 1, 1], [2, 1, 1], fs=8000, duration=.1,
                                 speed_of_sound=343., f_cross=240, **options)[0]

    base = render()
    np.testing.assert_array_equal(base, render(signed_wall_fit=False))
    result = render(signed_wall_fit=True)
    assert np.isfinite(result).all() and not np.array_equal(result, base)

    def diagnostic(alpha, centers, f_hi):
        return wall.fit(alpha, centers, f_hi, fdtd._LAMBDA4 / (9 * f_hi))[0]

    with monkeypatch.context() as patch:
        patch.setattr(fdtd, "_fit_random_cached", diagnostic)
        np.testing.assert_array_equal(result, render())

    def unavailable(*args, **kwargs):
        raise ValueError("No passive candidate")

    monkeypatch.setattr(wall, "fit", unavailable)
    np.testing.assert_array_equal(base, render(signed_wall_fit=True))
    assert "WARNING: signed wall fit rejected" in capsys.readouterr().out


def test_invalid_wall_data():
    with pytest.raises(ValueError, match="increasing"):
        wall.fit([.1, .2], [125, 125], 500, .0001)
    with pytest.raises(ValueError, match="Nyquist"):
        wall.fit([.1, .2], [125, 250], 500, .002)


def test_resonance_uses_material_bands_and_stays_passive():
    from auralis.engine import reflection

    centers = 62.5 * 2.**np.arange(8)
    alpha = [.06, .08, .12, .08, .06, .05, .04, .03]
    dt = 1 / 20000
    base = wall.fit(alpha, centers, 1000, dt)[0]
    model, peaks = wall.resonant_fit(alpha, centers, 1000, dt, fdtd._LAMBDA4, base)
    assert len(peaks) == 1
    gain, damping, square = peaks[0]
    assert gain > 0
    assert np.sqrt(square) / (2 * np.pi) == pytest.approx(250)
    assert damping / np.sqrt(square) == pytest.approx(2**.5 - 2**-.5)
    f = np.geomspace(50, 1200, 48)
    target = np.interp(f, centers, alpha)
    loss = np.mean((wall.absorption(f, dt, *model, peaks) - target)**2)
    assert loss < np.mean((wall.absorption(f, dt, *base) - target)**2)
    check = np.linspace(.01, .5 / dt - .01, 65536)
    z, drive = reflection._wall_B(check, model[1], model[2], dt, peaks)
    assert np.all((model[0] + dt * drive / (1j * z.imag)).real >= 0)
    k, margin = fdtd.wall_dc_residue(peaks, dt)
    assert k >= -margin
    assert fdtd._nyquist_drive(model[1], peaks, dt, fdtd._LAMBDA4) < 4


def test_constant_material_keeps_its_original_fit():
    centers = 125 * 2.**np.arange(6)
    alpha = np.full(6, .12)
    dt = 1 / 20000
    base = wall.fit(alpha, centers, 1000, dt)[0]
    model, peaks = wall.resonant_fit(alpha, centers, 1000, dt, fdtd._LAMBDA4, base)
    assert model is base and not peaks


def test_resonant_wall_opt_in_and_fallback(monkeypatch, capsys):
    from auralis.engine.geometry import make_shoebox
    from auralis.engine.pipeline import BakeConfig

    monkeypatch.setenv("AURALIS_GPU", "0")
    monkeypatch.setenv("AURALIS_FDTD_RESONANT", "1")
    scene = make_shoebox((4, 3, 2.7))
    scene.absorption[:] = [.06, .12, .06, .06, .06, .05, .04]

    def render(**options):
        return fdtd.run_low_band(scene, [1, 1, 1], [2, 1, 1], fs=8000, duration=.1,
                                 speed_of_sound=343., f_cross=240, **options)[0]

    assert not BakeConfig().fdtd_resonant_wall_fit
    base = render(signed_wall_fit=True)
    np.testing.assert_array_equal(base, render(signed_wall_fit=True, resonant_wall_fit=False))
    result = render(resonant_wall_fit=True)
    assert np.isfinite(result).all() and not np.array_equal(base, result)
    np.testing.assert_array_equal(result, render(signed_wall_fit=True, resonant_wall_fit=True))

    def unavailable(*args):
        raise ValueError("Invalid resonance")

    monkeypatch.setattr(wall, "resonant_fit", unavailable)
    np.testing.assert_array_equal(base, render(resonant_wall_fit=True))
    assert "WARNING: resonance rejected" in capsys.readouterr().out
    monkeypatch.setenv("AURALIS_FDTD_RESONANT", "0")
    with pytest.raises(ValueError, match="needs resonant wall sections"):
        render(resonant_wall_fit=True)


def test_resonance_rejects_invalid_bands_and_unsafe_drive(monkeypatch):
    dt = 1 / 20000
    centers = 125 * 2.**np.arange(6)
    alpha = [.06, .12, .06, .06, .05, .04]
    base = wall.fit(alpha, centers, 1000, dt)[0]
    with pytest.raises(ValueError, match="positive frequencies"):
        wall.resonant_fit(alpha, centers[::-1], 1000, dt, fdtd._LAMBDA4, base)
    with pytest.raises(ValueError, match="Nyquist"):
        wall.resonant_fit(alpha, centers, 1000, .001, fdtd._LAMBDA4, base)
    drive = Mock(return_value=4.0)
    monkeypatch.setattr(walls, "_nyquist_drive", drive)
    model, peaks = wall.resonant_fit(alpha, centers, 1000, dt, fdtd._LAMBDA4, base)
    drive.assert_called()
    assert model is base and not peaks
