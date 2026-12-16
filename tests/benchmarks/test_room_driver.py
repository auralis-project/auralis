"""Check source power integration, coherent mixing and paired room protocols."""
import json
from itertools import product

import numpy as np
import pytest

from benchmarks.bras.sources import room_driver_scores as study
from benchmarks.bras.sources.driver_transfer import spectra
from benchmarks.bras.rooms.room_curves import low_spectrum


def test_spherical_power():
    # The poles represent zero solid angle. Opposite phases must not cancel in power.
    mid = np.array([[90, 90, 90], [1, 2, 1], [-1, -2, -1], [90, 90, 90]])
    high = np.array([[0, 0, 3]] * 4)
    power = study.power_table([0, 60, 120, 180], mid, high, [2, 1, 1])
    np.testing.assert_array_equal(np.argmax(power, axis=0), [0, 1, 2])
    np.testing.assert_allclose(power[1], [1, 4, 1], atol=1e-10)
    with pytest.raises(ValueError, match="polar grid"):
        study.power_table([90], mid, high, [1, 1, 1])


def test_pressure_mixing():
    rng = np.random.default_rng(42)
    x = rng.normal(size=(3, 2, 500))
    centers = [100, 200, 400]
    power = np.eye(3)
    weights = study.response_weights(centers, power, 1000, 1000)
    np.testing.assert_allclose(weights.sum(axis=0), 1)
    np.testing.assert_allclose(weights[:, centers], power)
    np.testing.assert_allclose(study.combine(x[[1, 1, 1]], centers, power, 1000), x[1], atol=1e-12)
    gains = np.tile([[1], [4], [9]], (1, 3))
    expected = (x[0] + 2*x[1] + 3*x[2]) / 6
    np.testing.assert_allclose(study.combine(x, centers, gains, 1000), expected, atol=1e-12)
    with pytest.raises(ValueError, match="spectra"):
        study.combine(x, centers, power * 0, 1000)


def test_driver_protocol(tmp_path, monkeypatch):
    monkeypatch.setattr(study, "chart_inputs", lambda r: (None, {}, None))
    monkeypatch.setattr(study, "plane_limit", lambda *a: 100)
    series = {key: {"bras": np.ones(17), "treble": np.zeros(17)} for key in study.KEYS}
    monkeypatch.setattr(study, "read_chart", lambda *a, **k: series)
    paths = []
    x = np.zeros((10, 17, 4))
    units = np.arange(17) % 3
    for seed, unit in product([1234, 2234, 3234], study.UNITS):
        engine = {"seed": seed, "ism_order": 3, "max_planes": 100, "eyring_tail": True,
                  "fdtd_signed_wall_fit": True, "fdtd_smooth_apertures": True}
        i = study.UNITS.index(unit)
        s = {"room": "CR2", "fc": 710, "materials": "table", "engine": engine,
             "positions": unit, "height_m": study.HEIGHTS["CR2"][i]}
        vals = x.copy()
        vals[:, units == i] += 1
        t = {"pairs": study.PAIRS, "hz": study.FREQ, "metrics": study.KEYS + ["D50"],
             "auralis": vals.tolist(), "measured": (x+1).tolist()}
        paths.append(tmp_path / f"{seed}-{unit}.json")
        paths[-1].write_text(json.dumps({"summary": s, "thirds": t}))
    rows = list(study.compare("CR2", None, paths, study.FREQ, np.eye(3)[:, units]))
    assert len(rows) == 84
    assert {row["seed"] for row in rows} == {
        "1234", "2234", "3234", "ensemble", "omit-1234", "omit-2234", "omit-3234"}
    for row in rows:
        if row["layout"] == "dominant":
            assert row["auralis"] == 0
            assert row["paired_rmse"] in (0, "")
        else:
            assert row["auralis"] > 0
    with pytest.raises(ValueError, match="requested seeds"):
        study.load("CR2", paths[:-1])
    with pytest.raises(ValueError, match="duplicate"):
        study.load("CR2", paths + paths[:1])
    with pytest.raises(ValueError, match="distinct seeds"):
        study.load("CR2", paths, [1234, 2234, 1234])
    with pytest.raises(ValueError, match="protocol"):
        study.load("CR2", paths, eyring_match=True)
    with pytest.raises(ValueError, match="protocol"):
        study.load("CR2", paths, sofa_xy=True)
    with pytest.raises(ValueError, match="protocol"):
        study.load("CR2", paths, polar=True)
    with pytest.raises(ValueError, match="row protocol"):
        study.load("CR2", paths, seat_rows="raised")
    s["cr2_mesh_sha256"] = "unexpected"
    paths[-1].write_text(json.dumps({"summary": s, "thirds": t}))
    with pytest.raises(ValueError, match="protocol"):
        study.load("CR2", paths)
    del s["cr2_mesh_sha256"]
    s["seat_rows"] = "raised"
    paths[-1].write_text(json.dumps({"summary": s, "thirds": t}))
    with pytest.raises(ValueError, match="protocol"):
        study.load("CR2", paths)
    del s["seat_rows"]
    s["polar"] = True
    paths[-1].write_text(json.dumps({"summary": s, "thirds": t}))
    with pytest.raises(ValueError, match="protocol"):
        study.load("CR2", paths)
    del s["polar"]
    s["sofa_xy"] = True
    paths[-1].write_text(json.dumps({"summary": s, "thirds": t}))
    with pytest.raises(ValueError, match="protocol"):
        study.load("CR2", paths)
    del s["sofa_xy"]
    s["height_m"] += .1
    paths[-1].write_text(json.dumps({"summary": s, "thirds": t}))
    with pytest.raises(ValueError, match="protocol"):
        study.load("CR2", paths)
    s["height_m"] = study.HEIGHTS["CR2"][i]
    paths[-1].write_text(json.dumps({"summary": s, "thirds": t}))
    for path in paths:
        data = json.loads(path.read_text())
        data["summary"]["engine"]["eyring_match"] = True
        path.write_text(json.dumps(data))
    with pytest.raises(ValueError, match="protocol"):
        study.load("CR2", paths)
    matched = study.compare("CR2", None, paths, study.FREQ, np.eye(3)[:, units],
                            eyring_match=True)
    assert list(matched) == [dict(row, layout=row["layout"] + "_matched") for row in rows]
    with pytest.raises(ValueError, match="protocol"):
        study.load("CR2", paths, eyring_match=True, grid="rot18")
    for path in paths:
        data = json.loads(path.read_text())
        data["summary"]["engine"].update(fdtd_wall_frame=True, fdtd_ppw=18.)
        data["summary"]["subgrid_cap"] = 60_000_000
        path.write_text(json.dumps(data))
    with pytest.raises(ValueError, match="protocol"):
        study.load("CR2", paths, eyring_match=True, grid="rot18")
    runs, _ = study.load("CR2", paths, eyring_match=True, grid="rot18", subgrid_cap=60_000_000)
    assert len(runs) == 9
    with pytest.raises(ValueError, match="protocol"):
        study.load("CR2", paths, eyring_match=True, grid="rot18", subgrid_cap=60_000_000,
                   resonance=True)
    for path in paths:
        data = json.loads(path.read_text())
        data["summary"]["engine"]["fdtd_resonant_wall_fit"] = True
        path.write_text(json.dumps(data))
    with pytest.raises(ValueError, match="protocol"):
        study.load("CR2", paths, eyring_match=True, grid="rot18", subgrid_cap=60_000_000)
    selected, _ = study.load("CR2", paths, eyring_match=True, grid="rot18",
                             subgrid_cap=60_000_000, resonance=True)
    assert selected.keys() == runs.keys()


def test_identical_drivers_restore_single_response():
    fs = 16000
    t = np.arange(fs) / fs
    x = np.random.default_rng(42).standard_normal(len(t)) * np.exp(-10*t)
    power = np.random.default_rng(14).uniform(size=(3, len(study.FREQ)))
    ir = np.tile(x, (3, 1, 1))
    actual = study.energy_bands(ir, study.FREQ, power, fs)
    np.testing.assert_allclose(actual[0], study.thirds(x, fs), atol=1e-10, rtol=0)
    extended = study.energy_bands(ir, study.FREQ, power, fs, include_d80=True)
    reference = study.thirds(x, fs, include_d80=True)
    np.testing.assert_array_equal(extended[:, :, :4], actual)
    np.testing.assert_array_equal(reference[:, :4], study.thirds(x, fs))
    np.testing.assert_allclose(extended[0], reference, atol=1e-10, rtol=0)
    assert np.all(reference[:, 4] > reference[:, 3])


def test_transfer_of_coincident_drivers():
    sample_rate = 2000
    x = np.random.default_rng(42).standard_normal((2, 3000))
    pressure = np.stack([x, x, x])
    centers = np.array([63, 125, 250, 500])
    power = np.random.default_rng(14).uniform(size=(3, len(centers)))
    expected = [low_spectrum(row, sample_rate) for row in x]
    for spectrum in spectra(pressure, centers, power, sample_rate).values():
        np.testing.assert_allclose(spectrum, expected, rtol=0, atol=1e-10)


def test_wave_cache_isolates_wave_inputs_and_outputs():
    from benchmarks.bras.sources.driver_pressure import reuse_wave

    calls = []

    @reuse_wave
    def wave(vertices, position, *, ppw):
        calls.append(ppw)
        return vertices + position, {"ppw": ppw}

    vertices = np.eye(3)
    position = np.array([1., 2., 3.])
    x, info = wave(vertices, position, ppw=9.)
    x[:] = 0
    info["ppw"] = 0
    y, meta = wave(vertices.copy(), position.copy(), ppw=9.)
    np.testing.assert_array_equal(y, vertices + position)
    assert meta == {"ppw": 9.}
    wave(vertices, position, ppw=18.)
    wave(vertices, position + 1, ppw=9.)
    vertices[0, 0] = 2.
    wave(vertices, position, ppw=9.)
    assert calls == [9., 18., 9., 9.]


def test_grid_spectrum_matches_original_and_quarter_hz():
    from benchmarks.bras.sources.driver_grid import spectrum
    from benchmarks.bras.rooms.transfer_run import quarter_spectrum

    rng = np.random.default_rng(42)
    fs = 2000
    centers = np.array([63, 125, 250, 500])
    power = rng.uniform(size=(3, len(centers)))
    pressure = rng.normal(size=(3, 2, 10347))
    expected = spectra(pressure, centers, power, fs)["energy"]
    np.testing.assert_array_equal(spectrum(pressure, centers, power, fs=fs), expected)
    same = pressure[[0, 0, 0]]
    actual = spectrum(same, centers, power, quarter=True, fs=fs)
    np.testing.assert_allclose(actual, [quarter_spectrum(x, fs) for x in pressure[0]],
                               atol=1e-10, rtol=0)


def test_grid_transfer_labels_and_positions():
    from benchmarks.bras.sources.driver_grid import SEEDS, spectrum, transfer_rows

    pressure = np.random.default_rng(2).normal(size=(3, 10, 1024))
    centers = np.array([63, 125, 250])
    power = np.eye(3)
    values = spectrum(pressure, centers, power)
    refs = {False: (values, {pair: dict(bras=values[i], treble=values[i])
                             for i, pair in [(3, "LS1-MP4"), (9, "LS2-MP5")]})}
    rows = list(transfer_rows("base9", SEEDS[0], pressure, centers, power, refs))
    assert len(rows) == 17
    assert [r[3] for r in rows if r[4] == "title"] == ["LS1-MP5"]
    for row in rows:
        if row[4] == "title":
            assert row[5] > 0
        else:
            assert row[5] == row[6] == 0
            assert row[7] == pytest.approx(1.)


def test_grid_series_are_distinct_and_keep_the_same_inputs(tmp_path, monkeypatch):
    from benchmarks.bras.sources import driver_grid as grid

    measured = np.zeros((10, 17, 4))
    monkeypatch.setattr(grid, "references", lambda *a: (measured, {}))
    monkeypatch.setattr(grid, "read_chart", lambda *a, **k: dict.fromkeys(study.KEYS))
    monkeypatch.setattr(grid, "source_power", lambda: (study.FREQ, None))
    groups = []

    def load(room, paths, seeds, *, eyring_match, grid, subgrid_cap):
        assert room == "CR2" and eyring_match
        groups.append((grid, subgrid_cap, seeds))
        return {}, measured

    def score(job):
        root, name, seed = job[:3]
        return [(root, name, seed)], []

    monkeypatch.setattr(grid, "load", load)
    monkeypatch.setattr(grid, "score_seed", score)
    args = (tmp_path, None, None, None, None)
    first, _ = grid.compare(*args)
    assert len(first) == 42
    assert [(name, cap) for name, cap, _ in groups[-2:]] == [
        ("base9", 60_000_000), ("rot9", 60_000_000)]
    all_rows, _ = grid.compare(*args, workers=2, repeat=True)
    assert all_rows[:42] == first
    assert len({(name, seed) for root, name, seed in all_rows}) == len(all_rows) == 56
    assert {root.parent for root, _, _ in all_rows[42:]} == {tmp_path / "repeat"}
    assert {name for _, name, _ in all_rows[42:]} == {"base9", "rot9"}
    assert {seed for _, _, seed in all_rows[42:]} == set(range(8234, 14235, 1000))


def test_resonant_curve_sensitivity():
    from benchmarks.bras.sources.driver_resonance import split_errors

    curve = {"bras": np.ones(17), "treble": np.zeros(17)}
    sim = np.ones((10, 17))
    sim[:, :6] = 0
    recorded = np.zeros_like(sim)
    low, high, lo, hi = split_errors("CR4", sim, recorded, curve, "chart", "auralis")
    assert low == 1 and high == 0
    assert lo == 8 / 14 and hi == 11 / 14
    assert split_errors("CR4", sim, recorded, curve, "sofa", "treble") == (0, 0, "", "")
    low, high, lo, hi = split_errors("CR2", sim, recorded, curve, "sofa", "auralis")
    assert low == pytest.approx(1 / 3) and high == 1
    assert lo == -11 / 14 and hi == -8 / 14
