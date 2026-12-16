"""Check frequency-dependent driver power, phase and archived room comparisons."""
from collections import defaultdict
import csv
from statistics import fmean

import numpy as np
import pytest

from benchmarks.treble import DATA as TREBLE_DATA
from benchmarks.bras.sources.crossover_summary import combined, counts, frequency_counts, margins
from benchmarks.bras.sources.driver_crossover import (
    continuous, filters, interpolate, power_spectrum, root,
)

from benchmarks.bras.sources.driver_grid import spectrum
from benchmarks.bras.rooms.room_curves import FREQ
from benchmarks.bras.sources.room_driver_scores import energy_bands


def test_log_frequency_endpoints_and_matrix_interpolation():
    points = np.array([np.eye(3), np.diag([0, 3, 0])], complex)
    points[1, 0, 1] = 2j
    out = interpolate([0, 100, 200, 400, 500], [100, 400], points)
    np.testing.assert_array_equal(out[[0, 1, 3, 4]], points[[0, 0, 1, 1]])
    np.testing.assert_allclose(out[2], points.mean(0))
    for f in ([100, 0], [100, 100], [200, 100], [100, np.nan]):
        with pytest.raises(ValueError, match="frequencies"):
            interpolate([100], f, points)


def test_complex_root_recovers_spectral_power():
    rng = np.random.default_rng(42)
    a = rng.normal(size=(11, 3, 2)) + 1j*rng.normal(size=(11, 3, 2))
    matrices = a @ a.conj().transpose(0, 2, 1)
    h = root(matrices)
    np.testing.assert_allclose(h, h.conj().transpose(0, 2, 1), atol=1e-13)
    np.testing.assert_allclose(h @ h, matrices, atol=1e-13)
    z = rng.normal(size=(3, 11)) + 1j*rng.normal(size=(3, 11))
    actual = np.sum(abs(np.einsum("if,fij->jf", z, h))**2, axis=0)
    expected = np.sum(abs(np.einsum("if,fij->jf", z, a))**2, axis=0)
    np.testing.assert_allclose(actual, expected, atol=1e-12)
    with pytest.raises(ValueError, match="Negative"):
        root(-matrices)
    matrices[0, 0, 1] += 1j
    with pytest.raises(ValueError, match="Hermitian"):
        root(matrices)


def test_constant_power_matches_independent_band_metrics():
    fs = 16000
    rng = np.random.default_rng(30)
    p = rng.normal(size=(3, 2, fs))*np.exp(-8*np.arange(fs)/fs)
    power = np.tile([[1.], [2.], [3.]], (1, len(FREQ)))
    c = np.stack([np.diag(x/x.sum()) for x in power.T])
    bank = filters(fs, fs, FREQ, power, c)
    expected = energy_bands(p, FREQ, power, fs)
    for result in continuous(p, bank, fs):
        np.testing.assert_allclose(result, expected, rtol=1e-12, atol=1e-12)
    with pytest.raises(ValueError, match="filter bank"):
        continuous(p[:, :, :-1], bank, fs)
    with pytest.raises(ValueError, match="Inconsistent"):
        filters(fs, fs, FREQ, power, 2*c)
    power[:, 0] = 0
    with pytest.raises(ValueError, match="Missing"):
        filters(fs, fs, FREQ, power, c)


def test_total_power_changes_only_relative_source_colour():
    rng = np.random.default_rng(83)
    pressure = rng.normal(size=(3, 2, 5000))
    power = rng.uniform(.1, 1, size=(3, len(FREQ)))
    shares = power/power.sum(0)
    for quarter in (False, True):
        previous = spectrum(pressure, FREQ, power, quarter, fs=2000)
        flat = power_spectrum(pressure, FREQ, shares, quarter, fs=2000)
        np.testing.assert_allclose(flat, previous, rtol=0, atol=1e-12)
        raw = power_spectrum(pressure, FREQ, power, quarter, fs=2000)
        scaled = power_spectrum(pressure, FREQ, power*8, quarter, fs=2000)
        np.testing.assert_allclose(scaled, raw, rtol=0, atol=1e-12)
        assert np.max(abs(raw-flat)) > .1


def read(name):
    data = TREBLE_DATA
    with (data / (name+".csv")).open(newline="") as stream:
        return list(csv.DictReader(stream))


def compare_records(old, new):
    fields = sorted(set(old[0]) & set(new[0]))
    assert sorted(tuple(r[k] for k in fields) for r in old) == sorted(
        tuple(r[k] for k in fields) for r in new)


def test_archived_rooms():
    rows = read("driver_crossover")
    assert len(rows) == 6508
    rows = [r for r in rows if not r["layout"].endswith("-check")]
    for room, path, layouts in (("CR2", "cr2_mesh", ("original", "source")),
                                ("CR4", "cr4_rows", ("patch", "raised"))):
        old = [r for r in read(path) if r["band"] == "all" and r["layout"] in ("", *layouts)
               and not r["seed"].startswith("omit-")]
        new = [r for r in rows if r["room"] == room and r["mix"] in ("", "band")]
        compare_records(old, new)
        for model in ("shares", "matrix", "power"):
            alt = [r for r in rows if r["room"] == room and r["mix"] == model]
            assert len(alt) == sum(r["mix"] == "band" for r in new)


def test_archived_transfers():
    rows = read("driver_crossover_transfer")
    assert len(rows) == 4376
    rows = [r for r in rows if not r["layout"].endswith("-check")]
    old = [r for r in read("cr2_mesh_transfer") if r["layout"] in ("", "original", "source")]
    compare_records(old, [r for r in rows if r["mix"] in ("", "shares")])
    old = [r for r in read("driver_radiation_transfer") if r["radiation"] == "covariance"]
    compare_records(old, [r for r in rows if r["mix"] == "matrix" and r["layout"] == "original"
                          and r["grid"] == "rot9"])


def test_joint_results_and_omissions():
    rows, bands = read("driver_crossover"), read("driver_crossover_bands")
    assert len(bands) == 1836
    for case, chart, sofa in [
        (("CR2", "source", "rot9", "matrix"), (6, 5, 3, 3, 0, 14), (6, 6, 4, 3, 14, 14)),
        (("CR4", "raised", "rot9", "shares"), (8, 7, 8, 2, 0, 14), (8, 8, 7, 4, 5, 14)),
    ]:
        for reference, expected in (("chart", chart), ("sofa", sofa)):
            assert counts(margins(rows, *case, reference, "0")) == expected
            first = margins(rows, *case, reference, "0")
            room, layout, grid, mix = case
            check = margins(rows, room, layout+"-check", grid, mix, reference, "0")
            with pytest.raises(ValueError, match="disjoint"):
                combined(first, first)
            assert len(combined(first, check)) == expected[0]
            wins = frequency_counts(bands, *case, reference)
            assert all(0 <= n <= 17 for n in wins)
        with pytest.raises(ValueError, match="Missing"):
            margins([r for r in rows if r["seed"] != "1234"], *case, "chart", "0")
        with pytest.raises(ValueError, match="Incomplete"):
            frequency_counts([r for r in bands if r["hz"] != "125"], *case, "chart")


def test_recompute_populations_from_bands():
    rooms = read("driver_crossover")
    bands = read("driver_crossover_bands")
    keys = ("room", "layout", "grid", "mix", "metric")
    errors = defaultdict(list)
    by_band = defaultdict(list)
    for r in rooms:
        if r["seed"].isdigit() and r["ddof"] == "0":
            key = tuple(r[k] for k in keys)
            errors[key, r["reference"]].append(float(r["sd_mae"]))
    for r in bands:
        by_band[tuple(r[k] for k in keys)].append(r)
    assert len(by_band)*2 == len(errors)
    for (key, ref), values in errors.items():
        subset = by_band[key]
        assert [int(r["hz"]) for r in subset] == FREQ
        assert len(values) == (7 if key[2] == "rot18" else 14)
        field = "sd_mae" if ref == "chart" else "sofa_sd_mae"
        assert fmean(values) == pytest.approx(fmean(float(r[field]) for r in subset), abs=1e-12)


def test_matrix_transfer_against_both_references():
    rows = read("driver_crossover_transfer")
    controls = [r for r in rows if r["grid"] == "treble"]
    assert len(controls) == 8
    for row in controls:
        for layout in ("source", "source-check"):
            keys = ("step_hz", "reference", "pair")
            subset = [r for r in rows if r["layout"] == layout and r["grid"] == "rot9"
                      and r["mix"] == "matrix" and all(r[k] == row[k] for k in keys)]
            assert len({r["seed"] for r in subset}) == len(subset) == 14
            for r in subset:
                assert float(r["mae_db"]) < float(row["mae_db"])
                assert float(r["rmse_db"]) < float(row["rmse_db"])
                assert float(r["correlation"]) > float(row["correlation"])


def test_pooled_matrix_scores():
    rows = read("driver_crossover")
    for room, layout, ref, losses in [
        ("CR2", "source", "chart", [3]),
        ("CR2", "source", "sofa", []),
        ("CR4", "raised", "chart", [5]),
        ("CR4", "raised", "sofa", [4]),
    ]:
        args = "rot9", "matrix", ref, "0"
        first = margins(rows, room, layout, *args)
        check = margins(rows, room, layout+"-check", *args)
        pooled = combined(first, check)
        assert [i for i, margin in enumerate(pooled) if margin <= 0] == losses
        if room == "CR4" and ref == "chart":
            assert counts(check)[1] == 6
