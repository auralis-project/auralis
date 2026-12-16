"""Check matched spacings, transfer sensitivity and archived scores at both resolutions."""
import csv
import json
from statistics import fmean

import numpy as np
import pytest

from benchmarks.treble import DATA as TREBLE_DATA
from benchmarks.bras.grids.grid_resolution import MODES, check_grid
from benchmarks.bras.grids.grid_transfer import PAIRED, TRIALS, evaluate, selections
from benchmarks.bras.grids.offset_summary import room_errors, transfer_margins
from benchmarks.bras.rooms.room_curves import FREQ
from benchmarks.bras.rooms.transfer_check import metrics


def test_resolution_metadata_and_option_scope(tmp_path, monkeypatch):
    from benchmarks.bras.grids import wall_grids
    from benchmarks.bras.grids.grid_symmetry import check_run

    before = dict(wall_grids.GRIDS["rot9"])
    captured = []
    monkeypatch.setattr(wall_grids, "run", lambda *args: captured.append(
        dict(wall_grids.GRIDS["rot9"])))
    for ppw in (None, 13.5):
        wall_grids.capture("CR2", None, None, None, None, tmp_path, "low", "000", ppw=ppw)
        assert wall_grids.GRIDS["rot9"] == before
    assert captured[0] == dict(before, fdtd_wall_order4=True)
    assert captured[1] == dict(captured[0], fdtd_ppw=13.5)

    path = tmp_path / "capture.log"
    engine = dict(captured[1], fdtd_smooth_apertures=True, fdtd_resonant_wall_fit=True)
    path.write_text("".join(json.dumps({"room": "CR2", "engine": dict(engine, seed=s)})+"\n"
                            for s in (TRIALS[0], TRIALS[14])))
    check_run(path, "CR2", True, ppw=13.5)
    with pytest.raises(ValueError):
        check_run(path, "CR2", True, ppw=9.)


def test_equal_subcell_spacing():
    def grid(dx):
        return np.tile([dx, 0., 0., 0., 4., 5., 6., *([-2.5*dx]*3), 30, 40, 50], (2, 1))

    old = grid(.06)
    check_grid(grid(.04), "111", old)
    with pytest.raises(AssertionError):
        check_grid(grid(.04), "000", old)
    with pytest.raises(AssertionError):
        check_grid(grid(.03), "111", old)
    with pytest.raises(ValueError):
        check_grid(old[:, :-1], "111")


def test_shifted_grids_partition_the_full_frequency_set():
    cases = dict(selections())
    assert len(cases) == 21
    all_bins = cases["quarter"]
    assert np.array_equal(all_bins, np.arange(641))
    phases = np.concatenate([cases[f"phase-{i}"] for i in range(4)])
    np.testing.assert_array_equal(np.sort(phases), all_bins)
    for label, bins in (("quarter", all_bins), ("integer", all_bins[::4])):
        dropped = []
        for lo in range(40, 200, 20):
            kept = cases[f"{label}-omit-{lo}"]
            assert set(kept) <= set(bins)
            dropped.extend(np.setdiff1d(bins, kept))
        np.testing.assert_array_equal(dropped, bins)


def test_removing_bins_centres_each_spectrum_again():
    rng = np.random.default_rng(42)
    a, b = rng.normal(size=(2, 641))
    for _, take in selections():
        x, y = a[take], b[take]
        expected = metrics(x-x.mean(), y-y.mean())
        actual = evaluate(np.stack([x, x+12]), y-17)
        np.testing.assert_allclose(actual, [expected, expected], rtol=0, atol=1e-13)
    with pytest.raises(ValueError):
        evaluate(np.ones_like(a), b)


def read(name):
    folder = TREBLE_DATA
    with (folder / (name+".csv")).open(newline="") as stream:
        return list(csv.DictReader(stream))


def test_full_spectrum_matches_both_steps_and_references():
    rows = read("grid_resolution_transfer")
    data = read("grid_resolution_checks")
    checks = [r for r in data if r["source"] == "matrix"]
    diagonal = [r for r in data if r["source"] == "diagonal"]
    keys = ("origin", "pair", "reference", "selection", "bins")
    assert len(data) == 2*len(checks)
    assert [tuple(r[k] for k in keys) for r in checks] == [
        tuple(r[k] for k in keys) for r in diagonal]
    groups = dict(selections())
    expected = {(mode, pair, ref, name) for mode in MODES for pair in PAIRED
                for ref in ("plot", "sofa") for name, _ in selections()}
    for row in checks:
        key = tuple(row[k] for k in ("origin", "pair", "reference", "selection"))
        expected.remove(key)
        assert int(row["bins"]) == len(groups[key[-1]])
    assert not expected
    for mode, margin, wins in transfer_margins(rows):
        full = [r for r in checks if r["origin"] == mode
                and r["selection"] in ("quarter", "phase-0")]
        assert len(full) == 8
        actual = [min(float(r[k]) for r in full) for k in
                  ("mae_gain_db", "rmse_gain_db", "correlation_gain")]
        np.testing.assert_allclose(actual, margin, rtol=0, atol=1e-12)
        if mode.startswith("13.5-"):
            assert wins == len(TRIALS)
            assert all(int(r["wins"]) == wins for r in checks
                       if r["origin"] == mode and r["selection"].startswith("phase-"))


def ordered(rows):
    return sorted(tuple(r.items()) for r in rows)


def test_transfers_on_original_grids_are_exact():
    expected = [r for r in read("wall_grids_transfer") if r["origin"].startswith("fourth-")
                or r["origin"] == "treble"]
    actual = [r for r in read("grid_resolution_transfer") if not r["origin"].startswith("13.5-")]
    for r in expected:
        r["origin"] = r["origin"].replace("fourth-", "9-")
    assert ordered(actual) == ordered(expected)


def test_original_room_scores_match_the_two_studies():
    rows = read("grid_resolution")
    assert len(rows) == 4*7*(1+len(MODES)*len(TRIALS))
    for room, study, prefix in (("CR2", "wall_grids", "fourth-"),
                                ("CR4", "grid_subdivision", "x3-fourth-")):
        expected = [r for r in read(study) if r["room"] == room
                    and (not r["origin"] or r["origin"].startswith(prefix))]
        for r in expected:
            r["origin"] = r["origin"].replace(prefix, "9-")
        actual = [r for r in rows if r["room"] == room and not r["origin"].startswith("13.5-")]
        assert ordered(actual) == ordered(expected)
    for r in rows:
        if r["origin"]:
            assert r["grid"] == "rot"+r["origin"].split("-")[0]


def test_room_and_band_errors_agree():
    rows = read("grid_resolution")
    bands = read("grid_resolution_bands")
    assert len(bands) == len(MODES)*7*len(FREQ)
    for room, metrics in [("CR2", ("EDT", "Ts", "C50")), ("CR4", ("EDT", "Ts", "C50", "D50"))]:
        for ref in ("chart", "sofa"):
            results = dict(room_errors(rows, room, ref, "0"))
            for mode in MODES:
                for i, metric in enumerate(metrics):
                    selected = [r for r in bands if r["room"] == room and r["origin"] == mode
                                and r["metric"] == metric]
                    assert [int(r["hz"]) for r in selected] == FREQ
                    for j, field in enumerate(("mean", "sd")):
                        error = fmean(float(r[f"{ref}_{field}_mae"]) for r in selected)
                        expected = fmean(x[i+j*len(metrics)] for x in results[mode])
                        assert error == pytest.approx(expected, abs=1e-12, rel=0)


def test_comparison_at_the_same_resolution_in_both_rooms():
    rows = read("grid_resolution")
    for ref, count in (("chart", 11), ("sofa", 12)):
        totals = {name: 0 for name in MODES}
        for room in ("CR2", "CR4"):
            values = dict(room_errors(rows, room, ref, "0"))
            target, = values.pop("treble")
            for mode, series in values.items():
                totals[mode] += sum(fmean(x) < t for x, t in zip(zip(*series), target))
                if room == "CR4" and ref == "chart" and mode.startswith("13.5-"):
                    for group in (series[:14], series[14:]):
                        assert all(fmean(x) < t for x, t in zip(zip(*group), target))
        assert totals["9-000"] == totals["9-pair"] == 13
        assert totals["13.5-000"] == count
        assert totals["13.5-pair"] == 12


def test_last_interval_reversal_with_and_without_cross_terms():
    for row in read("grid_resolution_checks"):
        if row["origin"] != "13.5-pair" or "-omit-" not in row["selection"]:
            continue
        reversal = row["pair"] == "LS1-MP4" and row["selection"].endswith("-180")
        assert int(row["wins"]) == (0 if reversal else len(TRIALS))
        for key in ("mae_gain_db", "rmse_gain_db", "correlation_gain"):
            assert (float(row[key]) < 0) == reversal
