"""Audit grid resolutions, uncertainty intervals and the independent ray series."""
import csv
from pathlib import Path
from statistics import fmean
import sys

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
from offset_summary import TRIALS, transfer_margins
from spacing_summary import MATCHED, MODES, SEEDS, count, differences, together
from wave_spacing import FC, FREQ, lower_margin, matched_ppw, precision, sensitivity


def test_frequency_and_seeds():
    assert tuple(map(int, SEEDS)) == tuple(range(1234, 56235, 1000))
    assert len(set(SEEDS)) == 56
    for room, grid in MATCHED.items():
        assert float(grid.split("-")[0]) == matched_ppw(room)
        assert matched_ppw(room)*FC[room]*1.5 == 9*1065


def test_lower_bound_against_dense_search():
    observed = np.array([-.02, 0., .5, .25])
    control = np.array([.01, -.8, .5, .29])
    runs = np.array([[-.1, 0., .4, .25], [-.08, .1, .7, .27], [.02, .2, .5, .20]])
    for fixed in (True, False):
        lower = lower_margin(observed, runs, control, .05, fixed)
        dx = np.linspace(-.05, .05, 101)[:, None]
        truth = observed if fixed else observed+dx[:, None]
        reference = np.min(abs(control+dx-truth), axis=-2)
        sim = np.mean(abs(runs-truth), axis=-2)
        brute = reference-sim
        np.testing.assert_allclose(lower, brute if fixed else brute.min(0), atol=1e-14)
        nominal = abs(control-observed)-abs(runs-observed).mean(0)
        assert np.all(lower <= nominal+1e-14)
        assert np.all(lower >= nominal-(.05 if fixed else .15)-1e-14)
    with pytest.raises(ValueError):
        lower_margin(observed, runs, control, -.1)


def test_removing_one_band_does_not_change_the_main_score():
    x = np.zeros((1, len(SEEDS), 10, len(FREQ), 4))
    x[:, :, :, 0] = 17.
    raw = np.zeros_like(x[0, 0])
    curve = {k: np.zeros(len(FREQ)) for k in ("treble_sd", "bras_sd", "bras")}
    curve["treble"] = np.ones(len(FREQ))
    trials = tuple(map(int, SEEDS))
    results = list(sensitivity("CR2", x, raw, {"EDT": curve}, ["9-000"], trials))
    assert len(results) == 12
    first = results[0]
    assert first[6] == 0.
    assert first[8] == pytest.approx(-1/16)
    assert first[9] == 1.
    assert first[10] == 16
    assert first[11] == 0.
    # Opposite mistakes cancel before the absolute value in an ensemble prediction.
    x.fill(2.)
    x[:, 28:] = -2.
    records = list(sensitivity("CR2", x, raw, {"EDT": curve}, ["9-000"], trials))
    assert records[2][6] == -1.
    assert records[2][11] == 1.
    assert records[0][11] == records[1][11] == -1.
    with pytest.raises(ValueError):
        list(sensitivity("CR2", x, raw, {"EDT": curve}, ["9-000"], trials[::-1]))


def test_count_rejects_missing_runs_and_preserves_joint_signs():
    data = [[1., -1.]]*28+[[1., 1.]]*28
    assert count(data) == [1, 1, 2, 2, 1, 2, 1, 28]
    with pytest.raises(ValueError):
        count(data[:-1])
    with pytest.raises(ValueError):
        together({"CR2": {"9-000": data}, "CR4": {"18-000": data[1:]}})


def read(name):
    folder = Path(__file__).resolve().parents[1] / "tools" / "data"
    with (folder / (name+".csv")).open(newline="") as stream:
        return list(csv.DictReader(stream))


@pytest.mark.parametrize("suffix", ["", "_transfer"])
def test_known_seeds_reproduce_the_original_single_grids(suffix):
    def selected(row):
        return row["origin"] in ("9-000", "13.5-000", "", "treble") and (
            not row["seed"] or row["seed"] in TRIALS)

    def controls(name):
        return sorted(tuple(r.items()) for r in read(name+suffix) if selected(r))

    assert controls("wave_spacing") == controls("grid_resolution")


def test_transfer_coverage():
    data = read("wave_spacing_transfer")
    assert len(data) == 8+len(MODES["CR2"])*len(SEEDS)*26
    results = list(transfer_margins(data, SEEDS))
    assert {m for m, _, _ in results} == set(MODES["CR2"])
    for _, gains, wins in results:
        assert wins <= len(SEEDS) and np.isfinite(gains).all()


def test_limits_reproduce_per_seed_and_per_band_scores():
    data = read("wave_spacing")
    limits = read("wave_spacing_limits")
    bands = read("wave_spacing_bands")
    steps = precision()
    assert len(limits) == (3*2+4*3)*2*2*3
    assert len(bands) == (3*2+4*3)*len(FREQ)
    assert len(data) == 4*(7+(3*2+4*3)*len(SEEDS))
    for ref in ("chart", "sofa"):
        for room, keys in [("CR2", ("EDT", "Ts", "C50")), ("CR4", ("EDT", "Ts", "C50", "D50"))]:
            assert set(differences(data, room, ref, "1")) == set(MODES[room])
            for mode, series in differences(data, room, ref, "0").items():
                for i, vector in enumerate(zip(*series)):
                    metric = keys[i % len(keys)]
                    stat, tag = ("mean", "mean") if i < len(keys) else ("spread", "sd")
                    rows = [r for r in limits if (r["room"], r["origin"], r["reference"],
                            r["metric"], r["stat"]) == (room, mode, ref, metric, stat)]
                    assert [r["series"] for r in rows] == ["initial", "repeat", "all"]
                    for r, group in zip(rows, (vector[:28], vector[28:], vector)):
                        m = fmean(group)
                        assert m == pytest.approx(float(r["margin"]), rel=0, abs=1e-12)
                        bound = steps[metric]*(1.5 if ref == "chart" else .5)
                        assert m-bound-1e-12 <= float(r["rounding_floor"]) <= m+1e-12
                        assert float(r["omit_min"]) <= m+1e-12
                        assert float(r["omit_max"]) >= m-1e-12
                    selection = [r for r in bands if r["room"] == room and r["origin"] == mode
                                 and r["metric"] == metric]
                    assert [int(r["hz"]) for r in selection] == FREQ
                    errors = [abs(float(r[f"treble_{tag}"])-float(r[f"{ref}_{tag}"]))
                              - float(r[f"{ref}_{tag}_mae"]) for r in selection]
                    assert fmean(errors) == pytest.approx(fmean(vector), rel=0, abs=1e-12)
