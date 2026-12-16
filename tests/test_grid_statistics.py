"""Check spatial variance identities and the archived position averages."""
import csv
from pathlib import Path
import sys

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
from grid_statistics import FREQ, METHODS, TRIALS, deviations


def test_reversed_positions_keep_spread_but_cancel_in_the_mean():
    x = np.array([[-1., 1.], [1., -1.]])[:, None, :, None, None]
    result, lost = deviations(x)
    np.testing.assert_array_equal(result.ravel(), [0., 1., 1.])
    np.testing.assert_array_equal(lost, 1.)
    shifted = x+np.array([3., 9.])[:, None, None, None, None]
    np.testing.assert_array_equal(deviations(shifted)[0], result)


def test_same_shape_different_amplitudes():
    x = np.array([[-1., 1.], [-3., 3.]])[:, None, :, None, None]
    result, lost = deviations(x)
    np.testing.assert_allclose(result.ravel(), [2., 2., np.sqrt(5.)])
    np.testing.assert_array_equal(lost, 1.)
    with pytest.raises(ValueError):
        deviations(x[:1])
    with pytest.raises(ValueError):
        deviations(np.full_like(x, np.nan))


def read(name):
    folder = Path(__file__).resolve().parents[1] / "tools" / "data"
    with (folder / (name+".csv")).open(newline="") as stream:
        return list(csv.DictReader(stream))


def test_spread_controls_match_all_prior_runs():
    controls = {}
    keys = ("room", "metric", "reference", "ddof", "seed")
    for name, mapping in [
            ("room_offsets", {"pair-prediction": "second", "eight-prediction": "eight"}),
            ("wall_grids", {"fourth-pair": "fourth"}),
            ("grid_subdivision", {"x3-second-pair": "second-x3", "x3-fourth-pair": "fourth-x3"})]:
        for row in read(name):
            if row["origin"] in mapping and row["seed"].isdigit():
                key = mapping[row["origin"]], *(row[k] for k in keys)
                controls[key] = float(row["sd_mae"])
    rows = read("grid_statistics")
    assert len(controls) == len(rows) == (3*7+2*4)*4*len(TRIALS)
    for row in rows:
        key = row["grids"], *(row[k] for k in keys)
        assert float(row["position"]) == pytest.approx(controls.pop(key), abs=1e-12, rel=0)
        assert all(np.isfinite(float(row[k])) for k in (*METHODS, "treble"))


def test_population_spreads_are_ordered():
    rows = read("grid_statistics_bands")
    assert len(rows) == (3*7+2*4)*len(FREQ)
    for row in rows:
        point, average, rms = [float(row[k]) for k in METHODS]
        assert 0 <= point <= average+1e-12 and average <= rms+1e-12
        assert float(row["lost_variance"]) >= 0
