"""Check geometry resolution, archived controls and completeness of the auditorium scores."""
import csv
from pathlib import Path
from statistics import fmean
import sys

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
from grid_subdivision import MODES, check_factor, predictions
from offset_scores import TRIALS
from offset_summary import room_errors
from room_curves import FREQ


def test_reject_mix_of_coarse_and_fine_geometry(tmp_path):
    path = tmp_path / "geometry.log"
    for text in ("", "subgrid x2", "subgrid x3, reused\nsubgrid x2", "subgrid x30"):
        path.write_text(text)
        with pytest.raises(ValueError):
            check_factor(path, 3)
    path.write_text("subgrid x3, first\nsubgrid x3, reused")
    check_factor(path, 3)


def test_averages_keep_resolution_and_closure_separate():
    x = np.arange(8)[:, None]**2
    expected = [0, 1, .5, 4, 9, 6.5, 16, 25, 20.5, 36, 49, 42.5]
    np.testing.assert_array_equal(predictions(x)[:, 0], expected)
    with pytest.raises(ValueError):
        predictions(x[:-1])


def read(name):
    path = Path(__file__).resolve().parents[1] / "tools" / "data" / (name+".csv")
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def test_coarse_results_reproduce_all_saved_errors():
    rows = read("grid_subdivision")
    keys = sorted(set(rows[0])-{"origin"})
    expected = [(r["origin"], *(r[k] for k in keys)) for r in read("wall_grids")
                if r["room"] == "CR4"]
    actual = [(r["origin"][3:], *(r[k] for k in keys)) for r in rows
              if not r["origin"] or r["origin"].startswith("x2-")]
    assert sorted(actual) == sorted(expected)


def test_band_errors_reproduce_the_seed_averages():
    rows = read("grid_subdivision")
    bands = read("grid_subdivision_bands")
    assert len(rows) == 4*4*(1+len(MODES)*len(TRIALS))
    assert len(bands) == len(MODES)*4*len(FREQ)
    for ref in ("chart", "sofa"):
        results = dict(room_errors(rows, "CR4", ref, "0"))
        assert set(results) == {"treble", *MODES}
        for mode in MODES:
            for i, metric in enumerate(("EDT", "Ts", "C50", "D50")):
                selection = [r for r in bands if r["origin"] == mode and r["metric"] == metric]
                assert [int(r["hz"]) for r in selection] == FREQ
                for j, field in enumerate(("mean", "sd")):
                    s = fmean(x[i+j*4] for x in results[mode])
                    error = fmean(float(r[f"{ref}_{field}_mae"]) for r in selection)
                    assert s == pytest.approx(error, abs=1e-12)
