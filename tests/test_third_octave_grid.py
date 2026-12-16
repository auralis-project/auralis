"""Check third octave power coverage and exact reproduction of the nominal analysis."""
import csv
from pathlib import Path
from statistics import fmean
import sys

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
from third_octave_grid import FS, GRIDS, analyse, edges, masks
from room_curves import FREQ, thirds


def test_complementary_power_and_shared_boundaries():
    n = 262144
    f = np.fft.rfftfreq(n, 1/FS)
    span = (f >= FREQ[0]) & (f <= FREQ[-1])
    for mode in GRIDS:
        h = masks(mode, n, FS)
        total = (h*h).sum(0)[span]
        lo, hi = edges(mode).T
        if mode == "nominal":
            assert total.min() < .80 and total.max() > 1.10
        else:
            np.testing.assert_array_equal(lo[1:], hi[:-1])
            np.testing.assert_allclose(total, 1, atol=1e-14, rtol=0)
        if mode in ("binary", "decimal"):
            centers = np.sqrt(lo*hi)
            assert centers[10] == pytest.approx(1000)
            count, factor = (3, 2) if mode == "binary" else (10, 10)
            np.testing.assert_allclose(centers[count:]/centers[:-count], factor)
    with pytest.raises(ValueError, match="Unknown"):
        edges("custom")


def test_analysis_matches_recorded_and_single_driver_responses():
    rng = np.random.default_rng(814)
    x = rng.normal(size=FS)*np.exp(-7*np.arange(FS)/FS)
    n = 1 << (len(x)+FS-1).bit_length()
    banks = [masks(mode, n, FS) for mode in GRIDS]
    measured = analyse(x[None, None], n, banks)
    np.testing.assert_array_equal(measured[0, 0], thirds(x, FS))
    a = np.zeros((3, 1, FS))
    a[0, 0] = x
    identity = np.broadcast_to(np.eye(3), (n//2+1, 3, 3))
    simulated = analyse(a, n, banks, identity, [1, 0, 0])
    # A three-channel batched FFT can round differently from a single-channel FFT.
    np.testing.assert_allclose(simulated, measured, atol=1e-12, rtol=0)
    with pytest.raises(ValueError, match="pressure"):
        analyse(a, n, banks)


def read(name):
    folder = Path(__file__).resolve().parents[1] / "tools" / "data"
    with (folder / (name+".csv")).open(newline="") as stream:
        return list(csv.DictReader(stream))


def test_archive_reproduces_original_predictions_and_treble_scores():
    old = [r for r in read("driver_phase") if r["mix"] in ("", "causal")]
    rows = read("third_octave_grid")
    assert len(rows) == 4*len(old) == 3584
    nominal = [r for r in rows if r["analysis"] == "nominal"]
    keys = sorted(old[0])
    assert sorted(tuple(r[k] for k in keys) for r in old) == sorted(
        tuple(r[k] for k in keys) for r in nominal)
    for mode in GRIDS[1:]:
        def reference(grid):
            return sorted(tuple(r[k] for k in keys) for r in rows if r["analysis"] == grid
                          and r["model"] == "treble" and r["reference"] == "chart")
        assert reference(mode) == reference("nominal")


def test_band_errors_equal_seed_averages():
    scores = read("third_octave_grid")
    bands = read("third_octave_bands")
    assert len(bands) == len(GRIDS)*len(FREQ)*7
    for mode, room, metric in {(r["analysis"], r["room"], r["metric"]) for r in bands}:
        def match(r):
            return (r["analysis"], r["room"], r["metric"]) == (mode, room, metric)
        group = [r for r in bands if match(r)]
        assert [int(r["hz"]) for r in group] == FREQ
        for ref, prefix in [("sofa", "sofa_"), ("chart", "")]:
            trials = [r for r in scores if match(r) and r["ddof"] == "0"
                      and r["reference"] == ref and r["seed"].isdigit()]
            assert len(trials) == 28
            for key in ("mean_mae", "sd_mae"):
                total = fmean(float(r[key]) for r in trials)
                assert fmean(float(r[prefix+key]) for r in group) == pytest.approx(total, abs=1e-12)
