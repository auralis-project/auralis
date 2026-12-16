"""Verify the wall grid controls, transfer comparisons and integration windows."""
import csv
from statistics import fmean

import numpy as np
import pytest

from benchmarks.treble import DATA as TREBLE_DATA
from benchmarks.bras.grids.offset_summary import room_errors, transfer_margins
from benchmarks.bras.rooms.room_curves import FREQ, thirds
from benchmarks.bras.sources.room_driver import GRIDS
from benchmarks.bras.grids.third_octave_grid import masks
from benchmarks.bras.grids.wall_grid_scores import (
    FS, MODES, TRIALS, WINDOWS, analyse, cases, split_levels,
)

from benchmarks.bras.grids import wall_grids


def test_fourth_order_is_scoped_to_the_capture(monkeypatch):
    original = GRIDS["rot9"].copy()

    def check(*args):
        assert GRIDS["rot9"] == dict(original, fdtd_wall_order4=True)
        raise RuntimeError("test capture")

    monkeypatch.setattr(wall_grids, "run", check)
    with pytest.raises(RuntimeError, match="test capture"):
        wall_grids.capture("CR2", None, None, None, None, None, "low", "000")
    assert GRIDS["rot9"] == original
    np.testing.assert_array_equal(cases([1., 3., 4., 8.]), [1., 3., 2., 4., 8., 6.])


def test_broadband_cut_agrees_with_explicit_windowed_filtering():
    rng = np.random.default_rng(42)
    x = rng.normal(size=(3, 4096))
    stop = 1567
    mask = rng.uniform(size=(3, 2049))
    mask[:, [0, -1]] = 0

    def energy(values):
        z = np.fft.rfft(values)
        y = np.fft.irfft(mask[:, None, :]*z)
        return (y*y).sum(axis=(1, 2))

    early = x.copy()
    early[:, stop:] = 0
    expected = 10*np.log10(energy(early)/energy(x-early))
    actual = split_levels(np.fft.rfft(x), mask**2, stop)
    np.testing.assert_allclose(actual, expected, atol=1e-12, rtol=0)
    mask[0, 0] = 1
    with pytest.raises(ValueError, match="DC"):
        split_levels(np.fft.rfft(x), mask**2, stop)


def test_prearrival_windows_keep_the_cutoff_fixed():
    x = np.random.default_rng(77).normal(size=FS)*np.exp(-7*np.arange(FS)/FS)
    x[:400] = 0
    n = 1 << (len(x)+FS-1).bit_length()
    bank = masks("nominal", n, FS)
    original, windows = analyse(x[None, None], n, bank, bank**2)
    np.testing.assert_allclose(original[0], thirds(x, FS), atol=1e-12, rtol=0)
    np.testing.assert_array_equal(windows[..., 0], original[..., 2])
    assert np.all(np.diff(windows[..., :3], axis=-1) >= -1e-12)
    assert windows[0, 0, 2] > windows[0, 0, 0]


def read(name):
    path = TREBLE_DATA / (name+".csv")
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def test_archived_original_grids_are_unchanged():
    old, new = read("room_offsets"), read("wall_grids")
    assert len(new) == 7*4*(1+len(TRIALS)*len(MODES))
    controls = {"": "", "000": "second-000", "111": "second-111",
                "pair-prediction": "second-pair"}
    keys = sorted(set(new[0])-{"origin"})
    expected = sorted((controls[r["origin"]], *(r[k] for k in keys)) for r in old
                      if r["origin"] in controls and (not r["seed"] or r["seed"].isdigit()))
    assert expected == sorted((r["origin"], *(r[k] for k in keys)) for r in new
                              if r["origin"] in controls.values())


def test_complete_room_and_transfer_scores():
    rows = read("wall_grids")
    for room in ("CR2", "CR4"):
        for ref in ("chart", "sofa"):
            for ddof in ("0", "1"):
                results = dict(room_errors(rows, room, ref, ddof))
                assert set(results) == {"treble", *MODES}
    transfers = read("wall_grids_transfer")
    assert len(transfers) == 8+26*len(MODES)*len(TRIALS)
    margins = {name: (gains, count) for name, gains, count in transfer_margins(transfers)}
    for mode in ("fourth-000", "fourth-pair"):
        gains, count = margins[mode]
        assert count == len(TRIALS)
        assert min(gains) > 0
    assert margins["fourth-111"][0][2] < 0


def test_band_scores_reproduce_the_onset_control():
    rows = read("wall_grids")
    bands = read("wall_grids_clarity")
    assert len(bands) == 2*len(MODES)*len(WINDOWS)*len(FREQ)
    for room in ("CR2", "CR4"):
        for mode in MODES:
            group = [r for r in bands if r["origin"] == mode and r["room"] == room]
            for w in WINDOWS:
                assert [int(r["hz"]) for r in group if r["window"] == w] == FREQ
            for ref in ("chart", "sofa"):
                scores = [r for r in rows if r["origin"] == mode and r["room"] == room
                          and r["metric"] == "C50" and r["ddof"] == "0" and r["reference"] == ref]
                assert len(scores) == len(TRIALS)
                for key in ("mean_mae", "sd_mae"):
                    expected = fmean(float(r[key]) for r in scores)
                    actual = fmean(float(r[ref+"_"+key]) for r in group if r["window"] == "onset")
                    assert actual == pytest.approx(expected, abs=1e-12)


def test_filtered_pressure_addition_matches_direct_waveform_sum():
    rng = np.random.default_rng(814)
    bank = masks("nominal", 131072, FS)[:3]
    identity = np.broadcast_to(np.eye(3), (65537, 3, 3))
    x, delta = rng.normal(size=(2, 3, 1, FS))*np.exp(-7*np.arange(FS)/FS)
    args = (131072, bank, bank**2, identity, [1., 2., 3.])
    combined = analyse(x+delta, *args)
    parts = analyse(delta, *args, base=x)
    for result, reference in zip(parts, combined):
        np.testing.assert_allclose(result, reference, rtol=0, atol=1e-12)


def test_pooled_wins_do_not_mix_grid_choices():
    rows = read("wall_grids")
    for reference in ("chart", "sofa"):
        for room, index in (("CR2", 5), ("CR4", 4)):
            results = dict(room_errors(rows, room, reference, "0"))
            control = results["treble"][0]
            for mode in ("fourth-000", "fourth-pair"):
                cases = np.asarray(results[mode])
                losses = np.flatnonzero(cases.mean(0) >= control).tolist()
                wins_all = (room == "CR2") == (mode == "fourth-000")
                assert losses == ([] if wins_all else [index])
                if room == "CR2" and mode == "fourth-000" and reference == "chart":
                    assert cases[:14, 3].mean() < control[3] < cases[14:, 3].mean()


def test_independent_spectral_sum_matches_both_spacings():
    old, new = read("room_offsets_transfer"), read("wall_grids_transfer")

    def selection(rows, tag):
        return {(r["seed"], r["step_hz"], r["pair"], r["reference"]):
                [float(r[k]) for k in ("mae_db", "rmse_db", "correlation")]
                for r in rows if r["origin"] == tag}

    for control, mode in [("000", "second-000"), ("111", "second-111"),
                          ("pair-prediction", "second-pair")]:
        original, repeated = selection(old, control), selection(new, mode)
        assert len(original) == 26*len(TRIALS)
        assert original.keys() == repeated.keys()
        if control == "000":
            assert original == repeated
        else:
            # Evaluating each spacing directly changes the order of level reductions.
            np.testing.assert_allclose([original[k] for k in original],
                                       [repeated[k] for k in original], atol=1e-12, rtol=0)
