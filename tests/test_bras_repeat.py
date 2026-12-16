"""Verify the repeated BRAS comparisons, controls, aggregation and exclusions."""
from pathlib import Path
from statistics import fmean
import sys

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
from bras_coverage import (DATA, FRESH, GRIDS, SEEDS, audit, fixed, join, series,
                           transfer_results)
from bras_repeat import MODES, NEW, new_scores
from offset_summary import read, room_errors, transfer_margins
from room_curves import FREQ
from wave_spacing import sensitivity


def test_separate_series_and_population_margins():
    assert tuple(map(str, NEW)) == FRESH
    assert tuple(map(int, SEEDS+FRESH)) == tuple(range(1234, 112235, 1000))
    x = np.zeros((1, 112, 10, len(FREQ), 4))
    x[:, :56] = 4.
    x[:, 56:84] = -2.
    x[:, 84:] = 1.
    raw = np.zeros_like(x[0, 0])
    curve = {key: np.zeros(len(FREQ)) for key in ("treble_sd", "bras_sd", "bras")}
    curve["treble"] = np.ones(len(FREQ))
    trials = tuple(map(int, SEEDS+FRESH))
    args = "CR2", x, raw, {"EDT": curve}, ("9-000",), trials
    rows, bands, limits = new_scores(*args)
    assert {row[3] for row in rows} == {"", *NEW}
    assert all(row[7] == -.5 for row in bands)
    wins = [r for r in limits if r[2] == "chart" and r[4] == "mean"]
    assert {r[5]: r[6] for r in wins} == {
        "initial": -3., "repeat": -3., "original": -3., "new_first": -1.,
        "new_last": 0., "new": -.5, "all": -1.75}
    assert wins[-2][-1] == .5
    with pytest.raises(ValueError):
        list(sensitivity(*args, validation=NEW[::-1]))
    with pytest.raises(ValueError):
        list(sensitivity(*args[:-1], trials[:56]*2, validation=trials[:56]))


def test_fixed_spectra_and_cr1():
    for ref in ("plot", "sofa"):
        results = fixed(DATA, ref)
        assert len(results) == 34
        assert sum(x == "ahead" for x in results.values()) == (34 if ref == "plot" else 33)
        if ref == "sofa":
            assert results["RS5", "LS1-MP1"] == "tie"


def test_reject_duplicate_and_changed_controls():
    old = [dict(seed="", value=5), *(dict(seed=s) for s in SEEDS)]
    new = [dict(seed="", value=5), *(dict(seed=s) for s in FRESH)]
    assert len(join(old, new)) == 113
    for bad in (new[:-1], new+[new[1]], [dict(seed="", value=4), *new[1:]]):
        with pytest.raises(ValueError):
            join(old, bad)


def test_require_both_transfer_steps_and_all_three_scores():
    rows = series(DATA, "_transfer")
    pair = ("CR2", "LS1-MP4")
    assert transfer_results(rows, "plot", SEEDS)[pair] == "ahead"
    for metric in ("correlation", "rmse_db", "mae_db"):
        sub = [r.copy() for r in rows]
        for r in sub:
            if r["pair"] == pair[1] and r["step_hz"] == "0.25" and r["seed"]:
                r[metric] = "-1" if metric == "correlation" else "100"
        assert transfer_results(sub, "plot", SEEDS)[pair] == "behind"
    with pytest.raises(ValueError):
        transfer_results([r for r in rows if r["step_hz"] == "1.0"], "plot", SEEDS)


def test_archived_cross_checks():
    rows = read(DATA, study="bras_repeat")
    bands = read(DATA, "_bands", "bras_repeat")
    limits = read(DATA, "_limits", "bras_repeat")
    assert len(rows) == 4*(7+15*56)
    assert len(bands) == 15*len(FREQ)
    assert len(limits) == 15*4*7
    prior = read(DATA, "_limits", "wave_spacing")+read(DATA, "_limits", "cr4_tablets")
    for room, modes in MODES.items():
        for ref in ("chart", "sofa"):
            values = dict(room_errors(rows, room, ref, "0", FRESH))
            target, = values.pop("treble")
            assert set(values) == set(modes)
            for mode, matrix in values.items():
                for i, vector in enumerate(zip(*matrix)):
                    n = len(target)//2
                    metric = ("EDT", "Ts", "C50", "D50")[i % n]
                    stat = "mean" if i < n else "spread"
                    key = room, mode, ref, metric, stat

                    def keep(r):
                        fields = ("room", "origin", "reference", "metric", "stat")
                        return tuple(r[k] for k in fields) == key

                    part = {r["series"]: r for r in limits if keep(r)}
                    assert len(part) == 7
                    original = [r for r in prior if keep(r) and r["series"] == "all"]
                    assert original and all(dict(r, series="original") == part["original"]
                                            for r in original)
                    for tag, v in (("new_first", vector[:28]), ("new_last", vector[28:]),
                                   ("new", vector)):
                        expected = target[i]-fmean(v)
                        assert float(part[tag]["margin"]) == pytest.approx(expected, abs=1e-12)
                    combined = fmean(float(part[k]["margin"]) for k in ("original", "new"))
                    assert float(part["all"]["margin"]) == pytest.approx(combined, abs=1e-12)


def test_archived_coverage_and_transfer():
    results = list(audit())
    assert len(results) == 6
    for ref, label, decisions, margins in results:
        assert len(decisions) == 50 and len(margins) == 14
        assert list(decisions.values()).count("tie") == int(ref == "sofa")
        exceptions = {k: v for k, v in decisions.items() if v != "ahead"}
        if ref == "plot":
            assert not exceptions
        else:
            assert exceptions == {("RS5", "LS1-MP1"): "tie", ("CR4", "Ts spread"): "behind"}
        for key, values in margins.items():
            assert len(values) == (112 if label == "all" else 56)
            assert (decisions[key] == "ahead") == (fmean(values) > 0)
    transfer = join(series(DATA, "_transfer"), series(DATA, "_transfer", new=True))
    assert len(transfer) == 8+112*26
    (mode, gains, wins), = transfer_margins(transfer, SEEDS+FRESH)
    assert mode == GRIDS["CR2"] and np.all(np.isfinite(gains)) and wins == 112
    assert min(gains) > 0


def test_pooled_plot_sensitivity():
    limits = read(DATA, "_limits", "bras_repeat")
    rows = [r for r in limits if r["origin"] == GRIDS[r["room"]] and r["series"] == "all"
            and r["reference"] == "chart"]
    assert len(rows) == 14
    for key, n in (("rounding_floor", 10), ("omit_min", 4), ("ensemble_margin", 11)):
        assert sum(float(r[key]) > 0 for r in rows) == n
    _, _, _, curves = next(row for row in audit() if row[:2] == ("plot", "all"))
    assert sum(min(row) > 0 for row in zip(*curves.values())) == 8
    for v in curves.values():
        assert min(fmean(v[:i]+v[i+14:]) for i in range(0, 112, 14)) > 0
