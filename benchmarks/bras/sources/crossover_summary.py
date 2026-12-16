"""Audit joint room wins and sensitivity to a single seed or frequency omission."""
import argparse
import csv
from pathlib import Path
from statistics import fmean

from benchmarks.treble import DATA as TREBLE_DATA

SEEDS = tuple(range(1234, 14235, 1000))
CHECK = tuple(range(15234, 28235, 1000))


def read(folder, suffix=""):
    with (folder / f"driver_crossover{suffix}.csv").open(newline="") as stream:
        return list(csv.DictReader(stream))


def positive(vector):
    return sum(value > 0 for value in vector)


def margins(rows, room, layout, grid, mix, reference, ddof):
    """Return one vector of Treble minus Auralis absolute errors per seed or ensemble."""
    metrics = ["EDT", "Ts", "C50"] + (["D50"] if room == "CR4" else [])
    scores = {}
    for r in rows:
        if (r["room"], r["reference"], r["ddof"]) != (room, reference, ddof):
            continue
        if r["model"] != "treble" and (r["layout"], r["grid"], r["mix"]) != (layout, grid, mix):
            continue
        key = (r["seed"], r["metric"])
        if key in scores:
            raise ValueError("Duplicate score")
        scores[key] = r
    series = tuple(map(str, CHECK if layout.endswith("-check") else SEEDS))
    seeds = (*series, "first", "repeat", "ensemble") if grid == "rot9" else (*series[:7], "first")
    if set(scores) != {(s, m) for s in ("", *seeds) for m in metrics}:
        raise ValueError("Missing or unexpected scores")
    return {s: [float(scores["", m][k])-float(scores[s, m][k])
                for k in ("mean_mae", "sd_mae") for m in metrics] for s in seeds}


def counts(values):
    """Count wins after scoring each run, averaging predictions or dropping one run."""
    seeds = [s for s in values if s.isdigit()]
    n = len(values["first"])
    trials = [values[s] for s in seeds]
    means = [fmean(col) for col in zip(*trials)]
    omissions = [all(fmean(col[:i]+col[i+1:]) > 0 for col in zip(*trials))
                 for i in range(len(trials))]
    return (n, positive(means), positive(values.get("ensemble", values["first"])),
            sum(positive(x) == n for x in trials), sum(omissions), len(trials))


def frequency_counts(rows, room, layout, grid, mix, reference):
    """Count single band omissions favouring Auralis on population spread for each metric."""
    target, error = ("chart_sd", "sd_mae") if reference == "chart" else ("sofa_sd", "sofa_sd_mae")
    margins = {}
    for r in rows:
        if (r["room"], r["layout"], r["grid"], r["mix"]) != (room, layout, grid, mix):
            continue
        bands = margins.setdefault(r["metric"], {})
        if r["hz"] in bands:
            raise ValueError("Duplicate band")
        bands[r["hz"]] = abs(float(r["treble_sd"])-float(r[target])) - float(r[error])
    metrics = ["EDT", "Ts", "C50"] + (["D50"] if room == "CR4" else [])
    if set(margins) != set(metrics) or any(len(bands) != 17 for bands in margins.values()):
        raise ValueError("Incomplete spread table")
    return [sum(sum(margins[m].values()) > x for x in margins[m].values()) for m in metrics]


def combined(first, check):
    """Pool per-run errors over both seed sets, without averaging predictions."""
    if ({s for s in first if s.isdigit()} != set(map(str, SEEDS))
            or {s for s in check if s.isdigit()} != set(map(str, CHECK))):
        raise ValueError("Expected two disjoint series of fourteen seeds")
    rows = [v for series in (first, check) for s, v in series.items() if s.isdigit()]
    if len(set(map(len, rows))) != 1:
        raise ValueError("Inconsistent room metrics")
    return [fmean(col) for col in zip(*rows)]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, nargs="?", default=TREBLE_DATA)
    folder = parser.parse_args().folder
    rows, bands = read(folder), read(folder, "_bands")
    cases = sorted({(r["room"], r["layout"], r["grid"], r["mix"], r["reference"], r["ddof"])
                    for r in rows if r["model"] == "auralis"})
    print("room layout grid mix reference ddof total average ensemble joint omit_seed seeds",
          "omit_band_spread_EDT_Ts_C50_D50")
    for case in cases:
        freq = frequency_counts(bands, *case[:-1]) if case[-1] == "0" else ["-"]
        print(*case, *counts(margins(rows, *case)), *freq)
    print("Combined margins in metric order, first means and then population spread")
    for room, layout, grid, mix, ref, ddof in cases:
        if layout.endswith("-check") and ddof == "0":
            args = grid, mix, ref, ddof
            original = margins(rows, room, layout[:-6], *args)
            check = margins(rows, room, layout, *args)
            print(room, layout[:-6], grid, mix, ref, *combined(original, check))
