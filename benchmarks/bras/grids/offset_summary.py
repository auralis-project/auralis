"""Audit room scores and the two public CR2 spectra for each wave grid placement."""
import argparse
import csv
from pathlib import Path
from statistics import fmean

from benchmarks.treble import DATA as TREBLE_DATA
from benchmarks.bras.sources.crossover_summary import CHECK, SEEDS

TRIALS = tuple(map(str, SEEDS+CHECK))


def read(folder, suffix="", study="room_offsets"):
    """Read the archived table or an exported copy."""
    with (folder / f"{study}{suffix}.csv").open(newline="") as stream:
        return list(csv.DictReader(stream))


def room_errors(rows, room, reference, ddof, seeds_expected=TRIALS):
    """Return one error vector per seed, with means followed by spatial deviations."""
    metrics = ["EDT", "Ts", "C50"] + (["D50"] if room == "CR4" else [])
    groups = {}
    for r in rows:
        if (r["room"], r["reference"], r["ddof"]) != (room, reference, ddof):
            continue
        if r["seed"] and not r["seed"].isdigit():
            continue
        group = groups.setdefault(r["origin"] or "treble", {})
        key = r["seed"], r["metric"]
        if key in group:
            raise ValueError("Duplicate room score")
        group[key] = r
    for name, group in groups.items():
        seeds = ("",) if name == "treble" else seeds_expected
        if set(group) != {(s, m) for s in seeds for m in metrics}:
            raise ValueError("Incomplete room scores")
        yield name, [[float(group[s, m][k]) for k in ("mean_mae", "sd_mae") for m in metrics]
                     for s in seeds]


def transfer_margins(rows, seeds_expected=TRIALS):
    """Yield the worst pooled margins and the number of seeds winning all eight checks."""
    keys = [(step, pair, ref) for step in ("1.0", "0.25")
            for pair in ("LS1-MP4", "LS2-MP5") for ref in ("plot", "sofa")]
    groups = {}
    for r in rows:
        key = r["step_hz"], r["pair"], r["reference"]
        if key not in keys:
            continue
        group = groups.setdefault(r["origin"], {})
        if (key, r["seed"]) in group:
            raise ValueError("Duplicate transfer score")
        group[key, r["seed"]] = (float(r["mae_db"]), float(r["rmse_db"]), -float(r["correlation"]))
    control = groups.pop("treble")
    if set(control) != {(key, "") for key in keys}:
        raise ValueError("Missing transfer control")
    for mode, group in groups.items():
        if set(group) != {(key, seed) for key in keys for seed in seeds_expected}:
            raise ValueError("Incomplete transfer scores")
        trials = [[a-b for key in keys for a, b in zip(control[key, ""], group[key, seed])]
                  for seed in seeds_expected]
        pooled = [fmean(col) for col in zip(*trials)]
        yield mode, [min(pooled[i::3]) for i in range(3)], sum(min(x) > 0 for x in trials)


def summary(folder, ddof="0", study="room_offsets"):
    """Report separate series, pooled wins and the number of complete single-run wins."""
    rows = read(folder, study=study)
    rooms = ("CR4",) if study == "grid_subdivision" else ("CR2", "CR4")
    for room in rooms:
        for ref in ("chart", "sofa"):
            results = dict(room_errors(rows, room, ref, ddof))
            target, = results.pop("treble")

            def wins(series):
                return sum(fmean(col) < t for col, t in zip(zip(*series), target))

            print(room, ref, "mean errors, spread errors, wins first / repeat / pooled, full runs")
            print("treble", *map("{:.6f}".format, target))
            for mode, values in results.items():
                averages = [fmean(col) for col in zip(*values)]
                full = sum(wins([row]) == len(target) for row in values)
                print(mode, *map("{:.6f}".format, averages),
                      wins(values[:14]), wins(values[14:]), wins(values), full)
    if study == "grid_subdivision":
        return
    print("CR2 minimum pooled margins in MAE, RMS and correlation, full runs")
    for mode, values, count in transfer_margins(read(folder, "_transfer", study)):
        print(mode, *map("{:.6f}".format, values), count)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, nargs="?", default=TREBLE_DATA)
    parser.add_argument("--ddof", choices=("0", "1"), default="0")
    studies = ("room_offsets", "wall_grids", "grid_symmetry", "grid_subdivision", "grid_resolution")
    parser.add_argument("--study", default="room_offsets", choices=studies)
    summary(**vars(parser.parse_args()))
