"""Audit joint CR2 and CR4 comparisons and paired changes in CR4 across 56 ray seeds."""
import argparse
from pathlib import Path
from statistics import fmean, stdev

from benchmarks.treble import DATA as TREBLE_DATA
from benchmarks.bras.grids.offset_summary import read, room_errors, transfer_margins
from benchmarks.bras.grids.spacing_summary import SEEDS, count

LABELS = ("EDT", "Ts", "C50", "D50")


def margins(rows, room, ref, ddof):
    """Return per-run advantages over the fixed plot prediction in each metric's own unit."""
    data = dict(room_errors(rows, room, ref, ddof, SEEDS))
    target, = data.pop("treble")
    return {name: [[t-x for t, x in zip(target, row)] for row in runs]
            for name, runs in data.items()}


def effect(base, changed):
    """Return the paired change in advantage and its standard error over ray seeds."""
    if len(base) != len(SEEDS) or len(changed) != len(SEEDS):
        raise ValueError("Expected matched ray series")
    diff = [b-a for a, b in zip(base, changed)]
    return fmean(diff), stdev(diff)/len(diff)**.5


def position_scores(rows, mode, metric):
    """Return mean paired RMS and spread-weighted spatial correlation across bands and runs."""
    selected = [r for r in rows if r["origin"] == mode and r["metric"] == metric
                and r["room"] == "CR4" and r["reference"] == "sofa" and r["ddof"] == "0"]
    if tuple(r["seed"] for r in selected) != SEEDS:
        raise ValueError("Missing or reordered position scores")
    lo, hi, paired = [[float(r[k]) for r in selected] for k in ("lower", "upper", "paired")]
    if not all(0 <= a <= x+1e-10 and x <= b+1e-10 for a, b, x in zip(lo, hi, paired)):
        raise ValueError("Inconsistent bounds on position errors")
    lower, upper, error = (fmean(x*x for x in v) for v in (lo, hi, paired))
    if upper <= lower:
        raise ValueError("Spatial correlation is undefined")
    return fmean(paired), (upper+lower-2*error)/(upper-lower)


def summary(folder, ddof="0"):
    """Match the two rooms by source, grid spacing and seed before counting wins."""
    seats = read(folder, study="cr4_absorption")
    for study, tag in (("wave_spacing", ""), ("driver_coherence", "-coherence")):
        print(study)
        rows = read(folder, study=study)
        spectra = read(folder, "_transfer", study)
        for grid, gains, wins in transfer_margins(spectra, SEEDS):
            if grid == "9-000":
                print("Minimum transfer gains and complete runs", *gains, wins)
        for ref in ("chart", "sofa"):
            small = margins(rows, "CR2", ref, ddof)["9-000"]
            large = margins(seats, "CR4", ref, ddof)
            if large["18-000"+tag] != margins(rows, "CR4", ref, ddof)["18-000"]:
                raise ValueError("Inconsistent rigid control")
            print(ref, "Wins in groups of 14, initial 28, repeat 28, all 56, complete runs")
            print("CR2", *count(small))
            for grid in ("9", "18"):
                rigid, shared = [large[grid+name+tag] for name in ("-000", "-shared")]
                for name, values in (("rigid", rigid), ("shared", shared)):
                    print("CR4", grid, name, *count(values))
                    if grid == "18":
                        print("Both rooms", name, *count([x+y for x, y in zip(small, values)]))
                if ref == "sofa":
                    for metric in LABELS:
                        values = [v for suffix in ("-000", "-shared")
                                  for v in position_scores(seats, grid+suffix+tag, metric)]
                        print("RMS and correlation", grid, metric, *map("{:.6f}".format, values))
                print("CR4 margins for rigid, shared, difference, paired standard error")
                for i, (a, b) in enumerate(zip(zip(*rigid), zip(*shared))):
                    label = "mean" if i < 4 else "spread"
                    values = (fmean(a), fmean(b), *effect(a, b))
                    print(grid, LABELS[i % 4], label, *map("{:.7f}".format, values))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, nargs="?", default=TREBLE_DATA)
    parser.add_argument("--ddof", choices=("0", "1"), default="0")
    summary(**vars(parser.parse_args()))
