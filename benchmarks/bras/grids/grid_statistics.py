"""Separate spatial variation from variation across wave grid placements."""
import argparse
import csv
from pathlib import Path

import numpy as np

from benchmarks.bras.grids.grid_symmetry import FREQ, PAIRS, TRIALS, compare
from benchmarks.bras.grids.grid_subdivision import captures_for_room
from benchmarks.bras.grids.offset_scores import AXES, offsets
from benchmarks.bras.grids.wall_grid_scores import changes

METHODS = ("position", "deviation", "variance")
SUMMARY = ("room", "grids", "metric", "reference", "ddof", "seed", "treble", *METHODS)
BANDS = ("room", "grids", "metric", "hz", "chart", "sofa", "treble", *METHODS, "lost_variance")


def grids(room, second, fourth, captures, size):
    """Return all eight second order grids and the two fourth order grids."""
    shifts = offsets(second, room, size)[:len(AXES)]
    if room == "CR4":
        extra = captures_for_room(room, second, fourth, captures, size)
    else:
        extra = changes(room, second, fourth, size)
    np.testing.assert_array_equal(shifts[:2], extra[:2])
    return np.concatenate([shifts, extra[2:]])


def deviations(x):
    """Estimate population spread over positions, keeping grids and ray seeds separate."""
    if x.ndim != 5 or min(x.shape[0], x.shape[2]) < 2 or not np.isfinite(x).all():
        raise ValueError("Expected finite grids by seeds, positions, bands and metrics")
    per_grid = x.std(axis=2)
    point = x.mean(axis=0).std(axis=1)
    average = per_grid.mean(axis=0)
    rms = np.sqrt((per_grid**2).mean(axis=0))
    # Centre each grid separately. A common shift of all positions adds no spatial spread.
    centred = x-x.mean(axis=2, keepdims=True)
    lost = centred.var(axis=0).mean(axis=1)
    np.testing.assert_allclose(rms**2, point**2+lost, rtol=1e-12, atol=1e-14)
    return np.stack([point, average, rms]), lost


def report(room, sim, raw, curves):
    """Score only the spread curves, with equal weights for all grids in each group."""
    groups = {"second": sim[:2], "eight": sim[:8], "fourth": sim[8:10]}
    if room == "CR4":
        groups.update({"second-x3": sim[10:12], "fourth-x3": sim[12:14]})
    shape = (14 if room == "CR4" else 10, len(TRIALS), len(PAIRS), len(FREQ), 4)
    if sim.shape != shape or raw.shape != shape[2:]:
        raise ValueError("Incomplete room records")
    totals, bands = [], []
    for group, values in groups.items():
        sd, lost = deviations(values)
        for i, (metric, curve) in enumerate(curves.items()):
            chart = curve["bras_sd"]
            sofa = raw[:, :, i].std(axis=0)
            treble = curve["treble_sd"]
            for j, hz in enumerate(FREQ):
                bands.append([room, group, metric, hz, chart[j], sofa[j], treble[j],
                              *sd[:, :, j, i].mean(axis=1), lost[:, j, i].mean()])
            for ddof in (0, 1):
                scale = np.sqrt((len(PAIRS)-ddof)/len(PAIRS))
                for label, target in (("chart", scale*chart), ("sofa", sofa)):
                    control = np.mean(abs(scale*treble-target))
                    errors = abs(sd[:, :, :, i]-target).mean(axis=2)
                    for seed, row in zip(TRIALS, errors.T):
                        totals.append([room, group, metric, label, ddof, seed, control, *row])
    return totals, bands


def write(folder, tables):
    """Write all seed errors and population spread by band, without raw pressure data."""
    folder.mkdir(parents=True, exist_ok=True)
    for suffix, header, rows in zip(("", "_bands"), (SUMMARY, BANDS), tables):
        with (folder / f"grid_statistics{suffix}.csv").open("w", newline="") as stream:
            writer = csv.writer(stream, lineterminator="\n")
            writer.writerow(header)
            writer.writerows(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("mesh", "rows", "checks", "second", "fourth", "subdivision",
                 "chart2", "chart4", "sofa2", "sofa4", "output"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    tables = ([], [])
    for room, folder, chart, sofa in (("CR2", args.mesh, args.chart2, args.sofa2),
                                      ("CR4", args.rows, args.chart4, args.sofa4)):
        arrays = compare(room, folder, args.checks, args.second, args.fourth, args.subdivision,
                         chart, sofa, workers=args.workers, loader=grids, mix=np.asarray,
                         parameters_only=True)
        for dest, rows in zip(tables, report(room, *arrays)):
            dest.extend(rows)
    write(args.output, tables)
