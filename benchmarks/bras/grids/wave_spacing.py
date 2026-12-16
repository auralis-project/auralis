"""Compare single wave grids with the same points per wavelength at a common frequency."""
import argparse
import csv
from pathlib import Path

import numpy as np

from benchmarks.bras.grids.grid_resolution import read_grid
from benchmarks.bras.grids.grid_symmetry import FREQ, TRIALS, compare, report, write_tables
from benchmarks.bras.grids.plot_deviations import DATA, TOLERANCE, audit, read
from benchmarks.bras.rooms.room_protocol import FC
from benchmarks.bras.grids.spacing_summary import MATCHED, MODES, REPEAT

LIMITS = ("room", "origin", "reference", "metric", "stat", "series", "margin",
          "rounding_floor", "omit_min", "omit_max", "bands_ahead", "ensemble_margin")


def matched_ppw(room):
    """Use nine wave points at 1.5 times the higher crossover frequency in both rooms."""
    highest = max(FC[name] for name in MODES)
    return 9*highest/FC[room]


def grids(room, original, dense, fine, size):
    """Verify unchanged bounds and the spacing ratios of the original placements."""
    if float(MATCHED[room].split("-")[0]) != matched_ppw(room):
        raise ValueError("Inconsistent reference frequency")
    fields = []
    for mode, directory, factor in zip(MODES[room], (original, dense, fine), (3, 2, 3)):
        ppw = float(mode.split("-")[0])
        field, meta = read_grid(room, directory, "000", ppw, factor, size)
        if not fields:
            first = meta
        np.testing.assert_array_equal(meta[:, 1:7], first[:, 1:7])
        np.testing.assert_allclose(meta[:, 0]*ppw, first[:, 0]*9, rtol=0, atol=1e-14)
        fields.append(field)
    return np.stack(fields)


def lower_margin(truth, predicted, treble, radius, fixed=False):
    """Minimise the mean absolute error advantage in each band over rounding intervals."""
    if not np.isfinite(radius) or radius < 0:
        raise ValueError("Invalid rounding radius")
    low, high = treble-radius, treble+radius

    def margin(x):
        distance = np.maximum(0., np.maximum(low-x, x-high))
        return distance-np.mean(abs(predicted-x), axis=0)

    if fixed:
        return margin(truth)
    left, right = truth-radius, truth+radius
    # Between the two corners of the distance function and on either side,
    # the margin is concave. A minimum lies at an endpoint of one such piece.
    points = (left, right, np.clip(low, left, right), np.clip(high, left, right))
    return np.minimum.reduce([margin(x) for x in points])


def precision():
    """Recover the assumed per-position decimal step from the archived chart values."""
    steps = {}
    for key, _, _, _, step, error, _ in audit(read(DATA)):
        if error > TOLERANCE:
            raise ValueError("Incompatible population deviation")
        steps["D50" if key == "Definition" else key] = step
    return steps


def sensitivity(room, sim, raw, curves, modes, trials, *, validation=()):
    """Bound rounding effects and omit each third octave in turn on the population scores."""
    expected = TRIALS+REPEAT+validation
    if tuple(trials) != expected or sim.shape[:2] != (len(modes), len(trials)):
        raise ValueError("Missing or reordered runs")
    block = len(TRIALS)
    groups = [("initial", slice(None, block)), ("repeat", slice(block, 2*block))]
    if validation:
        if len(validation) != 2*block or len(set(expected)) != len(expected):
            raise ValueError("Expected two independent validation blocks")
        groups.extend([("original", slice(None, 2*block)),
                       ("new_first", slice(2*block, 3*block)),
                       ("new_last", slice(3*block, None)),
                       ("new", slice(2*block, None))])
    groups.append(("all", slice(None)))
    steps = precision()
    for mode, values in zip(modes, sim):
        for i, (metric, curve) in enumerate(curves.items()):
            for stat, reduce, tag in (("mean", np.mean, ""), ("spread", np.std, "_sd")):
                estimate = reduce(values[..., i], axis=1)
                treble = curve["treble"+tag]
                targets = (("chart", curve["bras"+tag]), ("sofa", reduce(raw[..., i], axis=0)))
                for ref, truth in targets:
                    for part, subset in groups:
                        x = estimate[subset]
                        pooled = reduce(values[subset, ..., i].mean(axis=0), axis=0)
                        ensemble = np.mean(abs(treble-truth)-abs(pooled-truth))
                        margin = abs(treble-truth)-np.mean(abs(x-truth), axis=0)
                        bound = lower_margin(truth, x, treble, steps[metric]/2, ref == "sofa")
                        omitted = (margin.sum()-margin)/(len(FREQ)-1)
                        yield [room, mode, ref, metric, stat, part, margin.mean(), bound.mean(),
                               omitted.min(), omitted.max(), int(np.sum(margin > 0)),
                               ensemble]


def tables(room, sim, raw, curves, modes, trials):
    """Keep the per-seed scores, pooled band table and sensitivity checks separate."""
    rows, bands = report(room, sim, raw, curves, modes, trials)
    for row in rows:
        if row[1]:
            row[2] = "rot"+row[1].split("-")[0]
    return rows, bands, list(sensitivity(room, sim, raw, curves, modes, trials))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("room", choices=MODES)
    for name in ("folder", "checks", "repeat", "original", "dense", "fine", "chart", "sofa"):
        parser.add_argument(name, type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--plots", nargs=2, type=Path)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    room = args.room
    extra = args.repeat / ("check"+room[-1]), REPEAT
    result = compare(room, args.folder, args.checks, args.original, args.dense, args.fine,
                     args.chart, args.sofa, args.plots, args.workers, loader=grids,
                     modes=MODES[room], mix=np.asarray, extra=extra, room_report=tables)
    rows, bands, limits, transfers = result
    name = f"wave_spacing_{room}"
    write_tables(args.output, (name, name+"_bands", "wave_spacing_transfer"),
                 (rows, bands, transfers))
    with (args.output / f"{name}_limits.csv").open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(LIMITS)
        writer.writerows(limits)
