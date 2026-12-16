"""Test third reflections against paired room runs and the published Treble curves."""
import argparse
import csv
from pathlib import Path

import numpy as np

from benchmarks.bras.rooms.room_spread import FREQ, read_runs


def sensitivity(delta):
    """Return mean advantage and its extrema after dropping three adjacent bands."""
    delta = np.asarray(delta, float)
    if delta.shape != (len(FREQ),) or not np.isfinite(delta).all():
        raise ValueError("Expected finite errors for all 17 third octaves")
    trimmed = (delta.sum() - np.convolve(delta, np.ones(3), mode="valid")) / (len(delta) - 3)
    return delta.mean(), trimmed.min(), trimmed.max()


def compare(room, chart, paths):
    """Score both orders against each reference without assuming paired Treble values."""
    curves, runs, raw, layout = read_runs(room, chart, paths, compare_orders=True)
    for (seed, tail, third), sim in sorted(runs.items()):
        if not third:
            continue
        base = runs[seed, tail, False]
        for i, (metric, panel) in enumerate(curves.items()):
            measured = raw[:, :, i]
            second, third_values = base[:, :, i], sim[:, :, i]
            for ref in ("chart", "sofa"):
                target = panel["bras"] if ref == "chart" else measured.mean(axis=0)
                treble = abs(panel["treble"] - target)
                e2 = abs(second.mean(axis=0) - target)
                e3 = abs(third_values.mean(axis=0) - target)
                row = dict(room=room, layout=layout, seed=seed,
                           tail="eyring" if tail else "default", metric=metric, reference=ref,
                           treble=treble.mean(), second=e2.mean(), third=e3.mean())
                for key, delta in (("vs_second", e2 - e3), ("vs_treble", treble - e3)):
                    mean, low, high = sensitivity(delta)
                    row.update({key: mean, key + "_min": low, key + "_max": high})
                for key, values in (("second", second), ("third", third_values)):
                    row[key + "_paired_rmse"] = (np.sqrt(np.mean((values - measured)**2))
                                                  if ref == "sofa" else "")
                yield row


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("room", choices=("CR2", "CR4"))
    parser.add_argument("chart", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("runs", type=Path, nargs="+")
    args = parser.parse_args()
    rows = list(compare(args.room, args.chart, args.runs))
    with args.output.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
