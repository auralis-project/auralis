"""Compare five wall treatments on the same BRAS recordings at fixed resolution."""
import argparse
import csv
from pathlib import Path

import numpy as np

from benchmarks.bras.rooms.transfer_check import PAIRS, load, metrics

GROUPS = (("CR2", "table"), ("CR3", "manifest"), ("CR3", "initial"),
          ("CR4", "table"), ("CR4", "initial"))
METHODS = ("fdtd", "aniso", "fourth", "both", "aligned")


def scores(paths, fine=False):
    """Require a complete paired experiment with identical measurements within each room."""
    groups = GROUPS[-2:] if fine else GROUPS
    methods = METHODS[:2] if fine else METHODS
    references = {}
    runs = {}
    for path in paths:
        with np.load(path) as data:
            room, materials = str(data["room"]), str(data["materials"])
            if (room, materials) not in groups or "fc" not in data:
                raise ValueError(f"Unexpected protocol in {path}")
            cap = data.get("subgrid_cap", 450_000_000)
            if cap != (1_500_000_000 if fine else 450_000_000):
                raise ValueError(f"Unexpected subgrid cap in {path}")
        key, sim, ref = load(path, room=room, materials=materials)
        method, layout, ppw = key
        if method not in methods or layout != "table" or ppw != 9:
            raise ValueError(f"Unexpected method, layout or resolution in {path}")
        if not np.array_equal(references.setdefault(room, ref), ref):
            raise ValueError(f"Different recordings in {room}")
        run = room, materials, method
        if run in runs:
            raise ValueError(f"Duplicate run {run}")
        runs[run] = np.array([metrics(x, y) for x, y in zip(sim, ref)])
    missing = [(r, m, w) for r, m in groups for w in methods if (r, m, w) not in runs]
    if missing:
        raise ValueError(f"Missing runs {missing}")
    return runs


def report(runs, output):
    """Save individual errors and print paired MAE changes in dB across ten positions."""
    with output.open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["room", "materials", "pair", "method", "mae_db", "rmse_db", "correlation"])
        for room, materials in GROUPS:
            if (room, materials, "fdtd") not in runs:
                continue
            methods = METHODS if (room, materials, "both") in runs else METHODS[:2]
            print(room, materials)
            for method in methods:
                values = runs[room, materials, method]
                for pair, row in zip(PAIRS, values):
                    writer.writerow([room, materials, pair, method, *[f"{v:.8f}" for v in row]])
                print(method, "mean MAE, RMSE, r", values.mean(axis=0).round(5))
            base, aniso, *rest = (runs[room, materials, w][:, 0] for w in methods)
            if not rest:
                print("anisotropy", (aniso - base).mean(), "negative count", sum(aniso < base))
                continue
            fourth, both, aligned = rest
            for label, delta in (("anisotropy", aniso - base), ("order", fourth - base),
                                 ("interaction", both - aniso - fourth + base),
                                 ("rotation", aligned - both), ("combined", aligned - base)):
                print(label, "mean, median, p90, negative count", round(delta.mean(), 5),
                      *np.percentile(delta, [50, 90]).round(5), int((delta < 0).sum()))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("runs", type=Path, nargs="+")
    parser.add_argument("--fine", action="store_true", help="CR4 subgrid control only")
    args = parser.parse_args()
    report(scores(args.runs, args.fine), args.output)
