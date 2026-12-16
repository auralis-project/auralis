"""Measure the effect of directional wall apertures on BRAS third-octave room curves."""
import argparse
import csv
from pathlib import Path

import numpy as np

from benchmarks.bras.rooms.room_spread import FC, FREQ, read_runs
from benchmarks.bras.rooms.room_orders import sensitivity
from auralis.engine.fdtd import design_crossover


def centre_gain(fc, fs):
    """Signed low-pass amplitude at the band centres with the crossover delay removed."""
    lp, _, delay = design_crossover(fc, fs)
    phase = np.outer(FREQ, np.arange(len(lp)) - delay) * (2 * np.pi / fs)
    return np.cos(phase) @ lp


def compare(room, chart, paths):
    """Keep the per-band means and paired errors for each seed and tail model."""
    curves, runs, raw, layout = read_runs(room, chart, paths, compare_apertures=True)
    gain = centre_gain(FC[room], 44100)
    for (seed, tail, aniso), corrected in sorted(runs.items()):
        if not aniso:
            continue
        baseline = runs[seed, tail, False]
        for i, (metric, panel) in enumerate(curves.items()):
            for j, hz in enumerate(FREQ):
                ref = raw[:, j, i]
                row = dict(room=room, layout=layout, seed=seed,
                           tail="eyring" if tail else "default", metric=metric,
                           hz=hz, crossover=FC[room], low_pass=gain[j],
                           chart=panel["bras"][j], sofa=ref.mean(), treble=panel["treble"][j])
                for name, data in (("base", baseline), ("aniso", corrected)):
                    x = data[:, j, i]
                    row[name] = x.mean()
                    row[name + "_mse"] = np.mean((x - ref)**2)
                yield row


def summary(rows):
    """Pool frequencies within one run and retain its seed for paired comparisons."""
    groups = {}
    for row in rows:
        key = tuple(row[k] for k in ("room", "layout", "tail", "metric", "seed"))
        groups.setdefault(key, []).append(row)
    for (room, layout, tail, metric, seed), data in sorted(groups.items()):
        if [r["hz"] for r in data] != FREQ:
            raise ValueError("Expected one row per third octave in frequency order")
        low = np.array(FREQ) < FC[room]
        for name, keep in (("all", np.ones(len(FREQ), bool)), ("low", low), ("high", ~low)):
            subset = [r for r, include in zip(data, keep) if include]
            for ref in ("chart", "sofa"):
                out = dict(room=room, layout=layout, tail=tail, metric=metric, seed=seed,
                           bands=name, reference=ref)
                errors = {}
                for model in ("treble", "base", "aniso"):
                    error = np.array([r[model] - r[ref] for r in subset])
                    errors[model] = abs(error)
                    out[model + "_mae"] = errors[model].mean()
                    out[model + "_bias"] = error.mean()
                    if model != "treble":
                        mse = [r[model + "_mse"] for r in subset]
                        out[model + "_rmse"] = np.sqrt(np.mean(mse)) if ref == "sofa" else ""
                for model in ("treble", "base"):
                    delta = errors[model] - errors["aniso"]
                    limits = sensitivity(delta)[1:] if name == "all" else ("", "")
                    out[f"vs_{model}_min"], out[f"vs_{model}_max"] = limits
                yield out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("room", choices=("CR2", "CR4"))
    parser.add_argument("chart", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("runs", type=Path, nargs="+")
    parser.add_argument("--bands", type=Path, help="also save individual band means and errors")
    args = parser.parse_args()
    rows = list(compare(args.room, args.chart, args.runs))
    for path, records in ((args.output, list(summary(rows))), (args.bands, rows)):
        if path is not None:
            with path.open("w", newline="") as stream:
                writer = csv.DictWriter(stream, fieldnames=records[0], lineterminator="\n")
                writer.writeheader()
                writer.writerows(records)
