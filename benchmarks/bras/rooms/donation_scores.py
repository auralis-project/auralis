"""Separate effects of boundary volume smoothing and directional face apertures."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np

from benchmarks.bras.rooms.room_spread import FC, FREQ, PAIRS, read_runs


def contrasts(values):
    """Return conditional changes, interaction and symmetric shares of the diagonal."""
    iso0, iso8, axis0, axis8 = values
    no_smoothing = axis0 - iso0
    smoothing = axis8 - iso8
    stop_iso = iso0 - iso8
    stop_axis = axis0 - axis8
    return dict(iso0=iso0, iso8=iso8, axis0=axis0, axis8=axis8,
                axis_effect0=no_smoothing, axis_effect8=smoothing,
                interaction=smoothing - no_smoothing,
                axis_share=(no_smoothing + smoothing) / 2,
                stop_smoothing_share=(stop_iso + stop_axis) / 2)


def cells(room, chart, paths):
    """Require the same positions, seeds, tails and measurements for all four cells."""
    groups = {0: [], 8: []}
    spectra = {}
    for path in paths:
        record = json.loads(path.read_text())
        s = record["summary"]
        cfg = s["engine"]
        smooth = cfg.get("fdtd_smooth_apertures", False)
        directional = cfg.get("fdtd_conformal_aniso", False) or smooth
        sweeps = s.get("donation", {}).get("sweeps", 0 if directional and not smooth else 8)
        if type(sweeps) is not int or sweeps not in groups:
            raise ValueError(f"Unexpected smoothing count in {path}")
        groups[sweeps].append(path)
        spectrum = record["spectrum_mae_db"]
        if set(spectrum) != set(PAIRS) or not np.isfinite(list(spectrum.values())).all():
            raise ValueError(f"Invalid transfer spectrum errors in {path}")
        key = cfg.get("seed", 1234), cfg.get("eyring_tail", False), directional, sweeps
        spectra[key] = np.mean([spectrum[p] for p in PAIRS])
    zero, eight = [read_runs(room, chart, groups[n], compare_apertures=True, sweeps=n)
                   for n in (0, 8)]
    curves, direct, raw, layout = zero
    _, smooth, measured, other = eight
    if layout != other or direct.keys() != smooth.keys() or not np.array_equal(raw, measured):
        raise ValueError("Need matched smoothing runs")
    for seed, tail, axis in sorted(direct):
        if axis:
            continue
        levels = [spectra[seed, tail, flag, n] for flag in (False, True) for n in (0, 8)]
        yield dict(room=room, layout=layout, seed=seed, tail="eyring" if tail else "default",
                   metric="spectrum_db", bands="40-200", score="sofa_mae", **contrasts(levels))
        configs = [group[seed, tail, flag] for flag in (False, True) for group in (direct, smooth)]
        for i, (metric, panel) in enumerate(curves.items()):
            low = np.array(FREQ) < FC[room]
            for band, mask in (("low", low), ("high", ~low), ("all", low | ~low)):
                ref = raw[:, mask, i]
                errors = []
                for x in configs:
                    pred = x[:, mask, i]
                    delta = pred.mean(axis=0) - panel["bras"][mask]
                    rmse = np.sqrt(np.mean((pred - ref)**2))
                    errors.append([abs(delta).mean(), delta.mean(), rmse])
                for name, values in zip(("chart_mae", "chart_bias", "sofa_rmse"), zip(*errors)):
                    yield dict(room=room, layout=layout, seed=seed,
                               tail="eyring" if tail else "default", metric=metric,
                               bands=band, score=name, **contrasts(values))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("room", choices=("CR2", "CR4"))
    parser.add_argument("chart", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("runs", type=Path, nargs="+")
    args = parser.parse_args()
    rows = list(cells(args.room, args.chart, args.runs))
    with args.output.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
