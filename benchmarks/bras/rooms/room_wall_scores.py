"""Compare grid refinement and signed wall fits on matched room simulations."""

import argparse
import csv
import json
from itertools import product
from pathlib import Path

import numpy as np

from benchmarks.bras.rooms.room_orders import sensitivity
from benchmarks.bras.rooms.room_spread import (
    FC, FREQ, KEYS, PAIRS, chart_inputs, plane_limit, read_chart,
)


def compare(room, chart, paths):
    """Require the full design and the same ten reference responses for every run."""
    curves = read_chart(chart, spread=True)
    if list(curves) != KEYS + (["D50"] if room == "CR4" else []):
        raise ValueError("Unexpected chart panels")
    base, man, _ = chart_inputs(room)
    limit = plane_limit(base, man)
    runs = {}
    raw = None
    for path in paths:
        data = json.loads(path.read_text())
        s, t = data["summary"], data["thirds"]
        cfg = s["engine"].copy()
        seed = cfg.pop("seed")
        smooth = cfg.pop("fdtd_smooth_apertures", False)
        model = "baseline"
        records = None
        for name in ("signed", "band"):
            if name + "_wall_diagnostic" in cfg:
                model = name
                records = cfg.pop(name + "_wall_diagnostic")
                break
        ppw = cfg.pop("fdtd_ppw", 9)
        if (
            s["room"] != room
            or s["fc"] != FC[room]
            or s["materials"] != "table"
            or "positions" in s
            or "donation" in s
            or type(smooth) is not bool
            or type(seed) is not int
            or cfg.get("eyring_tail") is not True
            or cfg != {"max_planes": limit, "ism_order": 3, "eyring_tail": True}
            or t["pairs"] != PAIRS
            or t["hz"] != FREQ
            or t["metrics"] != KEYS + ["D50"]
        ):
            raise ValueError(f"Unexpected protocol in {path}")
        key = seed, smooth, ppw, model
        if key in runs:
            raise ValueError(f"Duplicate simulation in {path}")
        sim, measured = (np.asarray(t[k], float) for k in ("auralis", "measured"))
        if any(x.shape != (10, 17, 4) or not np.isfinite(x).all() for x in (sim, measured)):
            raise ValueError(f"Invalid third octaves in {path}")
        if raw is not None and not np.array_equal(raw, measured):
            raise ValueError(f"Different measurement in {path}")
        raw = measured
        fits = {}
        if model != "baseline":
            for field in ("baseline", "signed"):
                values = np.array([m[field] for m in records], float)
                if (
                    values.shape != (len(man["materials"]),)
                    or not np.isfinite(values).all()
                    or np.any(values < 0)
                ):
                    raise ValueError(f"Invalid material errors in {path}")
                fits[field] = np.sqrt(np.mean(values**2))
        runs[key] = sim, fits
    expected = {
        (seed, smooth, ppw, model)
        for seed, smooth in product((1234, 2234, 3234), (False, True))
        for ppw, model in ((9, "baseline"), (12, "baseline"), (9, "signed"), (9, "band"))
    }
    if set(runs) != expected:
        raise ValueError("Expected three seeds, two aperture models and four wall runs")
    for (seed, smooth, ppw, model), (sim, fits) in sorted(runs.items()):
        if fits != runs[1234, False, ppw, model][1]:
            raise ValueError("Material fit changed with seed or aperture model")
        for i, (metric, panel) in enumerate(curves.items()):
            x, y = sim[:, :, i], raw[:, :, i]
            for ref, target in (("chart", panel["bras"]), ("sofa", y.mean(axis=0))):
                error = abs(x.mean(axis=0) - target)
                treble = abs(panel["treble"] - target)
                _, low, high = sensitivity(treble - error)
                yield {
                    "room": room,
                    "seed": seed,
                    "directional": int(smooth),
                    "ppw": ppw,
                    "model": model,
                    "metric": metric,
                    "reference": ref,
                    "treble": treble.mean(),
                    "auralis": error.mean(),
                    "low_mae": error[np.array(FREQ) < FC[room]].mean(),
                    "paired_rmse": np.sqrt(np.mean((x - y) ** 2)) if ref == "sofa" else "",
                    "margin_min": low,
                    "margin_max": high,
                    "alpha_base": fits.get("baseline", ""),
                    "alpha_fit": fits.get("signed", ""),
                }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("room", choices=("CR2", "CR4"))
    parser.add_argument("chart", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("paths", type=Path, nargs="+")
    args = parser.parse_args()
    rows = list(compare(args.room, args.chart, args.paths))
    with args.output.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
