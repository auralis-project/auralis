"""Compare room means and spatial spread without reconstructing missing paired responses."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np

from benchmarks.bras.rooms.room_curves import FREQ, KEYS, chart_inputs, plane_limit, read_chart
from benchmarks.bras.rooms.room_protocol import FC

PAIRS = [f"LS{s}-MP{m}" for s in (1, 2) for m in range(1, 6)]
COLUMNS = ["room", "layout", "tail", "seed", "metric", "reference", "ddof", "mean_mae",
           "sd_mae", "lower", "upper", "paired", "bands"]


def bounds(mean, sd, target_mean, target_sd):
    """Bound pooled RMSE across positions and bands using population deviations."""
    bias = np.asarray(mean) - target_mean
    return tuple(np.sqrt(np.mean(bias**2 + (sd + sign * target_sd)**2)) for sign in (-1, 1))


def scores(sim, raw, curves, bands):
    """Use both possible chart variance conventions and both measurement analyses."""
    for ddof in (0, 1):
        # A sample deviation for ten positions is larger by sqrt(10 / 9).
        scale = np.sqrt((len(PAIRS) - ddof) / len(PAIRS))
        for key, chart in curves.items():
            i = (KEYS + ["D50"]).index(key)
            x, y = sim[:, bands, i], raw[:, bands, i]
            chart = {k: v[bands] for k, v in chart.items()}
            predicted = {"treble": (chart["treble"], scale * chart["treble_sd"]),
                         "auralis": (x.mean(axis=0), x.std(axis=0))}
            targets = {"chart": (chart["bras"], scale * chart["bras_sd"]),
                       "sofa": (y.mean(axis=0), y.std(axis=0))}
            for ref, (mu, sigma) in targets.items():
                for model, (mean, sd) in predicted.items():
                    lo, hi = bounds(mean, sd, mu, sigma)
                    paired = None
                    if model == "auralis" and ref == "sofa":
                        paired = np.sqrt(np.mean((x - y)**2))
                        if not lo - 1e-10 <= paired <= hi + 1e-10:
                            raise ValueError("Invalid positional error bounds")
                    yield model, [key, ref, ddof, np.mean(abs(mean - mu)),
                                  np.mean(abs(sd - sigma)), lo, hi, paired]


def read_runs(room, chart, paths, compare_planes=False, compare_orders=False,
              compare_apertures=False, sweeps=None):
    """Validate paired runs with only the requested change in image search settings."""
    if sum((compare_planes, compare_orders, compare_apertures)) > 1:
        raise ValueError("Choose one comparison at a time")
    if sweeps is not None and (not compare_apertures or sweeps not in (0, 8)):
        raise ValueError("Explicit smoothing needs an aperture comparison at 0 or 8 sweeps")
    curves = read_chart(chart, spread=True)
    if list(curves) != KEYS + (["D50"] if room == "CR4" else []):
        raise ValueError("Unexpected chart panels for this room")
    runs = {}
    if compare_planes or compare_orders or compare_apertures:
        base, man, _ = chart_inputs(room)
        limit = plane_limit(base, man)
    layout = None
    raw = None
    for path in paths:
        data = json.loads(path.read_text())
        s, t = data["summary"], data["thirds"]
        if "donation" in s and sweeps is None:
            raise ValueError(f"Unexpected volume smoothing override in {path}")
        name = s.get("positions", "table")
        if name not in ("sofa", "table") or (layout is not None and name != layout):
            raise ValueError(f"Inconsistent coordinates in {path}")
        layout = name
        cfg = s["engine"].copy()
        seed = cfg.pop("seed", 1234)
        enabled = cfg.pop("eyring_tail", False)
        full = "max_planes" in cfg
        if compare_orders or compare_apertures or (compare_planes and full):
            count = cfg.pop("max_planes", None)
            if type(count) is not int or count != limit:
                raise ValueError(f"Unexpected plane budget in {path}")
        variant = full
        if compare_orders:
            order = cfg.pop("ism_order", 2)
            if type(order) is not int or order not in (2, 3):
                raise ValueError(f"Unexpected image order in {path}")
            variant = order == 3
        if compare_apertures:
            order = cfg.pop("ism_order", None)
            if type(order) is not int or order != 3:
                raise ValueError(f"Expected third-order images in {path}")
            variant = "fdtd_conformal_aniso" in cfg
            if variant and (cfg.pop("fdtd_conformal_aniso") is not True
                            or cfg.pop("fdtd_wall_order4", None) is not False):
                raise ValueError(f"Unexpected aperture settings in {path}")
            if "fdtd_smooth_apertures" in cfg:
                if (cfg.pop("fdtd_smooth_apertures") is not True or sweeps != 8
                        or variant or "donation" in s):
                    raise ValueError(f"Unexpected smoothed apertures in {path}")
                variant = True
            elif sweeps is not None:
                info = s.get("donation", {})
                count = info.get("sweeps", 0 if variant else 8)
                if (type(count) is not int or count != sweeps
                        or info.get("directional", variant) is not variant):
                    raise ValueError(f"Unexpected volume smoothing settings in {path}")
        if (s["room"] != room or s["fc"] != FC[room] or s["materials"] != "table"
                or cfg or type(enabled) is not bool or type(seed) is not int):
            raise ValueError(f"Unexpected protocol in {path}")
        if (t["pairs"] != PAIRS or t["hz"] != FREQ or t["metrics"] != KEYS + ["D50"]
                or (seed, enabled, variant) in runs):
            raise ValueError(f"Duplicate or mismatched run in {path}")
        for field in ("auralis", "measured"):
            values = np.asarray(t[field], float)
            if values.shape != (10, 17, 4) or not np.isfinite(values).all():
                raise ValueError(f"Invalid third octaves in {path}")
            if field == "auralis":
                runs[seed, enabled, variant] = values
            elif raw is None:
                raw = values
            elif not np.array_equal(raw, values):
                raise ValueError(f"Different measurement in {path}")
    if not runs or any((seed, not tail, full) not in runs for seed, tail, full in runs):
        raise ValueError("Need both tails for each seed")
    if compare_planes or compare_orders or compare_apertures:
        if any((seed, tail, not v) not in runs for seed, tail, v in runs):
            expected = "image orders" if compare_orders else "plane budgets"
            if compare_apertures:
                expected = "aperture models"
            raise ValueError(f"Need both {expected} for each seed and tail")
    return curves, runs, raw, layout


def compare(room, chart, paths, compare_planes=False):
    """Check all paired runs and return one row per model, metric and convention."""
    curves, runs, raw, layout = read_runs(room, chart, paths, compare_planes)
    frequency = np.asarray(FREQ)
    groups = {"all": np.ones(len(FREQ), bool), "low": frequency < FC[room],
              "high": frequency >= FC[room]}
    for run, ((seed, enabled, full), sim) in enumerate(sorted(runs.items())):
        for band, mask in groups.items():
            for model, values in scores(sim, raw, curves, mask):
                if model == "treble" and run:
                    continue
                variant = "treble" if model == "treble" else ("eyring" if enabled else "default")
                budget = [("all" if full else "base") if model == "auralis" else ""]
                yield [room, layout, variant, *(budget if compare_planes else []),
                       seed if model == "auralis" else "",
                       *values[:3], *["" if v is None else round(v, 7) for v in values[3:]], band]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("room", choices=("CR2", "CR4"))
    parser.add_argument("chart", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("runs", type=Path, nargs="+")
    parser.add_argument("--compare-planes", action="store_true",
                        help="require paired runs with and without --all-planes")
    args = parser.parse_args()
    rows = list(compare(args.room, args.chart, args.runs, args.compare_planes))
    columns = COLUMNS[:3] + ["planes"] + COLUMNS[3:] if args.compare_planes else COLUMNS
    with args.output.open("w") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerows([columns, *rows])
