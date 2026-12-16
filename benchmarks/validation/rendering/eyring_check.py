"""Summarise matched room and chart runs with and without a diffuse Eyring tail."""
import argparse
import csv
import json
import math
from pathlib import Path
from statistics import mean

METRICS = ("T30", "EDT", "Ts", "C50", "C80", "D50")
BANDS = {"500", "1k", "2k", "4k"}


def read_run(path, initial):
    """Read one standard protocol run, keeping initial estimates separate."""
    data = json.loads(path.read_text())
    summary = data["summary"]
    cfg = dict(summary["engine"])
    room = summary["room"]
    seed = cfg.pop("seed", 1234)
    enabled = cfg.pop("eyring_tail", False)
    chart = summary.get("chart_mae", {})
    if initial:
        if chart or cfg.pop("infer_materials", None) is not False:
            raise ValueError(f"Expected an initial material run in {path}")
    if cfg.pop("octave_scattering", False) or cfg:
        raise ValueError(f"Unexpected engine overrides in {path}")
    source = "initial" if initial else ("chart" if chart else "manifest")
    rows = [r for r in data["rows"] if r["band"] in BANDS]
    positions = {r["pair"] for r in rows}
    keys = {(r["pair"], r["band"]) for r in rows}
    if (len(positions) != (4 if room == "CR1" else 10) or len(keys) != len(rows)
            or len(keys) != len(positions) * len(BANDS)):
        raise ValueError(f"Missing or duplicate positions in {path}")
    refs = {(r["pair"], r["band"]): [r[k + "_ref"] for k in METRICS] for r in rows}
    errors = {("position", k): mean(abs(r[k] - r[k + "_ref"]) for r in rows) for k in METRICS}
    for key, scores in chart.items():
        errors["curve", key] = scores["auralis"]
    if not all(map(math.isfinite, errors.values())):
        raise ValueError(f"Non-finite score in {path}")
    other = {key: scores["treble"] for key, scores in chart.items()}
    return (room, source, seed), enabled, (refs, other, summary["fc"]), errors


def compare(paths, initial):
    """Pair by room, materials and seed, checking reference values before scoring."""
    runs = {}
    for path in [*paths, *initial]:
        key, enabled, reference, scores = read_run(path, path in initial)
        pair = runs.setdefault(key, {})
        if enabled in pair:
            raise ValueError(f"Duplicate run in {path}")
        pair[enabled] = reference, scores
    for key, pair in sorted(runs.items()):
        if pair.keys() != {False, True} or pair[False][0] != pair[True][0]:
            raise ValueError(f"Missing or mismatched comparison for {key}")
        for (scope, metric), base in pair[False][1].items():
            new = pair[True][1][scope, metric]
            published = pair[False][0][1][metric] if scope == "curve" else None
            yield [*key, scope, metric, round(base, 6), round(new, 6),
                   round(published, 6) if published is not None else ""]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("runs", type=Path, nargs="+")
    parser.add_argument("--initial", type=Path, nargs="+", default=[])
    args = parser.parse_args()
    rows = list(compare(args.runs, args.initial))
    with args.output.open("w") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["room", "materials", "seed", "scope", "metric", "default_mae",
                         "eyring_mae", "published_mae"])
        writer.writerows(rows)
