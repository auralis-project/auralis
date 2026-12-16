"""Pair BRAS projection logs and report spectral errors and wall coverage."""
import argparse
import csv
import json
import math
import re
from pathlib import Path

MODES = {"CR2": 42, "CR3": 440, "CR4": 1100}
SETTINGS = {
    "cut": True, "fc": 60, "project": True, "continuous": True, "scale": .75,
    "blend_mass": True, "cuda_modes": True, "edge_layers": True, "split_walls": True,
    "match_wall_planes": True, "snap_creases": True, "tip_passes": 0, "surface_edge": None,
    "volume_residual": False, "edge_residual": False, "level": 0, "residual": False,
    "dispersive": False, "fdtd_ppw": 9.,
}


def read_run(path, *, panel_passes=0):
    """Read one finished run, including coverage in m² as rounded in the log."""
    text = path.read_text()
    lines = text.strip().splitlines()
    if lines and lines[-1] == "EXIT 0":
        lines.pop()
    records = [line for line in lines if line.startswith("{")]
    if len(records) != 1 or records[0] != lines[-1]:
        raise ValueError(f"Expected one completed simulation in {path}")
    data = json.loads(records[0])
    room, passes = data["room"], data["crease_passes"]
    partial = data.get("partial_snap", False)
    if (room not in MODES or passes not in (0, 3) or type(partial) is not bool
            or data.get("panel_passes", 0) != panel_passes):
        raise ValueError(f"Unexpected comparison group in {path}")
    for key, expected in {**SETTINGS, "modes": MODES[room]}.items():
        if key not in data or data[key] != expected:
            raise ValueError(f"Unexpected {key} in {path}")
    placed = re.findall(r"DG placed (\d+) boundary nodes on model edges", text)
    moved = re.findall(r"DG moved (\d+) more nodes partway to model edges", text)
    areas = re.findall(r"DG projected ([\d.]+) of ([\d.]+) m²", text)
    fallback = re.findall(r"DG used nearest faces for (\S+) m²", text)
    if len(placed) != 1 or len(moved) != int(partial) or len(areas) != 1 or len(fallback) > 1:
        raise ValueError(f"Inconsistent projection diagnostics in {path}")
    projected, total = map(float, areas[0])
    nearest = float(fallback[0]) if fallback else 0.
    metrics = [data["wave_mae_db"], *(data["mae"][k] for k in ("T30", "EDT", "C50", "Ts"))]
    if any(v is None or not math.isfinite(v) or v < 0 for v in [nearest, *metrics]):
        raise ValueError(f"Missing or invalid error or fallback area in {path}")
    cells = data["cells"]
    if not 0 < projected <= total or cells <= 0 or int(cells) != cells:
        raise ValueError(f"Invalid mesh in {path}")
    key = room, passes, int(partial)
    geometry = int(cells), int(placed[0]), total
    return key, geometry, [int(moved[0]) if moved else 0, projected, nearest, *metrics]


def compare(paths):
    """Return all twelve rows in protocol order, enforcing a common mesh per pair."""
    runs = {}
    for path in paths:
        key, geometry, results = read_run(path)
        if key in runs:
            raise ValueError(f"Duplicate run {key}")
        runs[key] = geometry, results
    rows = []
    for room in MODES:
        for passes in (0, 3):
            for partial in (0, 1):
                key = room, passes, partial
                if key not in runs:
                    raise ValueError(f"Missing run {key}")
                geometry, results = runs[key]
                if geometry != runs[room, passes, 0][0]:
                    raise ValueError(f"Different mesh or full projections for {room}, {passes}")
                rows.append([*key, *geometry, *results])
    return rows


def panel_rows(paths):
    """Compare one, two and three panel passes with fixed solver and projection options."""
    runs = {}
    for path in paths:
        records = [line for line in path.read_text().splitlines() if line.startswith("{")]
        if len(records) != 1:
            raise ValueError(f"Expected one panel run in {path}")
        count = json.loads(records[0]).get("panel_passes")
        if type(count) is not int or count not in (1, 2, 3):
            raise ValueError(f"Invalid panel count in {path}")
        (room, passes, partial), geometry, results = read_run(path, panel_passes=count)
        if passes or partial or (room, count) in runs:
            raise ValueError(f"Mixed or duplicate panel run in {path}")
        runs[room, count] = [room, count, *geometry, *results[1:]]
    if len(runs) != 3 * len(MODES):
        raise ValueError("Missing panel runs")
    return [runs[key] for key in sorted(runs)]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("logs", nargs="+", type=Path)
    parser.add_argument("--panels", action="store_true", help="compare nine panel runs")
    args = parser.parse_args()
    rows = panel_rows(args.logs) if args.panels else compare(args.logs)
    with args.output.open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        header = (["room", "panels", "cells", "full", "m2"] if args.panels else
                  ["room", "passes", "partial", "cells", "full", "m2", "extra"])
        writer.writerow([*header, "mapped_m2", "near_m2", "mae_db", "T30_s", "EDT_s",
                         "C50_dB", "Ts_ms"])
        for row in rows:
            writer.writerow([*row[:-5], *(round(v, 7) for v in row[-5:])])
