"""Verify panel response controls and summarize ten paired positions per room."""
import argparse
import csv
import math
from pathlib import Path
from statistics import mean

ROOMS = ("CR2", "CR3", "CR4")
LOSSES = ("plane", "nearest", "uniform")
PAIRS = [f"LS{s}-MP{r}" for s in (1, 2) for r in range(1, 6)]


def controls(folder):
    """Read the recorded full hybrid runs with zero crease passes and no partial moves."""
    expected = {}
    for name in ("partial_rooms", "panel_rooms"):
        with (folder / f"{name}.csv").open() as stream:
            for row in csv.DictReader(stream):
                if name == "partial_rooms" and (int(row["passes"]) or int(row["partial"])):
                    continue
                key = row["room"], int(row.get("panels", 0))
                if key in expected:
                    raise ValueError(f"Duplicate hybrid control {key}")
                expected[key] = float(row["mae_db"])
    return expected


def summarize(rows, expected):
    """Reject missing pairs, duplicate runs and any drift from the hybrid control."""
    data = {}
    for row in rows:
        key = row["room"], int(row["passes"]), row["loss"], row["pair"]
        if key in data:
            raise ValueError(f"Duplicate response {key}")
        values = tuple(float(row[k]) for k in ("mae_db", "shift_db", "wall_db"))
        if not all(math.isfinite(x) and x >= 0 for x in values):
            raise ValueError(f"Invalid response {key}")
        if (key[1] == 0 and values[1] != 0) or (key[2] == "plane" and values[2] != 0):
            raise ValueError(f"Nonzero self comparison {key}")
        data[key] = values
    keys = {(r, p, k, pair) for r in ROOMS for p in range(4) for k in LOSSES for pair in PAIRS}
    if data.keys() != keys:
        raise ValueError("Incomplete or unexpected panel response grid")
    results = []
    for room in ROOMS:
        for level in range(4):
            for loss in LOSSES:
                scores = [data[room, level, loss, pair] for pair in PAIRS]
                mae, shift, wall = map(mean, zip(*scores))
                if loss == "plane" and not math.isclose(mae, expected[room, level], abs_tol=1e-6):
                    raise ValueError(f"Hybrid control mismatch at {room}, {level}: {mae}")
                wins = sum(score[0] < data[room, 0, loss, pair][0]
                           for pair, score in zip(PAIRS, scores))
                metrics = [round(v, 6) for v in (mae, shift, wall)]
                results.append([room, level, loss, *metrics, wins])
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("inputs", nargs="+", type=Path)
    args = parser.parse_args()
    rows = []
    for path in args.inputs:
        with path.open() as stream:
            rows.extend(csv.DictReader(stream))
    result = summarize(rows, controls(Path(__file__).parent / "data"))
    with args.output.open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["room", "passes", "loss", "mae_db", "shift_db", "wall_db", "wins"])
        writer.writerows(result)
