"""Compare fixed Auralis experiments with the available Treble BRAS plots."""
import argparse
import csv
from itertools import product
from math import isfinite
from pathlib import Path
from statistics import fmean

DATA = Path(__file__).resolve().parent / "data"
SEEDS = tuple(str(1234 + 1000*i) for i in range(14))
REFS = ("plot", "sofa")
ROOMS = {"CR2": ("EDT", "Ts", "C50"), "CR4": ("EDT", "Ts", "C50", "D50")}
FIGURES = ("3 LS2-MP4", "4 LS2-MP1", "5 LS2-MP4", "7a LS1-MP1", "7b LS2-MP1",
           "7c LS3-MP1", "8b LS2-MP2", "8c LS2-MP3", "9a LS1-MP1", "9b LS1-MP2",
           "9c LS1-MP3")


def select(rows, **fields):
    """Match the full protocol labels, including the spectrum window and reference."""
    return [r for r in rows if all(r[k] == v for k, v in fields.items())]


def read(folder, name, **fields):
    with (folder / (name + ".csv")).open(newline="") as stream:
        return select(csv.DictReader(stream), **fields)


def score(scene, group, item, metric, reference, rows, a, t, *, seeds=("",), baseline=None,
          ddof="", step=""):
    """Compare the mean over a complete seed set against a single published prediction."""
    if sorted(r.get("seed", "") for r in rows) != sorted(seeds):
        raise ValueError(f"Missing or duplicate run for {scene} {group} {item} {metric}")
    if baseline is not None and (len(baseline) != 1 or baseline[0]["seed"] != ""):
        raise ValueError("Expected one Treble prediction")
    values = [float(r[a]) for r in rows]
    targets = {float(r[t]) for r in (rows if baseline is None else baseline)}
    if len(targets) != 1 or not all(map(isfinite, values + list(targets))):
        raise ValueError("Nonfinite score or inconsistent Treble prediction")
    treble = targets.pop()
    sign = 1 if metric == "correlation" else -1
    estimate = fmean(values)
    wins = sum(sign*(v-treble) > 0 for v in values)
    return dict(scene=scene, group=group, item=item, metric=metric, reference=reference,
                ddof=ddof, step_hz=step, auralis=estimate, treble=treble,
                margin=sign*(estimate-treble), runs=len(values), wins=wins)


def effects(folder):
    """Require both spectral shape scores at each published position."""
    source = read(folder, "rs_source", phase="measured")
    tables = {
        "RS1": (read(folder, "rs1_scatter", mode="tube", model="magnitude",
                     window="origin", subset="all"), FIGURES),
        "RS5": (read(folder, "rs5_sheet", mode="complex_mass", window="0.025", band="chamber"),
                [f"LS{i}-MP{j}" for i, j in product((1, 2, 3), (1, 3, 4))]),
        "RS6": (select(source, scene="RS6", mode="wide_far_chamber", window="origin",
                       band="benchmark"), ["LS3-MP2", "LS3-MP3"]),
        "RS7": (select(source, scene="RS7", mode="pitch", window="80", band="article"),
                [f"LS1-MP{i}" for i in range(1, 5)]),
    }
    for scene, (table, items) in tables.items():
        for item, ref in product(items, REFS):
            label = "full" if (scene, ref) == ("RS7", "sofa") else ref
            rows = select(table, reference=label, pair=item.split()[-1])
            if scene == "RS1":
                rows = select(rows, figure=item.split()[0])
            for metric, suffix in (("correlation", "r"), ("centred_rms_db", "db")):
                yield score(scene, "spectrum", item, metric, ref, rows,
                            "auralis_" + suffix, "treble_" + suffix)


def rooms(folder):
    """Keep averages and spatial standard deviations separate."""
    table = []
    for name in ("cr1_leaf", "cr1_leaf_repeat"):
        table.extend(read(folder, name, smooth="0", signed="0", tail="leaf", layout="mid",
                          band="all"))
    for ref, key in (("plot", "chart"), ("sofa", "sofa")):
        for source, metric in product(("1", "2"), ("EDT", "T30", "Ts", "C80")):
            rows = select(table, reference=key, source=source, metric=metric)
            yield score("CR1", "mean", "LS"+source, metric, ref, rows, "auralis", "treble",
                        seeds=SEEDS[:7])
    table = read(folder, "driver_resonance")
    for room, metrics in ROOMS.items():
        for ref, metric, ddof in product(REFS, metrics, ("0", "1")):
            rows = select(table, room=room, metric=metric, ddof=ddof,
                          reference="chart" if ref == "plot" else ref)
            runs = select(rows, model="auralis", grid="rot9")
            base = select(rows, model="treble", grid="")
            if ddof == "0":
                yield score(room, "mean", "all", metric, ref, runs, "mean_mae", "mean_mae",
                            seeds=SEEDS, baseline=base)
            yield score(room, "spread", "all", metric, ref, runs, "sd_mae", "sd_mae",
                        seeds=SEEDS, baseline=base, ddof=ddof)


def transfer(folder):
    """Compare both frequency steps and retain the conflicting MP5 title separately."""
    table = read(folder, "driver_resonance_transfer")
    labels = [(pair, ref) for pair, ref in product(("LS1-MP4", "LS2-MP5"), REFS)]
    for step, (pair, ref) in product(("1.0", "0.25"), labels + [("LS1-MP5", "title")]):
        rows = select(table, step_hz=step, grid="rot9", pair=pair, reference=ref)
        alternate = ref == "title"
        base = select(table, step_hz=step, grid="treble",
                      pair="LS2-MP5" if alternate else pair,
                      reference="plot" if alternate else ref)
        for metric in ("mae_db", "rmse_db", "correlation"):
            yield score("CR2", "title" if alternate else "transfer", pair, metric,
                        "plot" if alternate else ref, rows, metric, metric,
                        seeds=SEEDS, baseline=base, step=step)


def definitions(folder):
    """Preserve both readings of the disputed fourth panel outside the room totals."""
    table = read(folder, "room_definition")
    for ref, metric, ddof in product(REFS, ("D50", "D80"), ("0", "1")):
        rows = select(table, metric=metric, ddof=ddof, reference="chart" if ref == "plot" else ref)
        if ddof == "0":
            yield score("CR2", "panel_mean", "all", metric, ref, rows, "auralis_mean",
                        "treble_mean", seeds=SEEDS)
        yield score("CR2", "panel_spread", "all", metric, ref, rows, "auralis_sd",
                    "treble_sd", seeds=SEEDS, ddof=ddof)


def compare(folder=DATA):
    return [row for table in (effects, rooms, transfer, definitions) for row in table(folder)]


def write(rows, stream):
    writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    results = compare()
    with args.output.open("w", newline="") as stream:
        write(results, stream)
