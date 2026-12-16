"""Audit the common wave spacing across four ray series using the archived scores."""
import argparse
from pathlib import Path
from statistics import fmean, stdev

from benchmarks.treble import DATA as TREBLE_DATA
from benchmarks.bras.grids.offset_summary import TRIALS, read, room_errors, transfer_margins

REPEAT = tuple(range(29234, 56235, 1000))
SEEDS = (*TRIALS, *map(str, REPEAT))
MODES = {"CR2": ("9-000", "13.5-000"), "CR4": ("9-000", "13.5-000", "18-000")}
MATCHED = {"CR2": "9-000", "CR4": "18-000"}


def count(series):
    """Count positive mean margins across curves, separately for each seed group."""
    if len(series) != len(SEEDS) or not series[0] or len(set(map(len, series))) != 1:
        raise ValueError("Incomplete set of ray scores")

    def wins(rows):
        return sum(fmean(x) > 0 for x in zip(*rows))

    blocks = [wins(series[i:i+14]) for i in range(0, len(series), 14)]
    return [*blocks, wins(series[:28]), wins(series[28:]), wins(series),
            sum(wins([row]) == len(row) for row in series)]


def differences(rows, room, ref, ddof):
    """Keep the original seed ordering and subtract each error from the Treble error."""
    data = dict(room_errors(rows, room, ref, ddof, SEEDS))
    target, = data.pop("treble")
    if set(data) != set(MODES[room]):
        raise ValueError("Unexpected grid resolutions")
    return {mode: [[t-x for t, x in zip(target, row)] for row in values]
            for mode, values in data.items()}


def together(results, modes=MATCHED):
    """Join the two rooms by shared ray seed, preserving separate metric units."""
    a, b = [results[r][modes[r]] for r in ("CR2", "CR4")]
    if len(a) != len(b):
        raise ValueError("Unmatched ray series")
    return [x+y for x, y in zip(a, b)]


def summary(folder, ddof="0"):
    """Report single room and joint wins, then sensitivity to ray seeds and rounding."""
    rows = read(folder, study="wave_spacing")
    limits = read(folder, "_limits", "wave_spacing")
    print("Wins by series of 14, initial 28, repeat 28, all 56, complete individual runs")
    for ref in ("chart", "sofa"):
        results = {}
        for room, grid in MATCHED.items():
            results[room] = differences(rows, room, ref, ddof)
            for mode, values in results[room].items():
                print(ref, room, mode, *count(values))
        for mode in ("9-000", "13.5-000"):
            print(ref, mode, *count(together(results, dict.fromkeys(MATCHED, mode))))
        joint = together(results)
        print(ref, "common spacing", *count(joint))
        if ddof != "0":
            continue
        print("Room, metric, statistic, initial and repeat margins, pooled margin, ray SE,"
              " rounding floor, minimum after one band omission, ensemble margin")
        selected = {(r["room"], r["metric"], r["stat"]): r for r in limits
                    if r["reference"] == ref and r["series"] == "all"
                    and r["origin"] == MATCHED[r["room"]]}
        for room, mode in MATCHED.items():
            metrics = ["EDT", "Ts", "C50"] + (["D50"] if room == "CR4" else [])
            for i, vector in enumerate(zip(*results[room][mode])):
                key = room, metrics[i % len(metrics)], "mean" if i < len(metrics) else "spread"
                row = selected.pop(key)
                if abs(float(row["margin"])-fmean(vector)) > 1e-12:
                    raise ValueError("Inconsistent band and seed scores")
                values = [fmean(vector[:28]), fmean(vector[28:]), fmean(vector),
                          stdev(vector)/len(vector)**.5, float(row["rounding_floor"]),
                          float(row["omit_min"]), float(row["ensemble_margin"])]
                print(*key, *map("{:.7f}".format, values))
        if selected:
            raise ValueError("Unexpected sensitivity checks")
    print("Minimum pooled gains in MAE, RMS and correlation, then complete transfer wins")
    transfer = read(folder, "_transfer", "wave_spacing")
    for mode, gains, wins in transfer_margins(transfer, SEEDS):
        print(mode, *map("{:.7f}".format, gains), wins)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, nargs="?", default=TREBLE_DATA)
    parser.add_argument("--ddof", choices=("0", "1"), default="0")
    summary(**vars(parser.parse_args()))
