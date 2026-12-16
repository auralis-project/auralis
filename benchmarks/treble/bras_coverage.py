"""Audit published BRAS comparisons with a fixed room model across two ray series."""
import argparse
from collections import Counter
import math
from pathlib import Path
from statistics import fmean, stdev

from benchmarks.treble.bras_comparison import DATA, REFS, ROOMS, effects, read, score, select
from benchmarks.bras.grids.spacing_summary import SEEDS, count, room_errors, transfer_margins

FRESH = tuple(map(str, range(57234, 112235, 1000)))
GRIDS = {"CR2": "9-000", "CR4": "9-open"}
TRANSFERS = ("LS1-MP4", "LS2-MP5")


def stable_spectrum(rows):
    """Check both spectral scores over all nine digitisation variants for a screen pair."""
    keys = {(r["column_shift"], r["scale_change"]) for r in rows}
    shifts = ("-1", "0", "1")
    if len(rows) != 9 or keys != {(x, y) for x in shifts for y in shifts}:
        raise ValueError("Incomplete screen calibration")
    return all(float(r["auralis_r"]) > float(r["treble_r"])
               and float(r["auralis_db"]) < float(r["treble_db"]) for r in rows)


def fixed(folder, ref):
    """Count each spectrum once, and retain the one unresolved SOFA comparison."""
    results = {}
    spectra = select(effects(folder), reference=ref)
    calibration = read(folder, "rs5_calibration", reference=ref)
    for row in spectra:
        key = row["scene"], row["item"]
        if key in results:
            continue
        pair = select(spectra, scene=key[0], item=key[1])
        if len(pair) != 2 or {r["metric"] for r in pair} != {"correlation", "centred_rms_db"}:
            raise ValueError("Incomplete spectral comparison")
        result = "ahead" if min(r["margin"] for r in pair) > 0 else "behind"
        if key[0] == "RS5" and result == "ahead":
            if not stable_spectrum(select(calibration, pair=key[1])):
                result = "tie"
        results[key] = result
    key = "chart" if ref == "plot" else ref
    raw = []
    for study in ("cr1_leaf", "cr1_leaf_repeat"):
        raw.extend(read(folder, study, smooth="0", signed="0", tail="leaf", layout="mid",
                        band="all", reference=key))
    for source in ("1", "2"):
        for metric in ("EDT", "T30", "Ts", "C80"):
            rows = select(raw, source=source, metric=metric)
            label = "LS"+source+" "+metric
            entry = score("CR1", "mean", label, metric, ref, rows, "auralis", "treble",
                          seeds=SEEDS[:7])
            results["CR1", label] = "ahead" if entry["margin"] > 0 else "behind"
    if len(results) != 34:
        raise ValueError("Missing or repeated fixed comparisons")
    return results


def series(folder, suffix="", *, new=False):
    """Select the same protocol in both series and include one copy of each reference."""
    if new:
        source = read(folder, "bras_repeat"+suffix)
    else:
        source = read(folder, "wave_spacing"+suffix)
        if not suffix:
            source = select(source, room="CR2")+read(folder, "cr4_tablets")
    if suffix:
        return [r for r in source if r["origin"] in ("treble", GRIDS["CR2"])]
    return [r for r in source if r["origin"] in ("", GRIDS[r["room"]])]


def join(original, new):
    """Reject inconsistent controls or missing and duplicated seed identifiers."""
    def split(rows, seeds):
        baseline = [r for r in rows if not r["seed"]]
        values = [r for r in rows if r["seed"]]
        keys = [tuple(r.get(k, "") for k in ("room", "origin", "seed", "metric", "ddof",
                                             "step_hz", "pair", "reference")) for r in values]
        if len(keys) != len(set(keys)) or {r["seed"] for r in values} != set(seeds):
            raise ValueError("Incomplete or repeated ray scores")
        return baseline, values

    baseline, first = split(original, SEEDS)
    check, second = split(new, FRESH)
    if not baseline or check != baseline:
        raise ValueError("The reference changed")
    return baseline+first+second


def room_margins(rows, ref, seeds, ddof):
    """Report one margin per position statistic and seed in the original metric units."""
    for room, grid in GRIDS.items():
        key = "chart" if ref == "plot" else ref
        data = dict(room_errors(rows, room, key, ddof, seeds))
        target, = data.pop("treble")
        if set(data) != {grid}:
            raise ValueError("Unexpected room protocol")
        for i, vector in enumerate(zip(*data[grid])):
            name = ROOMS[room][i % len(ROOMS[room])]
            stat = "mean" if i < len(ROOMS[room]) else "spread"
            margins = [target[i]-v for v in vector]
            if not all(map(math.isfinite, margins)):
                raise ValueError("Invalid error")
            yield (room, name+" "+stat), margins


def transfer_results(rows, ref, seeds):
    """Require all three scores at both frequency steps, using the same seeds as the rooms."""
    results = {}
    for pair in TRANSFERS:
        gains = []
        for step in ("1.0", "0.25"):
            part = select(rows, pair=pair, reference=ref, step_hz=step)
            base = select(part, origin="treble")
            values = select(part, origin=GRIDS["CR2"])
            for metric in ("mae_db", "rmse_db", "correlation"):
                row = score("CR2", "transfer", pair, metric, ref, values, metric, metric,
                            seeds=seeds, baseline=base, step=step)
                gains.append(row["margin"])
        results["CR2", pair] = "ahead" if min(gains) > 0 else "behind"
    return results


def audit(folder=DATA, ddof="0"):
    """Read the archived runs and report the two independent groups before pooling them."""
    data, transfers = [join(series(folder, s), series(folder, s, new=True))
                       for s in ("", "_transfer")]
    for ref in REFS:
        stable = fixed(folder, ref)
        for label, seeds in (("original", SEEDS), ("new", FRESH), ("all", SEEDS+FRESH)):
            def subset(rows):
                return [r for r in rows if not r["seed"] or r["seed"] in seeds]

            curves = dict(room_margins(subset(data), ref, seeds, ddof))
            results = {**stable, **transfer_results(subset(transfers), ref, seeds)}
            for key, vector in curves.items():
                results[key] = "ahead" if fmean(vector) > 0 else "behind"
            if len(results) != 50:
                raise ValueError("Missing published comparison")
            yield ref, label, results, curves


def summary(folder, ddof):
    """Print counts, exceptions, variation between ray runs and minimum transfer gains."""
    for ref, label, results, curves in audit(folder, ddof):
        print(ref, label, dict(Counter(results.values())))
        for key, result in results.items():
            if result != "ahead":
                print(*key, result)
        if label != "all":
            print("Room wins by blocks of 14 and 28, pooled, complete runs",
                  *count(list(zip(*curves.values()))))
        else:
            print("Pooled room advantage, ray standard error, smallest margin after"
                  " dropping a block of 14 consecutive seeds")
            for key, vector in curves.items():
                omitted = [fmean(vector[:i]+vector[i+14:]) for i in range(0, len(vector), 14)]
                print(*key, f"{fmean(vector):.7f}", f"{stdev(vector)/len(vector)**.5:.7f}",
                      f"{min(omitted):.7f}")
    for new, seeds in ((False, SEEDS), (True, FRESH)):
        rows = series(folder, "_transfer", new=new)
        (_, gains, wins), = transfer_margins(rows, seeds)
        print("Transfer gains and complete runs", seeds[0], *map("{:.7f}".format, gains), wins)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, nargs="?", default=DATA)
    parser.add_argument("--ddof", choices=("0", "1"), default="0")
    summary(**vars(parser.parse_args()))
