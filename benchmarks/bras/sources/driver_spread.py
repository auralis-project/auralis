"""Separate spatial spread errors below and above the two room crossovers."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
from pathlib import Path

import numpy as np

from benchmarks.bras.sources.driver_grid import REPEAT, SEEDS, checked_energy
from benchmarks.bras.rooms.room_curves import FREQ, KEYS, read_chart
from benchmarks.bras.sources.room_driver_scores import load, source_power
from benchmarks.bras.rooms.room_protocol import FC


def split(room, sim, raw, curves):
    """Report errors per run and after averaging predictions at each position."""
    low = np.asarray(FREQ) < FC[room]
    for i, (metric, panel) in enumerate(curves.items()):
        spread = sim[:, :, :, i].std(axis=1)
        ensemble = sim[:, :, :, i].mean(axis=0).std(axis=0)
        for ref, target in (("chart", panel["bras_sd"]), ("sofa", raw[:, :, i].std(axis=0))):
            for band, mask in (("below", low), ("above", ~low), ("all", np.ones_like(low))):
                def error(values):
                    return np.mean(np.abs(values[..., mask] - target[mask]))

                yield dict(room=room, metric=metric, reference=ref, band=band, count=mask.sum(),
                           target_sd=target[mask].mean(), auralis_sd=spread[:, mask].mean(),
                           ensemble_sd=ensemble[mask].mean(),
                           treble_sd=panel["treble_sd"][mask].mean(),
                           auralis_mae=error(spread), ensemble_mae=error(ensemble),
                           treble_mae=error(panel["treble_sd"]))


def compare(folder, chart2, chart4, workers=1):
    """Check all three driver pressures for each seed before computing the spread."""
    seeds = SEEDS + REPEAT
    centers, power = source_power()
    for room, chart in (("CR2", chart2), ("CR4", chart4)):
        curves = read_chart(chart, spread=True)
        if list(curves) != KEYS + (["D50"] if room == "CR4" else []):
            raise ValueError("Unexpected chart panels")
        root = folder / (room[-1] + "rot9")
        paths = sorted(root.glob(f"{room}-*.json"))
        runs, raw = load(room, paths, seeds, grid="rot9", eyring_match=True, resonance=True)

        def evaluate(seed):
            return checked_energy(root, room, seed, runs, centers, power)[1]

        with ThreadPoolExecutor(max_workers=workers) as pool:
            sim = np.stack(list(pool.map(evaluate, seeds)))
        yield from split(room, sim, raw, curves)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("folder", "chart2", "chart4"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    rows = list(compare(**vars(args)))
    with (args.folder / "driver_spread.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
