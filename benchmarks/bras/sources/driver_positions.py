"""Check the CR2 driver protocol with the original recording coordinates."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
from pathlib import Path

import numpy as np

from benchmarks.bras.sources.driver_grid import (
    REPEAT, ROOM_COLUMNS, SEEDS, SPECTRUM_COLUMNS, references,
)

from benchmarks.bras.sources.driver_resonance import trial
from benchmarks.bras.rooms.room_curves import KEYS, read_chart
from benchmarks.bras.sources.room_driver_scores import load, source_power


def compare(folder, chart, sofa, mp4, mp5, workers=1):
    """Keep the heights and wave settings fixed across all fourteen ray seeds."""
    measured, refs = references(sofa, mp4, mp5)
    curves = read_chart(chart, spread=True)
    if list(curves) != KEYS:
        raise ValueError("Unexpected chart panels")
    centers, power = source_power()
    seeds = SEEDS + REPEAT
    paths = sorted(folder.glob("CR2-*.json"))
    runs, raw = load("CR2", paths, seeds, grid="rot9", eyring_match=True, resonance=True,
                     sofa_xy=True)
    np.testing.assert_allclose(measured, raw, atol=1e-10, rtol=0)
    jobs = [(folder, "CR2", "rot9", seed, runs, raw, curves, centers, power, refs)
            for seed in seeds]
    rooms, spectra = [], []
    with ThreadPoolExecutor(max_workers=workers) as pool:
        for rows, transfers in pool.map(trial, jobs):
            rooms.extend(rows)
            spectra.extend(transfers)
    return rooms, spectra


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("folder", "chart", "sofa", "mp4", "mp5"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    rooms, spectra = compare(**vars(args))
    columns = ["room", *ROOM_COLUMNS, "low_mae", "high_mae", "margin_min", "margin_max"]
    for suffix, header, rows in [("", columns, rooms), ("_transfer", SPECTRUM_COLUMNS, spectra)]:
        path = args.folder / f"driver_positions{suffix}.csv"
        with path.open("w", newline="") as stream:
            writer = csv.writer(stream, lineterminator="\n")
            writer.writerow(header)
            writer.writerows(rows)
