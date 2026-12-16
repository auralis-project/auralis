"""Audit CR4 row geometry against the same chart, recordings and original pressure runs."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
from pathlib import Path

import numpy as np

from benchmarks.bras.seating.cr4_rows import OPTIONS
from benchmarks.bras.sources.driver_grid import (
    REPEAT, ROOM_COLUMNS, SEEDS, checked_energy, recordings,
)

from benchmarks.bras.rooms.room_curves import FREQ, KEYS, read_chart, thirds
from benchmarks.bras.sources.room_driver_scores import load, source_power
from benchmarks.bras.rooms.room_protocol import FC
from benchmarks.bras.rooms.room_spread import scores


def band_stats(layout, sim, raw, curves):
    """Report each of the 17 bands separately before averaging absolute errors."""
    for i, metric in enumerate(KEYS + ["D50"]):
        panel = curves[metric]
        for j, hz in enumerate(FREQ):
            x, y = sim[:, :, j, i], raw[:, j, i]
            mean, sd = x.mean(axis=1), x.std(axis=1)
            mu, sigma = panel["bras"][j], panel["bras_sd"][j]
            yield dict(layout=layout, metric=metric, hz=hz, chart_mean=mu, chart_sd=sigma,
                       sofa_mean=y.mean(), sofa_sd=y.std(), treble_mean=panel["treble"][j],
                       treble_sd=panel["treble_sd"][j], auralis_mean=mean.mean(),
                       auralis_sd=sd.mean(), ensemble_sd=x.mean(axis=0).std(),
                       mean_mae=np.mean(abs(mean-mu)),
                       sd_mae=np.mean(abs(sd-sigma)), sofa_mean_mae=np.mean(abs(mean-y.mean())),
                       sofa_sd_mae=np.mean(abs(sd-y.std())),
                       paired=np.sqrt(np.mean((x-y)**2, axis=1)).mean())


def room_stats(layout, sim, raw, curves, seeds):
    """Keep both variance conventions and use the same positions on either side of 355 Hz."""
    low = np.asarray(FREQ) < FC["CR4"]
    if not len(sim) == len(seeds) == 14:
        raise ValueError("Both seven-seed series are required")
    predictions = list(zip(seeds, sim))
    # Average each position separately before taking its spatial deviation.
    predictions.extend([("first", sim[:7].mean(0)), ("repeat", sim[7:].mean(0)),
                        ("ensemble", sim.mean(0))])
    predictions.extend((f"omit-{seed}", np.delete(sim, j, axis=0).mean(0))
                       for j, seed in enumerate(seeds))
    for seed, x in predictions:
        for band, mask in (("all", slice(None)), ("below", low), ("above", ~low)):
            for model, row in scores(x, raw, curves, mask):
                if model == "treble":
                    if layout == "patch" and seed == seeds[0]:
                        yield [band, "", "", "", model, *row]
                else:
                    yield [band, layout, "rot9", seed, model, *row]


def compare(original, folder, chart, sofa, workers=1):
    """Reject mixed row layouts or mismatched recordings, then recompute every driver."""
    curves = read_chart(chart, spread=True)
    if list(curves) != KEYS + ["D50"]:
        raise ValueError("Expected the CR4 room chart")
    ir, fs = recordings(sofa)
    measured = np.stack([thirds(x, fs) for x in ir])
    centers, power = source_power()
    seeds = SEEDS + REPEAT
    rooms, bands = [], []
    for mode in (None, *OPTIONS):
        root = original if mode is None else folder / mode
        paths = sorted(root.glob("CR4-*.json"))
        runs, raw = load("CR4", paths, seeds, grid="rot9", eyring_match=True,
                         resonance=True, seat_rows=mode)
        np.testing.assert_allclose(measured, raw, atol=1e-10, rtol=0)

        def evaluate(seed):
            return checked_energy(root, "CR4", seed, runs, centers, power)[1]

        with ThreadPoolExecutor(max_workers=workers) as pool:
            sim = np.stack(list(pool.map(evaluate, seeds)))
        rooms.extend(room_stats(mode or "patch", sim, raw, curves, seeds))
        bands.extend(band_stats(mode or "patch", sim, raw, curves))
    return rooms, bands


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("original", "folder", "chart", "sofa"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    rooms, bands = compare(**vars(args))
    with (args.folder / "cr4_rows.csv").open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["band", "layout", *ROOM_COLUMNS])
        writer.writerows(rooms)
    with (args.folder / "cr4_rows_bands.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=bands[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(bands)
