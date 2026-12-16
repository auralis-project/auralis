"""Score CR2 grid orientation and resolution with a fixed three-height source model."""
import argparse
import csv
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

from benchmarks.bras.rooms.room_curves import KEYS, low_spectrum, read_chart, thirds
from benchmarks.bras.sources.room_driver import GRIDS, UNITS
from benchmarks.bras.sources.room_driver_scores import energy_bands, load, source_power
from benchmarks.bras.rooms.room_spread import PAIRS, scores
from benchmarks.bras.rooms.transfer_check import HZ, metrics, read_plot
from benchmarks.bras.rooms.transfer_run import quarter_spectrum

SEEDS = tuple(range(1234, 7235, 1000))
REPEAT = tuple(range(8234, 14235, 1000))
CASES = [*GRIDS, "base9_x2", "rot9_x2"]
ROOM_COLUMNS = ["grid", "seed", "model", "metric", "reference", "ddof", "mean_mae",
                "sd_mae", "lower", "upper", "paired"]
SPECTRUM_COLUMNS = ["grid", "seed", "step_hz", "pair", "reference", "mae_db", "rmse_db",
                    "correlation"]


def spectrum(pressure, centers, power, quarter=False, fs=44100):
    """Sum driver powers at 40 to 200 Hz, preserving relative gain across the three units."""
    step = 4 if quarter else 1
    hz = np.linspace(40, 200, 160 * step + 1)
    n = fs * step * int(np.ceil(pressure.shape[-1] / (fs * step)))
    indices = np.arange(40 * step, 200 * step + 1) * (n // (fs * step))
    mag = abs(np.fft.rfft(pressure, n)[:, :, indices])
    weights = np.stack([np.interp(np.log(hz), np.log(centers), p)
                        for p in power / power.sum(axis=0)])
    energy = np.sum(weights[:, None, :] * mag**2, axis=0)
    db = 20 * np.log10(np.maximum(np.sqrt(energy), 1e-20))
    return db - db.mean(axis=1, keepdims=True)


def recordings(sofa):
    """Read both sources and five receivers in source order. Return pressure and rate in Hz."""
    import h5py

    with h5py.File(sofa) as src:
        fs = int(np.asarray(src["Data.SamplingRate"]).flat[0])
        ir = src["Data.IR"]
        if ir.shape[:3] != (1, 5, 2):
            raise ValueError("Expected ten BRAS positions")
        raw = [ir[0, r, s].astype(float) for s in range(2) for r in range(5)]
    return raw, fs


def references(sofa, mp4, mp5):
    """Check that the two plotted measurements agree with the original recordings."""
    raw, fs = recordings(sofa)
    refs = {}
    for quarter, transform in [(False, low_spectrum), (True, quarter_spectrum)]:
        hz = np.linspace(40, 200, 641) if quarter else HZ
        recorded = [transform(x, fs) for x in raw]
        panels = {}
        for path, pair, title in [(mp4, "LS1-MP4", "LS1-MP4"), (mp5, "LS2-MP5", "LS1-MP5")]:
            label, panel = read_plot(path, hz)
            errors = np.array([metrics(x, panel["bras"]) for x in recorded])
            i = PAIRS.index(pair)
            if label != title or errors[:, 0].argmin() != i or errors[i, 2] < .99:
                raise ValueError(f"Unmatched transfer plot for {pair}")
            panels[pair] = panel
        refs[quarter] = recorded, panels
    return np.stack([thirds(x, fs) for x in raw]), refs


def transfer_rows(grid, seed, pressure, centers, power, refs, *, reference_grid="base9",
                  transform=spectrum):
    """Retain the alternate title and the eight pairs outside the two public plots."""
    for quarter, (recorded, panels) in refs.items():
        step = .25 if quarter else 1.
        sim = transform(pressure, centers, power, quarter)
        for i, pair in enumerate(PAIRS):
            yield [grid, seed, step, pair, "sofa", *metrics(sim[i], recorded[i])]
            if pair not in panels:
                continue
            panel = panels[pair]
            yield [grid, seed, step, pair, "plot", *metrics(sim[i], panel["bras"])]
            if pair == "LS2-MP5":
                other = "LS1-MP5"
                yield [grid, seed, step, other, "title",
                       *metrics(sim[PAIRS.index(other)], panel["bras"])]
            if seed == SEEDS[0] and grid == reference_grid:
                for label, y in (("plot", panel["bras"]), ("sofa", recorded[i])):
                    yield ["treble", "", step, pair, label, *metrics(panel["treble"], y)]


def checked_energy(root, room, seed, runs, centers, power, *, include_d80=False):
    """Recompute all driver metrics before mixing the ten absolute pressure responses."""
    pressure = []
    for unit in UNITS:
        x = np.load(root / f"{room}-{seed}-{unit}.npy", allow_pickle=False)
        if x.ndim != 2 or len(x) != len(PAIRS) or not np.isfinite(x).all():
            raise ValueError("Invalid pressure array")
        np.testing.assert_allclose([thirds(y, 44100) for y in x], runs[seed, unit],
                                   atol=1e-8, rtol=1e-8)
        pressure.append(x)
    pressure = np.stack(pressure)
    sim = energy_bands(pressure, centers, power, include_d80=include_d80)
    if not np.isfinite(sim).all():
        raise ValueError("Invalid energy model")
    return pressure, sim


def score_seed(job):
    """Check all three stored driver pressures before scoring a single ray seed."""
    root, grid, seed, runs, raw, curves, centers, power, refs = job
    rooms = []
    pressure, sim = checked_energy(root, "CR2", seed, runs, centers, power)
    for model, row in scores(sim, raw, curves, slice(None)):
        if model == "treble":
            if grid == "base9" and seed == SEEDS[0]:
                rooms.append(["", "", model, *row])
        else:
            rooms.append([grid, seed, model, *row])
    return rooms, list(transfer_rows(grid, seed, pressure, centers, power, refs))


def compare(folder, chart, sofa, mp4, mp5, workers=1, repeat=False):
    """Use identical measured curves, source powers and seven seeds for all six cases."""
    measured, refs = references(sofa, mp4, mp5)
    curves = read_chart(chart, spread=True)
    if list(curves) != KEYS:
        raise ValueError("Unexpected chart panels")
    centers, power = source_power()
    rooms, transfers, jobs = [], [], []
    series = [(grid, folder / grid, SEEDS) for grid in CASES]
    if repeat:
        series.extend((grid, folder / "repeat" / grid, REPEAT) for grid in ("base9", "rot9"))
    for grid, root, seeds in series:
        paths = sorted(root.glob("CR2-*.json"))
        cap = 60_000_000 if grid.endswith("_x2") else 450_000_000
        runs, raw = load("CR2", paths, seeds, eyring_match=True, grid=grid.split("_")[0],
                         subgrid_cap=cap)
        np.testing.assert_allclose(raw, measured, atol=1e-10, rtol=0)
        for seed in seeds:
            jobs.append((root, grid, seed, runs, raw, curves, centers, power, refs))
    with ThreadPoolExecutor(max_workers=workers) as pool:
        for room_rows, transfer_scores in pool.map(score_seed, jobs):
            rooms.extend(room_rows)
            transfers.extend(transfer_scores)
    return rooms, transfers


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("folder", "chart", "sofa", "mp4", "mp5"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--workers", type=int, default=1, help="concurrent seed analyses")
    parser.add_argument("--repeat", action="store_true", help="include the second seed series")
    args = parser.parse_args()
    rooms, transfers = compare(**vars(args))
    for name, columns, rows in [("driver_grid", ROOM_COLUMNS, rooms),
                                ("driver_grid_transfer", SPECTRUM_COLUMNS, transfers)]:
        with (args.folder / f"{name}.csv").open("w", newline="") as stream:
            writer = csv.writer(stream, lineterminator="\n")
            writer.writerow(columns)
            writer.writerows(rows)
