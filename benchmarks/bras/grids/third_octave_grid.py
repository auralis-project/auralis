"""Audit third octave boundaries with identical filters on simulations and recordings."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
from pathlib import Path

import numpy as np

from benchmarks.bras.sources.crossover_summary import CHECK
from benchmarks.bras.sources.driver_covariance import covariance, parameters
from benchmarks.bras.sources.driver_crossover import filters
from benchmarks.bras.sources.driver_grid import (
    REPEAT, ROOM_COLUMNS, SEEDS, checked_energy, recordings,
)

from benchmarks.bras.sources.driver_phase import FS, causal_factor, source_grid
from benchmarks.bras.rooms.room_curves import FREQ, KEYS, read_chart
from benchmarks.bras.sources.room_driver_scores import load, power_table
from benchmarks.bras.rooms.room_spread import scores
from auralis.engine.rirmetrics import _onset

GRIDS = ("nominal", "shared", "binary", "decimal")


def edges(mode):
    """Return pairs of passband boundaries in Hz for each label from 100 Hz to 4 kHz."""
    labels = np.asarray(FREQ, float)
    if mode == "nominal":
        return np.column_stack((labels*2**(-1/6), labels*2**(1/6)))
    if mode == "shared":
        extended = np.r_[80., labels, 5000.]
        bounds = np.sqrt(extended[:-1]*extended[1:])
    elif mode == "binary":
        bounds = 1000*2**((np.arange(len(labels)+1)-10.5)/3)
    elif mode == "decimal":
        bounds = 1000*10**((np.arange(len(labels)+1)-10.5)/10)
    else:
        raise ValueError("Unknown third octave grid")
    return np.column_stack((bounds[:-1], bounds[1:]))


def masks(mode, n, fs):
    """Use the original six percent transitions, changing only the edge frequencies."""
    f = np.fft.rfftfreq(n, 1/fs)
    result = []
    for lo, hi in edges(mode):
        d = np.minimum(f/lo - 1, 1 - f/hi)
        result.append(np.sin(np.pi/4 * (1 + np.clip(d/.06, -1, 1))))
    return np.asarray(result)


def analyse(pressure, n, banks, factor=None, weights=None):
    """Use one measured or three simulated channels per pair, with a fixed broadband onset."""
    channels, pairs, size = pressure.shape
    if (channels != (1 if factor is None else 3) or size+FS > n
            or not np.isfinite(pressure).all()):
        raise ValueError("Invalid pressure shape or values")
    out = np.empty((len(banks), pairs, len(FREQ), 4))
    for j, pair in enumerate(pressure.transpose(1, 0, 2)):
        z = np.fft.rfft(pair, n)
        if factor is None:
            onset = _onset(pair[0], FS)
        else:
            onset = _onset(np.sqrt(np.average(pair**2, axis=0, weights=weights)), FS)
            z = np.einsum("if,fij->jf", z, factor)
        for k, bank in enumerate(banks):
            for i, mask in enumerate(bank):
                y = np.fft.irfft(z*mask, n)[:, :size]
                out[k, j, i] = parameters(np.sum(y**2, axis=0), onset, FS)
    if not np.isfinite(out).all():
        raise ValueError("Invalid third octave metrics")
    return out


def report(room, layout, predictions, measured, curves):
    """Score each grid with both references and both interpretations of chart spread."""
    seeds = SEEDS + REPEAT + CHECK
    if predictions.shape != (len(GRIDS), len(seeds), 10, len(FREQ), 4):
        raise ValueError("Expected 28 seeds and ten pairs per grid")
    rows, bands = [], []
    for mode, sim, raw in zip(GRIDS, predictions, measured):
        cases = list(zip(seeds, sim))
        cases.extend([("first", sim[:14].mean(0)), ("repeat", sim[14:].mean(0)),
                      ("ensemble", sim.mean(0))])
        for seed, x in cases:
            for model, row in scores(x, raw, curves, slice(None)):
                if model == "treble":
                    if seed == seeds[0]:
                        rows.append([room, mode, "", "", "", "", model, *row])
                else:
                    rows.append([room, mode, layout, "causal", "rot9", seed, model, *row])
        for i, (metric, curve) in enumerate(curves.items()):
            for j, (lo, hi) in enumerate(edges(mode)):
                x, y = sim[:, :, j, i], raw[:, j, i]
                mean, sd = x.mean(axis=1), x.std(axis=1)
                mu, sigma = curve["bras"][j], curve["bras_sd"][j]
                bands.append([room, mode, metric, FREQ[j], lo, hi, mu, sigma, y.mean(), y.std(),
                              curve["treble"][j], curve["treble_sd"][j], mean.mean(), sd.mean(),
                              np.mean(abs(mean-mu)), np.mean(abs(sd-sigma)),
                              np.mean(abs(mean-y.mean())), np.mean(abs(sd-y.std()))])
    return rows, bands


def compare(mesh, rows, checks, chart2, chart4, sofa2, sofa4, output, workers=1):
    """Repeat the causal source experiment with four analysis grids on the same pressures."""
    from BRAS.bras_dodeca_check import F3, unit_spectra
    source = unit_spectra()
    power, matrices = power_table(*source), covariance(*source)
    rooms, bands = [], []
    for room, chart, sofa, layout, first in [
            ("CR2", chart2, sofa2, "source", mesh / "source"),
            ("CR4", chart4, sofa4, "raised", rows / "raised")]:
        curves = read_chart(chart, spread=True)
        if list(curves) != KEYS + (["D50"] if room == "CR4" else []):
            raise ValueError("Unexpected chart panels")
        ir, fs = recordings(sofa)
        if fs != FS:
            raise ValueError("Unexpected recording rate")
        size = np.load(first / f"{room}-{SEEDS[0]}-low.npy", mmap_mode="r").shape[1]
        bank = filters(size, FS, F3, power, matrices)
        n = bank[2]
        factor = causal_factor(source_grid(n, FS, F3, matrices))
        banks = [masks(mode, n, FS) for mode in GRIDS]
        np.testing.assert_array_equal(banks[0], bank[-2])
        f = np.fft.rfftfreq(n, 1/FS)
        for mode, h in zip(GRIDS, banks):
            total = (h*h).sum(axis=0)[(f >= FREQ[0]) & (f <= FREQ[-1])]
            print(room, mode, "power sum", total.min(), total.max())
        measured = analyse(np.stack(ir)[None], n, banks)
        predictions = []
        for folder, seeds in [(first, SEEDS+REPEAT), (checks / ("check"+room[-1]), CHECK)]:
            print(room, folder.name, flush=True)
            paths = sorted(folder.glob(f"{room}-*.json"))
            runs, raw = load(room, paths, seeds, grid="rot9", eyring_match=True, resonance=True,
                             cr2_mesh=mesh / "source.obj" if room == "CR2" else None,
                             seat_rows="raised" if room == "CR4" else None)
            np.testing.assert_array_equal(measured[0], raw)

            def evaluate(seed):
                pressure, _ = checked_energy(folder, room, seed, runs, F3, power)
                return analyse(pressure, n, banks, factor, bank[-1])

            with ThreadPoolExecutor(max_workers=workers) as pool:
                predictions.extend(pool.map(evaluate, seeds))
        by_seed, by_band = report(room, layout, np.stack(predictions, axis=1), measured, curves)
        rooms.extend(by_seed)
        bands.extend(by_band)
    output.mkdir(parents=True, exist_ok=True)
    header = ["room", "analysis", "layout", "mix", *ROOM_COLUMNS]
    band_header = ["room", "analysis", "metric", "hz", "lo_hz", "hi_hz", "chart_mean",
                   "chart_sd", "sofa_mean", "sofa_sd", "treble_mean", "treble_sd", "auralis_mean",
                   "auralis_sd", "mean_mae", "sd_mae", "sofa_mean_mae", "sofa_sd_mae"]
    for name, fields, data in [("grid", header, rooms), ("bands", band_header, bands)]:
        with (output / f"third_octave_{name}.csv").open("w", newline="") as stream:
            writer = csv.writer(stream, lineterminator="\n")
            writer.writerow(fields)
            writer.writerows(data)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("mesh", "rows", "checks", "chart2", "chart4", "sofa2", "sofa4", "output"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    compare(**vars(args))
