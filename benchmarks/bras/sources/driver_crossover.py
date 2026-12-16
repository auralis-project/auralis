"""Evaluate the three driver responses with frequency-dependent source powers."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
from pathlib import Path

import numpy as np

from benchmarks.bras.sources.crossover_summary import CHECK
from benchmarks.bras.sources.driver_covariance import covariance, parameters, spectral_sum
from benchmarks.bras.sources.driver_grid import (
    REPEAT, ROOM_COLUMNS, SEEDS, SPECTRUM_COLUMNS, checked_energy, recordings, references, spectrum,
    transfer_rows,
)

from benchmarks.bras.rooms.room_curves import FREQ, KEYS, read_chart, thirds
from benchmarks.bras.sources.room_driver_scores import load, power_table
from benchmarks.bras.rooms.room_spread import scores
from auralis.engine.rirmetrics import _onset

CASES = ("band", "shares", "power", "matrix")


def interpolate(hz, centers, tables):
    """Interpolate spectral tables along the first axis in log Hz, holding both endpoints."""
    centers, tables, hz = map(np.asarray, (centers, tables, hz))
    if (centers.ndim != 1 or not centers.size or not np.isfinite(centers).all()
            or np.any(centers <= 0) or np.any(np.diff(centers) <= 0)
            or tables.shape[:1] != centers.shape or not np.isfinite(tables).all()
            or hz.ndim != 1 or not np.isfinite(hz).all() or np.any(hz < 0)):
        raise ValueError("Invalid frequencies or source spectra")
    x = np.log(np.maximum(hz, centers[0]))
    y = np.log(centers)
    columns = tables.reshape(len(centers), -1).T
    return np.stack([np.interp(x, y, col) for col in columns], axis=1).reshape(
        (len(x), *tables.shape[1:]))


def root(matrices):
    """Return the positive Hermitian square root at each frequency, including zero modes."""
    if (matrices.ndim != 3 or matrices.shape[1:] != (3, 3) or not np.isfinite(matrices).all()
            or not np.allclose(matrices, matrices.conj().transpose(0, 2, 1), atol=1e-12, rtol=0)):
        raise ValueError("Expected Hermitian driver covariance")
    values, vectors = np.linalg.eigh(matrices)
    if np.min(values) < -1e-12:
        raise ValueError("Negative eigenvalue in driver covariance")
    scaled = vectors*np.sqrt(np.maximum(values, 0))[:, None, :]
    return scaled @ vectors.conj().transpose(0, 2, 1)


def filters(size, fs, centers, power, matrices):
    """Prepare pressure gains for flat total power, source colour and correlated units."""
    if fs < 12000 or size < 1 or power.shape != (3, len(centers)) or np.any(power < 0):
        raise ValueError("Invalid rate, length or powers")
    total = power.sum(axis=0)
    if not np.isfinite(total).all() or np.any(total <= 0):
        raise ValueError("Missing source power")
    shares = (power/total).T
    if (matrices.shape != (len(centers), 3, 3)
            or not np.allclose(matrices.diagonal(axis1=1, axis2=2), shares, atol=1e-12, rtol=0)):
        raise ValueError("Inconsistent source spectra")
    n = 1 << (size + fs - 1).bit_length()
    f = np.fft.rfftfreq(n, 1/fs)
    independent = np.sqrt(interpolate(f, centers, shares)).T
    coloured = np.sqrt(interpolate(f, centers, power.T)).T
    correlated = root(interpolate(f, centers, matrices))
    masks = []
    for fc in FREQ:
        lo, hi = fc * 2 ** (-1/6), fc * 2 ** (1/6)
        d = np.minimum(f/lo - 1, 1 - f/hi)
        masks.append(np.sin(np.pi/4 * (1 + np.clip(d/.06, -1, 1))))
    weights = interpolate(FREQ, centers, shares).mean(axis=0)
    return size, fs, n, independent, coloured, correlated, masks, weights


def continuous(pressure, bank, fs=44100):
    """Keep the original broadband onset for all three continuous crossover models."""
    size, rate, n, independent, coloured, correlated, masks, weights = bank
    if (pressure.ndim != 3 or pressure.shape[0] != 3 or not np.isfinite(pressure).all()
            or fs != rate or pressure.shape[-1] != size):
        raise ValueError("Pressure does not match the filter bank")
    result = np.empty((3, pressure.shape[1], len(FREQ), 4))
    for j, pair in enumerate(pressure.transpose(1, 0, 2)):
        k = _onset(np.sqrt(np.average(pair**2, axis=0, weights=weights)), fs)
        z = np.fft.rfft(pair, n)
        # With pressure row z, the power of z H is z H H* z* for the Hermitian root H.
        fields = (z*independent, z*coloured, np.einsum("if,fij->jf", z, correlated))
        for mode, field in enumerate(fields):
            for i, mask in enumerate(masks):
                x = np.fft.irfft(field*mask, n)[:, :size]
                result[mode, j, i] = parameters(np.sum(x**2, axis=0), k, fs)
    if not np.isfinite(result).all():
        raise ValueError("Nonfinite room parameters")
    return result


def power_spectrum(pressure, centers, power, quarter=False, fs=44100):
    """Keep the measured total source power in the centred spectrum from 40 to 200 Hz."""
    return spectral_sum(pressure, centers, np.array([np.diag(p) for p in power.T]), quarter, fs)


def room_rows(room, layout, grid, simulations, raw, curves, seeds):
    """Score each seed and each seven or fourteen seed average at the ten positions."""
    if simulations.shape != (len(CASES), len(seeds), 10, len(FREQ), 4):
        raise ValueError("Unexpected room predictions")
    for mode, sim in zip(CASES, simulations):
        cases = list(zip(seeds, sim))
        cases.append(("first", sim[:len(SEEDS)].mean(0)))
        if grid == "rot9":
            cases.extend([("repeat", sim[len(SEEDS):].mean(0)), ("ensemble", sim.mean(0))])
        for seed, x in cases:
            for model, row in scores(x, raw, curves, slice(None)):
                if model == "treble":
                    if (mode == "band" and seed == SEEDS[0] and grid == "rot9"
                            and layout in ("original", "patch")):
                        yield [room, "", "", "", "", model, *row]
                else:
                    yield [room, layout, mode, grid, seed, model, *row]


def band_rows(room, layout, grid, simulations, raw, curves):
    """Report spread errors at each frequency and the mean paired error across seeds."""
    for mode, sim in zip(CASES, simulations):
        for i, (metric, curve) in enumerate(curves.items()):
            for j, hz in enumerate(FREQ):
                x = sim[:, :, j, i]
                y = raw[:, j, i]
                target = curve["bras_sd"][j]
                sd = x.std(axis=1)
                yield [room, layout, grid, mode, metric, hz, target, y.std(),
                       curve["treble_sd"][j], sd.mean(), np.mean(abs(sd-target)),
                       np.mean(abs(sd-y.std())), np.sqrt(np.mean((x-y)**2, axis=1)).mean()]


def compare(original, mesh, rows, chart2, chart4, sofa2, sofa4, mp4, mp5, output, workers=1,
            checks=None):
    """Rebuild the room and transfer tables from verified absolute pressure captures."""
    from BRAS.bras_dodeca_check import F3, unit_spectra
    source = unit_spectra()
    power, matrices = power_table(*source), covariance(*source)
    measured2, refs = references(sofa2, mp4, mp5)
    ir, rate = recordings(sofa4)
    measured4 = np.stack([thirds(x, rate) for x in ir])
    variants = [("CR2", "original", "rot9", original / "2rot9"),
                ("CR2", "source", "rot9", mesh / "source"),
                ("CR2", "original", "rot18", original / "2rot18"),
                ("CR2", "source", "rot18", mesh / "fine"),
                ("CR4", "patch", "rot9", original / "4rot9"),
                ("CR4", "raised", "rot9", rows / "raised")]
    if checks is not None:
        variants.extend([("CR2", "source-check", "rot9", checks / "check2"),
                         ("CR4", "raised-check", "rot9", checks / "check4")])
    rooms, spectra, bands = [], [], []
    for room, layout, grid, folder in variants:
        print(room, layout, grid, flush=True)
        curves = read_chart(chart2 if room == "CR2" else chart4, spread=True)
        if list(curves) != KEYS + (["D50"] if room == "CR4" else []):
            raise ValueError("Unexpected chart panels")
        seeds = SEEDS + REPEAT if grid == "rot9" else SEEDS
        if layout.endswith("-check"):
            seeds = CHECK
        paths = sorted(folder.glob(f"{room}-*.json"))
        runs, raw = load(room, paths, seeds, grid=grid, eyring_match=True, resonance=True,
                         cr2_mesh=mesh / "source.obj" if layout.startswith("source") else None,
                         seat_rows="raised" if layout.startswith("raised") else None)
        measured = measured2 if room == "CR2" else measured4
        np.testing.assert_allclose(measured, raw, atol=1e-10, rtol=0)
        first = np.load(folder / f"{room}-{seeds[0]}-low.npy", mmap_mode="r")
        bank = filters(first.shape[1], 44100, F3, power, matrices)

        def evaluate(seed):
            pressure, sim = checked_energy(folder, room, seed, runs, F3, power)
            other = continuous(pressure, bank)
            transfers = []
            if room == "CR2":
                for mode, transform, table in (("shares", spectrum, power),
                                               ("power", power_spectrum, power),
                                               ("matrix", spectral_sum, matrices)):
                    baseline = "rot9" if mode == "shares" and layout == "original" else None
                    for r in transfer_rows(grid, seed, pressure, F3, table, refs,
                                           transform=transform, reference_grid=baseline):
                        prefix = ["", ""] if r[0] == "treble" else [layout, mode]
                        transfers.append([*prefix, *r])
            return np.stack([sim, *other]), transfers

        predictions = []
        with ThreadPoolExecutor(max_workers=workers) as pool:
            for sim, transfers in pool.map(evaluate, seeds):
                predictions.append(sim)
                spectra.extend(transfers)
        simulations = np.stack(predictions, axis=1)
        rooms.extend(room_rows(room, layout, grid, simulations, raw, curves, seeds))
        bands.extend(band_rows(room, layout, grid, simulations, raw, curves))
    band_header = ["room", "layout", "grid", "mix", "metric", "hz", "chart_sd", "sofa_sd",
                   "treble_sd", "auralis_sd", "sd_mae", "sofa_sd_mae", "paired"]
    output.mkdir(parents=True, exist_ok=True)
    for suffix, header, data in [("", ["room", "layout", "mix", *ROOM_COLUMNS], rooms),
                                 ("_bands", band_header, bands),
                                 ("_transfer", ["layout", "mix", *SPECTRUM_COLUMNS], spectra)]:
        with (output / f"driver_crossover{suffix}.csv").open("w", newline="") as stream:
            writer = csv.writer(stream, lineterminator="\n")
            writer.writerow(header)
            writer.writerows(data)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("original", "mesh", "rows", "chart2", "chart4", "sofa2", "sofa4", "mp4", "mp5",
                 "output"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--checks", type=Path, help="include the second set of 14 seeds")
    args = parser.parse_args()
    compare(**vars(args))
