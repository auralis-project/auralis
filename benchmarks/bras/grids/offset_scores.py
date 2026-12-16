"""Compare single wave grids with uniform pressure and energy averages across grid origins."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
from pathlib import Path

import numpy as np

from benchmarks.bras.sources.crossover_summary import CHECK
from benchmarks.bras.sources.driver_covariance import covariance, parameters, spectral_sum
from benchmarks.bras.sources.driver_crossover import filters, interpolate
from benchmarks.bras.sources.driver_grid import (
    REPEAT, ROOM_COLUMNS, SEEDS, SPECTRUM_COLUMNS, UNITS, checked_energy, recordings, references,
    transfer_rows,
)

from benchmarks.bras.sources.driver_phase import FS, causal_factor, source_grid
from benchmarks.bras.rooms.room_curves import KEYS, read_chart, thirds
from benchmarks.bras.sources.room_driver_scores import load, power_table
from benchmarks.bras.rooms.room_spread import PAIRS, scores
from benchmarks.bras.grids.room_offsets import centring
from auralis.engine.rirmetrics import _onset

AXES = ("000", "111", "100", "010", "001", "011", "101", "110")
ORIGINS = (*AXES, "centred")
MIXES = (*ORIGINS, "pair-pressure", "pair-energy", "eight-pressure", "eight-energy")
MODES = (*MIXES, "pair-prediction", "eight-prediction")
TRIALS = SEEDS + REPEAT + CHECK


def offsets(folder, room, size):
    """Check all displacements and both independent pressure differences per driver."""
    out = np.zeros((len(ORIGINS), len(UNITS), len(PAIRS), size))
    reference = None
    for i, axes in enumerate(ORIGINS[1:], 1):
        for j, unit in enumerate(UNITS):
            with np.load(folder / f"{room}-{axes}-{unit}.npz") as src:
                if (src["axes"], src["room"], src["unit"]) != (axes, room, unit):
                    raise ValueError("Unexpected grid capture")
                grids = src["grids"]
                if grids.shape != (2, 13) or not np.isfinite(grids).all():
                    raise ValueError("Invalid grid metadata")
                if reference is None:
                    reference = grids[:, :7].copy()
                np.testing.assert_array_equal(grids[:, :7], reference)
                if axes == "centred":
                    shift = 2 + centring(grids[:, 4:7]-grids[:, 1:4], grids[:, :1])
                else:
                    shift = 2 + np.array(list(axes), float)/2
                expected = grids[:, 1:4] - grids[:, :1]*shift
                np.testing.assert_allclose(grids[:, 7:10], expected, atol=1e-12, rtol=0)
                x = src["delta"]
                if x.shape != out[i, j].shape or not np.isfinite(x).all():
                    raise ValueError("Invalid pressure difference")
                np.testing.assert_allclose(x, src["verify"], atol=1e-12, rtol=0)
                out[i, j] = x
    return out


def combine(fields, power):
    """Apply a quadratic power function before or after averaging equal pressure weights."""
    energies = [power(x) for x in fields]
    out = list(energies)
    for count in (2, 8):
        out.extend((power(fields[:count].mean(axis=0)), np.mean(energies[:count], axis=0)))
    return np.stack(out)


def predictions(values):
    """Add arithmetic means of the individual grid predictions in their native units."""
    return np.concatenate([values, values[:2].mean(0, keepdims=True),
                           values[:8].mean(0, keepdims=True)])


def bands(x, n, factor, masks):
    """Yield the three filtered source channels for each nominal third octave."""
    z = np.einsum("if,fij->jf", np.fft.rfft(x, n), factor)
    for mask in masks:
        yield np.fft.irfft(z*mask, n)[:, :x.shape[-1]]


def analyse(pressure, changes, n, factor, masks, weights):
    """Filter the pressure differences once per position and add them to each ray seed."""
    size = pressure.shape[-1]
    bank = np.empty((len(masks), len(ORIGINS), 3, size))
    for i, delta in enumerate(changes):
        for k, y in enumerate(bands(delta, n, factor, masks)):
            bank[k, i] = y
    out = np.empty((len(pressure), len(MIXES), len(masks), 4))
    for s, base in enumerate(pressure):
        broad = combine(changes+base, lambda x: np.average(x**2, axis=0, weights=weights))
        starts = [_onset(np.sqrt(x), FS) for x in broad]
        for k, y in enumerate(bands(base, n, factor, masks)):
            energy = combine(bank[k]+y, lambda x: np.sum(x**2, axis=0))
            out[s, :, k] = [parameters(e, a, FS) for e, a in zip(energy, starts)]
    if not np.isfinite(out).all():
        raise ValueError("Invalid room metrics")
    return np.stack([predictions(row) for row in out])


def spectra(pressure, changes, centers, matrices):
    """Combine absolute powers at 0.25 Hz before taking centred levels at each spacing."""
    if not 3*FS < pressure.shape[-1] <= 4*FS:
        raise ValueError("Both transfer grids require a four second FFT")
    c = interpolate(np.linspace(40, 200, 641), centers, matrices)

    def power(z):
        return np.einsum("irf,fij,jrf->rf", z, c, z.conj()).real

    fields = np.stack([np.fft.rfft(pressure+x, 4*FS)[:, :, 160:801] for x in changes])
    energy = combine(fields, power)
    levels = 10*np.log10(np.maximum(energy, 1e-40))
    result = {}
    for quarter, x in [(True, levels), (False, levels[..., ::4])]:
        relative = x - x.mean(axis=-1, keepdims=True)
        # Keep the original reduction order for the published control.
        control = spectral_sum(pressure, centers, matrices, quarter)
        np.testing.assert_allclose(relative[0], control, atol=1e-10, rtol=0)
        relative[0] = control
        result[quarter] = predictions(relative)
    return result


def report(room, layout, predictions, raw, curves):
    """Score each ray seed and each of the three averages of position predictions."""
    for mode, values in zip(MODES, predictions):
        cases = list(zip(TRIALS, values))
        cases.extend([("first", values[:14].mean(0)), ("repeat", values[14:].mean(0)),
                      ("ensemble", values.mean(0))])
        for seed, x in cases:
            for model, row in scores(x, raw, curves, slice(None)):
                if model == "treble":
                    if seed == TRIALS[0] and mode == "000":
                        yield [room, "", "", "", "", model, *row]
                else:
                    yield [room, layout, mode, "rot9", seed, model, *row]


def compare(room, folder, checks, offsets_dir, chart, sofa, workers, plots):
    """Check the original captures before changing only the deterministic wave part."""
    from BRAS.bras_dodeca_check import F3, unit_spectra
    source = unit_spectra()
    power, matrices = power_table(*source), covariance(*source)
    curves = read_chart(chart, spread=True)
    if list(curves) != KEYS + (["D50"] if room == "CR4" else []):
        raise ValueError("Unexpected chart panels")
    if room == "CR2":
        if not plots:
            raise ValueError("Both transfer plots are required for CR2")
        measured, refs = references(sofa, *plots)
    else:
        ir, fs = recordings(sofa)
        measured = np.stack([thirds(x, fs) for x in ir])
    layout = "source" if room == "CR2" else "raised"
    base = []
    with ThreadPoolExecutor(max_workers=workers) as pool:
        series = [(folder / layout, SEEDS+REPEAT), (checks / ("check"+room[-1]), CHECK)]
        for directory, seeds in series:
            paths = sorted(directory.glob(f"{room}-*.json"))
            runs, raw = load(room, paths, seeds, grid="rot9", eyring_match=True, resonance=True,
                             cr2_mesh=folder / "source.obj" if room == "CR2" else None,
                             seat_rows="raised" if room == "CR4" else None)
            np.testing.assert_allclose(measured, raw, atol=1e-10, rtol=0)

            def verify(seed):
                return checked_energy(directory, room, seed, runs, F3, power)[0]

            base.extend(pool.map(verify, seeds))
            print(room, directory.name, "pressures checked", flush=True)
        base = np.stack(base)
        size = base.shape[-1]
        delta = offsets(offsets_dir, room, size)
        _, _, n, _, _, _, masks, weights = filters(size, FS, F3, power, matrices)
        factor = causal_factor(source_grid(n, FS, F3, matrices))

        def evaluate(j):
            return analyse(base[:, :, j], delta[:, :, j], n, factor, masks, weights)

        responses = np.stack(list(pool.map(evaluate, range(len(PAIRS)))), axis=2)
        rooms = list(report(room, layout, responses.swapaxes(0, 1), raw, curves))
        transfers = []
        if room == "CR2":
            def evaluate_hz(x):
                return spectra(x, delta, F3, matrices)

            for seed, levels in zip(TRIALS, pool.map(evaluate_hz, base)):
                for index, mode in enumerate(MODES):
                    def select(data, centers, table, quarter):
                        return data[quarter][index]

                    transfers.extend(transfer_rows(mode, seed, levels, F3, matrices, refs,
                                                   reference_grid="000", transform=select))
    return rooms, transfers


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("room", choices=("CR2", "CR4"))
    for name in ("folder", "checks", "offsets_dir", "chart", "sofa", "output"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--plots", nargs=2, type=Path)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    output = args.output
    del args.output
    room_rows, transfer = compare(**vars(args))
    output.mkdir(parents=True, exist_ok=True)
    header = ["room", "layout", "origin", *ROOM_COLUMNS]
    for name, columns, rows in [(args.room, header, room_rows),
                                ("transfer", ["origin", *SPECTRUM_COLUMNS[1:]], transfer)]:
        if rows:
            with (output / f"room_offsets_{name}.csv").open("w", newline="") as stream:
                writer = csv.writer(stream, lineterminator="\n")
                writer.writerow(columns)
                writer.writerows(rows)
