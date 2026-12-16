"""Check source phase and room timing with the same pressure recordings."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
from pathlib import Path

import numpy as np

from benchmarks.bras.sources.crossover_summary import CHECK
from benchmarks.bras.sources.driver_covariance import covariance, parameters, spectral_sum
from benchmarks.bras.sources.driver_crossover import filters, interpolate
from benchmarks.bras.sources.driver_grid import (
    REPEAT, ROOM_COLUMNS, SEEDS, checked_energy, recordings,
)

from benchmarks.bras.rooms.room_curves import FREQ, KEYS, read_chart, thirds
from benchmarks.bras.sources.room_driver_scores import load, power_table
from benchmarks.bras.rooms.room_spread import scores
from auralis.engine.rirmetrics import _onset, _rt_from_edc, schroeder_db

FS = 44100
MODES = ("matrix", "causal", "matrix-onset", "causal-onset", "matrix-pad", "causal-pad")


def plus(spectrum):
    """Project onto nonnegative lags, splitting the two self-paired FFT samples equally."""
    x = np.fft.irfft(spectrum, axis=0)
    half = len(x)//2
    x[0] *= .5
    x[half] *= .5
    x[half+1:] = 0
    return np.fft.rfft(x, axis=0)


def adjoint(x):
    return x.conj().swapaxes(-1, -2)


def causal_factor(c, iterations=30):
    """Factor a positive definite one-sided matrix spectrum on an even real FFT grid."""
    if (c.ndim != 3 or c.shape[1:] != (3, 3) or len(c) < 3 or not np.isfinite(c).all()
            or np.any(c[[0, -1]].imag) or not np.allclose(c, adjoint(c), atol=1e-12, rtol=0)):
        raise ValueError("Expected Hermitian spectra with real endpoints")
    if np.min(np.linalg.eigvalsh(c)) <= 0:
        raise ValueError("Source spectrum must be positive definite")
    # Separate the large differences in driver gain before iterating on coherence.
    diagonal = c.diagonal(axis1=1, axis2=2).real
    d = np.exp(plus(np.log(diagonal)))
    coherence = c/(d[:, :, None]*d[:, None, :].conj())
    h = np.broadcast_to(np.eye(3), c.shape).copy()
    for _ in range(iterations):
        inv = np.linalg.inv(h)
        ratio = inv @ coherence @ adjoint(inv)
        if np.max(abs(ratio-np.eye(3))) < 1e-10:
            result = h*d[:, :, None]
            np.testing.assert_allclose(result @ adjoint(result), c, atol=1e-10, rtol=1e-10)
            return result
        h = h @ plus(ratio+np.eye(3))
    raise RuntimeError("Matrix spectral factorisation did not converge")


def source_grid(n, fs, centers, matrices, *, method=interpolate):
    """Hold the real part outside the source range and taper imaginary parts to DC and Nyquist."""
    if n < 4 or n % 2 or not 0 < centers[0] < centers[-1] < fs/2:
        raise ValueError("Expected an even FFT and positive source frequencies below Nyquist")
    hz = np.fft.rfftfreq(n, 1/fs)
    c = method(hz, centers, matrices)
    weight = np.minimum(hz/centers[0], (fs/2-hz)/(fs/2-centers[-1]))
    c = c.astype(complex)
    c.imag *= np.minimum(1, weight)[:, None, None]
    c[[0, -1]] = c[[0, -1]].real
    return c


def preceding(field):
    """Return the negative-lag fraction of each input driver's filter energy."""
    x = np.fft.irfft(field, axis=0)
    energy = np.sum(x**2, axis=2)
    return energy[len(x)//2:].sum(0)/energy.sum(0)


def padded_edt(energy, size, fs):
    """Include one second of negative filter lags in the decay fit, preserving the end time."""
    if size+fs > len(energy):
        raise ValueError("Missing space for leading filter lags")
    x = np.concatenate((energy[-fs:], energy[:size]))
    edt = _rt_from_edc(schroeder_db(np.sqrt(x)), fs, -.5, -10)
    if edt is None:
        raise ValueError("Insufficient decay range")
    return edt


def padded_measurements(ir, fs, masks, n, raw):
    """Apply the same leading silence to recorded pressures and retain all onset metrics."""
    if fs != FS or any(len(x)+fs > n for x in ir):
        raise ValueError("Unexpected recording rate or duration")
    padded = raw.copy()
    for j, x in enumerate(ir):
        z = np.fft.rfft(x, n)
        for i, mask in enumerate(masks):
            padded[j, i, 0] = padded_edt(np.fft.irfft(z*mask, n)**2, len(x), fs)
    return padded


def trial(pressure, bank, causal):
    """Change either phase, onset detection or leading silence, keeping all other settings."""
    size, fs, n, _, _, matrix, masks, weights = bank
    if pressure.shape[0] != 3 or pressure.shape[-1] != size:
        raise ValueError("Incorrect pressure size")
    result = np.empty((len(MODES), pressure.shape[1], len(FREQ), 4))
    shifts = np.empty((2, pressure.shape[1]))
    for j, pair in enumerate(pressure.transpose(1, 0, 2)):
        k = _onset(np.sqrt(np.average(pair**2, axis=0, weights=weights)), fs)
        z = np.fft.rfft(pair, n)
        for mode, factor in enumerate((matrix, causal)):
            field = np.einsum("if,fij->jf", z, factor)
            broadband = np.fft.irfft(field, n)[:, :size]
            start = _onset(np.sqrt(np.sum(broadband**2, axis=0)), fs)
            shifts[mode, j] = 1000*(start-k)/fs
            for i, mask in enumerate(masks):
                y = np.fft.irfft(field*mask, n)
                energy = np.sum(y**2, axis=0)
                base = parameters(energy[:size], k, fs)
                result[mode, j, i] = base
                result[mode+2, j, i] = parameters(energy[:size], start, fs)
                result[mode+4, j, i] = (padded_edt(energy, size, fs), *base[1:])
    if not np.isfinite(result).all():
        raise ValueError("Invalid room parameter")
    return result, shifts


def report(room, layout, sim, raw, padded, curves, seeds, shifts):
    """Report each seed, the two repeats and the pooled prediction at every position."""
    rooms, bands = [], []
    for mode, values in zip(MODES, sim):
        ref = padded if mode.endswith("-pad") else raw
        offset = shifts[MODES.index(mode) % 2]
        cases = list(zip(seeds, values))
        cases.extend([("first", values[:14].mean(0)), ("repeat", values[14:].mean(0)),
                      ("ensemble", values.mean(0))])
        for seed, x in cases:
            for model, row in scores(x, ref, curves, slice(None)):
                if model == "treble":
                    if seed == seeds[0] and mode in ("matrix", "matrix-pad"):
                        label = "pad" if mode == "matrix-pad" else ""
                        rooms.append([room, "", label, "", "", model, *row])
                else:
                    rooms.append([room, layout, mode, "rot9", seed, model, *row])
        for i, (metric, curve) in enumerate(curves.items()):
            for j, hz in enumerate(FREQ):
                x = values[:, :, j, i]
                y = ref[:, j, i]
                sd = x.std(axis=1)
                target = curve["bras_sd"][j]
                bands.append([room, layout, mode, metric, hz, target, y.std(),
                              curve["treble_sd"][j], sd.mean(), np.mean(abs(sd-target)),
                              np.mean(abs(sd-y.std())), np.sqrt(np.mean((x-y)**2, axis=1)).mean()])
        if mode.endswith("-onset"):
            print(room, mode, "onset shift in ms", offset.min(), offset.mean(), offset.max())
    return rooms, bands


def resolution_check(n, centers, matrices, causal):
    """Double the FFT length and prepare the quarter Hz grid for direct pressure checks."""
    fine = causal_factor(source_grid(2*n, FS, centers, matrices))
    change = np.linalg.norm(fine[::2]-causal)/np.linalg.norm(causal)
    print("Relative factor change on doubling the FFT", change)
    print("Fine grid negative energy fractions", preceding(fine))
    return causal_factor(source_grid(4*FS, FS, centers, matrices))[160:801]


def transfer_check(pressure, centers, matrices, factor):
    """Compare centred levels at all ten positions from 40 to 200 Hz, including endpoints."""
    if pressure.shape[-1] > 4*FS:
        raise ValueError("Pressure exceeds the four second transfer window")
    z = np.fft.rfft(pressure, 4*FS)[:, :, 160:801]
    fields = np.einsum("ipf,fij->jpf", z, factor)
    levels = 10*np.log10(np.maximum(np.sum(abs(fields)**2, axis=0), 1e-40))
    errors = []
    for quarter in (False, True):
        y = levels if quarter else levels[:, ::4]
        expected = spectral_sum(pressure, centers, matrices, quarter)
        actual = y - y.mean(axis=1, keepdims=True)
        np.testing.assert_allclose(actual, expected, atol=1e-9, rtol=0)
        errors.append(np.max(abs(actual-expected)))
    return errors


def compare(mesh, rows, checks, chart2, chart4, sofa2, sofa4, output, workers=1,
            verify_factors=False):
    """Compare two sets of fourteen seeds on the exported room and the raised seat rows."""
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
        measured = np.stack([thirds(x, fs) for x in ir])
        size = np.load(first / f"{room}-{SEEDS[0]}-low.npy", mmap_mode="r").shape[1]
        bank = filters(size, FS, F3, power, matrices)
        n = bank[2]
        padded = padded_measurements(ir, fs, bank[-2], n, measured)
        c = source_grid(n, FS, F3, matrices)
        causal = causal_factor(c)
        error = np.max(abs(causal @ adjoint(causal) - c))
        print(room, "maximum spectral error", error)
        for label, h in [("matrix", bank[5]), ("causal", causal)]:
            print(room, label, "negative energy fractions", preceding(h))
        factor = None
        if verify_factors and room == "CR2":
            factor = resolution_check(n, F3, matrices, causal)
        predictions, shifts, errors = [], [], []
        for folder, seeds in [(first, SEEDS+REPEAT), (checks / ("check"+room[-1]), CHECK)]:
            print(room, folder.name, flush=True)
            paths = sorted(folder.glob(f"{room}-*.json"))
            runs, raw = load(room, paths, seeds, grid="rot9", eyring_match=True, resonance=True,
                             cr2_mesh=mesh / "source.obj" if room == "CR2" else None,
                             seat_rows="raised" if room == "CR4" else None)
            np.testing.assert_allclose(measured, raw, atol=1e-10, rtol=0)

            def evaluate(seed):
                pressure, _ = checked_energy(folder, room, seed, runs, F3, power)
                error = transfer_check(pressure, F3, matrices, factor) if factor is not None else ()
                return trial(pressure, bank, causal), error

            with ThreadPoolExecutor(max_workers=workers) as pool:
                for (values, offset), error in pool.map(evaluate, seeds):
                    errors.append(error)
                    predictions.append(values)
                    shifts.append(offset)
        if factor is not None:
            print("Maximum level error in dB at 1 Hz and 0.25 Hz", np.max(errors, axis=0))
        scores_by_seed, by_band = report(room, layout, np.stack(predictions, axis=1), raw,
                                         padded, curves, SEEDS+REPEAT+CHECK,
                                         np.stack(shifts, axis=1))
        rooms.extend(scores_by_seed)
        bands.extend(by_band)
    labels = ["room", "layout", "mix"]
    band_header = [*labels, "metric", "hz", "chart_sd", "sofa_sd", "treble_sd", "auralis_sd",
                   "sd_mae", "sofa_sd_mae", "paired"]
    output.mkdir(parents=True, exist_ok=True)
    for suffix, header, data in [("", [*labels, *ROOM_COLUMNS], rooms),
                                 ("_bands", band_header, bands)]:
        with (output / f"driver_phase{suffix}.csv").open("w", newline="") as stream:
            writer = csv.writer(stream, lineterminator="\n")
            writer.writerow(header)
            writer.writerows(data)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("mesh", "rows", "checks", "chart2", "chart4", "sofa2", "sofa4", "output"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--verify-factors", action="store_true")
    args = parser.parse_args()
    compare(**vars(args))
