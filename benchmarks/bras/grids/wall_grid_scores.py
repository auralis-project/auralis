"""Audit wall closure and early energy integration on the two opposite wave grids."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import json
from pathlib import Path

import numpy as np

from benchmarks.bras.sources.driver_covariance import covariance, parameters, spectral_sum
from benchmarks.bras.sources.driver_crossover import filters
from benchmarks.bras.sources.driver_grid import (
    ROOM_COLUMNS, SPECTRUM_COLUMNS, UNITS, checked_energy, recordings, references, transfer_rows,
)

from benchmarks.bras.sources.driver_phase import FS, causal_factor, source_grid
from benchmarks.bras.grids.offset_scores import TRIALS
from benchmarks.bras.rooms.room_curves import FREQ, KEYS, read_chart, thirds
from benchmarks.bras.sources.room_driver_scores import load, power_table
from benchmarks.bras.rooms.room_spread import PAIRS, scores
from auralis.engine.rirmetrics import _onset

MODES = ("second-000", "second-111", "second-pair", "fourth-000", "fourth-111", "fourth-pair")
WINDOWS = ("onset", "record", "padded", "split")


def changes(room, second, fourth, size):
    """Check grid geometry and independent pressure differences for the three new runs."""
    if second.resolve() == fourth.resolve():
        raise ValueError("Keep the two closure folders separate")
    result = np.zeros((4, len(UNITS), len(PAIRS), size))
    reference = {}
    for i, (root, axes) in enumerate([(second, "111"), (fourth, "000"), (fourth, "111")], 1):
        for j, unit in enumerate(UNITS):
            path = root / f"{room}-{axes}-{unit}.npz"
            if i > 1:
                lines = path.with_suffix(".log").read_text().splitlines()
                runs = [json.loads(x) for x in lines if x.startswith('{"room":')]
                if ([x["engine"]["seed"] for x in runs] != [TRIALS[0], TRIALS[14]]
                        or any(x["room"] != room or x["engine"].get("fdtd_wall_order4") is not True
                               for x in runs)):
                    raise ValueError("Missing fourth order wall runs")
            with np.load(path) as src:
                if (src["axes"], src["room"], src["unit"]) != (axes, room, unit):
                    raise ValueError("Unexpected grid capture")
                grids = src["grids"]
                if grids.shape != (2, 13) or not np.isfinite(grids).all():
                    raise ValueError("Invalid grid metadata")
                np.testing.assert_array_equal(grids, reference.setdefault(axes, grids))
                np.testing.assert_array_equal(grids[:, :7], reference["111"][:, :7])
                shift = 2 if axes == "000" else 2.5
                origin = grids[:, 1:4]-shift*grids[:, :1]
                np.testing.assert_allclose(grids[:, 7:10], origin, rtol=0, atol=1e-12)
                x = src["delta"]
                if x.shape != result[i, j].shape or not np.isfinite(x).all():
                    raise ValueError("Invalid pressure difference")
                np.testing.assert_allclose(x, src["verify"], rtol=0, atol=1e-12)
                result[i, j] = x
    return result


def split_levels(z, masks2, stop):
    """Return C50 in dB after splitting broadband pressure before third octave analysis."""
    n = 2*(z.shape[-1]-1)
    if not 0 < stop < n or np.any(masks2[:, [0, -1]]):
        raise ValueError("Expected an interior cut and zero DC and Nyquist weights")
    early = np.fft.rfft(np.fft.irfft(z, n)[:, :stop], n)
    # The common Parseval factor cancels since the endpoints carry no energy.
    a = masks2 @ (abs(early)**2).sum(axis=0)
    b = masks2 @ (abs(z-early)**2).sum(axis=0)
    if np.any(a <= 0) or np.any(b <= 0):
        raise ValueError("Missing early or late energy")
    return 10*np.log10(a/b)


def analyse(pressure, n, masks, masks2, factor=None, weights=None, base=None):
    """Return the original room parameters and four C50 readings in dB per position."""
    size = pressure.shape[-1]
    if (pressure.shape[0] != (1 if factor is None else 3) or size+FS > n
            or not np.isfinite(pressure).all()):
        raise ValueError("Unexpected channel count, length or pressure")
    out = np.empty((pressure.shape[1], len(masks), 4))
    clarity = np.empty((*out.shape[:2], len(WINDOWS)))
    for j, pair in enumerate(pressure.transpose(1, 0, 2)):
        z = np.fft.rfft(pair, n)
        reference = None
        if base is not None:
            reference = np.einsum("if,fij->jf", np.fft.rfft(base[:, j], n), factor)
            pair = pair+base[:, j]
        if factor is None:
            start = _onset(pair[0], FS)
        else:
            start = _onset(np.sqrt(np.average(pair**2, axis=0, weights=weights)), FS)
            z = np.einsum("if,fij->jf", z, factor)
        stop = start+round(.05*FS)
        split = split_levels(z if reference is None else z+reference, masks2, stop)
        for k, mask in enumerate(masks):
            y = np.fft.irfft(z*mask, n)
            # Preserve the reduction order of the grid origin experiment.
            if reference is not None:
                y += np.fft.irfft(reference*mask, n)
            energy = np.sum(y[:, :size]**2, axis=0)
            out[j, k] = parameters(energy, start, FS)
            early = energy[:stop].sum()
            late = energy[stop:].sum()
            pad = np.sum(y[:, -FS:]**2)
            clarity[j, k] = [out[j, k, 2], 10*np.log10(early/late),
                             10*np.log10((early+pad)/late), split[k]]
    if not np.isfinite(out).all() or not np.isfinite(clarity).all():
        raise ValueError("Invalid room parameter")
    return out, clarity


def cases(values):
    """Keep both individual predictions and their arithmetic mean for each closure."""
    a, b, c, d = values
    return np.stack([a, b, (a+b)/2, c, d, (c+d)/2])


def band_rows(room, mode, values, measured, curve):
    """Compare position means and population deviations for every C50 integration control."""
    for k, window in enumerate(WINDOWS):
        for j, hz in enumerate(FREQ):
            x = values[:, :, j, k]
            y = measured[:, j, k]
            row = [room, mode, window, hz]
            for reduce, label in [(np.mean, ""), (np.std, "_sd")]:
                target = curve["bras"+label][j]
                control = curve["treble"+label][j]
                observed = reduce(y)
                predicted = reduce(x, axis=1)
                row.extend([target, observed, control, predicted.mean(),
                            abs(predicted-target).mean(), abs(predicted-observed).mean()])
            yield row


def transfer_scores(seed, base, delta, centers, matrices, refs):
    """Combine the two relative levels at each frequency before evaluating either plot."""
    levels = {q: cases([spectral_sum(base+d, centers, matrices, q) for d in delta])
              for q in refs}
    for i, name in enumerate(MODES):
        def select(data, centers, table, quarter):
            return data[quarter][i]

        yield from transfer_rows(name, seed, levels, centers, matrices, refs,
                                 reference_grid=MODES[0], transform=select)


def compare(room, folder, checks, second, fourth, chart, sofa, plots=None, workers=1):
    """Score the same closure and integration choices across both ray series."""
    from BRAS.bras_dodeca_check import F3, unit_spectra
    source = unit_spectra()
    power, matrices = power_table(*source), covariance(*source)
    curves = read_chart(chart, spread=True)
    if list(curves) != KEYS + (["D50"] if room == "CR4" else []):
        raise ValueError("Unexpected chart panels")
    if room == "CR2" and not plots:
        raise ValueError("Expected both CR2 plots")
    refs = references(sofa, *plots)[1] if room == "CR2" else None
    layout = "source" if room == "CR2" else "raised"
    first = folder / layout
    size = np.load(first / f"{room}-{TRIALS[0]}-low.npy", mmap_mode="r").shape[1]
    delta = changes(room, second, fourth, size)
    _, _, n, _, _, _, masks, weights = filters(size, FS, F3, power, matrices)
    masks2 = np.square(masks)
    factor = causal_factor(source_grid(n, FS, F3, matrices))
    ir, rate = recordings(sofa)
    if rate != FS:
        raise ValueError("Expected 44100 Hz recordings")
    measured, recorded = analyse(np.stack(ir)[None], n, masks, masks2)
    np.testing.assert_allclose(measured, [thirds(x, rate) for x in ir], rtol=0, atol=1e-10)
    sims, readings, transfers = [], [], []
    with ThreadPoolExecutor(max_workers=workers) as pool:
        for directory, seeds in [(first, TRIALS[:14]), (checks / ("check"+room[-1]), TRIALS[14:])]:
            paths = sorted(directory.glob(f"{room}-*.json"))
            runs, raw = load(room, paths, seeds, grid="rot9", eyring_match=True, resonance=True,
                             cr2_mesh=folder / "source.obj" if room == "CR2" else None,
                             seat_rows="raised" if room == "CR4" else None)
            np.testing.assert_allclose(measured, raw, atol=1e-10, rtol=0)

            def evaluate(seed):
                base = checked_energy(directory, room, seed, runs, F3, power)[0]
                results = [analyse(d, n, masks, masks2, factor, weights, base) for d in delta]
                hz = list(transfer_scores(seed, base, delta, F3, matrices, refs)) if refs else []
                return [cases(x) for x in zip(*results)], hz

            for (prediction, windows), hz in pool.map(evaluate, seeds):
                sims.append(prediction)
                readings.append(windows)
                transfers.extend(hz)
            print(room, directory.name, "verified", flush=True)
    rooms, bands = [], []
    for mode, values, controls in zip(MODES, np.stack(sims, axis=1), np.stack(readings, axis=1)):
        bands.extend(band_rows(room, mode, controls, recorded, curves["C50"]))
        for seed, x in zip(TRIALS, values):
            for model, row in scores(x, raw, curves, slice(None)):
                if model == "treble":
                    if mode == MODES[0] and seed == TRIALS[0]:
                        rooms.append([room, "", "", "", model, *row])
                else:
                    rooms.append([room, mode, "rot9", seed, model, *row])
    return rooms, bands, transfers


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("mesh", "rows", "checks", "second", "fourth", "chart2", "chart4", "sofa2",
                 "sofa4", "mp4", "mp5", "output"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    tables = [[], [], []]
    for room, folder, chart, sofa, plots in [
            ("CR2", args.mesh, args.chart2, args.sofa2, (args.mp4, args.mp5)),
            ("CR4", args.rows, args.chart4, args.sofa4, None)]:
        results = compare(room, folder, args.checks, args.second, args.fourth, chart, sofa,
                          plots, args.workers)
        for table, rows in zip(tables, results):
            table.extend(rows)
    columns = ["room", "origin", "window", "hz"]
    for stat in ("mean", "sd"):
        columns.extend([f"{field}_{stat}" for field in ("chart", "sofa", "treble", "auralis")])
        columns.extend([f"{field}_{stat}_mae" for field in ("chart", "sofa")])
    headers = [["room", "origin", *ROOM_COLUMNS], columns, ["origin", *SPECTRUM_COLUMNS[1:]]]
    for suffix, header, table in zip(("", "_clarity", "_transfer"), headers, tables):
        with (args.output / f"wall_grids{suffix}.csv").open("w", newline="") as stream:
            writer = csv.writer(stream, lineterminator="\n")
            writer.writerow(header)
            writer.writerows(table)
