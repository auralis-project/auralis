"""Measure sensitivity to the lower and upper anchors of the wall-aligned wave grid."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import json
from pathlib import Path

import numpy as np

from benchmarks.bras.sources.driver_covariance import covariance, parameters, spectral_sum
from benchmarks.bras.sources.driver_crossover import filters, interpolate
from benchmarks.bras.sources.driver_grid import (
    ROOM_COLUMNS, SPECTRUM_COLUMNS, UNITS, checked_energy, recordings, references, transfer_rows,
)

from benchmarks.bras.sources.driver_phase import FS, causal_factor, source_grid
from benchmarks.bras.grids.offset_scores import TRIALS, bands
from benchmarks.bras.rooms.room_curves import FREQ, KEYS, read_chart, thirds
from benchmarks.bras.sources.room_driver_scores import load, power_table
from benchmarks.bras.rooms.room_spread import PAIRS, scores
from auralis.engine.rirmetrics import _onset

ORDERS = ("second", "fourth")
ANCHORS = ("lower", "centred", "upper", "ends", "simpson")
MODES = tuple(f"{order}-{anchor}" for order in ORDERS for anchor in ANCHORS)


def positions(extent, dx):
    """Return lower, centred and upper displacements in metres for each room dimension."""
    if np.any(dx <= 0) or np.any(extent <= 0):
        raise ValueError("Expected a positive grid spacing and positive room dimensions")
    extra = np.ceil(extent/dx)*dx-extent
    return np.stack([np.zeros_like(extra), extra/2, extra])


def predictions(values):
    """Keep the three predictions and two symmetric averages for each wall closure."""
    if len(values) != 6:
        raise ValueError("Expected three placements for each wall order")
    result = []
    for lower, middle, upper in (values[:3], values[3:]):
        ends = (lower+upper)/2
        result.extend([lower, middle, upper, ends, (ends+2*middle)/3])
    return np.stack(result)


def check_run(path, room, fourth, ppw=9.):
    """Verify that both displacement checks used the intended solver settings."""
    lines = path.read_text().splitlines()
    runs = [json.loads(x) for x in lines if x.startswith('{"room":')]
    if [x["engine"]["seed"] for x in runs] != [TRIALS[0], TRIALS[14]]:
        raise ValueError("Expected both ray series")
    for run in runs:
        engine = run["engine"]
        if (run["room"] != room or engine.get("fdtd_wall_order4", False) is not fourth
                or engine.get("fdtd_ppw", 9.) != ppw
                or not engine["fdtd_wall_frame"] or not engine["fdtd_smooth_apertures"]
                or not engine["fdtd_resonant_wall_fit"]):
            raise ValueError("Unexpected wall or grid setting")


def changes(room, second, fourth, captures, size):
    """Load pressure differences and check each origin against the bounds of the scene."""
    out = np.zeros((6, len(UNITS), len(PAIRS), size))
    paths = [(second, "centred"), (captures / "second", "upper"), (fourth, "000"),
             (captures / "fourth", "centred"), (captures / "fourth", "upper")]
    reference = {}
    for i, (root, anchor) in enumerate(paths, 1):
        for j, unit in enumerate(UNITS):
            path = root / f"{room}-{anchor}-{unit}.npz"
            if i != 1:
                check_run(path.with_suffix(".log"), room, i >= 3)
            with np.load(path) as src:
                if (src["axes"], src["room"], src["unit"]) != (anchor, room, unit):
                    raise ValueError("Wrong room, grid or source unit")
                meta = src["grids"]
                if meta.shape != (2, 13) or not np.isfinite(meta).all():
                    raise ValueError("Invalid grid metadata")
                np.testing.assert_array_equal(meta, reference.setdefault(anchor, meta))
                np.testing.assert_array_equal(meta[:, :7], reference["centred"][:, :7])
                np.testing.assert_array_equal(meta[:, 10:], reference["centred"][:, 10:])
                dx, lo, hi = meta[:, :1], meta[:, 1:4], meta[:, 4:7]
                shifts = positions(hi-lo, dx)
                origin = lo-2*dx-shifts[i % 3]
                np.testing.assert_allclose(meta[:, 7:10], origin, rtol=0, atol=1e-12)
                x = src["delta"]
                if x.shape != out[i, j].shape or not np.isfinite(x).all():
                    raise ValueError("Invalid pressure difference")
                np.testing.assert_allclose(x, src["verify"], atol=1e-12, rtol=0)
                out[i, j] = x
    return out


def evaluate_pair(pressure, delta, n, factor, masks, weights, mix=predictions):
    """Reuse the filtered wave differences for all ray seeds of one source and receiver."""
    bank = np.empty((len(masks), len(delta), 3, pressure.shape[-1]))
    for i, x in enumerate(delta):
        for k, y in enumerate(bands(x, n, factor, masks)):
            bank[k, i] = y
    results = []
    for base in pressure:
        broad = np.average((base+delta)**2, axis=1, weights=weights)
        starts = [_onset(np.sqrt(x), FS) for x in broad]
        values = np.empty((len(delta), len(masks), 4))
        for k, y in enumerate(bands(base, n, factor, masks)):
            for i, start in enumerate(starts):
                energy = np.sum((bank[k, i]+y)**2, axis=0)
                values[i, k] = parameters(energy, start, FS)
        results.append(mix(values))
    return np.stack(results)


def transfer(seed, base, delta, centers, matrices, refs, modes=MODES, mix=predictions,
             method=None):
    """Average centred levels in dB at each frequency on both transfer grids."""
    levels = {q: mix([spectral_sum(base+d, centers, matrices, q, method=method) for d in delta])
              for q in refs}
    for i, mode in enumerate(modes):
        def select(data, centers, table, quarter):
            return data[quarter][i]

        yield from transfer_rows(mode, seed, levels, centers, matrices, refs,
                                 reference_grid=modes[0], transform=select)


def report(room, sim, raw, curves, modes=MODES, trials=TRIALS):
    """Keep errors for each seed and population statistics for each third octave."""
    rows, by_band = [], []
    for mode, values in zip(modes, sim):
        for seed, x in zip(trials, values):
            for model, row in scores(x, raw, curves, slice(None)):
                if model == "treble":
                    if mode == modes[0] and seed == trials[0]:
                        rows.append([room, "", "", "", model, *row])
                else:
                    rows.append([room, mode, "rot9", seed, model, *row])
        for i, (metric, curve) in enumerate(curves.items()):
            for j, hz in enumerate(FREQ):
                x = values[:, :, j, i]
                y = raw[:, j, i]
                row = [room, mode, metric, hz]
                for reduce, label in [(np.mean, ""), (np.std, "_sd")]:
                    predicted = reduce(x, axis=1)
                    target = curve["bras"+label][j]
                    row.extend([target, reduce(y), curve["treble"+label][j], predicted.mean(),
                                abs(predicted-target).mean(), abs(predicted-reduce(y)).mean()])
                by_band.append([*row, np.sqrt(np.mean((x-y)**2, axis=1)).mean()])
    return rows, by_band


def compare(room, folder, checks, second, fourth, captures, chart, sofa, plots=None,
            workers=1, *, loader=changes, modes=MODES, mix=predictions, parameters_only=False,
            extra=None, room_report=report, method=None, validation=None):
    """Compare matched grids across the original series and optional independent repeats."""
    from BRAS.bras_dodeca_check import F3, unit_spectra
    source = unit_spectra()
    power, matrices = power_table(*source), covariance(*source)
    curves = read_chart(chart, spread=True)
    if list(curves) != KEYS + (["D50"] if room == "CR4" else []):
        raise ValueError("Unexpected chart panels")
    if room == "CR2" and not parameters_only:
        if not plots:
            raise ValueError("Expected two transfer plots")
        measured, refs = references(sofa, *plots)
    else:
        ir, fs = recordings(sofa)
        measured = np.stack([thirds(x, fs) for x in ir])
    first = folder / ("source" if room == "CR2" else "raised")
    size = np.load(first / f"{room}-{TRIALS[0]}-low.npy", mmap_mode="r").shape[1]
    delta = loader(room, second, fourth, captures, size)
    _, _, n, _, _, _, masks, weights = filters(size, FS, F3, power, matrices)
    interpolation = interpolate if method is None else method
    factor = causal_factor(source_grid(n, FS, F3, matrices, method=interpolation))
    pressure, transfers = [], []
    with ThreadPoolExecutor(max_workers=workers) as pool:
        series = [(first, TRIALS[:14]), (checks / ("check"+room[-1]), TRIALS[14:])]
        trials = TRIALS
        for batch in (extra, validation):
            if batch is None:
                continue
            directory, more = batch
            trials = (*trials, *more)
            if len(set(trials)) != len(trials):
                raise ValueError("Duplicate ray seed")
            # An independent replay of the first seed checks that the original pressures
            # and the new series share the same scale, timing and deterministic wave.
            series.append((directory, (TRIALS[0], *more)))
        for directory, seeds in series:
            paths = sorted(directory.glob(f"{room}-*.json"))
            runs, raw = load(room, paths, seeds, grid="rot9", eyring_match=True, resonance=True,
                             cr2_mesh=folder / "source.obj" if room == "CR2" else None,
                             seat_rows="raised" if room == "CR4" else None)
            np.testing.assert_allclose(measured, raw, atol=1e-10, rtol=0)

            def verify(seed):
                return checked_energy(directory, room, seed, runs, F3, power)[0]

            captured = pool.map(verify, seeds)
            if pressure and seeds[0] == TRIALS[0]:
                replay = next(captured)
                np.testing.assert_array_equal(replay, pressure[0])
                print(room, "first seed replayed exactly", flush=True)
            pressure.extend(captured)
            print(room, directory.name, "verified", flush=True)
        base = np.stack(pressure)

        def evaluate(j):
            return evaluate_pair(base[:, :, j], delta[:, :, j], n, factor, masks, weights, mix)

        sim = np.stack(list(pool.map(evaluate, range(len(PAIRS)))), axis=2)
        if parameters_only:
            return sim.swapaxes(0, 1), raw, curves
        if sim.shape[1] != len(modes) or not np.isfinite(sim).all():
            raise ValueError("Invalid grid predictions")
        if room == "CR2":
            def evaluate_hz(i):
                return list(transfer(trials[i], base[i], delta, F3, matrices, refs,
                                     modes, mix, method))

            for rows in pool.map(evaluate_hz, range(len(trials))):
                transfers.extend(rows)
    results = room_report(room, sim.swapaxes(0, 1), raw, curves, modes, trials)
    return (*results, transfers)


def write_tables(output, names, tables):
    """Write room, band and optional transfer scores to separate files."""
    output.mkdir(parents=True, exist_ok=True)
    columns = ["room", "origin", "metric", "hz"]
    for stat in ("mean", "sd"):
        columns.extend([f"{field}_{stat}" for field in ("chart", "sofa", "treble", "auralis")])
        columns.extend([f"{field}_{stat}_mae" for field in ("chart", "sofa")])
    headers = [["room", "origin", *ROOM_COLUMNS], [*columns, "paired"],
               ["origin", *SPECTRUM_COLUMNS[1:]]]
    for suffix, header, rows in zip(names, headers, tables):
        if rows:
            with (output / f"{suffix}.csv").open("w", newline="") as stream:
                writer = csv.writer(stream, lineterminator="\n")
                writer.writerow(header)
                writer.writerows(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("room", choices=("CR2", "CR4"))
    for name in ("folder", "checks", "second", "fourth", "captures", "chart", "sofa", "output"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--plots", nargs=2, type=Path)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    output = args.output
    del args.output
    tables = compare(**vars(args))
    prefix = f"grid_symmetry_{args.room}"
    write_tables(output, (prefix, prefix+"_bands", "grid_symmetry_transfer"), tables)
