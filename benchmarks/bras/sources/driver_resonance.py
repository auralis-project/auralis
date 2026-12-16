"""Evaluate the material resonance option on the CR2 and CR4 driver experiments."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
from pathlib import Path

import numpy as np

from benchmarks.bras.sources.driver_grid import (
    REPEAT, ROOM_COLUMNS, SEEDS, SPECTRUM_COLUMNS, checked_energy, recordings, references,
    transfer_rows,
)

from benchmarks.bras.rooms.room_curves import FREQ, KEYS, chart_inputs, read_chart, thirds
from benchmarks.bras.sources.room_driver_scores import load, source_power
from benchmarks.bras.rooms.room_orders import sensitivity
from benchmarks.bras.rooms.room_protocol import FC
from benchmarks.bras.rooms.room_spread import scores
from auralis.engine import fdtd, wall_fit
from auralis.engine.project import build_scene

CASES = [("CR2", "rot9"), ("CR2", "rot18"), ("CR4", "rot9"), ("CR4", "base9")]


def equivalent_area(room, ppw):
    """Return equivalent absorption areas in m² from material tables and both wall models."""
    base, man, _ = chart_inputs(room)
    scene = build_scene(man, str(base))
    f_hi = 1.5 * FC[room]
    dt = fdtd._LAMBDA4 / (ppw * f_hi)
    freq = np.array([f for f in FREQ if f <= f_hi])
    area = np.zeros((3, len(freq)))
    for i, (centers, alpha) in enumerate(scene.mat_alpha_full):
        if scene.mat_phys[i] is not None:
            raise ValueError("Expected absorption tables only")
        model, before, after = wall_fit.fit(alpha, centers, f_hi, dt)
        if after > before:
            raise ValueError("The signed fit was rejected")
        peak, sections = wall_fit.resonant_fit(alpha, centers, f_hi, dt, fdtd._LAMBDA4, model)
        values = [np.interp(freq, centers, alpha),
                  wall_fit.absorption(freq, dt, *model),
                  wall_fit.absorption(freq, dt, *peak, sections)]
        area += scene.triangle_areas()[scene.tri_mat == i].sum() * np.array(values)
    for hz, values in zip(freq, area.T):
        yield [room, ppw, hz, *values]


def split_errors(room, simulated, measured, curve, reference, model):
    """Split mean errors at the crossover and check every omission of three adjacent bands."""
    target = curve["bras"] if reference == "chart" else measured.mean(axis=0)
    treble = abs(curve["treble"] - target)
    low = np.asarray(FREQ) < FC[room]
    if model == "treble":
        return treble[low].mean(), treble[~low].mean(), "", ""
    error = abs(simulated.mean(axis=0) - target)
    _, lo, hi = sensitivity(treble - error)
    return error[low].mean(), error[~low].mean(), lo, hi


def trial(job):
    """Use one pressure set for room means, spread, paired errors and both CR2 spectra."""
    root, room, grid, seed, runs, raw, curves, centers, power, refs = job
    pressure, sim = checked_energy(root, room, seed, runs, centers, power)
    rows = []
    for model, row in scores(sim, raw, curves, slice(None)):
        metric, reference = row[:2]
        i = (KEYS + ["D50"]).index(metric)
        row.extend(split_errors(room, sim[:, :, i], raw[:, :, i], curves[metric],
                                reference, model))
        if model == "treble":
            if grid == "rot9" and seed == SEEDS[0]:
                rows.append([room, "", "", model, *row])
        else:
            rows.append([room, grid, seed, model, *row])
    spectra = []
    if room == "CR2":
        spectra = list(transfer_rows(grid, seed, pressure, centers, power, refs,
                                     reference_grid="rot9"))
    return rows, spectra


def compare(folder, chart2, chart4, sofa2, sofa4, mp4, mp5, workers=1):
    """Validate all runs against the common measurements, including the second seed series."""
    measured2, refs = references(sofa2, mp4, mp5)
    ir, fs = recordings(sofa4)
    measured = {"CR2": measured2, "CR4": np.stack([thirds(x, fs) for x in ir])}
    charts = {"CR2": read_chart(chart2, spread=True), "CR4": read_chart(chart4, spread=True)}
    centers, power = source_power()
    jobs = []
    for room, grid in CASES:
        root = folder / (room[-1] + grid)
        curves = charts[room]
        if list(curves) != KEYS + (["D50"] if room == "CR4" else []):
            raise ValueError("Unexpected chart panels")
        seeds = SEEDS + REPEAT if grid == "rot9" else SEEDS
        paths = sorted(root.glob(f"{room}-*.json"))
        runs, raw = load(room, paths, seeds, grid=grid, eyring_match=True, resonance=True)
        np.testing.assert_allclose(measured[room], raw, atol=1e-10, rtol=0)
        for seed in seeds:
            jobs.append((root, room, grid, seed, runs, raw, curves, centers, power, refs))
    rooms, spectra = [], []
    with ThreadPoolExecutor(max_workers=workers) as pool:
        for rows, transfers in pool.map(trial, jobs):
            rooms.extend(rows)
            spectra.extend(transfers)
    return rooms, spectra


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("folder", "chart2", "chart4", "sofa2", "sofa4", "mp4", "mp5"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    rooms, spectra = compare(**vars(args))
    area = [row for room, ppw in [("CR2", 9), ("CR2", 18), ("CR4", 9)]
            for row in equivalent_area(room, ppw)]
    columns = ["room", "ppw", "hz", "input_m2", "signed_m2", "resonant_m2"]
    room_columns = ["room", *ROOM_COLUMNS, "low_mae", "high_mae", "margin_min", "margin_max"]
    for suffix, header, rows in [("", room_columns, rooms),
                                 ("_transfer", SPECTRUM_COLUMNS, spectra),
                                 ("_fit", columns, area)]:
        with (args.folder / f"driver_resonance{suffix}.csv").open("w", newline="") as stream:
            writer = csv.writer(stream, lineterminator="\n")
            writer.writerow(header)
            writer.writerows(rows)
