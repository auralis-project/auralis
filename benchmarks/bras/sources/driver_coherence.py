"""Interpolate driver power ratios in decibels and complex coherence in log frequency."""
import argparse
import csv
from pathlib import Path

import numpy as np

from benchmarks.bras.sources.driver_covariance import covariance
from benchmarks.bras.sources.driver_crossover import interpolate


def coherence_grid(hz, centers, matrices):
    """Interpolate positive powers and a unit-diagonal correlation matrix separately."""
    if (matrices.shape != (len(centers), 3, 3) or not np.isfinite(matrices).all()
            or not np.allclose(matrices, matrices.conj().swapaxes(1, 2), rtol=0, atol=1e-12)
            or np.min(np.linalg.eigvalsh(matrices)) <= 0):
        raise ValueError("Expected positive definite driver spectra")
    power = matrices.diagonal(axis1=1, axis2=2).real
    amplitude = np.sqrt(power)
    coherence = matrices/(amplitude[:, :, None]*amplitude[:, None, :])
    log_power = interpolate(hz, centers, np.log(power))
    weights = np.exp(log_power-log_power.max(axis=1, keepdims=True))
    gain = np.sqrt(weights/weights.sum(axis=1, keepdims=True))
    return interpolate(hz, centers, coherence)*(gain[:, :, None]*gain[:, None, :])


def omitted(centers, matrices):
    """Predict each interior source band from its neighbours without using room responses."""
    for i, center in enumerate(centers[1:-1], 1):
        keep = np.arange(len(centers)) != i
        for name, method in (("linear", interpolate), ("coherence", coherence_grid)):
            estimate, = method([center], centers[keep], matrices[keep])
            difference = estimate-matrices[i]
            yield center, name, np.linalg.norm(difference), np.linalg.norm(difference.diagonal())


def source_check(folder):
    """Write leave-one-out errors, including the bands outside the room score range."""
    from BRAS.bras_dodeca_check import F3, unit_spectra
    rows = list(omitted(F3, covariance(*unit_spectra())))
    folder.mkdir(exist_ok=True, parents=True)
    with (folder / "driver_coherence_source.csv").open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["hz", "method", "frobenius", "diagonal"])
        writer.writerows(rows)


def single(room, original, unused, unused_fine, size):
    """Reuse the common spacing and three geometry subdivisions in both rooms."""
    from benchmarks.bras.grids.grid_resolution import read_grid
    from benchmarks.bras.grids.wave_spacing import matched_ppw
    field, _ = read_grid(room, original, "000", matched_ppw(room), 3, size)
    return field[None]


def score(room, folder, checks, repeat, original, chart, sofa, output, plots=None, workers=1):
    """Use one fixed interpolation for both the time and frequency domain comparisons."""
    from benchmarks.bras.grids.grid_symmetry import compare, write_tables
    from benchmarks.bras.grids.spacing_summary import MATCHED, REPEAT
    from benchmarks.bras.grids.wave_spacing import LIMITS, tables
    extra = repeat / ("check"+room[-1]), REPEAT
    result = compare(room, folder, checks, original, None, None, chart, sofa, plots, workers,
                     loader=single, modes=(MATCHED[room],), mix=np.asarray, extra=extra,
                     room_report=tables, method=coherence_grid)
    rows, bands, limits, transfers = result
    name = f"driver_coherence_{room}"
    write_tables(output, (name, name+"_bands", "driver_coherence_transfer"),
                 (rows, bands, transfers))
    with (output / f"{name}_limits.csv").open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(LIMITS)
        writer.writerows(limits)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    tasks = parser.add_subparsers(dest="task", required=True)
    source = tasks.add_parser("source")
    source.add_argument("folder", type=Path)
    room = tasks.add_parser("room")
    room.add_argument("room", choices=("CR2", "CR4"))
    for name in ("folder", "checks", "repeat", "original", "chart", "sofa", "output"):
        room.add_argument(name, type=Path)
    room.add_argument("--plots", nargs=2, type=Path)
    room.add_argument("--workers", type=int, default=1)
    args = vars(parser.parse_args())
    if args.pop("task") == "source":
        source_check(**args)
    else:
        score(**args)
