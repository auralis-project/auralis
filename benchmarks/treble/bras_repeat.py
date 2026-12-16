"""Check the nine-point seat prediction and its controls with 56 new ray seeds."""
import argparse
import csv
from pathlib import Path

import numpy as np

from benchmarks.bras.seating.cr4_tablet_scores import check_log
from benchmarks.bras.grids.grid_resolution import read_grid
from benchmarks.bras.grids.grid_symmetry import UNITS, compare, report, write_tables
from benchmarks.bras.grids.spacing_summary import REPEAT
from benchmarks.bras.grids.wave_spacing import LIMITS, sensitivity

NEW = tuple(range(57234, 112235, 1000))
MODES = {"CR2": ("9-000",), "CR4": ("9-000", "9-open", "18-000")}


def fields(room, original, panels, common, size):
    """Check all driver captures and hold the grid fixed for the slotted backrests."""
    result = []
    directories = {"9-000": original, "9-open": panels / "open", "18-000": common}
    for mode in MODES[room]:
        folder = directories[mode]
        ppw = int(mode.split("-")[0])
        if room == "CR4":
            for unit in UNITS:
                check_log(folder / f"CR4-000-{unit}.log", mode)
        pressure, grid = read_grid(room, folder, "000", ppw, 3, size)
        if mode == "9-000":
            reference = grid
        elif mode == "9-open":
            np.testing.assert_array_equal(grid, reference)
            if np.any(np.all(pressure == result[0], axis=(1, 2))):
                raise ValueError("Missing aperture effect")
        else:
            np.testing.assert_array_equal(grid[:, 1:7], reference[:, 1:7])
            np.testing.assert_allclose(grid[:, 0]*2, reference[:, 0], rtol=0, atol=1e-14)
        result.append(pressure)
    return np.stack(result)


def new_scores(room, sim, raw, curves, modes, trials):
    """Keep the new runs separate and include both series in the sensitivity checks."""
    checks = list(sensitivity(room, sim, raw, curves, modes, trials, validation=NEW))
    rows, bands = report(room, sim[:, -len(NEW):], raw, curves, modes, NEW)
    for row in rows:
        if row[1]:
            row[2] = "rot"+row[1].split("-")[0]
    return rows, bands, checks


def run(mesh, rows, checks, repeat, validation, walls, fine, panels, common,
        chart2, chart4, sofa2, sofa4, mp4, mp5, output, workers=1):
    """Recheck the first seed in both batches and count it only in the original series."""
    scores, bands, limits, transfers = [], [], [], []
    for room, folder, original, chart, sofa, plots in (
            ("CR2", mesh, walls, chart2, sofa2, (mp4, mp5)),
            ("CR4", rows, fine, chart4, sofa4, None)):
        subdir = "check"+room[-1]
        data = compare(room, folder, checks, original, panels, common, chart, sofa, plots,
                       workers, loader=fields, modes=MODES[room], mix=np.asarray,
                       extra=(repeat / subdir, REPEAT), validation=(validation / subdir, NEW),
                       room_report=new_scores)
        scores.extend(data[0])
        bands.extend(data[1])
        limits.extend(data[2])
        transfers.extend(row for row in data[3] if row[1] == "" or row[1] in NEW)
    name = "bras_repeat"
    write_tables(output, (name, name+"_bands", name+"_transfer"), (scores, bands, transfers))
    with (output / f"{name}_limits.csv").open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(LIMITS)
        writer.writerows(limits)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("mesh", "rows", "checks", "repeat", "validation", "walls", "fine", "panels",
                 "common", "chart2", "chart4", "sofa2", "sofa4", "mp4", "mp5", "output"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--workers", type=int, default=1)
    run(**vars(parser.parse_args()))
