"""Audit the linear aperture projection and static matching over both ray series."""
import argparse
import csv
from pathlib import Path
import re

import numpy as np

from benchmarks.treble.bras_repeat import NEW
from benchmarks.bras.seating.cr4_slit import MODES
from benchmarks.bras.seating.cr4_tablet_scores import check_log
from benchmarks.bras.grids.grid_resolution import read_grid
from benchmarks.bras.grids.grid_symmetry import UNITS, compare, report, write_tables
from benchmarks.bras.grids.spacing_summary import REPEAT
from benchmarks.bras.grids.wave_spacing import LIMITS, sensitivity

CASES = ("9-open", *("9-linear-"+name for name in MODES))


def check_slit(path, mode):
    """Distinguish inactive links, plug flow and the static thin-sheet correction."""
    check_log(path, "9-slots", static=True)
    records = re.findall(r"Static slit (\w+), links (\d+), strips (\d+), max ([\d.]+)",
                         path.read_text())
    if mode not in MODES or len(records) != 2 or records[0] != records[1]:
        raise ValueError("Missing or inconsistent static aperture record")
    name, links, strips, weight = records[0]
    expected = .8529997 if mode == "thin" else .2642293
    if ((name, links, strips) != (mode, "16962", "6486")
            or abs(float(weight)-expected) > 1e-6):
        raise ValueError("Unexpected static aperture configuration")


def fields(room, panels, static, unused, size):
    """Use one grid, slotted mesh and material throughout."""
    if room != "CR4":
        raise ValueError("Expected CR4")
    result = []
    for mode in ("open", *MODES):
        folder = (panels if mode == "open" else static) / mode
        for unit in UNITS:
            path = folder / f"CR4-000-{unit}.log"
            if mode == "open":
                check_log(path, "9-open")
            else:
                check_slit(path, mode)
        pressure, grid = read_grid(room, folder, "000", 9, 3, size)
        if not result:
            reference = grid
        else:
            np.testing.assert_array_equal(grid, reference)
            for previous in result:
                if np.any(np.all(pressure == previous, axis=(1, 2))):
                    raise ValueError("Repeated pressure field")
        result.append(pressure)
    return np.stack(result)


def scores(room, sim, raw, curves, modes, trials):
    """Keep both series for the within-seed effect of changing the aperture model."""
    rows, bands = report(room, sim, raw, curves, modes, trials)
    return rows, bands, list(sensitivity(room, sim, raw, curves, modes, trials, validation=NEW))


def run(rows, checks, repeat, validation, panels, static, chart, sofa, output, workers=1):
    """Reuse the pressure and replay checks from the independent ray comparison."""
    results = compare("CR4", rows, checks, panels, static, None, chart, sofa, workers=workers,
                      loader=fields, modes=CASES, mix=np.asarray, extra=(repeat / "check4", REPEAT),
                      validation=(validation / "check4", NEW), room_report=scores)
    name = "cr4_slit"
    write_tables(output, (name, name+"_bands"), results[:2])
    with (output / f"{name}_limits.csv").open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(LIMITS)
        writer.writerows(results[2])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("rows", "checks", "repeat", "validation", "panels", "static",
                 "chart", "sofa", "output"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--workers", type=int, default=1)
    run(**vars(parser.parse_args()))
