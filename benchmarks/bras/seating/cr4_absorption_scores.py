"""Compare rigid and absorbing row backs at two fixed resolutions and source models."""
import argparse
import csv
from pathlib import Path
import re

import numpy as np

from benchmarks.bras.sources.driver_coherence import coherence_grid
from benchmarks.bras.grids.grid_resolution import read_grid
from benchmarks.bras.grids.grid_symmetry import UNITS, compare, write_tables
from benchmarks.bras.grids.spacing_summary import REPEAT
from benchmarks.bras.grids.wave_spacing import LIMITS, tables

MODES = ("9-000", "9-shared", "18-000", "18-shared")


def check_material(path, shared):
    """Distinguish both wave materials and require the same area ratio on every call."""
    text = path.read_text()
    matches = re.findall(r"Shared seating: floor ([\d.]+), backs ([\d.]+), scale ([\d.]+)", text)
    if shared:
        if len(matches) != 4 or len(set(matches)) != 1 or "rigid_rows" in text:
            raise ValueError("Missing or inconsistent seating material")
        floor, backs, ratio = map(float, matches[0])
        if (abs(floor-396.318) > .01 or abs(backs-451.585) > .01
                or abs(floor/(floor+backs)-ratio) > 2e-9):
            raise ValueError("Inconsistent equivalent absorption area")
    elif "Shared seating" in text or "rigid_rows" not in text:
        raise ValueError("Missing rigid control")


def captures(room, coarse, fine, shared, size):
    """Require identical grid bounds, sources and wall settings for each treatment pair."""
    if room != "CR4":
        raise ValueError("Expected CR4")
    fields = []
    for ppw, control in ((9, coarse), (18, fine)):
        for treatment, folder in enumerate((control, shared / str(ppw))):
            for unit in UNITS:
                check_material(folder / f"CR4-000-{unit}.log", treatment)
            field, meta = read_grid(room, folder, "000", ppw, 3, size)
            if not treatment:
                reference = meta
            else:
                np.testing.assert_array_equal(meta, reference)
                if np.any(np.all(field == fields[-1], axis=(1, 2))):
                    raise ValueError("Missing pressure change")
            fields.append(field)
    return np.stack(fields)


def run(folder, checks, repeat, coarse, fine, shared, chart, sofa, output, workers=1):
    """Compute matched per-seed errors with each source and the joint sensitivity table."""
    rows, bands, limits = [], [], []
    for method in (None, coherence_grid):
        modes = tuple(x+"-coherence" for x in MODES) if method else MODES
        result = compare("CR4", folder, checks, coarse, fine, shared, chart, sofa,
                         workers=workers, loader=captures, modes=modes, mix=np.asarray,
                         extra=(repeat / "check4", REPEAT), room_report=tables, method=method)
        data, frequencies, bounds, _ = result
        controls = [r for r in data if r[4] == "treble"]
        if method and controls != [r for r in rows if r[4] == "treble"]:
            raise ValueError("Mismatched Treble references")
        rows.extend(r for r in data if not method or r[4] != "treble")
        bands.extend(frequencies)
        limits.extend(bounds)
    name = "cr4_absorption"
    write_tables(output, (name, name+"_bands"), (rows, bands))
    with (output / f"{name}_limits.csv").open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(LIMITS)
        writer.writerows(limits)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("folder", "checks", "repeat", "coarse", "fine", "shared", "chart",
                 "sofa", "output"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--workers", type=int, default=1)
    run(**vars(parser.parse_args()))
