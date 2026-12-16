"""Audit rigid CR4 seat details and slit transmission on matched wave grids."""
import argparse
import csv
from pathlib import Path
import re

import numpy as np

from benchmarks.bras.grids.grid_resolution import read_grid
from benchmarks.bras.grids.grid_symmetry import UNITS, compare, write_tables
from benchmarks.bras.grids.spacing_summary import REPEAT
from benchmarks.bras.grids.wave_spacing import LIMITS, tables

# The coarse grid merges most of the backs and tablets into the same solid cells.
# Its slit test uses only the backs. The fine grid separates both layers.
FOLDERS = {"9-000": None, "9-folded": "9", "9-slots": "slots", "9-zero": "zero",
           "9-open": "open", "18-000": None, "18-folded": "18", "18-zero": "shut",
           "18-open": "flow"}


def check_log(path, mode, *, static=False):
    """Distinguish geometry, no-flow controls and active links for the two sources."""
    text = path.read_text()
    ppw, case = mode.split("-")
    if mode not in FOLDERS or "rigid_rows" not in text or "Shared seating" in text:
        raise ValueError("Expected rigid panels")
    if ("Static slit" in text) != static:
        raise ValueError("Unexpected static aperture setting")
    if "conformal UNAVAILABLE" in text or "WARNING:" in text:
        raise ValueError("Unexpected fallback or wall repair")
    panels = re.findall(r"CR4 panels (\w+), count (\d+), area ([\d.]+) m2", text)
    if case == "000":
        if panels:
            raise ValueError("Expected the continuous row control")
    else:
        layout = "folded" if ppw == "18" or case == "folded" else "slots"
        count, area = (1720, 309.664) if layout == "folded" else (860, 206.442)
        if len(panels) != 4 or len(set(panels)) != 1:
            raise ValueError("Missing or inconsistent panel geometry")
        name, n, size = panels[0]
        if (name, int(n)) != (layout, count) or abs(float(size)-area) > .001:
            raise ValueError("Unexpected panel geometry")
    connections = re.findall(r"Slit links (\d+), terminals (\d+), max load ([\d.]+), "
                             r"transmit (\d+)", text)
    if case not in ("open", "zero"):
        if connections:
            raise ValueError("Unexpected aperture links")
        return
    if len(connections) != 2 or len(set(connections)) != 1:
        raise ValueError("Inconsistent aperture links")
    n, ends, weight, enabled = connections[0]
    expected = (10598, 21196) if ppw == "9" else (41793, 81713)
    if ((int(n), int(ends)) != expected or not 0 < float(weight) < 1
            or int(enabled) != int(case == "open")):
        raise ValueError("Unexpected aperture configuration")


def captures(room, coarse, fine, root, size):
    """Match the grid spacing and bounds exactly within each set of layouts."""
    if room != "CR4":
        raise ValueError("Expected CR4")
    fields, controls = [], {9: coarse, 18: fine}
    for mode, name in FOLDERS.items():
        ppw = int(mode.split("-")[0])
        folder = controls[ppw] if name is None else root / name
        for unit in UNITS:
            check_log(folder / f"CR4-000-{unit}.log", mode)
        field, meta = read_grid(room, folder, "000", ppw, 3, size)
        if name is None:
            reference = meta
        else:
            np.testing.assert_array_equal(meta, reference)
            if np.any(np.all(field == fields[-1], axis=(1, 2))):
                raise ValueError("Missing pressure change")
        fields.append(field)
    return np.stack(fields)


def run(folder, checks, repeat, coarse, fine, root, chart, sofa, output, workers=1):
    """Use one source interpolation and 56 ray seeds on every geometry."""
    rows, bands, limits, _ = compare(
        "CR4", folder, checks, coarse, fine, root, chart, sofa, workers=workers,
        loader=captures, modes=tuple(FOLDERS), mix=np.asarray, extra=(repeat / "check4", REPEAT),
        room_report=tables)
    name = "cr4_tablets"
    write_tables(output, (name, name+"_bands"), (rows, bands))
    with (output / f"{name}_limits.csv").open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(LIMITS)
        writer.writerows(limits)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("folder", "checks", "repeat", "coarse", "fine", "root", "chart",
                 "sofa", "output"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--workers", type=int, default=1)
    run(**vars(parser.parse_args()))
