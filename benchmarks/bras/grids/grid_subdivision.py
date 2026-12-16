"""Compare two and three subdivisions per axis in the auditorium wave geometry."""
import argparse
from pathlib import Path
import re

import numpy as np

from benchmarks.bras.grids.grid_symmetry import ORDERS, UNITS, check_run, compare, write_tables
from benchmarks.bras.grids.wall_grid_scores import MODES as WALLS, cases, changes

MODES = tuple(f"x{s}-{name}" for s in (2, 3) for name in WALLS)


def predictions(values):
    """Average opposite placements only within a wall order and subdivision count."""
    return np.concatenate([cases(values[:4]), cases(values[4:])])


def check_factor(path, expected):
    """Reject missing geometry diagnostics or a change in resolution between sources."""
    factors = re.findall(r"subgrid x(\d+)", path.read_text())
    if not factors or set(factors) != {str(expected)}:
        raise ValueError(f"Expected subdivision by {expected} in {path.name}")


def captures_for_room(room, second, fourth, captures, size):
    """Match the two runs by grid, order, unit and verification seed."""
    base = changes(room, second, fourth, size)
    fine = np.empty_like(base)
    for i, order in enumerate(ORDERS):
        for j, axes in enumerate(("000", "111")):
            for k, unit in enumerate(UNITS):
                name = f"{room}-{axes}-{unit}.npz"
                path = captures / order / name
                log = path.with_suffix(".log")
                check_run(log, room, order == "fourth")
                check_factor(log, 3)
                original = fourth / name
                check_factor(original.with_suffix(".log"), 2)
                with np.load(path) as src, np.load(original) as control:
                    if (src["axes"], src["room"], src["unit"]) != (axes, room, unit):
                        raise ValueError("Wrong room, grid or source unit")
                    np.testing.assert_array_equal(src["grids"], control["grids"])
                    x = src["delta"]
                    if x.shape != base[0, k].shape or not np.isfinite(x).all():
                        raise ValueError("Invalid pressure difference")
                    np.testing.assert_allclose(x, src["verify"], atol=1e-12, rtol=0)
                    fine[2*i+j, k] = x
    return np.concatenate([base, fine])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("folder", "checks", "second", "fourth", "captures", "chart", "sofa", "output"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    output = args.output
    del args.output
    tables = compare("CR4", **vars(args), loader=captures_for_room, modes=MODES, mix=predictions)
    write_tables(output, ("grid_subdivision", "grid_subdivision_bands"), tables[:2])
