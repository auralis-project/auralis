"""Change wave spacing at fixed geometry sampling density in both rooms."""
import argparse
from pathlib import Path

import numpy as np

from benchmarks.bras.grids.grid_subdivision import check_factor
from benchmarks.bras.grids.grid_symmetry import PAIRS, UNITS, check_run, compare, write_tables
from benchmarks.bras.grids.wall_grid_scores import cases

MODES = tuple(f"{ppw}-{axes}" for ppw in ("9", "13.5") for axes in ("000", "111", "pair"))


def check_grid(meta, axes, coarse=None):
    """Check cell spacing, bounds and displacement for both sources in metres."""
    if meta.shape != (2, 13) or not np.isfinite(meta).all() or np.any(meta[:, 0] <= 0):
        raise ValueError("Invalid grid metadata")
    dx, lo, hi = meta[:, :1], meta[:, 1:4], meta[:, 4:7]
    if np.any(hi <= lo) or axes not in ("000", "111"):
        raise ValueError("Unexpected bounds or displacement")
    shift = 0. if axes == "000" else .5
    np.testing.assert_allclose(meta[:, 7:10], lo-(2+shift)*dx, rtol=0, atol=1e-12)
    if coarse is not None:
        np.testing.assert_allclose(dx/2, coarse[:, :1]/3, rtol=0, atol=1e-14)
        np.testing.assert_array_equal(meta[:, 1:7], coarse[:, 1:7])


def read_grid(room, folder, axes, ppw, factor, size):
    """Load fourth order pressure differences and verify the grid across drivers."""
    result = np.empty((len(UNITS), len(PAIRS), size))
    reference = None
    for k, unit in enumerate(UNITS):
        path = folder / f"{room}-{axes}-{unit}.npz"
        log = path.with_suffix(".log")
        check_run(log, room, True, ppw=ppw)
        check_factor(log, factor)
        with np.load(path) as src:
            if (src["axes"], src["room"], src["unit"]) != (axes, room, unit):
                raise ValueError("Wrong room, grid or source unit")
            meta = src["grids"]
            check_grid(meta, axes)
            if reference is None:
                reference = meta
            np.testing.assert_array_equal(meta, reference)
            x = src["delta"]
            if x.shape != (len(PAIRS), size) or not np.isfinite(x).all():
                raise ValueError("Invalid pressure difference")
            np.testing.assert_allclose(x, src["verify"], atol=1e-12, rtol=0)
            result[k] = x
    return result, reference


def grids(room, walls, subdivision, captures, size):
    """Check fourth order captures at nine and thirteen and a half points per wavelength."""
    original = walls if room == "CR2" else subdivision / "fourth"
    result = []
    controls = {}
    for folder, ppw, factor in ((original, 9., 3), (captures, 13.5, 2)):
        for axes in ("000", "111"):
            field, meta = read_grid(room, folder, axes, ppw, factor, size)
            check_grid(meta, axes, controls.get(axes))
            controls[axes] = meta
            result.append(field)
    return np.stack(result)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("room", choices=("CR2", "CR4"))
    for name in ("folder", "checks", "walls", "subdivision", "captures", "chart", "sofa", "output"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--plots", nargs=2, type=Path)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    tables = compare(args.room, args.folder, args.checks, args.walls, args.subdivision,
                     args.captures, args.chart, args.sofa, args.plots, args.workers,
                     loader=grids, modes=MODES, mix=cases)
    for row in tables[0]:
        if row[1]:
            row[2] = "rot"+row[1].split("-")[0]
    prefix = f"grid_resolution_{args.room}"
    write_tables(args.output, (prefix, prefix+"_bands", "grid_resolution_transfer"), tables)
