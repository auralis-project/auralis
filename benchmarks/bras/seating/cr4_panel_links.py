"""Join the unresolved air gaps of the CR4 seat rows with symmetric pressure links."""
import argparse
from pathlib import Path
from unittest.mock import patch

import numpy as np

from benchmarks.bras.seating.cr4_panel_grid import rotated
from benchmarks.bras.seating.cr4_rows import DEPTH, runs
from benchmarks.bras.seating.cr4_tablets import GAP, panel_scene
from benchmarks.bras.sources.room_driver import UNITS
from benchmarks.bras.grids.wall_grids import capture
from auralis.engine import subcell


def openings(scene, layout):
    """Return each internal slit as a lower midpoint, unit tangent and height in metres."""
    if layout not in ("slots", "folded"):
        raise ValueError("Unexpected panel layout")
    for _, count, (a, b) in runs(scene):
        step = (b-a)/count
        along = step/np.linalg.norm(step[:2])
        normal = np.sign(along[1])*np.array([along[1], -along[0], 0.])
        for i in range(1, count):
            lower = a+i*step+[0., 0., DEPTH]
            yield lower, along, DEPTH
            if layout == "folded":
                yield lower+normal*(DEPTH/4)+[0., 0., DEPTH/2], along, DEPTH/2


def intervals(centre, width):
    """Split an interval in grid units across cells centred on integers."""
    left, right = centre-.5*width, centre+.5*width
    for i in range(int(np.floor(left+.5)), int(np.ceil(right+.5))):
        length = min(i+.5, right)-max(i-.5, left)
        if length > 0:
            yield i, length


def raster(slits, rotation, dx, origin):
    """Integrate slit area on yz faces in grid units, neglecting the slight row slope."""
    for lower, along, height in slits:
        centre = (rotation @ lower-origin)/dx
        slope = rotation @ along
        if abs(slope[1]) < .99:
            raise ValueError("Expected the CR4 row orientation")
        width = abs(slope[1])*GAP/dx
        for y, wy in intervals(centre[1], width):
            x = centre[0]+(y-centre[1])*slope[0]/slope[1]
            zmid = centre[2]+.5*height/dx
            for z, wz in intervals(zmid, height/dx):
                yield round(x), y, z, wy*wz/abs(slope[1])


def channels(air, pieces):
    """Find the nearest air node on each side along x and span only the blocked cells."""
    parts = np.asarray(list(pieces))
    if (parts.ndim != 2 or parts.shape[1] != 4 or not np.isfinite(parts).all()
            or np.any(parts[:, 3] <= 0)):
        raise ValueError("Expected finite aperture pieces of positive area")
    x, y, z, area = parts.T
    centre = np.stack((x, y, z)).astype(int)
    if np.any(centre < 0) or np.any(centre.T >= air.shape):
        raise ValueError("Aperture outside the grid")
    open_ = air[tuple(centre)]
    if open_.any():
        print(f"Skipping {open_.sum()} already open pieces, {area[open_].sum():.7f} face units")
        centre, area = centre[:, ~open_], area[~open_]
    if not len(area):
        raise ValueError("No blocked aperture pieces")
    indices = []
    for sign in (-1, 1):
        p = centre.copy()
        for _ in range(6):
            p[0, ~air[tuple(p)]] += sign
            if np.any(p[0] < 0) or np.any(p[0] >= air.shape[0]):
                raise ValueError("Aperture touches the domain boundary")
            if air[tuple(p)].all():
                break
        if not air[tuple(p)].all():
            raise ValueError("Aperture without nearby air")
        indices.append(np.ravel_multi_index(tuple(p), air.shape))
    left, right = indices
    length = (right-left)//(air.shape[1]*air.shape[2])
    if not np.all(length >= 2):
        raise ValueError("Overlapping air terminals")
    if len(np.unique(np.stack((left, right)), axis=1).T) != len(left):
        raise ValueError("Separate panels share the same air terminals")
    return left, right, area, length


def make_links(air, pieces, transmit):
    """Integrate plug conductance A/L in grid units, or use zero for the stencil control."""
    a, b, area, length = channels(air, pieces)
    weight = area/length
    ends, inverse = np.unique(np.concatenate((a, b)), return_inverse=True)
    total = np.bincount(inverse, weights=np.tile(weight, 2))
    if not np.all((weight > 0) & np.isfinite(weight)) or np.max(total) >= 1:
        raise ValueError("At least one regular face of added conductance at a cell")
    print(f"Slit links {len(a)}, terminals {len(ends)}, max load {total.max():.7f}, "
          f"transmit {int(transmit)}")
    return a, b, weight if transmit else np.zeros_like(weight)


def run(chart, sofa, folder, checks, output, unit, ppw, transmit):
    """Run one type of aperture per process to keep the deterministic wave cache isolated."""
    layout = "folded" if ppw == 18 else "slots"
    geometry = {}
    original = subcell.open_pockets

    def mesh(scene, mode):
        model = panel_scene(scene, mode, layout=layout)
        geometry["slits"] = list(openings(scene, layout))
        geometry["rotation"] = rotated(model)
        return model

    def connect(scene, vox, *args, **kwargs):
        grid, links, stats = original(scene, vox, *args, **kwargs)
        if links is not None:
            raise ValueError("Unexpected additional pocket connections")
        pieces = raster(geometry["slits"], geometry["rotation"], grid.dx, grid.origin)
        return grid, make_links(grid.air, pieces, transmit), stats

    with patch("cr4_rows.row_scene", mesh), patch.object(subcell, "open_pockets", connect):
        capture("CR4", chart, sofa, folder, checks, output, unit, "000", ppw=ppw)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("chart", "sofa", "folder", "checks", "output"):
        parser.add_argument(name, type=Path)
    parser.add_argument("unit", choices=UNITS)
    parser.add_argument("ppw", type=int, choices=(9, 18))
    parser.add_argument("--transmit", action="store_true")
    run(**vars(parser.parse_args()))
