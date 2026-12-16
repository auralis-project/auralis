"""Resolve separate CR4 backrests and folded writing tablets in the wave mesh."""
import argparse
from functools import partial
from pathlib import Path
from unittest.mock import patch

import numpy as np

from benchmarks.bras.seating.cr4_rows import DEPTH, row_scene, runs
from benchmarks.bras.sources.room_driver import UNITS
from benchmarks.bras.grids.wall_grids import capture
from auralis.engine.fdtd import wall_frame_angle

GAP = .045
LAYOUTS = ("slots", "folded")


def panels(scene, layout):
    """Yield the lower edge and height in metres of each backrest and optional rear tablet."""
    if layout not in LAYOUTS:
        raise ValueError("Unexpected panel layout")
    up = np.array([0., 0., DEPTH])
    for _, count, (a, b) in runs(scene):
        step = (b-a)/count
        width = np.linalg.norm(step[:2])
        if not 0 < GAP < width:
            raise ValueError("Gap exceeds the seat width")
        trim = step*(.5*GAP/width)
        normal = np.array([abs(step[1]), -np.sign(step[1])*step[0], 0.])/width
        for i in range(count):
            edge = np.stack((a+i*step+trim, a+(i+1)*step-trim))+up
            yield edge, DEPTH
            if layout == "folded":
                yield edge+.5*up+normal*(DEPTH/4), DEPTH/2


def panel_scene(scene, mode, *, layout):
    """Keep the original rigid row material and replace only the thin sheets."""
    if mode != "raised":
        raise ValueError("Expected raised CR4 rows")
    result = row_scene(scene, mode)
    triangles = []
    for (a, b), height in panels(scene, layout):
        dz = np.array([0., 0., height])
        triangles.extend([[a, b, b+dz], [a, b+dz, a+dz]])
    result.tri_verts = np.concatenate((scene.tri_verts, np.asarray(triangles, np.float32)))
    result.tri_mat = np.append(scene.tri_mat, np.full(len(triangles), scene.n_mats, np.int32))
    if abs(wall_frame_angle(result)-wall_frame_angle(scene)) > 1e-7:
        raise ValueError("Panels changed the wall frame")
    area = result.triangle_areas()[scene.n_tris:].astype(float).sum()
    print(f"CR4 panels {layout}, count {len(triangles)//2}, area {area:.5f} m2")
    return result


def run(chart, sofa, folder, checks, output, unit, ppw, layout):
    """Capture a pressure change with two ray seeds at the specified resolution."""
    with patch("cr4_rows.row_scene", partial(panel_scene, layout=layout)):
        capture("CR4", chart, sofa, folder, checks, output, unit, "000", ppw=ppw)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("chart", "sofa", "folder", "checks", "output"):
        parser.add_argument(name, type=Path)
    parser.add_argument("unit", choices=UNITS)
    parser.add_argument("ppw", type=int, choices=(9, 18))
    parser.add_argument("layout", choices=LAYOUTS)
    run(**vars(parser.parse_args()))
