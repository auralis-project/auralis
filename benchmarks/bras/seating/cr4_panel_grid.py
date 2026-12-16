"""Check the openings that survive voxelisation of the CR4 seat panels."""
import argparse
from pathlib import Path

import numpy as np

from benchmarks.bras.seating.cr4_rows import DEPTH, runs
from benchmarks.bras.seating.cr4_tablets import GAP, panel_scene
from benchmarks.bras.rooms.room_curves import chart_inputs
from auralis.engine import fdtd, gridnative
from auralis.engine.project import build_scene


def rotated(scene):
    """Match the wall frame and the float32 geometry used to build the pressure grid."""
    angle = fdtd.wall_frame_angle(scene)
    c, s = np.cos(angle), np.sin(angle)
    return np.array([[c, -s, 0.], [s, c, 0.], [0., 0., 1.]])


def sheet_grid(scene, dx, origin):
    """Voxelise the panels alone on the room grid, cropping empty margins."""
    first = np.flatnonzero(scene.tri_mat == scene.n_mats-1)[0]
    t = (scene.tri_verts[first:].astype(float) @ rotated(scene).T).astype(np.float32)
    lo = np.floor((t.min(axis=(0, 1))-origin)/dx).astype(int)-5
    hi = np.ceil((t.max(axis=(0, 1))-origin)/dx).astype(int)+6
    start = origin+lo*dx
    if gridnative.lib() is None:
        raise RuntimeError("The geometry audit requires the native grid library")
    solid, _, _ = gridnative.voxelize_tris(t.astype(float), scene.tri_mat[first:],
                                           start, dx, hi-lo)
    return solid, start


def gap_links(solid, start, dx, point, normal, along):
    """Count open neighbour edges crossing one slit away from its upper and lower ends."""
    # The nearest integer grid plane to the middle of the backrest is safely inside it.
    centre = np.rint((point-start)/dx).astype(int)
    offsets = np.arange(-2, 3)
    ix, iy = np.meshgrid(offsets, offsets, indexing="ij")
    cells = centre+np.stack((ix, iy, np.zeros_like(iy)), axis=2)
    distance = (start+dx*cells-point) @ normal
    air = ~solid[tuple(cells.transpose(2, 0, 1))]
    total = 0
    for axis in (0, 1):
        a, b = [np.take(distance, np.arange(i, i+4), axis=axis) for i in (0, 1)]
        adjacent = [np.take(air, np.arange(i, i+4), axis=axis) for i in (0, 1)]
        mask = (a*b <= 0) & (a != b) & adjacent[0] & adjacent[1]
        if mask.any():
            cross = np.take(cells, np.arange(4), axis=axis)[mask].astype(float)
            cross[:, axis] += a[mask]/(a[mask]-b[mask])
            total += int(np.sum(abs((start+dx*cross-point) @ along) <= GAP/2))
    return total


def audit(scene, layout, dx, origin):
    """Check all internal backrest gaps and the air layer behind each folded tablet."""
    model = panel_scene(scene, "raised", layout=layout)
    rotation = rotated(model)
    solid, start = sheet_grid(model, dx, origin)
    links, air = [], []
    for _, count, span in runs(scene):
        a, b = span @ rotation.T
        step = (b-a)/count
        along = step.copy()
        along[2] = 0.
        along /= np.linalg.norm(along)
        normal = np.sign(along[1])*np.array([along[1], -along[0], 0.])
        for i in range(1, count):
            point = a+i*step+[0., 0., 1.5*DEPTH]
            links.append(gap_links(solid, start, dx, point, normal, along))
        if layout == "folded":
            # A horizontal line through the centre of each tablet, halfway up.
            probe = a+(np.arange(count)[:, None]+.5)*step+[0., 0., 1.75*DEPTH]
            cell = np.rint((probe-start)/dx).astype(int)
            cell = cell[:, None, :]+np.arange(-1, 6)[None, :, None]*[1, 0, 0]
            x = (start+dx*cell-probe[:, None, :]) @ normal
            free = ~solid[tuple(cell.transpose(2, 0, 1))]
            air.extend(np.sum(free & (x > 0) & (x < DEPTH/4), axis=1))
    return np.asarray(links), np.asarray(air, dtype=int)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("coarse", type=Path)
    parser.add_argument("fine", type=Path)
    args = parser.parse_args()
    base, manifest, _ = chart_inputs("CR4")
    scene = build_scene(manifest, str(base))
    for folder in (args.coarse, args.fine):
        with np.load(folder / "CR4-000-mid.npz") as data:
            grid = data["grids"][0]
        for layout in ("slots", "folded"):
            links, air = audit(scene, layout, grid[0], grid[7:10])
            print(layout, "dx", grid[0], "open slots", np.count_nonzero(links), "of", len(links))
            if air.size:
                print("Air nodes between panels, counts from zero up", np.bincount(air))
