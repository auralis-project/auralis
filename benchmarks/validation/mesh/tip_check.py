"""Measure unresolved partition crossings and the first rigid mode of a divided room."""
import argparse
import csv
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

from auralis.engine.dg import AcousticDG
from auralis.engine.dg_cut import cut_mesh


def open_area(tets):
    """Measure air in m² on the wall midplane, clipping each section at the tip."""
    x = tets[:, :, 0] - 2
    total = 0.
    for cell in tets[(x.min(axis=1) < 0) & (x.max(axis=1) >= 0)
                     & (tets[:, :, 1].min(axis=1) < 2.4)]:
        left = cell[cell[:, 0] < 2]
        right = cell[cell[:, 0] >= 2]
        delta = right - left[:, None]
        section = left[:, None] + delta * ((2 - left[:, None, :1]) / delta[:, :, :1])
        yz = section.reshape(-1, 3)[:, 1:]
        angle = np.arctan2(*(yz - yz.mean(axis=0)).T[::-1])
        polygon = yz[angle.argsort()]
        clipped = []
        for a, b in zip(np.roll(polygon, 1, axis=0), polygon):
            if (a[0] < 2.4) != (b[0] < 2.4):
                clipped.append(a + (b - a) * ((2.4 - a[0]) / (b[0] - a[0])))
            if b[0] < 2.4:
                clipped.append(b)
        if len(clipped) >= 3:
            y, z = np.array(clipped).T
            total += abs(y @ np.roll(z, 1) - z @ np.roll(y, 1)) / 2
    return total


def check(angle, step, snap, partial_snap=False):
    """Count cells across the centre plane below the opening, ignoring a 1 µm tolerance."""
    from benchmarks.validation.mesh.partition_check import C
    from benchmarks.validation.mesh.wall_projection_check import partition

    scene = partition(.02)
    c, s = np.cos(np.radians(angle)), np.sin(np.radians(angle))
    frame = np.array([[c, s, 0], [-s, c, 0], [0, 0, 1]])
    scene.tri_verts = (scene.tri_verts @ frame).astype(np.float32)
    for passes in range(4):
        mesh = cut_mesh(scene, step**3 / 6, [1, 1, 1] @ frame, 120000, edge_layers=True,
                        split_walls=True, snap_creases=snap, tip_passes=passes,
                        partial_snap=partial_snap)
        local = mesh.points @ frame.T
        x, y, _ = local[mesh.cells].transpose(2, 0, 1)
        crosses = ((x.min(axis=1) < 2 - 1e-6) & (x.max(axis=1) > 2 + 1e-6)
                   & (y.max(axis=1) < 2.4 - 1e-6))
        coincident = len(cKDTree(local).query_pairs(1e-7))
        model = AcousticDG(mesh, blend_mass=True)
        values, _ = model.basis(3, continuous=True)
        first = C * np.sqrt(values[1]) / (2 * np.pi)
        yield [angle, step, int(snap), passes, len(x), crosses.sum(), coincident,
               round(first, 7), round(open_area(local[mesh.cells]), 9)]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--angles", nargs="+", type=float, default=[0, 17, 33, 45, 73])
    parser.add_argument("--partial-snap", action="store_true",
                        help="run only aligned meshes with additional partial projection")
    args = parser.parse_args()
    with args.output.open("w") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["angle_deg", "step_m", "snap", "passes", "cells", "crossings",
                         "coincident_nodes", "first_hz", "open_m2"])
        for angle in args.angles:
            for step in (.48, .35, .27, .21):
                for snap in ((True,) if args.partial_snap else (False, True)):
                    writer.writerows(check(angle, step, snap, args.partial_snap))
                    stream.flush()
