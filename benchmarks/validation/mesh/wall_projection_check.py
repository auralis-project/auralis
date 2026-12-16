"""Measure wall area and pressure loss on the two sides of a partial partition."""
import argparse
import csv
from pathlib import Path

import numpy as np

from auralis.engine.dg import AcousticDG
from auralis.engine.dg_cut import cut_mesh
from auralis.engine.geometry import add_box, make_shoebox


def partition(width):
    """Use separate material IDs for the two broad faces of a wall of width in metres."""
    room = make_shoebox((4, 3, 2))
    scene = add_box(room, (width, 2.4, 2), (2 - width / 2, 0, 0), "concrete")
    x = scene.tri_verts[room.n_tris:, :, 0]
    for name in ("absorption", "transmission", "scattering"):
        values = getattr(scene, name)
        setattr(scene, name, np.vstack((values, values[-1:], values[-1:])))
    scene.mat_names.extend(["left", "right"])
    tags = scene.tri_mat[room.n_tris:]
    tags[(x == x.min()).all(axis=1)] = 4
    tags[(x == x.max()).all(axis=1)] = 5
    return scene


def check(width, h, angle=0):
    """Return misplaced area and the wall integral of squared pressure in m² for unit peaks."""
    scene = partition(width)
    c, s = np.cos(np.radians(angle)), np.sin(np.radians(angle))
    frame = np.array([[c, s, 0], [-s, c, 0], [0, 0, 1]])
    scene.tri_verts = (scene.tri_verts @ frame).astype(np.float32)
    for match in (False, True):
        mesh = cut_mesh(scene, h**3 / 6, [1, 1, 1] @ frame, 50000, project_walls=True,
                        split_walls=True, match_wall_planes=match)
        # One field per side. Both fall linearly to zero at the opening.
        local = mesh.points @ frame.T
        x, y, _ = local[mesh.cells.ravel()].T
        fields = np.column_stack((x < 2, x > 2)) * np.maximum(0, 1 - y[:, None] / 2.4)
        centers = local[mesh.patches[0], 0].mean(axis=1)
        for side in (0, 1):
            tag = 4 + side
            solver = AcousticDG(mesh, np.eye(scene.n_mats)[tag])
            area = solver.wall_area[solver.tags == tag]
            np.testing.assert_allclose(area.sum(), 4.8, rtol=1e-6)
            opposite = (centers[solver.tags == tag] - 2) * (1 - 2 * side) > 0
            loss = np.diag(fields.T @ (solver.wall @ fields))
            yield (angle, width, h, int(match), ("left", "right")[side],
                   *(round(v, 9) for v in (area[opposite].sum(), loss[side], loss[1 - side])))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--angles", type=float, nargs="+", default=[0, 17, 33, 45, 73])
    args = parser.parse_args()
    with args.output.open("w") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["angle_deg", "width_m", "step_m", "match", "side", "misplaced_m2",
                         "same_loss_m2", "opposite_loss_m2"])
        for angle in args.angles:
            for width in (.02, .05, .1):
                for h in (.48, .35, .27, .21):
                    writer.writerows(check(width, h, angle))
                    stream.flush()
