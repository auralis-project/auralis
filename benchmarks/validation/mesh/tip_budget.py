"""Compare partition tip refinement with uniform grids at similar pressure node counts."""
import argparse
import csv
from pathlib import Path

import numpy as np

from benchmarks.validation.mesh.partition_check import C
from benchmarks.validation.mesh.tip_check import open_area
from benchmarks.validation.mesh.wall_projection_check import partition
from auralis.engine.dg import AcousticDG
from auralis.engine.dg_cut import cut_mesh


def check(angle, step, rim_passes=0, local_rim_radius=False):
    """Match continuous degrees of freedom by geometry before solving for the first mode."""
    if local_rim_radius and not rim_passes:
        raise ValueError("--local-rim-radius needs --rim-passes")
    scene = partition(.02)
    c, s = np.cos(np.radians(angle)), np.sin(np.radians(angle))
    frame = np.array([[c, s, 0], [-s, c, 0], [0, 0, 1]])
    scene.tri_verts = (scene.tri_verts @ frame).astype(np.float32)

    def grid(h, passes=0, rims=0):
        return cut_mesh(scene, h**3 / 6, [1, 1, 1] @ frame, 120000, edge_layers=True,
                        split_walls=True, tip_passes=passes, rim_passes=rims,
                        local_rim_radius=local_rim_radius and rims > 0)

    adaptive = grid(step, 0 if rim_passes else 3, rim_passes)
    best = np.inf
    candidates = range(100, 69, -2) if rim_passes else range(100, 89, -1)
    for i in candidates:
        h = step * i / 100
        trial = grid(h)
        gap = abs(len(trial.points) - len(adaptive.points))
        if gap < best:
            best, uniform, spacing = gap, trial, h
    method = f"rim{rim_passes}" if rim_passes else "adaptive"
    if local_rim_radius:
        method = f"local_{method}"
    for method, mesh, h in [(method, adaptive, step), ("uniform", uniform, spacing)]:
        values, _ = AcousticDG(mesh, blend_mass=True).basis(3, continuous=True)
        first = C * np.sqrt(values[1]) / (2 * np.pi)
        area = open_area((mesh.points @ frame.T)[mesh.cells])
        yield [angle, step, method, round(h, 6), len(mesh.cells), len(mesh.points),
               round(first, 7), round(area, 9)]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--angles", nargs="+", type=float, default=[0, 17, 33, 45, 73])
    parser.add_argument("--rim-passes", type=int, choices=range(7), default=0)
    parser.add_argument("--local-rim-radius", action="store_true")
    args = parser.parse_args()
    with args.output.open("w") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["angle_deg", "step_m", "method", "spacing_m", "cells", "nodes",
                         "first_hz", "open_m2"])
        for angle in args.angles:
            for step in (.48, .35, .27, .21):
                writer.writerows(check(angle, step, args.rim_passes, args.local_rim_radius))
                stream.flush()
