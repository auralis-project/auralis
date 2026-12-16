"""Compare crease refinement and uniform grids on a rigid triangular prism."""
import argparse
import csv
from pathlib import Path

import numpy as np

from auralis.engine.dg import AcousticDG
from auralis.engine.dg_cut import cut_mesh
from benchmarks.validation.mesh.wedge_check import C, prism, target


def check(angle, step, dg=False):
    """Report volume in cubic metres and frequency errors in percent for six modes."""
    scene, rotation = prism(angle)
    seed = [.3, .48, .42] @ rotation

    def grid(h, passes=0):
        return cut_mesh(scene, h**3 / 6, seed, 50000, edge_layers=True, crease_passes=passes)

    def evaluate(mesh, method, spacing):
        solver = AcousticDG(mesh, blend_mass=not dg)
        if dg:
            freq, _ = solver.modes(6)
        else:
            values, _ = solver.basis(7, continuous=True)
            freq = C * np.sqrt(values[1:]) / (2 * np.pi)
        error = freq / target() - 1
        return (angle, step, method, spacing, len(mesh.cells), len(mesh.points),
                round(solver.volume.sum(), 8), round(100 * np.mean(abs(error)), 8))

    for passes in range(4):
        mesh = grid(step, passes)
        yield evaluate(mesh, f"pass{passes}", step)

    # Match the number of unknowns as well as the number of tetrahedra.
    # Only geometry enters this choice, before any uniform modes are solved.
    closest = {}
    for i in range(100, 64, -1):
        spacing = step * i / 100
        trial = grid(spacing)
        for key in ("cells", "points"):
            gap = abs(len(getattr(trial, key)) - len(getattr(mesh, key)))
            if key not in closest or gap < closest[key][0]:
                closest[key] = gap, trial, round(spacing, 6)
    for key, name in (("cells", "uniform"), ("points", "uniform_nodes")):
        _, trial, spacing = closest[key]
        yield evaluate(trial, name, spacing)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--dg", action="store_true", help="use discontinuous P1 elements")
    parser.add_argument("--angles", type=float, nargs="+", default=[0, 17, 33, 45, 73])
    args = parser.parse_args()
    with args.output.open("w") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["angle_deg", "step_m", "method", "spacing_m", "cells", "nodes",
                         "volume_m3", "frequency_mae_pct"])
        for angle in args.angles:
            for step in (.5, .375, .25):
                writer.writerows(check(angle, step, args.dg))
                stream.flush()
