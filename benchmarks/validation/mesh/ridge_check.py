"""Measure geometry and rigid modes before and after aligning cut nodes with creases."""
import argparse
import csv
from pathlib import Path

import numpy as np

from benchmarks.validation.mesh.wedge_check import C, prism, target
from auralis.engine.dg import AcousticDG
from auralis.engine.dg_cut import _quality, cut_mesh


def check(angle, step, passes):
    """Report geometry in SI units and six-mode mean absolute relative errors in percent."""
    scene, rotation = prism(angle)
    seed = [.3, .48, .42] @ rotation
    for snap in (False, True):
        mesh = cut_mesh(scene, step**3 / 6, seed, 50000, edge_layers=True,
                        crease_passes=passes, snap_creases=snap)
        det, shape = _quality(mesh.points[mesh.cells])
        if not snap:
            original, volume, quality = mesh, det, shape
        np.testing.assert_array_equal(mesh.cells, original.cells)
        assert mesh.materials == original.materials
        assert np.min(det / volume) >= .25 and np.min(shape / quality) >= .5
        moved = np.count_nonzero(np.any(mesh.points != original.points, axis=1))
        solver = AcousticDG(mesh, blend_mass=True)
        values, _ = solver.basis(7, continuous=True)
        continuous = C * np.sqrt(values[1:]) / (2 * np.pi)
        dg, _ = AcousticDG(mesh).modes(6)
        errors = [100 * np.mean(abs(hz / target() - 1)) for hz in (continuous, dg)]
        results = [solver.volume.sum(), solver.boundary_area.sum(), *errors]
        yield [angle, step, passes, int(snap), len(det), len(mesh.points), moved,
               *np.round(results, 8)]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--angles", nargs="+", type=float, default=[0, 17, 33, 45, 73])
    args = parser.parse_args()
    with args.output.open("w") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["angle_deg", "step_m", "passes", "snap", "cells", "nodes", "moved",
                         "volume_m3", "area_m2", "blended_pct", "dg_pct"])
        for angle in args.angles:
            for step in (.5, .375, .25):
                for passes in (0, 3):
                    writer.writerows(check(angle, step, passes))
                    stream.flush()
