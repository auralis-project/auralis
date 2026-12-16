"""Measure geometry and rigid frequencies after partial crease projection."""
import argparse
import csv
from pathlib import Path

import numpy as np

from benchmarks.validation.mesh.prism_enrichment import matrices, modes
from benchmarks.validation.mesh.wedge_check import C, prism, target
from auralis.engine.dg import AcousticDG
from auralis.engine.dg_cut import _quality, cut_mesh


def errors(mesh):
    """Return volume, area and six-mode mean absolute relative errors in percent."""
    model = AcousticDG(mesh)
    dg = model.modes(6)[0]
    _, k, m = matrices(model)
    quadratic, _ = modes(k, m, np.arange(k.shape[0]))
    blended, _ = AcousticDG(mesh, blend_mass=True).basis(7, continuous=True)
    hz = [dg, C * np.sqrt(blended[1:]) / (2 * np.pi), C * np.sqrt(quadratic) / (2 * np.pi)]
    return [model.volume.sum(), model.boundary_area.sum(),
            *(100 * np.mean(abs(f / target() - 1)) for f in hz)]


def check(angle, step, passes, panel_passes=0):
    """Verify unchanged topology, full projections and quality bounds for both meshes."""
    scene, rotation = prism(angle)
    args = scene, step**3 / 6, [.3, .48, .42] @ rotation, 50000
    original = cut_mesh(*args, edge_layers=True, crease_passes=passes, panel_passes=panel_passes)
    volume, quality = _quality(original.points[original.cells])
    fixed = np.zeros(len(original.points), bool)
    projected = original.points[fixed]
    for partial in (False, True):
        mesh = cut_mesh(*args, edge_layers=True, crease_passes=passes, snap_creases=True,
                        partial_snap=partial, panel_passes=panel_passes)
        np.testing.assert_array_equal(mesh.cells, original.cells)
        assert mesh.materials == original.materials
        det, shape = _quality(mesh.points[mesh.cells])
        assert np.min(det / volume) >= .25 and np.min(shape / quality) >= .5
        assert abs(det).max() <= step**3 * (1 + 1e-10)
        moved = np.any(mesh.points != original.points, axis=1)
        if partial:
            np.testing.assert_array_equal(mesh.points[fixed], projected)
        else:
            fixed, projected = moved, mesh.points[moved]
        extra = [panel_passes] if panel_passes else []
        yield [angle, step, passes, *extra, int(partial), len(det), int(moved.sum()),
               *np.round(errors(mesh), 7)]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--angles", nargs="+", type=float, default=[0, 17, 33, 45, 73])
    parser.add_argument("--panel-passes", type=int, choices=range(4), default=0,
                        help="replace crease refinement with panel refinement")
    args = parser.parse_args()
    with args.output.open("w") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        extra = ["panels"] if args.panel_passes else []
        writer.writerow(["deg", "step_m", "passes", *extra, "partial", "cells", "moved",
                         "volume_m3", "area_m2", "dg_pct", "blend_pct", "p2_pct"])
        for angle in args.angles:
            for step in (.5, .375, .25):
                for passes in ((0,) if args.panel_passes else (0, 3)):
                    writer.writerows(check(angle, step, passes, args.panel_passes))
                    stream.flush()
