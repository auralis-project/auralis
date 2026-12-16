"""Compare marking rules at the same cell limit on rigid boxes and triangular prisms."""
import argparse
import json

import numpy as np

from benchmarks.validation.mesh.wedge_check import C, prism, target
from auralis.engine.dg import AcousticDG
from auralis.engine.dg_cut import cut_mesh
from auralis.engine.geometry import make_shoebox


def check(angle, step, blend, band_hz=None):
    """Report mean absolute error in percent for the first six nonzero frequencies."""
    if angle is None:
        dims = [3., 2., 1.5]
        scene = make_shoebox(dims)
        seed = [.7, 1., .7]
        k = np.indices((6, 6, 6)).reshape(3, -1).T
        exact = np.sort(C / 2 * np.linalg.norm(k / dims, axis=1))[1:7]
    else:
        scene, rotation = prism(angle)
        seed = [.3, .48, .42] @ rotation
        exact = target()

    def error(values):
        return 100 * np.mean(abs(C * np.sqrt(values[1:]) / (2 * np.pi * exact) - 1))

    mesh = cut_mesh(scene, step**3 / 6, seed, 30000, edge_layers=True)
    solver = AcousticDG(mesh, blend_mass=blend)
    values, fields = solver.basis(7, continuous=True)
    ranking = solver._ranking(fields[:, 1:], .5, values[1:], continuous=True)
    volume = mesh.bisect(ranking, 30000, preserve_surface=True)
    edge = solver.refine_edges(fields[:, 1:], values[1:], len(volume.cells))
    result = dict(angle=angle, step=step, blend=blend, initial=error(values), cells=len(mesh.cells))
    grids = [("volume", volume), ("edge", edge)]
    if band_hz is not None:
        if not np.isfinite(band_hz) or band_hz <= 0:
            raise ValueError("Expected a finite positive band width in Hz")
        marked = solver._ranking(fields[:, 1:], .5, values[1:], continuous=True,
                                 band_hz=band_hz)
        grids.append(("band", mesh.bisect(marked, len(volume.cells), preserve_surface=True)))
        result["band_hz"] = band_hz
    for name, grid in grids:
        refined = AcousticDG(grid, blend_mass=blend)
        result[name] = error(refined.basis(7, continuous=True)[0])
        result[name + "_cells"] = len(grid.cells)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--residual-band-hz", type=float)
    args = parser.parse_args()
    for angle in (None, 0, 17, 33, 45, 73):
        for step in (.5, .375, .25):
            for blend in (False, True):
                print(json.dumps(check(angle, step, blend, args.residual_band_hz)), flush=True)
