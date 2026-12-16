"""Measure tetrahedral assembly and continuous mode setup on the CR2 cut mesh."""
import argparse
import resource
from hashlib import sha256
from pathlib import Path
from time import perf_counter

import numpy as np

import auralis
from auralis.engine.dg import AcousticDG
from auralis.engine.dg_cut import cut_mesh
from auralis.engine.project import build_scene


def benchmark(eager, step=.275):
    """Report seconds and process peak RSS in MiB on Linux, excluding meshing from timings."""
    path = Path(__file__).resolve().parents[1] / "BRAS/CR2/cr2_dodecahedron_fitted31_dir_omni.json"
    sim = auralis.Simulation.from_manifest(str(path))
    scene = build_scene(sim.manifest(), "")
    sources = [p.position for p in sim.sources]
    receivers = [p.position for p in sim.receivers]
    mesh = cut_mesh(scene, step**3 / 6, sources[0], 240000, project_walls=True,
                    split_walls=True, edge_layers=True, match_wall_planes=True)
    start = perf_counter()
    model = AcousticDG(mesh, .02, blend_mass=True)
    if eager:
        _ = model.mass, model.stiffness
    built = perf_counter()
    basis = model.basis(42, continuous=True)
    solved = perf_counter()
    ir = model.impulse(sources, receivers, 8000, .1, basis)
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024
    digest = sha256()
    for array in (*basis, ir):
        digest.update(np.ascontiguousarray(array))
    print(len(mesh.cells), int(eager), round(built - start, 5), round(solved - start, 5),
          round(peak, 1), digest.hexdigest())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--eager", action="store_true", help="force full DG matrices")
    parser.add_argument("--step", type=float, default=.275)
    benchmark(**vars(parser.parse_args()))
