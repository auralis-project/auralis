"""Compare complete CPU and CUDA pressure traces on the BRAS microphone grids."""
import argparse
import json
from pathlib import Path
from time import perf_counter

import numpy as np

import auralis
from auralis.engine.dg import DGOptions
from auralis.engine.project import build_scene


def check(room):
    step, modes = {"CR2": (.55, 42), "CR3": (1.5, 400), "CR4": (2., 1100)}[room]
    root = Path(__file__).resolve().parents[1]
    path = root / "BRAS" / room / f"{room.lower()}_dodecahedron_fitted31_dir_omni.json"
    settings = dict(fdtd_fcross=60, fdtd_source_directivity=False)
    sim = auralis.Simulation.from_manifest(str(path), engine=settings)
    scene = build_scene(sim.manifest(), "")
    sources = [s.engine_def() for s in sim.sources]
    receivers = [r.engine_def() for r in sim.receivers]
    cfg = sim.config
    times = []
    for cuda in (False, True):
        options = DGOptions((.75 * step)**3 / 6, modes=modes, refinements=0, max_cells=120000,
                            cut_cells=True, project_walls=True, continuous=True,
                            blend_mass=True, cuda_modes=cuda)
        start = perf_counter()
        bands = options.low_bands(scene, sources, receivers, cfg)
        times.append(perf_counter() - start)
        traces = np.stack([bands[s.name][0][r.name][0] for s in sources for r in receivers])
        if not cuda:
            reference = traces
    energy = np.linalg.norm(reference, axis=1)
    if np.any(energy == 0):
        raise ValueError("Silent reference probe")
    error = np.linalg.norm(traces - reference, axis=1) / energy
    print(json.dumps(dict(room=room, cpu_s=times[0], cuda_s=times[1], traces=error.size,
                          max_relative_error=float(error.max()))))
    if not np.all(error < 1e-6):
        raise ValueError("Modal pressure mismatch")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("room", choices=("CR2", "CR3", "CR4"))
    check(parser.parse_args().room)
