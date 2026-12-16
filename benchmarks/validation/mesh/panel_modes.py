"""Measure localization of mass-normalized modes before and after panel refinement."""
import argparse
import csv
from pathlib import Path

import numpy as np

from benchmarks import ROOT
from benchmarks.validation.mesh.partial_rooms import MODES
from benchmarks.validation.mesh.wall_coverage import STEPS

import auralis
from auralis.engine.dg import DGOptions
from auralis.engine.pipeline import low_band_setup
from auralis.engine.project import build_scene


def localization(model, fields):
    """Return effective volume in m³ and maximum single-cell mass fraction per mode."""
    volumes = model.volume[:, None]
    vectors = fields.reshape(len(volumes), 4, -1)
    result = []
    for start in range(0, fields.shape[1], 16):
        u = vectors[:, :, start:start + 16]
        mass = (u * (model.mass_blocks @ u)).sum(axis=1)
        total = mass.sum(axis=0)
        if not np.all(np.isfinite(total) & (total > 0)):
            raise ValueError("Invalid modal mass")
        # A spatially constant field must have the entire room as effective volume.
        effective = total**2 / (mass**2 / volumes).sum(axis=0)
        result.append(np.column_stack((effective, mass.max(axis=0) / total)))
    return np.vstack(result)


def evaluate(room, level):
    """Report the nonconstant rigid spectrum below 70 Hz, including a margin above 60 Hz."""
    path = ROOT / "BRAS" / room
    settings = {"fdtd_fcross": 60, "fdtd_source_directivity": False, "fdtd_ppw": 9.}
    sim = auralis.Simulation.from_manifest(
        str(path / f"{room.lower()}_dodecahedron_fitted31_dir_omni.json"), engine=settings)
    scene = build_scene(sim.manifest(), "")
    c, _, _ = low_band_setup(scene, sim.config)
    src = sim.sources[0].engine_def()
    seed = src.position if src.position_low is None else src.position_low
    options = DGOptions((.75 * STEPS[room])**3 / 6, modes=MODES[room], refinements=0,
                        max_cells=120000, continuous=True, cut_cells=True, blend_mass=True,
                        project_walls=True, match_wall_planes=True, edge_layers=True,
                        snap_creases=True, split_walls=True, cuda_modes=True, panel_passes=level)
    model, (values, fields) = options.solve(scene, c, seed=seed)
    hz = c * np.sqrt(values) / (2 * np.pi)
    if hz[-1] < 70 or np.any(np.diff(hz) < 0):
        raise ValueError("Incomplete rigid spectrum")
    stop = np.searchsorted(hz, 70)
    stats = localization(model, fields[:, :stop])
    volume = model.volume.sum()
    np.testing.assert_allclose(stats[0, 0], volume, rtol=1e-6)
    for i in range(1, stop):
        yield [room, level, i, round(hz[i], 7), round(volume, 5),
               round(stats[i, 0], 8), round(stats[i, 1], 8)]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("room", choices=list(MODES))
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    with args.output.open("w") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["room", "passes", "rank", "hz", "volume_m3", "effective_m3", "max_mass"])
        for level in range(4):
            writer.writerows(evaluate(args.room, level))
            stream.flush()
