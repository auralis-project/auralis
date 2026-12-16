"""Measure the volume, surface coverage and probe inclusion of cut tetrahedra."""
import argparse
import json
from pathlib import Path

import numpy as np

import auralis
from auralis.engine.dg import AcousticDG
from auralis.engine.dg_cut import cut_mesh
from auralis.engine.project import build_scene


def check(room, spacing, modes):
    root = Path(__file__).resolve().parents[1]
    path = root / "BRAS" / room / f"{room.lower()}_dodecahedron_fitted31_dir_omni.json"
    sim = auralis.Simulation.from_manifest(str(path))
    scene = build_scene(sim.manifest(), "")
    probes = [p.position for p in sim.sources + sim.receivers]
    mesh = cut_mesh(scene, spacing**3 / 6, probes[0], 120000)
    model = AcousticDG(mesh)
    model.taps(probes)
    before = np.bincount(scene.tri_mat, scene.triangle_areas())
    after = np.bincount(model.tags, model.boundary_area, minlength=len(before))
    frequencies = model.modes(modes)[0].tolist() if modes else []
    print(json.dumps(dict(room=room, modes_hz=frequencies, spacing=spacing, cells=len(mesh.cells),
                          volume=model.volume.sum(), area=after.sum(), original=before.sum(),
                          material_area_change=np.sum(abs(after - before)) / before.sum())))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--modes", type=int, default=0)
    args = parser.parse_args()
    for room, spacing in (("CR2", .55), ("CR3", 1.5), ("CR4", 2.)):
        for scale in (1, .75):
            check(room, spacing * scale, args.modes)
