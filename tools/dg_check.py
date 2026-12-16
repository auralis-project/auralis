"""Measure modal errors, tetrahedral refinement and rotation sensitivity on rigid rooms."""
import json
import time

import numpy as np

from auralis.engine.dg import AcousticDG, Mesh
from auralis.engine.geometry import make_shoebox


def check(angle, volume, levels, uniform=False):
    dims = np.array([3., 2., 1.5])
    scene = make_shoebox(dims)
    a = np.radians(angle)
    co, si = np.cos(a), np.sin(a)
    scene.tri_verts = scene.tri_verts @ np.array([[co, si, 0], [-si, co, 0], [0, 0, 1]])
    meshes = Mesh.from_scene(scene, volume)
    wave = np.indices((5, 5, 5)).reshape(3, -1).T
    exact = np.sort(343 / 2 * np.linalg.norm(wave / dims, axis=1))[1:5]
    for level in range(levels):
        start = time.perf_counter()
        solver = AcousticDG(meshes)
        f, modes = solver.modes(len(exact))
        relative = np.mean(abs(f / exact - 1))
        marked = solver.mark(modes)
        print(json.dumps(dict(angle=angle, level=level, uniform=uniform, max_volume=volume,
                              cells=len(meshes.cells), volume=solver.volume.sum(),
                              area=solver.boundary_area.sum(), mean_error=relative,
                              hz=f.tolist(), marked=int(marked.sum()),
                              seconds=time.perf_counter() - start)), flush=True)
        if level + 1 < levels:
            meshes = meshes.refine(np.ones_like(marked) if uniform else marked)


if __name__ == "__main__":
    for angle in (0, 31):
        check(angle, .2, 2)
        check(angle, .2, 2, uniform=True)
