"""Check rigid right triangular prisms against even modes of the reflected square."""
import argparse
import json
import time

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import eigs

from auralis.engine.dg import AcousticDG, Mesh
from auralis.engine import fdtd
from auralis.engine.conformal import conformal_corrections
from auralis.engine.geometry import SceneData

C = 343.


def prism(angle):
    """Build a 2 m high prism with a base that covers half a 3 m square."""
    corners = np.array([[0, 0, 0], [3, 0, 0], [0, 3, 0], [0, 0, 2], [3, 0, 2], [0, 3, 2]])
    faces = [[0, 1, 2], [3, 5, 4], [0, 3, 1], [1, 3, 4],
             [0, 2, 3], [3, 2, 5], [1, 4, 2], [2, 4, 5]]
    a = np.radians(angle)
    c, s = np.cos(a), np.sin(a)
    rotation = np.array([[c, s, 0], [-s, c, 0], [0, 0, 1]])
    coeff = np.zeros((1, 7))
    return (SceneData(corners[np.asarray(faces)] @ rotation, np.zeros(8), coeff, coeff, coeff),
            rotation)


def target():
    """Neumann symmetry permits one mode per unordered horizontal index pair."""
    x, y, z = np.indices((6, 6, 6))
    hz = C / 2 * np.sqrt((x / 3)**2 + (y / 3)**2 + (z / 2)**2)
    return np.sort(hz[x >= y])[1:7]


def fdtd_modes(scene, origin, frame, scale):
    """Extract eigenfrequencies of the actual rigid two-step FDTD stencil."""
    if frame:
        angle = fdtd.wall_frame_angle(scene)
        c, s = np.cos(angle), np.sin(angle)
        rotation = np.array([[c, s, 0], [-s, c, 0], [0, 0, 1]])
        scene.tri_verts = (scene.tri_verts @ rotation).astype(np.float32)
        origin = origin @ rotation
    vox = fdtd.voxelize(scene, fdtd.wave_dx(200, C) / scale, origin,
                        include_points=[origin])
    phi, weights, stats = conformal_corrections(
        scene, vox, smooth_sweeps=0 if frame else 8, per_axis=frame)
    g = fdtd.FdtdGrid(vox, np.zeros(1), C, order=4, phi=phi, face_area_w=weights,
                      excess_axis=stats.get("excess_axis"), wall_order4=frame)
    n = g.n_air
    center = g.c_now.copy()
    center[g.i4] = g.c4_c
    matrix = sparse.diags(center - 2., format="csr")

    def add(rows, cols, coeff):
        ii = np.broadcast_to(rows[:, None], cols.shape).ravel()
        jj = cols.ravel()
        val = np.broadcast_to(np.asarray(coeff).reshape(-1, 1), cols.shape).ravel()
        return sparse.coo_matrix((val, (ii, jj)), shape=(n, n+1)).tocsr()[:, :n]

    matrix += add(g.i2, g.nb[g.i2], g.c_nb[g.i2])
    matrix += add(g.i4, g.nb[g.i4], g.c4_nb)
    matrix += add(g.i4, g.nb2[g.i4], g.c4_nb2)
    if getattr(g, "i4w", None) is not None and len(g.i4w):
        w = g.i4w
        matrix += add(w, g.nb[w], g.c_nb[w] * fdtd._C4_NB)
        matrix += add(w, g.nb2[w], g.c_nb[w] * fdtd._C4_NB2)
    if g.n_links:
        matrix += add(g.l_cell, g.l_nb[:, None], g.l_k)
        matrix -= add(g.l_cell, g.l_cell[:, None], g.l_k)
    np.testing.assert_allclose(matrix @ np.ones(n), 0, atol=1e-6)
    ev = eigs(matrix, k=9, sigma=1e-5, return_eigenvectors=False,
              v0=np.random.default_rng(42).standard_normal(n))
    if abs(ev.imag).max() > 1e-6:
        raise ValueError("Complex rigid modes")
    freq = np.arcsin(np.sqrt(np.maximum(-ev.real, 0)) / 2) / (np.pi * g.dt)
    return n, np.sort(freq)[1:]


def report(angle, name, cells, peaks, start):
    ref = target()
    freq = peaks[:len(ref)]
    print(json.dumps(dict(angle=angle, method=name, cells=cells, hz=freq.tolist(),
                          seconds=time.perf_counter()-start,
                          mean_error=float(np.mean(abs(freq/ref-1))))), flush=True)


def check(angle):
    for frame, scale in ((False, 1), (True, 1), (True, 2)):
        start = time.perf_counter()
        scene, rotation = prism(angle)
        n, freq = fdtd_modes(scene, [.3, .48, .42] @ rotation, frame, scale)
        name = "frame" if frame else "fdtd"
        report(angle, name if scale == 1 else "frame-fine", n, freq, start)
    scene, _ = prism(angle)
    start = time.perf_counter()
    mesh = Mesh.from_scene(scene, .12)
    for step in (0, 1):
        solver = AcousticDG(mesh)
        freq, fields = solver.modes(8)
        report(angle, "adaptive" if step else "dg", len(mesh.cells), freq, start)
        if not step:
            start = time.perf_counter()
            budget = n // 4
            capped = solver.adapt(fields, max_cells=budget)
            for level in range(1, 13):
                model = AcousticDG(capped)
                freq, vectors = model.modes(8)
                report(angle, f"capped-{level}", len(capped.cells), freq, start)
                if len(capped.cells) >= budget - 6 or level == 12:
                    break
                capped = model.adapt(vectors, max_cells=budget)
            start = time.perf_counter()
            mesh = mesh.refine(solver.mark(fields))


def check_cuts(angle, edge_layers=False):
    from auralis.engine.dg_cut import cut_mesh
    scene, rotation = prism(angle)
    seed = [.3, .48, .42] @ rotation
    for h in (.5, .375, .25):
        start = time.perf_counter()
        mesh = cut_mesh(scene, h**3 / 6, seed, 30000, edge_layers=edge_layers)
        solver = AcousticDG(mesh)
        freq, _ = solver.modes(8)
        report(angle, f"cut-{h}", len(mesh.cells), freq, start)
        start = time.perf_counter()
        values, _ = solver.basis(9, continuous=True)
        freq = C * np.sqrt(values[1:]) / (2 * np.pi)
        report(angle, f"continuous-{h}", len(mesh.cells), freq, start)
        solver = AcousticDG(mesh, blend_mass=True)
        start = time.perf_counter()
        values, _ = solver.basis(9, continuous=True)
        freq = C * np.sqrt(values[1:]) / (2 * np.pi)
        report(angle, f"blended-{h}", len(mesh.cells), freq, start)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cut", action="store_true")
    parser.add_argument("--edge-layers", action="store_true")
    parser.add_argument("--angles", type=float, nargs="+", default=[0, 17])
    args = parser.parse_args()
    if args.edge_layers and not args.cut:
        parser.error("--edge-layers needs --cut")
    for angle in args.angles:
        if args.cut:
            check_cuts(angle, args.edge_layers)
        else:
            check(angle)
