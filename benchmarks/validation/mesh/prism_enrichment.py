"""Measure hierarchical quadratic enrichment on fixed and cut rigid prism meshes."""
import argparse
import csv
from itertools import combinations, permutations
from math import factorial
from pathlib import Path

import numpy as np
from scipy.sparse.linalg import eigsh

from benchmarks.validation.mesh.wedge_check import C, prism, target
from auralis.engine.dg import AcousticDG, Mesh, _blocks
from auralis.engine.dg_cut import cut_mesh

EDGES = np.array(list(combinations(range(4), 2)))


def exact_mesh(step):
    """Split cubes along monotone paths so the plane x = y follows triangle faces."""
    n, m = int(np.ceil(3 / step)), int(np.ceil(2 / step))
    lower = np.indices((n, n, m)).reshape(3, -1).T
    paths = np.eye(3, dtype=int)[np.array(list(permutations(range(3))))].cumsum(axis=1)
    offsets = np.pad(paths, ((0, 0), (1, 0), (0, 0)))
    cells = (lower[:, None, None] + offsets).reshape(-1, 4, 3)
    cells = cells[(cells[:, :, 0] <= cells[:, :, 1]).all(axis=1)]
    points, ids = np.unique(cells.reshape(-1, 3), axis=0, return_inverse=True)
    cells = ids.reshape(-1, 4)
    faces = cells[:, list(combinations(range(4), 3))].reshape(-1, 3)
    unique, counts = np.unique(np.sort(faces), axis=0, return_counts=True)
    surface = {tuple(f): 0 for f in unique[counts == 1]}
    return Mesh(points * [3 / n, 3 / n, 2 / m], cells, surface)


def moment(powers):
    """Volume average of a barycentric monomial in a tetrahedron."""
    return 6 * np.prod([factorial(p) for p in powers]) / factorial(3 + sum(powers))


def matrices(solver):
    """Assemble exact P2 integrals with vertex hats and shared edge bubbles 4 Li Lj."""
    cells = solver.mesh.cells
    edges, ids = np.unique(np.sort(cells[:, EDGES].reshape(-1, 2)), axis=0, return_inverse=True)
    nodes = np.column_stack((cells, len(solver.mesh.points) + ids.reshape(-1, 6)))
    unit = np.eye(4, dtype=int)
    powers = np.vstack((unit, unit[EDGES].sum(axis=1)))
    scales = np.repeat([1, 4], [4, 6])
    ref = np.array([[moment(a + b) for b in powers] for a in powers])
    mass = ref * np.outer(scales, scales)
    # Represent each derivative as a linear combination of the four barycentric coordinates.
    deriv = np.zeros((10, 4, 4))
    deriv[:4] = unit[:, :, None]
    for k, (i, j) in enumerate(EDGES, 4):
        deriv[k, i, j] = deriv[k, j, i] = 4
    weights = np.einsum("aij,jk,blk->ilab", deriv, ref[:4, :4], deriv)
    gram = solver.grad @ solver.grad.transpose(0, 2, 1)
    stiffness = (gram.reshape(-1, 16) @ weights.reshape(16, 100)).reshape(-1, 10, 10)
    size = len(solver.mesh.points) + len(edges)
    vol = solver.volume[:, None, None]
    return edges, _blocks(nodes, vol * stiffness, size), _blocks(nodes, vol * mass, size)


def modes(k, m, ids):
    """Compute six nonconstant rigid modes with the given degrees of freedom."""
    a, b = (matrix[ids][:, ids] for matrix in (k, m))
    start = np.random.default_rng(42).standard_normal(len(ids))
    lam, u = eigsh(a, M=b, sigma=-.01, k=7, v0=start)
    if abs(lam[0]) > 1e-7 or lam[1] < 1e-8:
        raise ValueError("Expected one constant mode")
    return lam[1:], u[:, 1:]


def ranking(k, m, lam, fields):
    """Rank quadratic edge corrections by the predicted relative eigenvalue reduction."""
    n = len(fields)
    residual = k[n:, :n] @ fields - (m[n:, :n] @ fields) * lam
    pivot = k.diagonal()[n:, None] - m.diagonal()[n:, None] * lam
    if np.any(pivot <= 0):
        raise ValueError("Edge modes overlap the target band. Refine the base mesh")
    score = (residual**2 / (pivot * lam)).sum(axis=1)
    return np.argsort(-score, kind="stable")


def evaluate(mesh):
    """Compare adaptive, longest and random edge sets at one extra unknown per vertex."""
    model = AcousticDG(mesh)
    edges, k, m = matrices(model)
    n = len(mesh.points)
    vertices = np.arange(n)
    lam, fields = modes(k, m, vertices)
    lengths = np.linalg.norm(mesh.points[edges[:, 1]] - mesh.points[edges[:, 0]], axis=1)
    choices = {"residual": ranking(k, m, lam, fields),
               "longest": np.argsort(-lengths, kind="stable"),
               "random": np.random.default_rng(42).permutation(len(edges))}
    yield "linear", n, C * np.sqrt(lam) / (2 * np.pi)
    for name, order in choices.items():
        ids = np.r_[vertices, n + np.sort(order[:n])]
        values, _ = modes(k, m, ids)
        yield name, len(ids), C * np.sqrt(values) / (2 * np.pi)
    values, _ = modes(k, m, np.arange(k.shape[0]))
    yield "quadratic", k.shape[0], C * np.sqrt(values) / (2 * np.pi)
    yield "dg", model.ndof, model.modes(6)[0]


def check(angle, step):
    """Compare identical boundary triangles across all approximation spaces."""
    if angle == 0:
        yield "exact", exact_mesh(step)
    scene, rotation = prism(angle)
    seed = [.3, .48, .42] @ rotation
    for name, passes, snap in (("cut", 0, False), ("snap", 0, True), ("refined", 3, True)):
        yield name, cut_mesh(scene, step**3 / 6, seed, 50000, edge_layers=True,
                             crease_passes=passes, snap_creases=snap)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--angles", type=float, nargs="+", default=[0, 17, 33, 45, 73])
    args = parser.parse_args()
    with args.output.open("w") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["angle_deg", "step_m", "geometry", "cells", "method", "dof", "mae_pct",
                         *[f"f{i}_hz" for i in range(1, 7)]])
        for angle in args.angles:
            for step in (.5, .375, .25):
                for geometry, mesh in check(angle, step):
                    for method, size, freq in evaluate(mesh):
                        error = 100 * np.mean(abs(freq / target() - 1))
                        writer.writerow([angle, step, geometry, len(mesh.cells), method, size,
                                         round(error, 6), *np.round(freq, 4)])
                        stream.flush()
