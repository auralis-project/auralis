"""Track rigid modes on shared tetrahedra and exchange well matched frequencies."""
import argparse
import csv
from pathlib import Path

import numpy as np

from benchmarks import ROOT
from benchmarks.validation.mesh.panel_response import spectra, uniform_loss
from benchmarks.validation.mesh.partial_rooms import MODES
from benchmarks.validation.mesh.wall_coverage import STEPS

import auralis
from auralis.engine.dg import DGOptions
from auralis.engine.pipeline import low_band_setup
from auralis.engine.project import build_scene


def shared(left, right):
    """Align cell corners by exact coordinates, allowing arbitrary node and cell order."""
    points = np.vstack([left.points, right.points])
    _, ids = np.unique(points, axis=0, return_inverse=True)
    a, b = np.split(ids.ravel(), [len(left.points)])

    def index(nodes, mesh):
        corners = nodes[mesh.cells]
        order = np.argsort(corners, axis=1)
        keys = np.take_along_axis(corners, order, axis=1)
        table = {tuple(key): i for i, key in enumerate(keys)}
        if len(table) != len(keys):
            raise ValueError("Duplicate tetrahedron")
        return table, order

    first, p = index(a, left)
    second, q = index(b, right)
    common = sorted(first.keys() & second.keys())
    if not common:
        raise ValueError("No common cells")
    i = np.array([first[k] for k in common])
    j = np.array([second[k] for k in common])
    return 4 * i[:, None] + p[i], 4 * j[:, None] + q[j]


def overlap(left, right, u, v, count=0):
    """Return blended mass products of globally normalized fields on common cells."""
    a, b = shared(left.mesh, right.mesh)
    i, j = a[:, 0] // 4, b[:, 0] // 4
    np.testing.assert_allclose(left.volume[i], right.volume[j], rtol=1e-8, atol=1e-12)
    # The blended P1 mass matrix is invariant to simultaneous corner permutations.
    np.testing.assert_allclose(left.mass_blocks[i], right.mass_blocks[j], atol=1e-12)
    x, y = np.zeros(u.shape[1]), np.zeros(v.shape[1])
    cross = np.zeros((len(x), len(y)))
    gram = np.zeros((count, count))
    for start in range(0, len(i), 1024):
        s = slice(start, start + 1024)
        m = left.mass_blocks[i[s]]
        f, g = u[a[s]], v[b[s]]
        x += np.einsum("ijk,ijk->k", f, m @ f)
        mg = m @ g
        y += np.einsum("ijk,ijk->k", g, mg)
        cross += f.reshape(-1, len(x)).T @ mg.reshape(-1, len(y))
        if count:
            gram += g.reshape(-1, len(y))[:, :count].T @ mg.reshape(-1, len(y))[:, :count]
    return cross, x, y, left.volume[i].sum(), gram


def fraction(products, mass, gram):
    """Return the fraction of restricted pressure energy captured by a modal span."""
    if not len(products) or mass == 0:
        return 0.
    coefficients = np.linalg.pinv(gram, rcond=1e-10, hermitian=True) @ products
    score = products @ coefficients / mass
    if not -1e-8 <= score <= 1 + 1e-8:
        raise ValueError("Invalid projected energy")
    return float(np.clip(score, 0., 1.))


def match(cross, x, y):
    """Find mutual best squared correlations with at least half the mass on each side."""
    denom = np.outer(x, y)
    mac = np.divide(cross**2, denom, out=np.zeros_like(cross), where=denom > 0)
    if not np.isfinite(mac).all() or mac.max() > 1 + 1e-8:
        raise ValueError("Invalid modal correlation")
    i = np.arange(len(x))
    j = mac.argmax(axis=1)
    scores = mac[i, j]
    keep = (mac.argmax(axis=0)[j] == i) & (scores >= .9) & (x >= .5) & (y[j] >= .5)
    return j, scores, keep


def exchange(state, other, i, j):
    """Copy the selected squared angular frequencies into a new state matrix."""
    result = state.copy()
    result[len(state) // 2 + i, i] = other[len(other) // 2 + j, j]
    return result


def run(room, output):
    """Exchange matched frequencies in both directions under fixed uniform damping."""
    path = ROOT / "BRAS" / room
    settings = {"fdtd_fcross": 60, "fdtd_source_directivity": False, "fdtd_ppw": 9.}
    sim = auralis.Simulation.from_manifest(
        str(path / f"{room.lower()}_dodecahedron_fitted31_dir_omni.json"), engine=settings)
    scene = build_scene(sim.manifest(), "")
    cfg = sim.config
    sources = [s.engine_def() for s in sim.sources]
    receivers = [r.engine_def() for r in sim.receivers]
    c, _, _ = low_band_setup(scene, cfg)
    seed = sources[0].position_low
    if seed is None:
        seed = sources[0].position

    def solve(level):
        opts = DGOptions((.75 * STEPS[room])**3 / 6, modes=MODES[room], refinements=0,
                         max_cells=120000, continuous=True, cut_cells=True, blend_mass=True,
                         project_walls=True, match_wall_planes=True, edge_layers=True,
                         snap_creases=True, split_walls=True, cuda_modes=True, panel_passes=level)
        model, basis = opts.solve(scene, c, seed=seed)
        return opts, model, basis

    old, new = solve(0), solve(3)
    a, b = [c * np.sqrt(s[2][0]) / (2 * np.pi) for s in (old, new)]
    count = np.searchsorted(b, 65., side="right")
    cross, x, y, volume, gram = overlap(old[1], new[1], old[2][1], new[2][1], count)
    np.testing.assert_allclose(gram.diagonal(), y[:count], rtol=1e-8, atol=1e-12)
    targets, scores, keep = match(cross[1:, 1:], x[1:], y[1:])
    targets += 1
    i = np.flatnonzero(keep) + 1
    j = targets[keep]
    band = (a[1:] >= 40) & (a[1:] <= 60)
    with output.with_suffix(".span.csv").open("w") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["room", "rank", "radius_hz", "modes", "fraction"])
        for k in np.flatnonzero(band) + 1:
            for radius in (.5, 2., 5.):
                ids = np.flatnonzero(abs(b - a[k]) <= radius)
                score = fraction(cross[k, ids], x[k], gram[np.ix_(ids, ids)])
                writer.writerow([room, k, radius, len(ids), round(score, 8)])
    print(room, volume, x[0], y[0], keep.sum(), band.sum(), (band & keep).sum(), flush=True)
    with output.with_suffix(".modes.csv").open("w") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["room", "rank", "candidate", "hz", "candidate_hz", "mass",
                         "candidate_mass", "mac", "exchange"])
        for k, t in enumerate(targets):
            data = [a[k + 1], b[t], x[k + 1], y[t], scores[k]]
            writer.writerow([room, k + 1, t, *np.round(data, 8), int(keep[k])])

    state = old[1]._dynamics(old[2], cuda=True)
    n = len(a)
    rate = -np.trace(state[n:, n:]) / n
    first = uniform_loss(state, rate)
    last = uniform_loss(new[1]._dynamics(new[2], cuda=True), rate)

    def render(case, system):
        opts, model, basis = case
        return spectra(opts, scene, sources, receivers, cfg, model, basis, system)

    start = render(old, first)
    end = render(new, last)
    forward = render(old, exchange(first, last, i, j))
    reverse = render(new, exchange(last, first, j, i))
    with output.with_suffix(".pairs.csv").open("w") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["room", "pair", "full_db", "forward_db", "reverse_db",
                         "forward_gap_db", "reverse_gap_db"])
        for pair in sorted(start):
            u, v, f, r = [case[pair] for case in (start, end, forward, reverse)]
            data = [np.mean(abs(z)) for z in (v - u, f - u, r - v, f - v, r - u)]
            writer.writerow([room, pair, *np.round(data, 8)])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("room", choices=list(MODES))
    parser.add_argument("output", type=Path)
    run(**vars(parser.parse_args()))
