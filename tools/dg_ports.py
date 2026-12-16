"""Measure DG source and receiver interpolation on cut BRAS meshes."""
import argparse
import csv
from pathlib import Path
from statistics import median
from time import perf_counter

import numpy as np
from scipy import sparse

import auralis
from auralis.engine.dg import AcousticDG
from auralis.engine.dg_cut import cut_mesh
from auralis.engine.project import build_scene
from auralis.engine.reflection import invert_paris


def dense(model, points):
    """Reference pressure interpolation with a row for every probe and a full cell scan."""
    origin = model.mesh.points[model.mesh.cells[:, 0]]
    out = np.zeros((len(points), model.ndof))
    for row, point in zip(out, points):
        v = np.einsum("tij,tj->ti", model.grad, point - origin)
        v[:, 0] += 1
        keep = v.min(axis=1) >= -1e-10
        if not keep.any():
            raise ValueError(f"Probe outside the tetrahedral mesh at {point}")
        row.reshape(-1, 4)[keep] = v[keep] / keep.sum()
    return sparse.csr_matrix(out)


class Reference(AcousticDG):
    """Use the original dense scans and assembly for a direct output comparison."""

    taps = dense

    def _loads(self, ports, continuous):
        loads = self.taps(np.unique(ports, axis=0)).T.toarray()
        if continuous:
            nodal = np.zeros((len(self.mesh.points), loads.shape[1]))
            np.add.at(nodal, self.mesh.cells.ravel(), loads)
            loads = nodal
        return loads


def measure(operation, repeats):
    """Time one warm operation per repetition in seconds."""
    result = operation()
    times = []
    for _ in range(repeats):
        start = perf_counter()
        result = operation()
        times.append(perf_counter() - start)
    return result, round(median(times), 7)


def setup(room):
    """Add deterministic interior points to the room sources and microphones."""
    step = {"CR2": .55, "CR3": 1.5, "CR4": 2.}[room]
    root = Path(__file__).resolve().parents[1]
    path = root / "BRAS" / room / f"{room.lower()}_dodecahedron_fitted31_dir_omni.json"
    sim = auralis.Simulation.from_manifest(str(path))
    scene = build_scene(sim.manifest(), "")
    ports = [p.engine_def().position for p in [*sim.sources, *sim.receivers]]
    mesh = cut_mesh(scene, (.75 * step)**3 / 6, ports[0], 120000, edge_layers=True,
                    split_walls=True)
    model = AcousticDG(mesh)
    rng = np.random.default_rng(42)
    extra = rng.choice(mesh.cells, size=512 - len(ports), p=model.volume / model.volume.sum())
    weights = rng.dirichlet(np.ones(4), len(extra))
    points = np.vstack((ports, np.einsum("ij,ijk->ik", weights, mesh.points[extra])))
    return mesh, points, [invert_paris(x) for x in scene.absorption[:, 0]]


def check(room, repeats):
    """Check cold and warm interpolation including sparse row construction."""
    mesh, points, _ = setup(room)
    model = AcousticDG(mesh)
    for count in (2, 5, 7, 32, 128, 512):
        probes = points[:count]
        ref, before = measure(lambda probes=probes: dense(model, probes), repeats)
        def cold(probes=probes):
            model.__dict__.pop("_probe_bounds", None)
            model.__dict__.pop("_probe_slabs", None)
            return model.taps(probes)

        _, first = measure(cold, repeats)
        got, after = measure(lambda probes=probes: model.taps(probes), repeats)
        for key in ("indptr", "indices", "data"):
            a, b = getattr(ref, key), getattr(got, key)
            assert a.dtype == b.dtype and a.tobytes() == b.tobytes()
        yield [room, len(mesh.cells), count, got.nnz, count * model.ndof * 8, before, first, after]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("room", choices=("CR2", "CR3", "CR4"))
    parser.add_argument("output", type=Path)
    parser.add_argument("--repeats", type=int, default=3)
    args = parser.parse_args()
    with args.output.open("w") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["room", "cells", "ports", "nonzeros", "dense_bytes", "dense_s",
                         "cold_s", "warm_s"])
        for row in check(args.room, args.repeats):
            writer.writerow(row)
            stream.flush()
