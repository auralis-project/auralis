"""Compare continuous P1 interpolation weights at fixed BRAS ports across panel meshes."""
import argparse
import csv
from collections import defaultdict
from pathlib import Path

import numpy as np

from benchmarks import ROOT
from benchmarks.validation.mesh.wall_coverage import STEPS

import auralis
from auralis.engine.dg import AcousticDG
from auralis.engine.dg_cut import cut_mesh
from auralis.engine.pipeline import low_band_setup, wave_probes
from auralis.engine.project import build_scene
from auralis.engine.reflection import invert_paris


def weights(model, ports):
    """Key continuous weights by position in metres, rejecting ambiguous wall traces."""
    points = model.mesh.points
    nodes = model.mesh.cells.ravel()
    _, inverse, counts = np.unique(points, axis=0, return_inverse=True, return_counts=True)
    copies = counts[inverse.ravel()]
    rows = model.taps(list(ports.values()))
    result = {}
    for i, (name, position) in enumerate(ports.items()):
        row = rows.getrow(i)
        stencil = defaultdict(float)
        for node, value in zip(nodes[row.indices], row.data):
            if copies[node] != 1:
                raise ValueError(f"Ambiguous vertex at {name}")
            stencil[tuple(points[node])] += value
        w = np.array(list(stencil.values()))
        np.testing.assert_allclose(w.sum(), 1., atol=1e-10, rtol=0)
        np.testing.assert_allclose(w @ np.array(list(stencil)), position, atol=1e-9, rtol=0)
        result[name] = dict(stencil)
    return result


def compare(before, after):
    """Return the L1 distance and change in the second moment in square metres."""
    keys = sorted(before.keys() | after.keys())
    delta = np.array([after.get(k, 0.) - before.get(k, 0.) for k in keys])
    x = np.asarray(keys) - keys[0]
    return np.abs(delta).sum(), np.linalg.norm(x.T @ (delta[:, None] * x), ord=2)


def evaluate(room):
    """Compare every load and observation with its unrefined counterpart."""
    path = ROOT / "BRAS" / room
    settings = {"fdtd_fcross": 60, "fdtd_source_directivity": False, "fdtd_ppw": 9.}
    sim = auralis.Simulation.from_manifest(
        str(path / f"{room.lower()}_dodecahedron_fitted31_dir_omni.json"), engine=settings)
    scene = build_scene(sim.manifest(), "")
    c, _, fc = low_band_setup(scene, sim.config)
    sources = [s.engine_def() for s in sim.sources]
    ports = {s.name: s.position if s.position_low is None else s.position_low for s in sources}
    seed = ports[sources[0].name]
    for receiver in sim.receivers:
        probes = wave_probes(receiver.engine_def(), sim.config, fc, c)
        for i, point in enumerate(probes):
            ports[f"{receiver.name}.{i}"] = point
    beta = [invert_paris(x) for x in scene.absorption[:, 0]]
    for level in range(4):
        mesh = cut_mesh(scene, (.75 * STEPS[room])**3 / 6, seed, 120000,
                        project_walls=True, match_wall_planes=True, edge_layers=True,
                        split_walls=True, snap_creases=True, panel_passes=level)
        current = weights(AcousticDG(mesh, beta, c, blend_mass=True), ports)
        if level == 0:
            baseline = current
            continue
        for name in ports:
            change, moment = compare(baseline[name], current[name])
            yield [room, level, name, len(mesh.cells), change, moment]


def unchanged(rows, responses):
    """Compare spectra only where both the load and all receiver weights stay fixed."""
    for room in STEPS:
        for level in range(1, 4):
            grid = [r for r in rows if r["room"] == room and int(r["passes"]) == level]
            ports = {r["port"]: float(r["weight_l1"]) for r in grid}
            sources = ["LS1", "LS2"]
            receivers = [f"MP{i}" for i in range(1, 6)]
            expected = {f"{r}.{i}" for r in receivers for i in range(3)}
            if len(grid) != len(ports) or ports.keys() != expected.union(sources):
                raise ValueError("Missing, duplicate or unexpected probe")
            pairs = {f"{s}-{r}" for s in sources for r in receivers
                     if ports[s] == 0 and all(ports[f"{r}.{i}"] == 0 for i in range(3))}
            if not pairs:
                raise ValueError("No unchanged pairs")
            shifts = []
            for loss in ("plane", "uniform"):
                selected = [r for r in responses if r["room"] == room and r["loss"] == loss
                            and int(r["passes"]) == level and r["pair"] in pairs]
                if len(selected) != len(pairs) or {r["pair"] for r in selected} != pairs:
                    raise ValueError("Incomplete spectra for unchanged probes")
                shifts.append(round(np.mean([float(r["shift_db"]) for r in selected]), 6))
            yield [room, level, len(pairs), *shifts]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--responses", type=Path)
    args = parser.parse_args()
    with args.output.open("w") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["room", "passes", "port", "cells", "weight_l1", "moment_m2"])
        for room in STEPS:
            writer.writerows(evaluate(room))
            stream.flush()
    if args.responses:
        with args.output.open() as probes, args.responses.open() as spectra:
            for row in unchanged(list(csv.DictReader(probes)), list(csv.DictReader(spectra))):
                print(*row)
