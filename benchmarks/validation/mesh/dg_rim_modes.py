"""Compare continuous and discontinuous pressure on identical thin partition meshes."""
import argparse
import csv
from pathlib import Path
from time import perf_counter

import numpy as np

from benchmarks.validation.mesh.partition_check import C
from benchmarks.validation.mesh.wall_projection_check import partition
from auralis.engine.dg import AcousticDG
from auralis.engine.dg_cut import cut_mesh


def compare_orders(mesh, frame, reverse):
    """Time full DG bases and check damped pressure for six source and receiver pairs."""
    sources = np.array([[.9, 1., .8], [3.1, 1.2, 1.]]) @ frame
    receivers = np.array([[1.1, 1.7, 1.], [2., 2.7, .9], [2.8, .9, 1.2]]) @ frame
    times, hz, ir = {}, {}, {}
    for nested in (reverse, not reverse):
        model = AcousticDG(mesh, .02)
        start = perf_counter()
        basis = model.basis(3, nested_dissection=nested)
        times[nested] = round(perf_counter() - start, 6)
        hz[nested] = C * np.sqrt(basis[0][1:]) / (2 * np.pi)
        ir[nested] = model.impulse(sources, receivers, 2000, .5, basis)
    delta = np.linalg.norm(ir[True] - ir[False]) / np.linalg.norm(ir[False])
    if not np.isfinite(delta) or delta > 1e-6:
        raise ValueError(f"Relative pressure error {delta}")
    np.testing.assert_allclose(hz[False], hz[True], rtol=1e-7)
    return [times[False], times[True], np.max(abs(hz[True] - hz[False])), delta]


def check(angle, step, compare=False):
    """Return frequencies in Hz and basis times in seconds with consistent mass."""
    scene = partition(.02)
    c, s = np.cos(np.radians(angle)), np.sin(np.radians(angle))
    frame = np.array([[c, s, 0], [-s, c, 0], [0, 0, 1]])
    scene.tri_verts = (scene.tri_verts @ frame).astype(np.float32)
    for rule in ("initial", "common", "local"):
        mesh = cut_mesh(scene, step**3 / 6, [1, 1, 1] @ frame, 120000, edge_layers=True,
                        split_walls=True, rim_passes=0 if rule == "initial" else 3,
                        local_rim_radius=rule == "local")
        row = [angle, step, rule, len(mesh.cells), len(mesh.points)]
        if compare:
            yield row + compare_orders(mesh, frame, (step < .4) != (rule == "common"))
            continue
        model = AcousticDG(mesh)
        for continuous in (True, False):
            start = perf_counter()
            values, _ = model.basis(3, continuous=continuous)
            elapsed = perf_counter() - start
            hz = C * np.sqrt(values[1]) / (2 * np.pi)
            if not np.isfinite(hz) or hz <= 0:
                raise ValueError("Invalid partition frequency")
            row.extend([round(hz, 7), round(elapsed, 6)])
        yield row


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--angles", nargs="+", type=float, default=[0, 17, 33, 45, 73])
    parser.add_argument("--steps", nargs="+", type=float, default=[.48, .35])
    parser.add_argument("--compare-orders", action="store_true")
    args = parser.parse_args()
    with args.output.open("w") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        columns = (["default_s", "nested_s", "max_delta_hz", "relative_pressure"]
                   if args.compare_orders else ["continuous_hz", "continuous_s", "dg_hz", "dg_s"])
        writer.writerow(["angle_deg", "step_m", "rule", "cells", "nodes", *columns])
        for angle in args.angles:
            for step in args.steps:
                for row in check(angle, step, args.compare_orders):
                    writer.writerow(row)
                    stream.flush()
