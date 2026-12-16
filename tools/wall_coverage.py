"""Account for every square metre of BRAS wall projection by material and failure mode."""
import argparse
import csv
from pathlib import Path

import numpy as np

import auralis
from auralis.engine.dg_cut import cut_mesh
from auralis.engine.project import build_scene

STEPS = {"CR2": .55, "CR3": 1.5, "CR4": 2.}


def coverage(room, passes, panel_passes=0):
    """Return areas in m² on the full projection control grid at 75% spacing."""
    root = Path(__file__).resolve().parents[1]
    path = root / "BRAS" / room / f"{room.lower()}_dodecahedron_fitted31_dir_omni.json"
    sim = auralis.Simulation.from_manifest(str(path))
    scene = build_scene(sim.manifest(), "")
    report = {}
    mesh = cut_mesh(scene, (.75 * STEPS[room])**3 / 6, sim.sources[0].position, 120000,
                    project_walls=True, match_wall_planes=True, edge_layers=True,
                    split_walls=True, crease_passes=passes, snap_creases=True, wall_report=report,
                    panel_passes=panel_passes)
    print(room, "cells", len(mesh.cells), "nodes", len(mesh.points))
    _, tags, weights = mesh.patches
    before = np.bincount(scene.tri_mat, scene.triangle_areas(), minlength=scene.n_mats)
    after = np.bincount(tags, weights, minlength=scene.n_mats)
    np.testing.assert_allclose(sum(report.values()), before, rtol=2e-6, atol=1e-8)
    mapped = report["matched"] + report["no_plane"] + report["distant_plane"]
    np.testing.assert_allclose(mapped, after, rtol=1e-10, atol=1e-10)
    for i, material in enumerate(scene.mat_names):
        extra = [panel_passes, len(mesh.cells), len(mesh.points)] if panel_passes else []
        yield [room, passes, *extra, material, *(round(v[i], 6) for v in report.values())]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--rooms", nargs="+", choices=list(STEPS), default=list(STEPS))
    parser.add_argument("--panel-passes", type=int, choices=range(4), default=0)
    parser.add_argument("--creases", type=int, nargs="+", choices=range(4), default=[0, 3])
    args = parser.parse_args()
    with args.output.open("w") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        extra = ["panels", "cells", "nodes"] if args.panel_passes else []
        writer.writerow(["room", "passes", *extra, "material", "no_air", "no_face", "no_plane",
                         "distant_plane", "matched"])
        for room in args.rooms:
            for passes in args.creases:
                writer.writerows(coverage(room, passes, args.panel_passes))
                stream.flush()
