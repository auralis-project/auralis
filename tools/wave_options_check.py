"""Measure rotated box decay, narrow aperture conductance and CR1 coupling."""
import argparse
import csv
import json
from pathlib import Path
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "tools"))

import auralis  # noqa: E402
from auralis.engine import fdtd, subcell  # noqa: E402
from auralis.engine.geometry import make_shoebox, add_box  # noqa: E402


def rotation():
    """T20 in seconds at four rotations and two resolutions."""
    import oblique_wall_check as w
    w.CONF["wall_frame"] = dict(wall_frame=True)
    for dx in (.0424, .0212):
        for angle in (0, 15, 30, 45):
            w.decay_case(dx, angle, ["default", "aniso", "wall_frame"])


def grazing():
    """Compare absorbed power to a spherical wave at 73 to 82 degrees incidence."""
    import oblique_wall_check as w
    psi = 30
    wall, _, _ = w.plane_scene(psi, 12.)
    aligned = psi + np.degrees(fdtd.wall_frame_angle(wall))
    for dx in (.0424, .0212):
        for angle, variants in ((psi, ["default", "aniso"]), (aligned, ["aniso"])):
            w.absorb_case(dx, float(angle), variants, .032, u_src=.3, rad_in=1., rad=2.)


def slots():
    """Compare local flux with a fine solve of the entire channel box."""
    for gap in (.02, .04, .06):
        sc = make_shoebox((2.2, .8, .8))
        y = (.8 - gap) / 2
        for offset in (0, y + gap):
            sc = add_box(sc, (.2, y, .8), (1, offset, 0), "plaster")
        vox = fdtd.voxelize(sc, .1, [.5, .4, .4])
        for method, opts in (("default", {}), ("local", {"refine": True}),
                             ("fine", {"h_target": .1 / 36})):
            start = time.perf_counter()
            _, _, stats = subcell.open_pockets(sc, vox, **opts)
            st = stats["opened"][0]
            print(json.dumps(dict(gap=gap, method=method, seconds=time.perf_counter()-start,
                                  factor=st["F"], flux=st["w"], balance=st["flux_balance"])))


def coupling(refine, max_cells):
    """CR1 with a 4.1 degree opening, four pairs at the automatic crossover."""
    base = ROOT / "BRAS/CR1"
    path = base / "cr1_door1_dodecahedron_fitted31_dir.json"
    with (base / "reference_run/cr1_door1_fitted/report.csv").open() as stream:
        measured = {(r["paire"], r["bande"]): r for r in csv.DictReader(stream)}
    sim = auralis.Simulation.from_manifest(str(path), engine={
        "fdtd_refine_openings": refine, "fdtd_refine_max_cells": max_cells})
    res = sim.run(progress=False)
    if res.meta["wave_failed"]:
        raise RuntimeError(res.meta["wave_failed"])
    for p in res:
        for i, band in enumerate(("125", "250")):
            pair = f"{p.source}-{p.receiver}"
            ref = measured[pair, band]
            print(json.dumps(dict(pair=pair, refine=refine, band=band, fc=p.transition_hz,
                                  C50=p["C50"][i], T30=p["T30"][i], C50_ref=float(ref["C50_ref"]),
                                  T30_ref=float(ref["T30_ref"]))))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", choices=["rotation", "grazing", "slots", "coupling"])
    parser.add_argument("--refine", action="store_true")
    parser.add_argument("--max-cells", type=int, default=120_000_000)
    args = parser.parse_args()
    if args.case == "coupling":
        coupling(args.refine, args.max_cells)
    else:
        {"rotation": rotation, "grazing": grazing, "slots": slots}[args.case]()
