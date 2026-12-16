"""Separate modal and wall projection changes on the BRAS panel meshes."""
import argparse
import csv
from pathlib import Path
from unittest.mock import patch

import numpy as np

from benchmarks import ROOT
from benchmarks.validation.mesh.dg_room_check import references, relative_level
from benchmarks.validation.mesh.partial_rooms import MODES
from benchmarks.validation.mesh.wall_coverage import STEPS

import auralis
from auralis.engine.dg import AcousticDG, DGOptions
from auralis.engine.dg_cut import cut_mesh
from auralis.engine.pipeline import _omni_low, low_band_setup
from auralis.engine.project import build_scene
from auralis.engine.reflection import invert_paris


def uniform_loss(state, rate):
    """Replace the modal velocity block by one diagonal decay rate in inverse seconds."""
    n = len(state) // 2
    if state.shape != (2 * n, 2 * n) or not np.isfinite(rate) or rate <= 0:
        raise ValueError("Expected a second-order system and positive damping")
    result = state.copy()
    result[n:, n:] = -rate * np.eye(n)
    return result


def spectra(options, scene, sources, receivers, cfg, model, basis, state):
    """Reuse the actual probe, propagation and source filters with fixed dynamics."""
    class Prepared(DGOptions):
        def solve(self, *args, **kwargs):
            return model, basis

    with patch.object(model, "_dynamics", lambda *args, **kwargs: state):
        low = Prepared(**vars(options)).low_bands(scene, sources, receivers, cfg)
    levels = {}
    for source, (bands, error) in low.items():
        if error is not None:
            raise RuntimeError(error)
        for receiver, (ir, info, fc) in bands.items():
            if fc != 60 or info.engine != "fem":
                raise ValueError("Unexpected wave setup")
            levels[f"{source}-{receiver}"] = relative_level(_omni_low(ir, len(ir)), cfg.fs, 60)
    return levels


def controls(scene, options, seed, c, rate):
    """Solve once per mesh and compare matched, uniform and nearest-face damping."""
    model, basis = options.solve(scene, c, seed=seed)
    values, fields = basis
    n = len(values)
    state = model._dynamics(basis, cuda=True)
    if rate is None:
        rate = -np.trace(state[n:, n:]) / n
    yield "plane", model, basis, state, rate
    yield "uniform", model, basis, uniform_loss(state, rate), rate
    mesh = cut_mesh(scene, options.max_volume, seed, options.max_cells, edge_layers=True,
                    split_walls=True, snap_creases=True, project_walls=True,
                    panel_passes=options.panel_passes)
    np.testing.assert_array_equal(mesh.points, model.mesh.points)
    np.testing.assert_array_equal(mesh.cells, model.mesh.cells)
    beta = [invert_paris(x) for x in scene.absorption[:, 0]]
    nearest = AcousticDG(mesh, beta, c, blend_mass=True)
    for solver in (model, nearest):
        area = np.bincount(solver.tags, solver.wall_area, minlength=scene.n_mats)
        if solver is model:
            expected = area
        else:
            np.testing.assert_allclose(area, expected, rtol=1e-10, atol=1e-10)
    yield "nearest", nearest, (values, fields), nearest._dynamics(basis, cuda=True), rate


def run(room, sofa, output):
    """Save paired errors and rigid modal diagnostics for all four refinement levels."""
    path = ROOT / "BRAS" / room
    settings = {"fdtd_fcross": 60, "fdtd_source_directivity": False, "fdtd_ppw": 9.}
    sim = auralis.Simulation.from_manifest(
        str(path / f"{room.lower()}_dodecahedron_fitted31_dir_omni.json"), engine=settings)
    scene = build_scene(sim.manifest(), "")
    cfg = sim.config
    sources = [s.engine_def() for s in sim.sources]
    receivers = [r.engine_def() for r in sim.receivers]
    c, _, _ = low_band_setup(scene, cfg)
    ref = references(sofa, 60)
    seed = sources[0].position_low
    if seed is None:
        seed = sources[0].position
    rate = None
    initial = {}
    with output.open("w") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["room", "passes", "loss", "pair", "mae_db", "shift_db", "wall_db"])
        for level in range(4):
            opts = DGOptions((.75 * STEPS[room])**3 / 6, modes=MODES[room], refinements=0,
                             max_cells=120000, continuous=True, cut_cells=True, blend_mass=True,
                             project_walls=True, match_wall_planes=True, edge_layers=True,
                             snap_creases=True, split_walls=True, cuda_modes=True,
                             panel_passes=level)
            for kind, model, basis, state, rate in controls(scene, opts, seed, c, rate):
                db = spectra(opts, scene, sources, receivers, cfg, model, basis, state)
                if db.keys() != ref.keys() or not np.isfinite(list(db.values())).all():
                    raise ValueError("Invalid pair coverage or nonfinite spectrum")
                if kind == "plane":
                    plane = db
                    hz = c * np.sqrt(basis[0]) / (2 * np.pi)
                    if level == 0:
                        baseline = hz
                    band = (baseline >= 40) & (baseline <= 60)
                    if not band.any():
                        raise ValueError("No baseline modes in the comparison band")
                    print("MODES", room, level, len(model.volume), model.volume.sum(), rate,
                          int(band.sum()), np.mean(abs(hz[band] - baseline[band])),
                          np.mean(-state.diagonal()[len(hz):][band]), flush=True)
                if not level:
                    initial[kind] = db
                for pair in sorted(ref):
                    scores = [np.mean(abs(db[pair] - other[pair]))
                              for other in (ref, initial[kind], plane)]
                    writer.writerow([room, level, kind, pair, *np.round(scores, 8)])
                stream.flush()
                del model, basis, state


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("room", choices=list(MODES))
    parser.add_argument("sofa", type=Path)
    parser.add_argument("output", type=Path)
    run(**vars(parser.parse_args()))
