"""Compare the hybrid wave solvers on all ten room positions at a common crossover."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np

import auralis
from auralis.engine.dg import DGOptions


def relative_level(ir, fs, upper=100):
    """Mean-free pressure level in dB on integer frequencies from 40 to upper Hz."""
    n = int(np.ceil(len(ir) / fs))
    mag = abs(np.fft.rfft(ir, n * fs))[40*n:(upper+1)*n:n]
    db = 20 * np.log10(np.maximum(mag, 1e-20))
    return db - db.mean()


def references(sofa, upper=100):
    """Return all ten low frequency microphone spectra from the BRAS SOFA file."""
    import h5py
    with h5py.File(sofa) as src:
        fs = int(np.asarray(src["Data.SamplingRate"]).flat[0])
        ir = src["Data.IR"]
        if ir.shape[:3] != (1, 5, 2):
            raise ValueError(f"Expected ten BRAS positions, got {ir.shape}")
        return {f"LS{s+1}-MP{r+1}": relative_level(ir[0, r, s].astype(float), fs, upper)
                for s in range(2) for r in range(5)}


def check(sofa=None, room="CR2", cut=False, fdtd_only=False, ppw=9., project=False,
          continuous=False, scale=1., blend_mass=False, modes=None, cuda_modes=False, refine=False,
          wall_filters=False, edge_layers=False, split_walls=False, edge_residual=False,
          cell_limit=120000, crease_passes=0, match_wall_planes=False, snap_creases=False,
          tip_passes=0, partial_snap=False, panel_passes=0, residual_band_hz=None, rim_passes=0,
          local_rim_radius=False, nested_dissection=False):
    if nested_dissection and (not cut or fdtd_only or continuous or cuda_modes):
        raise ValueError("--nested-dissection needs discontinuous CPU modes with --cut")
    if local_rim_radius and not rim_passes:
        raise ValueError("--local-rim-radius needs --rim-passes")
    if rim_passes and (not cut or fdtd_only):
        raise ValueError("--rim-passes needs a DG cut run")
    if residual_band_hz is not None and not (
            cut and refine and continuous and not edge_residual and not fdtd_only):
        raise ValueError("--residual-band-hz needs continuous cut volume refinement")
    if panel_passes and (not cut or fdtd_only):
        raise ValueError("--panel-passes needs a DG cut run")
    if partial_snap and not snap_creases:
        raise ValueError("--partial-snap requires --snap-creases")
    if tip_passes and not split_walls:
        raise ValueError("--tip-passes needs --split-walls")
    if snap_creases and (not cut or fdtd_only):
        raise ValueError("--snap-creases needs a DG cut run")
    if match_wall_planes and not project:
        raise ValueError("--match-wall-planes needs --project")
    if crease_passes and (not cut or fdtd_only):
        raise ValueError("--crease-passes needs a DG cut run")
    if edge_residual and not (continuous and refine and cut):
        raise ValueError("--edge-residual needs --continuous --refine --cut")
    if split_walls and (not cut or fdtd_only):
        raise ValueError("--split-walls needs a DG cut run")
    if edge_layers and (not cut or fdtd_only):
        raise ValueError("--edge-layers needs a DG cut run")
    if room != "CR2" and not cut:
        raise ValueError("CR3 and CR4 require --cut")
    fc = 60 if cut else 100
    raw = references(sofa, fc) if sofa else None
    base = Path(__file__).resolve().parents[1] / "BRAS" / room
    path = base / f"{room.lower()}_dodecahedron_fitted31_dir_omni.json"
    with (base / "reference_run/report.csv").open() as stream:
        measured = {r["paire"]: r for r in csv.DictReader(stream) if r["bande"] == "125"}
    # Four edges per wavelength at the transition and a regular tetrahedron volume.
    length = 343. / (4 * 100)
    variants = [(None, False, False, None), (0, False, False, None), (1, False, False, None),
                (1, True, False, None), (1, True, True, None), (0, False, False, length),
                (1, False, False, length)]
    cases = [(v, 9., False) for v in variants]
    cases += [(variants[0], ppw, False) for ppw in (22.5, 27.)]
    cases += [(variants[-1], 9., True)]
    if (modes is not None or cuda_modes) and (not cut or fdtd_only):
        raise ValueError("--modes and --cuda-modes require a DG cut run")
    if cut:
        spacing, default_modes = {"CR2": (.55, 42), "CR3": (1.5, 360), "CR4": (2., 820)}[room]
        modes = default_modes if modes is None else modes
        cases = [(variants[0], 9., False), (variants[1], 9., False)]
    if blend_mass and not continuous:
        raise ValueError("--blend-mass requires --continuous")
    if ((continuous or wall_filters or refine or scale != 1.)
            and (not project or not 0 < scale <= 1)):
        raise ValueError("Use --project and a spacing scale in (0, 1]")
    if project:
        if not cut or fdtd_only:
            raise ValueError("--project requires --cut and DG")
        cases = cases[1:]
    if fdtd_only:
        cases = [(variants[0], ppw, False)]
    for (level, residual, dispersive, edge), resolution, volume_residual in cases:
        settings = {"fdtd_fcross": fc, "fdtd_source_directivity": False, "fdtd_ppw": resolution}
        sim = auralis.Simulation.from_manifest(str(path), engine=settings)
        volume = .25 if edge is None else edge**3 / (6 * np.sqrt(2))
        dg = None if level is None else DGOptions(
            volume, modes=121, refinements=level, preserve_surface=True, residual_modes=residual,
            dispersive_walls=dispersive, surface_edge=edge, volume_residual=volume_residual)
        if cut and level is not None:
            dispersive = wall_filters
            level = int(refine)
            volume_residual = refine and not edge_residual
            dg = DGOptions((spacing * scale)**3 / 6, modes=modes, refinements=level,
                           volume_residual=volume_residual, dispersive_walls=dispersive,
                           max_cells=cell_limit, cut_cells=True, project_walls=project,
                           edge_residual=edge_residual, fraction=1. if edge_residual else .5,
                           continuous=continuous, blend_mass=blend_mass, cuda_modes=cuda_modes,
                           edge_layers=edge_layers, split_walls=split_walls,
                           crease_passes=crease_passes, match_wall_planes=match_wall_planes,
                           snap_creases=snap_creases, tip_passes=tip_passes,
                           partial_snap=partial_snap, panel_passes=panel_passes,
                           residual_band_hz=residual_band_hz, rim_passes=rim_passes,
                           local_rim_radius=local_rim_radius, nested_dissection=nested_dissection)
        result = sim.run(progress=False, dg=dg, pair_workers=5, keep_bake_results=True)
        if result.meta["wave_failed"] or len(result) != len(measured):
            raise RuntimeError("Incomplete wave simulation")
        errors, spectra, seen = [], [], set()
        for pair in result:
            if pair.transition_hz != fc:
                raise RuntimeError("Unexpected transition frequency")
            engine = pair.bake_result.stats.get("fdtd_engine")
            if dg is not None and engine != (4 if dg.continuous else 3):
                raise RuntimeError("Unexpected wave solver")
            name = f"{pair.source}-{pair.receiver}"
            if name in seen:
                raise RuntimeError(f"Duplicate BRAS pair {name}")
            seen.add(name)
            ref = measured[name]
            if raw is not None:
                db = relative_level(pair.solver_omni["wave"], pair.fs, fc)
                spectra.append(np.mean(abs(db - raw[name])))
            keys = ("T30", "EDT", "C50", "Ts")
            errors.append([pair["Ts_ms" if key == "Ts" else key][0] - float(ref[key + "_ref"])
                           for key in keys])
        if seen != set(measured) or (raw is not None and seen != set(raw)):
            raise RuntimeError("Incomplete BRAS pair coverage")
        mae = np.mean(np.abs(errors), axis=0)
        if not np.isfinite(mae).all():
            raise ValueError("Invalid low octave")
        spectrum = float(np.mean(spectra)) if spectra else None
        if spectrum is not None and not np.isfinite(spectrum):
            raise ValueError("Invalid wave spectrum")
        print(json.dumps(dict(room=room, cut=cut and dg is not None, fc=fc, project=project,
                              continuous=continuous, scale=scale, blend_mass=blend_mass,
                              modes=dg.modes if dg else None, cuda_modes=cuda_modes,
                              edge_layers=edge_layers, split_walls=split_walls,
                              crease_passes=crease_passes, wave_mae_db=spectrum,
                              match_wall_planes=match_wall_planes, snap_creases=snap_creases,
                              **({"partial_snap": True} if partial_snap else {}),
                              **({"panel_passes": panel_passes} if panel_passes else {}),
                              **({"rim_passes": rim_passes} if rim_passes else {}),
                              **({"local_rim_radius": True} if local_rim_radius else {}),
                              **({"nested_dissection": True} if nested_dissection else {}),
                              **({"residual_band_hz": residual_band_hz} if residual_band_hz
                                 is not None else {}),
                              tip_passes=tip_passes, surface_edge=edge, fdtd_ppw=resolution,
                              volume_residual=volume_residual, edge_residual=edge_residual,
                              level=level, residual=residual, dispersive=dispersive,
                              cells=result[0].bake_result.stats["fdtd_cells"],
                              wave_s=result.meta["wave_precompute_s"], mae=dict(zip(keys, mae)))),
              flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sofa", type=Path)
    parser.add_argument("--room", choices=("CR2", "CR3", "CR4"), default="CR2")
    parser.add_argument("--continuous", action="store_true")
    parser.add_argument("--blend-mass", action="store_true")
    parser.add_argument("--cuda-modes", action="store_true")
    parser.add_argument("--wall-filters", action="store_true")
    parser.add_argument("--edge-residual", action="store_true")
    parser.add_argument("--residual-band-hz", type=float)
    parser.add_argument("--cell-limit", type=int, default=120000)
    parser.add_argument("--match-wall-planes", action="store_true")
    parser.add_argument("--tip-passes", type=int, default=0)
    parser.add_argument("--partial-snap", action="store_true")
    parser.add_argument("--panel-passes", type=int, choices=range(4), default=0)
    parser.add_argument("--rim-passes", type=int, choices=range(7), default=0)
    parser.add_argument("--local-rim-radius", action="store_true")
    parser.add_argument("--nested-dissection", action="store_true")
    parser.add_argument("--snap-creases", action="store_true")
    parser.add_argument("--crease-passes", type=int, default=0)
    parser.add_argument("--split-walls", action="store_true")
    parser.add_argument("--edge-layers", action="store_true")
    parser.add_argument("--refine", action="store_true")
    parser.add_argument("--modes", type=int)
    parser.add_argument("--scale", type=float, default=1.)
    parser.add_argument("--project", action="store_true")
    parser.add_argument("--cut", action="store_true")
    parser.add_argument("--fdtd-only", action="store_true")
    parser.add_argument("--ppw", type=float, default=9., help="resolution for --fdtd-only")
    check(**vars(parser.parse_args()))
