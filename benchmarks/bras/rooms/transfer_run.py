"""Generate ten relative room spectra for the transfer function comparison."""
import argparse
import json
from pathlib import Path

import numpy as np

from benchmarks.bras.rooms.room_curves import TABLE, apply_positions, chart_inputs, low_spectrum
from benchmarks.bras.rooms.room_protocol import FC, room_inputs

import auralis
from auralis.engine.conformal import subgrid_cap
from auralis.engine.dg import DGOptions


def quarter_spectrum(ir, fs):
    """Sample relative levels at quarter Hz without truncating the response."""
    n = 4 * fs * int(np.ceil(len(ir) / (4 * fs)))
    step = n // (4 * fs)
    mag = abs(np.fft.rfft(ir, n))[160 * step:801 * step:step]
    db = 20 * np.log10(np.maximum(mag, 1e-20))
    return db - db.mean()


def generate(sofa, output, ppw, layout, workers, step=None, aligned=False, control=False,
             wall=None, quarter=False, room="CR2", initial=False):
    """Save mean-free dB levels from 40 to 200 Hz, ordered by source then microphone."""
    import h5py

    spectrum = quarter_spectrum if quarter else low_spectrum
    if room != "CR2" and (step is not None or control or layout == "woofer"):
        raise ValueError("The modal, crossover and woofer checks require CR2")
    if initial and room not in ("CR3", "CR4"):
        raise ValueError("Initial materials require CR3 or CR4")
    base, man, _ = chart_inputs(room) if room in TABLE else room_inputs(room)
    materials = "table" if room in TABLE else "manifest"
    if initial:
        path = base / f"{room.lower()}_dodecahedron_initial31_dir.json"
        man["materials"] = json.loads(path.read_text())["materials"]
        man["engine"]["infer_materials"] = False
        materials = "initial"
    with h5py.File(sofa) as src:
        if room != "CR2":
            check = {"pairs": [dict(pair) for pair in man["pairs"]]}
            apply_positions(check, src)
            for pair, measured in zip(man["pairs"], check["pairs"]):
                for key in ("source", "receiver"):
                    if not np.allclose(pair[key], measured[key], rtol=0, atol=.001):
                        raise ValueError(f"{room} SOFA mismatch at {pair['label']}")
        if layout != "table":
            apply_positions(man, src)
        fs = int(np.asarray(src["Data.SamplingRate"]).flat[0])
        ir = src["Data.IR"]
        if ir.shape[:3] != (1, 5, 2):
            raise ValueError("Expected ten BRAS positions")
        reference = [spectrum(ir[0, r, s].astype(float), fs)
                     for s in range(2) for r in range(5)]
    dg = None
    engine = {"fdtd_ppw": ppw, "fdtd_wall_frame": aligned}
    if wall:
        if step is not None or control or aligned:
            raise ValueError("Choose only one wall or solver experiment")
        engine.update(fdtd_conformal_aniso=wall in ("aniso", "both"),
                      fdtd_wall_order4=wall in ("fourth", "both"))
    if control:
        if step is not None or ppw != 9. or aligned:
            raise ValueError("The crossover control requires the default FDTD grid")
        ppw = 9 * 710 / 250
        engine = {"fdtd_fcross": 250., "fdtd_ppw": ppw}
    if step is not None:
        if aligned:
            raise ValueError("Wall alignment applies only to FDTD")
        if not np.isfinite(step) or step <= 0 or ppw != 9.:
            raise ValueError("Choose either a positive element step or an FDTD resolution")
        engine = {"fdtd_fcross": 250.}
        dg = DGOptions(step**3 / 6, modes=1400, refinements=0, max_cells=240000,
                       cut_cells=True, project_walls=True, continuous=True, blend_mass=True,
                       split_walls=True, edge_layers=True, match_wall_planes=True, cuda_modes=True)
    sim = auralis.Simulation.from_manifest(man, base_dir=str(base), engine=engine)
    if layout == "woofer":
        for source in sim.sources:
            source.position_low = np.array([*source.position[:2], .462])
    results = sim.run(progress=False, keep_bake_results=True, pair_workers=workers, dg=dg)
    if results.meta["wave_failed"]:
        raise RuntimeError(results.meta["wave_failed"])
    levels = {}
    for pair in results:
        b = pair.bake_result
        expected = (250 if control else FC[room], 2) if dg is None else (250, 4)
        if (pair.transition_hz, b.stats.get("fdtd_engine")) != expected:
            raise RuntimeError("Unexpected transition frequency or wave solver")
        levels[f"{pair.source}-{pair.receiver}"] = spectrum(b.ambi[:, 0].astype(float), b.fs)
    names = [f"LS{s}-MP{r}" for s in (1, 2) for r in range(1, 6)]
    if set(levels) != set(names):
        raise ValueError("Missing or unexpected pairs")
    resolution = {"ppw": ppw} if dg is None else {"step": step}
    np.savez(output, subgrid_cap=subgrid_cap(), room=room, materials=materials, fc=expected[0],
             layout=layout, aligned=aligned, control=control,
             wall=wall or "", **resolution, pairs=names,
             hz=np.linspace(40, 200, 641 if quarter else 161),
             auralis=np.stack([levels[k] for k in names]), bras=np.stack(reference))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("sofa", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--wall", choices=("aniso", "fourth", "both"))
    parser.add_argument("--quarter", action="store_true", help="use 0.25 Hz spacing")
    parser.add_argument("--room", choices=("CR2", "CR3", "CR4"), default="CR2")
    parser.add_argument("--initial", action="store_true")
    parser.add_argument("--control", action="store_true")
    parser.add_argument("--aligned", action="store_true")
    parser.add_argument("--step", type=float, help="continuous element step in metres")
    parser.add_argument("--ppw", type=float, default=9.)
    parser.add_argument("--layout", choices=("table", "sofa", "woofer"), default="table")
    parser.add_argument("--workers", type=int, default=5)
    generate(**vars(parser.parse_args()))
