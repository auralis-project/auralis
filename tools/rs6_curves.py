"""Simulate both RS6 receivers with controlled source, grid and boundary settings."""
import argparse
import os
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from auralis.engine.fdtd import run_low_band

sys.path.insert(0, str(ROOT / "BRAS" / "RS6"))
import rs6_diffraction_object as body

PAIRS = ("LS3-MP2", "LS3-MP3")
GRID = ("wide_aligned", "wide_shifted")
BOUNDARY = ("wide_chamber", "wide_far", "wide_far_chamber", "wide_chamber_omni")
FAR_GRID = ("wide_far_chamber_aligned", "wide_far_chamber_shifted")
CONTROLS = BOUNDARY + FAR_GRID + ("wide_outer_chamber",)
MODES = ("rounded", "reference", "woofer", "refined", "high", "infinite", "double", "infinite_ref",
         "thick", "thick_double", "thick_ref", "thick_round",
         "wide", "wide_double", "wide_ref", "wide_round",
         "wide_direct", "wide_panel", "wide_rigid", "wide_cabinet") + GRID + CONTROLS
FS = 44100


def positions(mode):
    """Return source and microphone coordinates in metres and the wave frequency in Hz."""
    if mode not in MODES:
        raise ValueError("Unknown RS6 configuration")
    if mode in ("rounded", "thick_round", "wide_round"):
        return [2.49, 2.99, .8], [[8.51, 2.99, z] for z in (.4, .8)], 2000
    reference = mode in ("reference", "infinite_ref", "thick_ref", "wide_ref")
    dz = 0 if reference else body.R.GENELEC_WOOFER_DZ
    return [2.487, 2.985, .8 + dz], [[8.512, 2.985, z] for z in (.4, .8)], (
        3000 if mode == "refined" else 2000)


def spacing(mode, fc):
    """Return grid spacing in metres for the selected mode and wave frequency in Hz."""
    if mode in GRID:
        return body.BODY_DX / 72
    if mode in FAR_GRID:
        return body.BODY_DX / 60
    return body.C / (9 * 1.5 * fc)


def simulate(folder, mode):
    """Store 70 ms of pressure so both 40 ms window conventions can be tested."""
    src, mics, fc = positions(mode)
    directional = mode in ("wide_direct",) + GRID + CONTROLS and mode != "wide_chamber_omni"
    os.environ.update(AURALIS_FDTD_CONFORMAL="1", AURALIS_FDTD_CONFORMAL_ANISO="1",
                      RS6_PANEL="1" if mode == "wide_panel" else "0",
                      RS6_DIRSRC="1" if directional else "0",
                      RS6_CABINET="drawing" if mode == "wide_cabinet" else "0")
    half = body.BODY_LY / 2
    y = body.BODY_C[1]
    dx = spacing(mode, fc)
    # Add a whole number of cells to keep the obstacle at the same grid offset.
    extra = 2 if mode == "wide_outer_chamber" else int(mode.startswith("wide_far"))
    clearance = 1 + np.ceil(extra / dx) * dx if extra else 1
    lower = 100 if "chamber" in mode else 160
    pad = clearance + 1 if mode.startswith("wide") else 1.3
    cabinet = body.cabinet_tris(positions("reference")[0], dx)
    scene = body.scene_fdtd((src[0]-pad, mics[0][0]+pad, y-half-pad, y+half+pad), cabinet)
    if mode == "wide_rigid":
        scene.absorption[:] = 0
        scene.mat_alpha_full = [None, None]
    options = body.source_options()
    height = .8 + (2 if mode.endswith("double") else 1) * body.C / lower
    if mode == "high":
        options["domain_points"] = [*mics, [src[0], y, height]]
    left = src[0] - clearance
    if mode in GRID + FAR_GRID:
        options["ppw"] = body.C / (1.5 * fc * dx)
        front = body.BODY_C[0] - body.BODY_DX / 2
        left = front - np.ceil((front - left) / dx) * dx
        if mode.endswith("_shifted"):
            left -= dx / 2
    if mode.startswith(("thick", "wide")):
        options["pml_cells"] = int(np.ceil(body.C / (4 * lower * dx)))
    if "pml_cells" in options or mode in ("infinite", "double", "infinite_ref"):
        options["domain_box"] = ([left, y-half-clearance, -.1],
                                 [mics[0][0]+clearance, y+half+clearance, height])
    limit = 550_000_000 if mode == "wide_outer_chamber" else 450_000_000
    ir, info = run_low_band(scene, np.array(src), np.array(mics), fs=FS, duration=.07,
                            f_cross=fc, speed_of_sound=body.C, order=4, engine="gpu",
                            conformal=True, max_cells=limit, **options)
    print(info)
    if info.engine != "gpu" or info.f_cross != fc or not np.isfinite(ir).all():
        raise ValueError("Expected finite GPU wave responses")
    folder.mkdir(exist_ok=True, parents=True)
    np.savez(folder / f"{mode}.npz", ir=ir, src=src, mics=mics, fc=fc, fs=FS,
             mode=mode, dx=info.dx)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("mode", choices=MODES)
    simulate(**vars(parser.parse_args()))
