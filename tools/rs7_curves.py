"""Run the BRAS seat array on a shared grid for all four microphones."""
import argparse
import json
import os
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from auralis.engine.directivity import Directivity
from auralis.engine.fdtd import run_low_band

sys.path.insert(0, str(ROOT / "BRAS" / "RS7"))
import rs7_seat_dip as seats

FS = 44100
MODES = ("original", "wide", "reference", "rounded", "directional", "chamber",
         "exact", "coarse", "pitch", "shift")
MICS = np.array([[x, 2.985, z] for x in (9.014, 6.228) for z in (.337, .4)])


def setup(source, mode):
    """Return positions in metres, frequency in Hz, floor extent and solver options."""
    if source not in (1, 2) or mode not in MODES:
        raise ValueError("Invalid RS7 source or mode")
    axis = seats.U7.source_forward(f"LS{source}-MP1")
    src = np.array([3.187, 2.985, (.176, .52)[source-1]])
    mics = MICS.copy()
    fc = 1400 if mode in ("rounded", "exact", "coarse") else 2000
    if mode == "rounded":
        src = np.array([3.19, 2.99, (.18, .52)[source-1]])
        mics[:, 0] = np.round(mics[:, 0], 2)
        mics[:, 1] = 2.99
        mics[:, 2] = np.round(mics[:, 2], 2)
    elif mode not in ("reference", "exact"):
        src += seats.R.GENELEC_WOOFER_DZ * seats.R.loudspeaker_up(axis)
    y = seats.U7.Y_CENTER
    half = seats.U7.BEAM_LY / 2
    pad = 1.3 if mode == "original" else 2
    floor = (src[0]-pad, mics[0, 0]+pad, y-half-pad, y+half+pad)
    options = {}
    if mode != "original":
        lower = 100 if mode == "chamber" else 160
        dx = seats.C / (9 * 1.5 * fc)
        left = src[0] - 1
        if mode in ("pitch", "shift"):
            # Use 34 cells per pitch, 12 per beam and 24 over its height.
            dx = seats.U7.PITCH / 34
            options["ppw"] = seats.C / (1.5 * fc * dx)
            first = seats.U7.X_FIRST - seats.U7.BEAM_DX / 2
            left = first - np.ceil((first - left) / dx) * dx
            if mode == "shift":
                left -= dx / 2
        options["pml_cells"] = int(np.ceil(seats.C / (4 * lower * dx)))
        top = .52 + seats.C / lower
        options["domain_box"] = ([left, y-half-1, -.1], [mics[0, 0]+1, y+half+1, top])
    if mode in ("directional", "chamber"):
        path = ROOT / "BRAS" / "RS5" / "genelec8020_directivity.json"
        table = np.asarray(json.loads(path.read_text())["table"], float)
        options["src_axis"] = axis
        options["src_first_order"] = Directivity(table).first_order_weights()
    return src, mics, fc, floor, options


def simulate(folder, source, mode):
    """Store 110 ms of pressure to allow an 80 ms gate following arrival."""
    src, mics, fc, floor, options = setup(source, mode)
    os.environ.update(AURALIS_FDTD_CONFORMAL="1", AURALIS_FDTD_CONFORMAL_ANISO="1",
                      RS7_NOPANEL="0")
    scene = seats.scene_fdtd(floor)
    ir, info = run_low_band(scene, src, mics, fs=FS, duration=.11, f_cross=fc,
                            speed_of_sound=seats.C, order=4, engine="gpu", conformal=True,
                            max_cells=450_000_000, **options)
    print(info)
    if info.engine != "gpu" or info.f_cross != fc or not np.isfinite(ir).all():
        raise ValueError("Expected finite GPU wave responses")
    folder.mkdir(exist_ok=True, parents=True)
    np.savez(folder / f"{mode}-{source}.npz", ir=ir, src=src, mics=mics, fc=fc,
             fs=FS, mode=mode, source=source)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("source", type=int, choices=(1, 2))
    parser.add_argument("mode", choices=MODES)
    simulate(**vars(parser.parse_args()))
