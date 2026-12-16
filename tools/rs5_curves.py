"""Run the nine published RS5 positions with the RS6 boundary controls."""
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

sys.path.insert(0, str(ROOT / "BRAS" / "RS5"))
import rs5_diffraction_edge as edge

FS = 44100
FC = 2000
GRID = ("aligned", "shifted")
MODES = ("original", "wide", "reference", "infinite", "mesh", "directional", "chamber") + GRID
HEIGHTS = (1.235, 2., 3.)
MICS = (1, 3, 4)


def setup(source, mode):
    """Return the scene, positions in metres and the open boundary options."""
    if source not in (1, 2, 3) or mode not in MODES:
        raise ValueError("Invalid RS5 source or mode")
    y = edge.Y_CENTER
    dz = 0 if mode == "reference" else edge.GENELEC_WOOFER_DZ
    src = [2.487, y, HEIGHTS[source-1] + dz]
    mics = [[8.512, y, h] for h in HEIGHTS]
    half = edge.SCREEN_W / 2
    pad = 1.3 if mode == "original" else 2
    domain = (src[0]-pad, mics[0][0]+pad, y-half-pad, y+half+pad)
    sides = None if mode == "infinite" else (y-half, y+half)
    scene = edge.scene05(domain, screen_y=sides)
    options = {}
    if mode in ("mesh", "directional", "chamber") + GRID:
        # The BRAS drawing locates the front face. The OBJ gives both faces and the top.
        scene = edge.scene05(domain, x_wall=(5.48715+5.51215)/2, h=2.07,
                             screen_y=(.610212, 5.36021))
    if mode in ("directional", "chamber") + GRID:
        path = ROOT / "BRAS" / "RS5" / "genelec8020_directivity.json"
        table = np.asarray(json.loads(path.read_text())["table"], float)
        options["src_axis"] = np.array([1., 0., 0.])
        options["src_first_order"] = Directivity(table).first_order_weights()
    if mode != "original":
        c = edge.C_SCENE5
        dx = c / (9 * 1.5 * FC)
        lower = 100 if mode in ("chamber",) + GRID else 160
        left = src[0] - 1
        if mode in GRID:
            # Two cells across the plate. Keep the physical faces fixed in both runs.
            dx = edge.E_WALL / 2
            options["ppw"] = c / (1.5 * FC * dx)
            front = scene.tri_verts[2:, :, 0].min()
            left = front - np.ceil((front - left) / dx) * dx
            if mode == "shifted":
                left -= dx / 2
        options["pml_cells"] = int(np.ceil(c / (4 * lower * dx)))
        top = max(HEIGHTS) + c / lower
        options["domain_box"] = ([left, y-half-1, -.1], [mics[0][0]+1, y+half+1, top])
    return scene, src, mics, options


def simulate(folder, source, mode):
    """Store 55 ms of pressure for three receivers on a common grid."""
    scene, src, mics, options = setup(source, mode)
    os.environ.update(AURALIS_FDTD_CONFORMAL="1", AURALIS_FDTD_CONFORMAL_ANISO="1")
    ir, info = run_low_band(scene, np.array(src), np.array(mics), fs=FS, duration=.055,
                            f_cross=FC, speed_of_sound=edge.C_SCENE5, order=4, engine="gpu",
                            conformal=True, max_cells=450_000_000, **options)
    print(info)
    if info.engine != "gpu" or info.f_cross != FC or not np.isfinite(ir).all():
        raise ValueError("Expected finite GPU wave responses")
    folder.mkdir(exist_ok=True, parents=True)
    np.savez(folder / f"{mode}-{source}.npz", ir=ir, src=src, mics=mics, fc=FC,
             fs=FS, mode=mode, source=source, dx=info.dx)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("source", type=int, choices=(1, 2, 3))
    parser.add_argument("mode", choices=MODES)
    simulate(**vars(parser.parse_args()))
