"""Store the absolute simulated pressure of each driver for an independent crossover check."""
import argparse
from contextlib import nullcontext
from copy import deepcopy
from functools import wraps
import pickle
from pathlib import Path
from unittest.mock import patch

import numpy as np

from benchmarks.bras.rooms import room_curves
from benchmarks.bras.sources.room_driver import GRIDS, HEIGHTS, UNITS, run
from benchmarks.bras.rooms.room_spread import PAIRS
from auralis.engine import fdtd


def reuse_wave(solve):
    """Reuse identical deterministic wave inputs within one capture, isolating mutable results."""
    cache = {}

    @wraps(solve)
    def run(*args, **kwargs):
        # The ray seed is absent from the wave call. Include the whole scene in the key.
        key = pickle.dumps((args, kwargs), protocol=5)
        if key not in cache:
            cache[key] = solve(*args, **kwargs)
        return deepcopy(cache[key])

    return run


def capture(room, chart, folder, sofa, seeds, *, eyring_match=False, grid="base9",
            unit=None, cache_waves=False, resonance=False, sofa_xy=False, polar=False,
            seat_rows=None, cr2_mesh=None):
    """Keep the original arrival delays and undo peak normalisation before mixing."""
    original = room_curves.run
    folder.mkdir(parents=True, exist_ok=True)

    def simulate(room, output, engine, **kwargs):
        engine = dict(engine, **GRIDS[grid])
        if resonance:
            engine["fdtd_resonant_wall_fit"] = True
        if eyring_match:
            engine["eyring_match"] = True
        results = original(room, output, engine, **kwargs)
        baked = {f"{p.source}-{p.receiver}": p.bake_result for p in results}
        if sorted(baked) != PAIRS:
            raise ValueError("Unexpected pair labels")
        pressure = []
        for pair in PAIRS:
            b = baked[pair]
            if b.fs != 44100 or not np.isfinite(b.ir_scale) or b.ir_scale <= 0:
                raise ValueError("Invalid sample rate or peak normalisation")
            pressure.append(b.ambi[:, 0].astype(float) / b.ir_scale)
        np.save(path.with_suffix(".npy"), np.stack(pressure), allow_pickle=False)
        return results

    units = UNITS if unit is None else (unit,)
    wave = (patch.object(fdtd, "run_low_band", reuse_wave(fdtd.run_low_band))
            if cache_waves else nullcontext())
    with fdtd.keep_grids(), wave, patch.object(room_curves, "run", simulate):
        for seed in seeds:
            for driver in units:
                path = folder / f"{room}-{seed}-{driver}.json"
                run(room, chart, path, sofa, driver, seed, sofa_xy=sofa_xy, polar=polar,
                    seat_rows=seat_rows, cr2_mesh=cr2_mesh)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("room", choices=list(HEIGHTS))
    parser.add_argument("chart", type=Path)
    parser.add_argument("folder", type=Path)
    parser.add_argument("sofa", type=Path)
    parser.add_argument("seeds", nargs="+", type=int)
    parser.add_argument("--eyring-match", action="store_true")
    parser.add_argument("--grid", choices=GRIDS, default="base9")
    parser.add_argument("--unit", choices=UNITS, help="capture only one source height")
    parser.add_argument("--cache-waves", action="store_true",
                        help="reuse identical wave solutions across seeds in memory")
    parser.add_argument("--resonance", action="store_true")
    parser.add_argument("--sofa-xy", action="store_true")
    parser.add_argument("--polar", action="store_true")
    parser.add_argument("--seat-rows", choices=("raised", "floor"))
    parser.add_argument("--cr2-mesh", type=Path)
    capture(**vars(parser.parse_args()))
