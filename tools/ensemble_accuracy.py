"""Measure CUDA synthesis roundoff against the CPU filters for the same GPU traces."""
import json
import os
from pathlib import Path

import numpy as np
import auralis


def check(room):
    base = Path(__file__).resolve().parents[1] / "BRAS" / room
    scene = base / f"{room.lower()}_dodecahedron_fitted31_dir_omni.json"
    sim = auralis.Simulation.from_manifest(str(scene))
    results = []
    for backend in ("cpu", "cuda"):
        os.environ["AURALIS_SYNTH_BACKEND"] = backend
        res = sim.run(progress=False, pair_workers=5, keep_bake_results=True)
        if res.meta["wave_failed"] or len(res) != 10:
            raise RuntimeError("Incomplete simulation")
        results.append(res)
    peak = {}
    equal = 0
    for a, b in zip(*results):
        assert (a.source, a.receiver) == (b.source, b.receiver)
        for key in ("hist", "hist_total", "dirs", "dirs4"):
            np.testing.assert_equal(getattr(a.bake_result, key), getattr(b.bake_result, key))
        for key in ("ir", "ambisonic", "omni"):
            x, y = getattr(a, key), getattr(b, key)
            delta = np.max(abs(x - y)) / np.max(abs(x))
            if not np.isfinite(delta):
                raise ValueError(f"Invalid error on {key}")
            peak[key] = max(peak.get(key, 0), float(delta))
        equal += a.parameters == b.parameters
    print(json.dumps(dict(room=room, same_metrics=equal, peak_relative_error=peak)), flush=True)


if __name__ == "__main__":
    for room in ("CR2", "CR3", "CR4"):
        check(room)
