"""Measure multi-receiver runs and emit exact output digests for comparing two installs."""
import hashlib
import json
from pathlib import Path
import time

import auralis


def run():
    """Warm and repeat a five-receiver CR2 hybrid run on the imported engine."""
    scene = Path(__file__).resolve().parents[1] / "BRAS/CR2/cr2_dodecahedron_fitted31_dir_omni.json"
    pairs = [("LS1", f"MP{i}") for i in range(1, 6)]
    sim = auralis.Simulation.from_manifest(str(scene), pairs=pairs)
    print(auralis.__file__)
    for i in range(4):
        t = time.perf_counter()
        results = sim.run(progress=False, keep_bake_results=True)
        elapsed = time.perf_counter() - t
        digest = hashlib.sha256()
        for pair in results:
            b = pair.bake_result
            if b.engine_used != "cuda" or b.stats.get("fdtd_engine") != 2:
                raise RuntimeError("Missing GPU solver")
            for a in (b.ir, b.ambi, b.hist, b.hist_total, b.dirs, b.dirs4):
                digest.update(a.tobytes())
            digest.update(json.dumps(pair.parameters, sort_keys=True).encode())
        print(json.dumps(dict(repeat=i, elapsed=elapsed, sha256=digest.hexdigest(),
                              setup=sum(p.bake_result.timings["setup_s"] for p in results))),
              flush=True)


if __name__ == "__main__":
    run()
