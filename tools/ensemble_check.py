"""Measure throughput and check exact results for multiple sources and five listeners."""
import argparse
import hashlib
import json
from pathlib import Path
import time

import auralis


def check(workers, repeats, mode, sources=2, source_gpus=None, pair_gpus=None, room="CR2"):
    base = Path(__file__).resolve().parents[1] / "BRAS" / room
    path = base / f"{room.lower()}_dodecahedron_fitted31_dir_omni.json"
    if sources < 2:
        raise ValueError("Choose at least two sources")
    man = json.loads(path.read_text())
    if sources > 2 and room != "CR2":
        raise ValueError("Extra source positions are only defined for CR2")
    if sources > 2:
        # Extra source positions are only for throughput, never measurement scoring.
        a, b = man["pairs"][0]["source"], man["pairs"][-1]["source"]
        receivers = {p["label"].split("-")[1]: p["receiver"] for p in man["pairs"]}
        man["pairs"] = []
        for j in range(sources):
            t = j / (sources - 1)
            pos = [(1 - t) * x + t * y for x, y in zip(a, b)]
            for name, point in receivers.items():
                man["pairs"].append(dict(label=f"LS{j+1}-{name}", source=pos, receiver=point))
    sim = auralis.Simulation.from_manifest(man, base_dir=str(path.parent), mode=mode)
    for i in range(repeats):
        start = time.perf_counter()
        kwargs = {} if workers == 1 else {"pair_workers": workers}
        if source_gpus is not None:
            kwargs["source_gpus"] = source_gpus
        if pair_gpus is not None:
            kwargs["pair_gpus"] = pair_gpus
        res = sim.run(progress=False, keep_bake_results=True, **kwargs)
        elapsed = time.perf_counter() - start
        digest = hashlib.sha256()
        if len(res) != 5 * sources or res.meta["wave_failed"]:
            raise RuntimeError("Incomplete run")
        for pair in res:
            b = pair.bake_result
            if b.engine_used != "cuda" or (mode is None and b.stats.get("fdtd_engine") != 2):
                raise RuntimeError("Missing GPU solver")
            for a in (b.ir, b.ambi, b.hist, b.hist_total, b.dirs, b.dirs4):
                digest.update(a.tobytes())
            digest.update(json.dumps(pair.parameters, sort_keys=True).encode())
        print(json.dumps(dict(mode=mode or "hybrid", workers=workers, repeat=i, sources=sources,
                              room=room, pair_gpus=pair_gpus, source_gpus=source_gpus,
                              seconds=elapsed, wave=res.meta["wave_precompute_s"],
                              digest=digest.hexdigest())), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("workers", type=int)
    parser.add_argument("--source-gpus", type=int, nargs="+")
    parser.add_argument("--pair-gpus", type=int, nargs="+")
    parser.add_argument("--room", choices=["CR2", "CR3", "CR4"], default="CR2")
    parser.add_argument("--sources", type=int, default=2)
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--mode", choices=["survey"])
    check(**vars(parser.parse_args()))
