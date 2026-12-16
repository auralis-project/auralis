"""Run the public room protocols and score the same pairs against archived measurements."""
import argparse
import csv
import json
from pathlib import Path
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import auralis  # noqa: E402

FC = {"CR1": 710, "CR2": 710, "CR3": 355, "CR4": 355}
BANDS = ["125", "250", "500", "1k", "2k", "4k"]
POSITIONS = {
    "CR1": {"LS1": [1.5, -2.23, .77], "LS2": [-1.77, -2.28, .72],
            "MP3": [-1.21, .68, 1.24], "MP4": [-4.35, .7, 1.24]},
    "CR2": {"LS1": [.93, -2.55, .72], "LS2": [.19, 2.88, .72],
            "MP1": [-.99, 1.46, 1.23], "MP2": [.44, -.147, 1.23],
            "MP3": [1.36, -.6, 1.23], "MP4": [-1.11, -.26, 1.23],
            "MP5": [-.99, -1.41, 1.23]},
}


def room_inputs(room):
    """Use published coordinates where specified and the BRAS manifest elsewhere."""
    base = ROOT / "BRAS" / room
    scene = ("cr1_door3_dodecahedron_fitted31_dir.json" if room == "CR1"
             else f"{room.lower()}_dodecahedron_fitted31_dir_omni.json")
    man = json.loads((base / scene).read_text())
    man.pop("source", None)
    man["engine"]["fdtd_fcross"] = FC[room]
    for pair in man["pairs"]:
        for key, name in zip(("source", "receiver"), pair["label"].split("-")):
            pair[key] = POSITIONS.get(room, {}).get(name, pair[key])
    ref = base / "reference_run"
    if room == "CR1":
        ref /= "cr1_door3_fitted"
    with (ref / "report.csv").open() as stream:
        measured = {(r["paire"], r["bande"]): r for r in csv.DictReader(stream)}
    return base, man, measured


def score(rows):
    """Mean errors on source means and absolute errors across individual positions."""
    out = {}
    for key in ("T30", "EDT", "Ts", "C80", "C50", "D50"):
        groups = {}
        for r in rows:
            groups.setdefault((r["pair"].split("-")[0], r["band"]), []).append(
                [r[key], r[key + "_ref"]])
        a = np.array([np.mean(v, axis=0) for v in groups.values()])
        b = np.concatenate(list(groups.values()))
        def error(x):
            delta = x[:, 0] - x[:, 1]
            return 100 * delta / x[:, 1] if key in ("T30", "EDT", "Ts") else delta
        e = error(a)
        out[key] = [float(np.mean(abs(e) if key in ("T30", "EDT", "Ts") else e)),
                    float(np.mean(abs(error(b)))), float(np.percentile(abs(error(b)), 90))]
    return out


def run(room, output, engine, inputs=None, workers=1):
    """Save octave scores and return all responses for optional spatial analysis."""
    base, man, measured = inputs or room_inputs(room)
    man["engine"].update(engine)
    sim = auralis.Simulation.from_manifest(man, base_dir=str(base), engine=engine)
    start = time.perf_counter()
    res = sim.run(progress=False, keep_bake_results=True, pair_workers=workers)
    elapsed = time.perf_counter() - start
    if res.meta["wave_failed"]:
        raise RuntimeError(res.meta["wave_failed"])
    rows = []
    for p in res:
        if p.transition_hz != FC[room]:
            raise RuntimeError(f"Unexpected crossover {p.transition_hz}")
        for i, band in enumerate(BANDS):
            name = f"{p.source}-{p.receiver}"
            ref = measured[name, band]
            row = dict(pair=name, band=band)
            for k in ("T30", "EDT", "Ts", "C80", "C50", "D50"):
                row[k] = float(p["Ts_ms" if k == "Ts" else k][i])
                row[k + "_ref"] = float(ref[k + "_ref"])
            rows.append(row)
    summary = dict(room=room, fc=FC[room], seconds=elapsed, engine=engine,
                   wave_s=res.meta["wave_precompute_s"], metrics=score(rows))
    print(json.dumps(summary))
    output.write_text(json.dumps(dict(summary=summary, rows=rows), indent=2) + "\n")
    return res


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("room", choices=list(FC))
    parser.add_argument("output", type=Path)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--engine", type=json.loads, default={})
    parser.add_argument("--initial", action="store_true", help="CR3 or CR4 initial materials")
    args = parser.parse_args()
    base, man, measured = room_inputs(args.room)
    if args.initial:
        if args.room not in ("CR3", "CR4"):
            parser.error("initial estimates are available for CR3 and CR4")
        path = base / f"{args.room.lower()}_dodecahedron_initial31_dir.json"
        man["materials"] = json.loads(path.read_text())["materials"]
        args.engine.setdefault("infer_materials", False)
    run(args.room, args.output, args.engine, inputs=(base, man, measured), workers=args.workers)
