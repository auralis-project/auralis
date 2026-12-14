"""Measure the effect of all_first_order on the public BRAS room scenes in Survey mode."""
import argparse
import csv
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import auralis  # noqa: E402

BANDS = ("125", "250", "500", "1k", "2k", "4k")


def check(room):
    """Report first reflection counts and C50 errors in dB across pairs and octaves."""
    base = ROOT / "BRAS" / room
    scene = base / f"{room.lower()}_dodecahedron_fitted31_dir_omni.json"
    with (base / "reference_run/report.csv").open(newline="") as stream:
        measured = {(row["paire"], row["bande"]): float(row["C50_ref"])
                    for row in csv.DictReader(stream) if row["bande"] in BANDS}
    scores = []
    for enabled in (False, True):
        sim = auralis.Simulation.from_manifest(str(scene), mode="survey",
                                               engine={"all_first_order": enabled})
        results = sim.run(progress=False, keep_bake_results=True)
        pairs = [p.bake_result for p in results]
        count = sum(e.order == 1 and e.kind == "specular" for p in pairs for e in p.events)
        predicted = {(f"{p.source}-{p.receiver}", band): value
                     for p in results for band, value in zip(BANDS, p["C50"])}
        if predicted.keys() != measured.keys() or None in predicted.values():
            raise ValueError(f"Incomplete C50 comparison for {room}")
        error = np.array([predicted[k] - measured[k] for k in sorted(measured)])
        scores.append(error)
        print(room, "all_first_order", enabled, "paths", count, "C50 MAE", abs(error).mean(),
              "P90", np.percentile(abs(error), 90), "early s",
              sum(p.timings["ism_s"] for p in pairs),
              flush=True)
    change = abs(scores[1] - scores[0])
    print(room, "absolute C50 change in dB, mean", change.mean(), "max", change.max())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("room", choices=("CR2", "CR3", "CR4"))
    check(parser.parse_args().room)
