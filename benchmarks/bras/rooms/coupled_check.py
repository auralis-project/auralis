"""Compare full tracing, one diffuse volume and two coupled volumes on both CR1 doors."""
import argparse
import csv
import json
from pathlib import Path
from statistics import mean

import numpy as np

from benchmarks.bras.rooms.room_protocol import room_inputs, run


def opening(base, door):
    """Approximate the clear slot by its jamb-to-leaf width times the door height."""
    path = base / f"CR1_RIR_DoorAngle{door}.obj"
    vertices = np.array([line.split()[1:4] for line in path.read_text().splitlines()
                         if line.startswith("v ")], dtype=float)
    jamb = [.570738, -1.488]
    # The free edge is on the chamber side and lies below y = -1.2 m in both meshes.
    x, y, _ = vertices.T
    edge = vertices[(x > jamb[0]) & (x < 1.5) & (y < -1.2) & (y > -1.6)]
    if not len(edge):
        raise ValueError("Missing door edge")
    distances = np.linalg.norm(edge[:, :2] - jamb, axis=1)
    width = distances.min()
    height = np.ptp(edge[distances == width, 2])
    if not np.isclose(height, 2.14):
        raise ValueError("Unexpected door geometry")
    return {"normal": [1., 0., 0.], "offset_m": (.570738 - .000262) / 2,
            "opening_m2": float(width * height)}


def inputs(door, materials):
    """Use the same rounded positions and crossover as the public room protocol."""
    base, man, _ = room_inputs("CR1")
    path = base / f"cr1_door{door}_dodecahedron_{materials}31_dir.json"
    variant = json.loads(path.read_text())
    for key in ("geometry", "materials"):
        man[key] = variant[key]
    ref = base / "reference_run" / f"cr1_door{door}_{materials}" / "report.csv"
    with ref.open() as stream:
        measured = {(r["paire"], r["bande"]): r for r in csv.DictReader(stream)}
    return base, man, measured


def check(directory, door, materials, seed, workers):
    """Write all three raw runs and yield errors for the two sources separately."""
    directory.mkdir(exist_ok=True, parents=True)
    for mode in ("full", "single", "coupled"):
        base, man, measured = inputs(door, materials)
        config = {"seed": seed}
        if materials == "initial":
            config["infer_materials"] = False
        if mode == "coupled":
            config["coupled_tail"] = opening(base, door)
        if mode == "single":
            config["eyring_tail"] = True
        path = directory / f"door{door}_{materials}_{seed}_{mode}.json"
        run("CR1", path, config, inputs=(base, man, measured), workers=workers)
        data = json.loads(path.read_text())
        for source in ("LS1", "LS2"):
            rows = [r for r in data["rows"] if r["pair"].startswith(source + "-")
                    and r["band"] in ("1k", "2k", "4k")]
            if len({(r["pair"], r["band"]) for r in rows}) != 6 or len(rows) != 6:
                raise ValueError("Incomplete CR1 comparison")
            errors = [mean(abs(r[k] - r[k + "_ref"]) for r in rows)
                      for k in ("T30", "EDT", "Ts", "C50", "C80", "D50")]
            if not np.isfinite(errors).all():
                raise ValueError("Non-finite score")
            yield [door, materials, seed, mode, source, *np.round(errors, 6)]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--door", type=int, choices=[1, 3], required=True)
    parser.add_argument("--materials", choices=["initial", "fitted"], required=True)
    parser.add_argument("--seed", type=int, default=1234)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    scores = list(check(args.directory, args.door, args.materials, args.seed, args.workers))
    output = args.directory / f"door{args.door}_{args.materials}_{args.seed}.csv"
    with output.open("w") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["door", "materials", "seed", "mode", "source", "T30_s", "EDT_s",
                         "Ts_ms", "C50_dB", "C80_dB", "D50"])
        writer.writerows(scores)
