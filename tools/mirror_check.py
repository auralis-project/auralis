"""Compare image searches for all dodecahedron pairs with a cold cache per room."""
import argparse
import csv
import hashlib
import json
import pickle
from pathlib import Path
from time import perf_counter
from unittest.mock import patch

import numpy as np

from auralis.engine import ism
from auralis.engine.air import air_attenuation_db_per_m, config_speed_of_sound
from auralis.engine.pipeline import PairResources
from auralis.engine.project import build_config, build_scene
from auralis.engine.reflection import build_admittance_table


def check(room, order):
    """Time the search only, comparing event bytes before directional source filtering."""
    base = Path(__file__).resolve().parents[1] / "BRAS" / room
    path = base / f"{room.lower()}_dodecahedron_fitted31_dir_omni.json"
    manifest = json.loads(path.read_text())
    scene = build_scene(manifest, str(base))
    cfg = build_config(manifest)
    air = air_attenuation_db_per_m(temperature_c=cfg.temperature_c,
                                   humidity_percent=cfg.humidity_percent,
                                   pressure_kpa=cfg.pressure_kpa)
    adm = build_admittance_table(scene.absorption, getattr(scene, "mat_phys", None))
    c = config_speed_of_sound(cfg)
    resources = PairResources()
    try:
        _, _, tracer = resources.select(scene, "native")
        planes, ids = resources.patches(scene.n_tris)
        for index, pair in enumerate(manifest["pairs"]):
            variants = ["previous", "both"]
            if order == 3:
                variants.append("reuse")
            times = {}
            reference = None
            # Rotate execution order without changing the order of pairs in each run.
            start = index % len(variants)
            for mode in variants[start:] + variants[:start]:
                threshold = np.inf if mode == "previous" else ism._MIRROR_THRESHOLD
                cache = resources.mirrors if mode == "reuse" else None
                with patch.object(ism, "_MIRROR_THRESHOLD", threshold):
                    t = perf_counter()
                    events = ism.compute_image_sources(
                        scene, planes, ids, tracer, pair["source"], pair["receiver"],
                        order, air, c, adm_table=adm, spherical=True, mirror_cache=cache)
                    times[mode] = perf_counter() - t
                payload = pickle.dumps(events, protocol=5)
                if reference is not None and payload != reference:
                    raise ValueError(f"Different events for {pair['label']} with {mode}")
                reference = payload
            yield [room, order, pair["label"], len(planes), len(events), times["previous"],
                   times["both"], times.get("reuse"), len(resources.mirrors.masks),
                   hashlib.sha256(reference).hexdigest()]
    finally:
        resources.close()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("room", choices=("CR2", "CR3", "CR4"))
    parser.add_argument("order", type=int, choices=(2, 3))
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    with args.output.open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow("room order pair planes events previous_s both_s reuse_s "
                        "masks sha256".split())
        for row in check(args.room, args.order):
            writer.writerow(row)
            stream.flush()
