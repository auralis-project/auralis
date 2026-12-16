"""Time final-leg culling at order two or finite mirror cones at order three."""
import argparse
import csv
import hashlib
import json
import pickle
from pathlib import Path
from time import perf_counter
from unittest.mock import patch

import numpy as np

from benchmarks.validation.rendering.spatial_check import bench
from auralis.engine import ism
from auralis.engine.air import config_speed_of_sound
from auralis.engine.geometry import extract_planes
from auralis.engine.native import NativeEngine


def check(room, order=2, max_planes=None, paths=False):
    """Time one search per source, excluding setup, directivity, filters and air loss."""
    _, emitters, head, _ = bench.measured(room)
    _, base, filename = bench.ROOMS[room]
    manifest = json.loads((Path(base) / filename).read_text())
    scene = bench.build_scene(manifest, base)
    cfg = bench.build_config(manifest)
    c = config_speed_of_sound(cfg)
    planes, ids = extract_planes(scene, max_planes or scene.n_tris)
    flag = "_CONE_THRESHOLD" if order == 3 else "_LAST_LEG_THRESHOLD"
    if paths:
        normals = np.array([p.normal for p in planes])
        ds = np.array([p.d for p in planes])
        patches = ism._PatchTable(scene, planes)
        end = ism._neighbours(head, normals, ds, patches)
    tracer = NativeEngine(scene)
    try:
        for index, (name, pos) in enumerate(sorted(emitters.items())):
            if paths:
                first = ism._neighbours(pos, normals, ds, patches)
                triples = first.sum(0) @ end.sum(0)
                with patch.object(ism, "_MIRROR_THRESHOLD", np.inf):
                    start = perf_counter()
                    events = ism.compute_image_sources(scene, planes, ids, tracer, pos, head,
                                                       3, np.zeros(7), c)
                    elapsed = perf_counter() - start
                direct = np.linalg.norm(pos - head) / c
                third = np.array([e.time - direct for e in events if e.order == 3])
                digest = hashlib.sha256(pickle.dumps(events, protocol=5)).hexdigest()
                yield [name, len(planes), triples, len(events), len(third),
                       np.sum((third >= bench.EARLY_S) & (third < .2)), np.sum(third >= .2),
                       elapsed, digest]
                continue
            times = {}
            reference = None
            # Alternate execution order to avoid always warming the cache for one method.
            for fast in ((False, True) if index % 2 == 0 else (True, False)):
                limit = getattr(ism, flag) if fast else np.inf
                # Isolate the original comparison from the two-ended image search.
                with patch.object(ism, flag, limit), patch.object(ism, "_MIRROR_THRESHOLD", np.inf):
                    start = perf_counter()
                    events = ism.compute_image_sources(scene, planes, ids, tracer, pos, head,
                                                       order, np.zeros(7), c)
                    times[fast] = round(perf_counter() - start, 7)
                payload = pickle.dumps(events, protocol=5)
                if reference is not None and payload != reference:
                    raise ValueError(f"Different image events for {name}")
                reference = payload
            delay = np.linalg.norm(pos - head) / c
            final = [e for e in events if e.order == order]
            extra = [e for e in final if max(e.planes) >= cfg.max_planes]
            late = sum(e.time - delay >= bench.EARLY_S for e in extra)
            yield [room, name, len(planes), len(events), len(final), len(extra), late,
                   times[False], times[True], hashlib.sha256(payload).hexdigest()]
    finally:
        tracer.close()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("room", choices=list(bench.ROOMS))
    parser.add_argument("output", type=Path)
    parser.add_argument("--scenes")
    parser.add_argument("--order", type=int, choices=(2, 3), default=2)
    parser.add_argument("--max-planes", type=int, help="cap both searches at this many planes")
    parser.add_argument("--third-paths", action="store_true",
                        help="count third-order candidates and arrivals without the baseline")
    args = parser.parse_args()
    if args.scenes:
        bench.SCENES = args.scenes
    with args.output.open("w") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        label = "third" if args.order == 3 else "second"
        if args.third_paths:
            writer.writerow(["source", "planes", "triples", "events", "third", "late80_200",
                             "late200", "seconds", "sha256"])
        else:
            writer.writerow(["room", "source", "planes", "events", label, "extra", "extra_late",
                             "full_s", "culled_s", "sha256"])
        for row in check(args.room, args.order, args.max_planes, args.third_paths):
            writer.writerow(row)
            stream.flush()
