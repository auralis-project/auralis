"""Compare octave decay before and after the geometrical renderer."""
import argparse
import csv
from pathlib import Path

import numpy as np

from benchmarks.bras.rooms.room_curves import TABLE, chart_inputs
from benchmarks.bras.rooms.room_protocol import BANDS, auralis, room_inputs
from auralis.engine.rirmetrics import _rt_from_edc, schroeder_db
from auralis.engine.project import build_scene


def check(room, chart, workers):
    """Return one row per octave, averaged across the ten source and receiver pairs."""
    base, man, measured = (chart_inputs if chart else room_inputs)(room)
    scene = build_scene(man, str(base))
    area = np.bincount(scene.tri_mat, scene.triangle_areas(), minlength=scene.n_mats)
    for i, (name, spec) in enumerate(man["materials"].items()):
        np.testing.assert_array_equal(scene.absorption[i], np.float32(spec["absorption"]))
        np.testing.assert_array_equal(scene.scattering[i], np.float32(spec["scattering"]))
        print(name, round(area[i], 2), "m²")
    engine = dict(fdtd=False, n_rays=1200000, max_planes=scene.n_tris, rcv_radius=.15)
    sim = auralis.Simulation.from_manifest(man, base_dir=str(base), engine=engine)
    results = sim.run(progress=False, keep_bake_results=True, pair_workers=workers)
    if len(results) != 10:
        raise ValueError("Expected ten positions")
    for i, band in enumerate(BANDS):
        rows = []
        for pair in results:
            bake = pair.bake_result
            if bake.config.fdtd:
                raise ValueError("Expected rays only")
            db = schroeder_db(np.sqrt(bake.hist_total[i]))
            rate = 1 / bake.config.bin_dt
            t30 = _rt_from_edc(db, rate, -5, -35)
            edt = _rt_from_edc(db, rate, -.5, -10)
            if None in (t30, edt, pair["T30"][i], pair["EDT"][i]):
                raise ValueError(f"Incomplete decay for {pair.source}-{pair.receiver} at {band}")
            ref = measured[f"{pair.source}-{pair.receiver}", band]
            rows.append([t30, pair["T30"][i], float(ref["T30_ref"]),
                         edt, pair["EDT"][i], float(ref["EDT_ref"])])
        yield [room, "chart" if chart else "manifest", band, *np.mean(rows, axis=0).round(5)]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--room", choices=TABLE)
    args = parser.parse_args()
    with args.output.open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["room", "materials", "band", "T30_hist", "T30_ir", "T30_ref",
                         "EDT_hist", "EDT_ir", "EDT_ref"])
        for room in ([args.room] if args.room else TABLE):
            for chart in (False, True):
                writer.writerows(check(room, chart, args.workers))
                stream.flush()
