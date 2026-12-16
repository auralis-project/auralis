"""Check the wall areas and volume distribution for the four BRAS boundary variants."""
import argparse
import csv
from pathlib import Path

import numpy as np

from benchmarks.bras.rooms.room_curves import chart_inputs
from benchmarks.bras.rooms.room_donation import check_grid
from auralis.engine.air import config_speed_of_sound
from auralis.engine.conformal import conformal_corrections
from auralis.engine.fdtd import FdtdGrid, voxelize, wave_dx
from auralis.engine.project import build_config, build_scene


def check(room):
    """Compare the two aperture models at fixed smoothing on a single voxel grid."""
    base, man, _ = chart_inputs(room)
    scene = build_scene(man, base)
    cfg = build_config(man)
    dx = wave_dx(cfg.fdtd_fcross, config_speed_of_sound(cfg), cfg.fdtd_ppw)
    vox = voxelize(scene, dx, man["pairs"][0]["source"])
    reference = None
    for sweeps in (0, 8):
        for directional in (False, True):
            phi, areas, stats = conformal_corrections(scene, vox, smooth_sweeps=sweeps,
                                                      per_axis=directional)
            info = check_grid(phi, areas, stats, directional)
            if reference is None:
                reference = areas
                wall = np.any(areas > 0, axis=1)
            if not np.array_equal(areas, reference):
                raise ValueError("Wall areas changed")
            if not directional:
                baseline = phi
            diff = np.max(np.abs(baseline - phi))
            if diff > 1e-12:
                raise ValueError("Directional correction changed cell volumes")
            excess = phi - 1
            # Closed grid with no absorbing collar. The interior order mask depends
            # on neighbours, cell volumes and links, independently of wall losses.
            grid = FdtdGrid(vox, np.zeros(len(scene.absorption)), config_speed_of_sound(cfg),
                            order=cfg.fdtd_order, phi=phi, face_area_w=areas,
                            excess_axis=stats.get("excess_axis"), wall_order4=False)
            yield dict(room=room, sweeps=sweeps, directional=int(directional), dx=dx,
                       wall_cells=int(wall.sum()), wall_share=excess[wall].sum() / excess.sum(),
                       wall_mean=phi[wall].mean(), max_difference=diff,
                       order4=int(grid.is4.sum()), links=grid.n_links, **info)
            del areas, stats, phi, excess, grid


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("room", choices=("CR2", "CR4"))
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    with args.output.open("w", newline="") as stream:
        for i, row in enumerate(check(args.room)):
            if not i:
                writer = csv.DictWriter(stream, fieldnames=row, lineterminator="\n")
                writer.writeheader()
            writer.writerow(row)
            stream.flush()
