"""Share the CR4 main floor absorption between its footprint and both faces of each row."""
import argparse
from pathlib import Path
from unittest.mock import patch

import numpy as np

from benchmarks.bras.seating.cr4_rows import row_scene
from benchmarks.bras.sources.room_driver import UNITS
from benchmarks.bras.grids.wall_grids import capture


def shared_scene(scene, mode):
    """Preserve the equivalent absorption area per band and the original balcony material."""
    if mode != "raised":
        raise ValueError("Expected raised CR4 rows")
    result = row_scene(scene, mode)
    seats = scene.mat_names.index("mat_CR4_seating")
    if scene.mat_phys[seats] is not None or scene.mat_alpha_full[seats] is None:
        raise ValueError("Expected tabulated seating absorption")
    patch_ids = scene.tri_mat == seats
    top = scene.tri_verts[:, :, 2].max(axis=1)
    main = np.flatnonzero(patch_ids & (top <= 1.001))
    balcony = np.flatnonzero(patch_ids & (top > 1.001))
    if not len(balcony) or scene.tri_verts[balcony, :, 2].min() < 1.74:
        raise ValueError("Unexpected balcony geometry")

    areas = result.triangle_areas().astype(float)
    floor = areas[main].sum()
    # Air is present on both sides of each free standing, zero thickness back.
    backs = 2*areas[scene.n_tris:].sum()
    if abs(floor-396.318) > .01 or abs(backs-451.585) > .01:
        raise ValueError("Unexpected main floor or row area")
    ratio = floor/(floor+backs)
    freq, alpha = scene.mat_alpha_full[seats]
    result.tri_mat[main] = scene.n_mats
    result.mat_names[-1] = "shared_seating"
    result.mat_alpha_full[-1] = freq.copy(), alpha*ratio
    result.absorption[-1] = scene.absorption[seats]*ratio
    print(f"Shared seating: floor {floor:.6f}, backs {backs:.6f}, scale {ratio:.9f}")
    return result


def filter_areas(scene, ppw, hz):
    """Return tabulated and fitted main floor absorption areas in m² on the two grids."""
    from auralis.engine.fdtd import _LAMBDA4, _nyquist_drive
    from auralis.engine.wall_fit import absorption, fit, resonant_fit
    from benchmarks.bras.rooms.room_protocol import FC

    changed = shared_scene(scene, "raised")
    main = changed.tri_mat[:scene.n_tris] == scene.n_mats
    floor = changed.triangle_areas()[:scene.n_tris][main].astype(float).sum()
    backs = 2*changed.triangle_areas()[scene.n_tris:].astype(float).sum()
    limit = 1.5*FC["CR4"]
    dt = _LAMBDA4/(limit*ppw)
    result = []
    for index, area in ((scene.mat_names.index("mat_CR4_seating"), floor), (-1, floor+backs)):
        centers, alpha = changed.mat_alpha_full[index]
        model, old, new = fit(alpha, centers, limit, dt)
        if new > old or _nyquist_drive(model[1], [], dt, _LAMBDA4) >= 4:
            raise ValueError("Unexpected wall fit rejection")
        peak, sections = resonant_fit(alpha, centers, limit, dt, _LAMBDA4, model)
        target = area*np.interp(hz, centers, alpha)
        if result:
            np.testing.assert_allclose(target, result[0], atol=1e-10, rtol=0)
        else:
            result.append(target)
        result.append(area*absorption(hz, dt, *peak, sections))
    return np.stack(result)


def run(chart, sofa, folder, checks, output, unit, ppw):
    """Change only the wave material map in the original fourth order grid captures."""
    with patch("cr4_rows.row_scene", shared_scene):
        capture("CR4", chart, sofa, folder, checks, output, unit, "000", ppw=ppw)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("chart", "sofa", "folder", "checks", "output"):
        parser.add_argument(name, type=Path)
    parser.add_argument("unit", choices=UNITS)
    parser.add_argument("ppw", type=int, choices=(9, 18))
    run(**vars(parser.parse_args()))
