"""Capture the change in room pressure when the wave grid changes origin."""
import argparse
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import numpy as np

from benchmarks.bras.sources.driver_pressure import capture
from benchmarks.bras.sources.room_driver import UNITS
from auralis.engine import fdtd


def limits(scene, dx, include_points):
    """Match the scene and probe bounds used for the closed domain, in metres."""
    v = np.asarray(scene.tri_verts, float).reshape(-1, 3)
    p = np.atleast_2d(np.asarray(include_points, float))
    return np.minimum(v.min(0), p.min(0)-6*dx), np.maximum(v.max(0), p.max(0)+6*dx)


def centring(extent, dx):
    """Split the unused fraction of a cell equally between the two ends of each axis."""
    cells = extent/dx
    return (np.ceil(cells)-cells)/2


def displacement(offset, extent, dx):
    """Return the lower-bound shift in cells for fixed, centred and upper grids."""
    if offset is None:
        return centring(extent, dx)
    if isinstance(offset, str):
        if offset != "upper":
            raise ValueError("Unknown grid anchor")
        return 2*centring(extent, dx)
    return offset


def shifted(voxelize, offset, calls):
    """Extend the lower bound along selected axes after rotation to the wall frame."""
    def run(scene, dx, src_pos, margin_cells=2, include_points=None, box=None):
        if box is not None or include_points is None or margin_cells != 2:
            raise ValueError("Expected the original closed room domain")
        lo, hi = limits(scene, dx, include_points)
        shift = displacement(offset, hi-lo, dx)
        new = lo - shift*dx
        result = voxelize(scene, dx, src_pos, margin_cells=margin_cells, box=(new, hi))
        np.testing.assert_array_equal(result.origin, new-margin_cells*dx)
        calls.append(np.r_[dx, lo, hi, result.origin, result.shape])
        return result
    return run


def run(room, chart, sofa, folder, checks, output, unit, axes):
    """Verify an additive pressure change against two complete, independently seeded runs."""
    if axes == "centred":
        offset = None
    elif axes == "upper":
        offset = axes
    elif len(axes) == 3 and set(axes) <= {"0", "1"}:
        offset = np.array(list(axes), float)/2
    else:
        raise ValueError("Expected three binary axes, centred or upper")
    calls = []
    first = folder / ("source" if room == "CR2" else "raised")
    second = checks / ("check"+room[-1])
    seeds = (1234, 15234)
    with TemporaryDirectory() as temp:
        dest = Path(temp)
        with patch.object(fdtd, "voxelize", shifted(fdtd.voxelize, offset, calls)):
            capture(room, chart, dest, sofa, seeds, grid="rot9", unit=unit,
                    cache_waves=True, resonance=True, eyring_match=True,
                    cr2_mesh=folder / "source.obj" if room == "CR2" else None,
                    seat_rows="raised" if room == "CR4" else None)
        if not calls:
            raise ValueError("No grid generated")
        deltas = []
        for seed, base in zip(seeds, (first, second)):
            name = f"{room}-{seed}-{unit}.npy"
            ref = np.load(base / name)
            x = np.load(dest / name)
            if x.shape != ref.shape or not np.isfinite(x).all():
                raise ValueError("Invalid pressure")
            deltas.append(x-ref)
            print("Pressure difference", np.linalg.norm(x-ref)/np.linalg.norm(ref))
        np.testing.assert_allclose(deltas[0], deltas[1], rtol=0, atol=1e-12)
        print("Calls", calls)
        print("Delta difference", np.max(abs(deltas[1]-deltas[0])),
              np.linalg.norm(deltas[1]-deltas[0])/np.linalg.norm(ref))
        output.mkdir(parents=True, exist_ok=True)
        np.savez(output / f"{room}-{axes}-{unit}.npz", delta=deltas[0], verify=deltas[1],
                 axes=axes, unit=unit, room=room, grids=np.stack(calls))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("room", choices=("CR2", "CR4"))
    for name in ("chart", "sofa", "folder", "checks", "output"):
        parser.add_argument(name, type=Path)
    parser.add_argument("unit", choices=UNITS)
    parser.add_argument("axes")
    run(**vars(parser.parse_args()))
