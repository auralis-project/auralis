"""Cross directional apertures with volume smoothing in a fixed BRAS room."""
import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import numpy as np

from benchmarks.bras.rooms.room_curves import compare
from auralis.engine import fdtd


def check_grid(phi, areas, stats, directional):
    """Check that the direction split accounts for the capped volume of every cell."""
    if not np.isfinite(phi).all() or np.min(phi) < 1 or not np.isfinite(areas).all():
        raise ValueError("Invalid conformal geometry")
    if directional:
        cells, values = stats["excess_axis"]
        excess = np.zeros_like(phi)
        excess[cells] = values.sum(axis=0)
        np.testing.assert_allclose(excess, phi - 1, atol=2e-12, rtol=0)
    elif "excess_axis" in stats:
        raise ValueError("Unexpected directional correction")
    return dict(cells=len(phi), factor=stats["factor"], capped=stats["n_phi_capped"],
                volume=stats["vol_donated_m3"], touched=int(np.count_nonzero(phi > 1)),
                variance=float(np.var(phi)))


def run(room, chart, output, sofa, directional, sweeps, seed, eyring_tail, workers):
    """Run a single study cell in a fresh process and verify both source grids."""
    original = fdtd.cached_conformal
    grids = []

    def prepare(scene, vox, *, per_axis, smooth_sweeps):
        if per_axis != directional or smooth_sweeps != (0 if directional else 8):
            raise ValueError("Unexpected conformal settings")
        result = original(scene, vox, per_axis=per_axis, smooth_sweeps=sweeps)
        grids.append(check_grid(*result[:3], directional))
        return result

    # Only the volume diffusion count changes. Keep the wall stencil at order two.
    with TemporaryDirectory() as folder:
        result = Path(folder) / "scores.json"
        with patch.object(fdtd, "cached_conformal", prepare):
            compare(room, chart, result, sofa, workers=workers, third_order=True,
                    anisotropic=directional, seed=seed, eyring_tail=eyring_tail)
        if len(grids) != 2 or grids[0] != grids[1]:
            raise RuntimeError("Expected identical conformal geometry for both sources")
        data = json.loads(result.read_text())
    data["summary"]["donation"] = dict(sweeps=sweeps, directional=directional, **grids[0])
    output.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("room", choices=("CR2", "CR4"))
    parser.add_argument("chart", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("sofa", type=Path)
    parser.add_argument("--directional", action="store_true")
    parser.add_argument("--sweeps", type=int, choices=(0, 8), required=True)
    parser.add_argument("--seed", type=int, default=1234)
    parser.add_argument("--eyring-tail", action="store_true")
    parser.add_argument("--workers", type=int, default=5)
    run(**vars(parser.parse_args()))
