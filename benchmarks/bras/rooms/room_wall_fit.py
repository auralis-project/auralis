"""Test two signed wall branches against tabulated absorption on a fixed wave grid."""

import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

from benchmarks.bras.rooms.room_curves import compare
from benchmarks.bras.rooms.room_protocol import FC
from auralis.engine import fdtd
from auralis.engine.wall_fit import fit


def run(room, chart, output, sofa, seed, smooth_apertures, band_average):
    """Compare the table fit with the same third-order image and Eyring settings."""
    records = []

    def replacement(alpha, centers, f_hi, l_max=None):
        if l_max is not None or f_hi != 1.5 * FC[room]:
            raise ValueError("Unexpected wall refit or crossover")
        dt = fdtd._LAMBDA4 / (9 * f_hi)
        model, before, after = fit(alpha, centers, f_hi, dt, band_average)
        records.append({"baseline": before, "signed": after})
        return model

    with TemporaryDirectory() as folder:
        path = Path(folder) / "run.json"
        with patch.object(fdtd, "_fit_random_cached", replacement):
            compare(
                room,
                chart,
                path,
                sofa,
                workers=5,
                third_order=True,
                seed=seed,
                smooth_apertures=smooth_apertures,
                eyring_tail=True,
            )
        data = json.loads(path.read_text())
    if not records or records[: len(records) // 2] != records[len(records) // 2 :]:
        raise RuntimeError("Expected the same wall fits for both sources")
    key = "band_wall_diagnostic" if band_average else "signed_wall_diagnostic"
    data["summary"]["engine"][key] = records[: len(records) // 2]
    output.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("room", choices=("CR2", "CR4"))
    parser.add_argument("chart", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("sofa", type=Path)
    parser.add_argument("--seed", type=int, required=True)
    parser.add_argument("--smooth-apertures", action="store_true")
    parser.add_argument("--band-average", action="store_true")
    run(**vars(parser.parse_args()))
