"""Simulate one published driver height with a choice of radiation pattern."""
import argparse
from contextlib import nullcontext
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

from benchmarks.bras.rooms import room_curves
from auralis.engine.conformal import subgrid_cap

HEIGHTS = {"CR2": (.462, .72, 1.023), "CR4": (1.12, 1.38, 1.68)}
UNITS = ("low", "mid", "high")
GRIDS = {"base9": {}, "rot9": {"fdtd_wall_frame": True}, "base18": {"fdtd_ppw": 18.},
         "rot18": {"fdtd_ppw": 18., "fdtd_wall_frame": True}}


def run(room, chart, output, sofa, unit, seed, *, sofa_xy=False, polar=False,
        seat_rows=None, cr2_mesh=None):
    """Use the selected driver height in metres and optional SOFA horizontal coordinates."""
    base, man, measured = room_curves.chart_inputs(room)
    if cr2_mesh is not None:
        from benchmarks.bras.rooms.cr2_geometry import use_mesh
        fingerprint = use_mesh(room, man, cr2_mesh)
    if polar and unit != "low":
        from benchmarks.bras.sources.driver_patterns import source
        man["source"] = source(unit)
    expected = HEIGHTS[room][1]
    if sofa_xy:
        import h5py

        if room != "CR2":
            raise ValueError("The SOFA coordinate check requires CR2")
        with h5py.File(sofa) as src:
            room_curves.apply_positions(man, src)
        # Keep all three published heights even though the SOFA centre differs by 3 mm.
        expected = .723
    height = HEIGHTS[room][UNITS.index(unit)]
    for pair in man["pairs"]:
        x, y, z = pair["source"]
        if abs(z - expected) > (1e-6 if sofa_xy else 0):
            raise ValueError("Unexpected mid driver height")
        pair["source"] = [x, y, height]
    wave = nullcontext()
    if seat_rows is not None:
        from auralis.engine import fdtd
        from benchmarks.bras.seating.cr4_rows import wave_with_rows
        if room != "CR4":
            raise ValueError("Seat rows require CR4")
        wave = patch.object(fdtd, "run_low_band", wave_with_rows(fdtd.run_low_band, seat_rows))
    with wave, TemporaryDirectory() as folder:
        result = Path(folder) / "scores.json"
        with patch.object(room_curves, "chart_inputs", return_value=(base, man, measured)):
            room_curves.compare(room, chart, result, sofa, workers=5, third_order=True,
                                smooth_apertures=True, signed_wall_fit=True,
                                eyring_tail=True, seed=seed)
        data = json.loads(result.read_text())
    data["summary"].update(positions=unit, height_m=height)
    if cr2_mesh is not None:
        data["summary"]["cr2_mesh_sha256"] = fingerprint
    if sofa_xy:
        data["summary"]["sofa_xy"] = True
    if polar and unit != "low":
        data["summary"]["polar"] = True
    if seat_rows is not None:
        data["summary"]["seat_rows"] = seat_rows
    if subgrid_cap() != 450_000_000:
        data["summary"]["subgrid_cap"] = subgrid_cap()
    output.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("room", choices=list(HEIGHTS))
    parser.add_argument("chart", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("sofa", type=Path)
    parser.add_argument("--unit", choices=UNITS, required=True)
    parser.add_argument("--seed", type=int, required=True)
    parser.add_argument("--sofa-xy", action="store_true")
    parser.add_argument("--polar", action="store_true")
    parser.add_argument("--seat-rows", choices=("raised", "floor"))
    parser.add_argument("--cr2-mesh", type=Path)
    run(**vars(parser.parse_args()))
