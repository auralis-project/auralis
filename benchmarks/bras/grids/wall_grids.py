"""Capture wave grid placements with the fourth order wall closure."""
import argparse
from pathlib import Path
from unittest.mock import patch

from benchmarks.bras.sources.room_driver import GRIDS, UNITS
from benchmarks.bras.grids.room_offsets import run


def capture(room, chart, sofa, folder, checks, output, unit, axes, ppw=None):
    """Retain the original pressure reference so both grids share the same ray terms."""
    options = {"fdtd_wall_order4": True}
    if ppw is not None:
        options["fdtd_ppw"] = ppw
    with patch.dict(GRIDS["rot9"], options):
        run(room, chart, sofa, folder, checks, output, unit, axes)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("room", choices=("CR2", "CR4"))
    for name in ("chart", "sofa", "folder", "checks", "output"):
        parser.add_argument(name, type=Path)
    parser.add_argument("unit", choices=UNITS)
    parser.add_argument("axes", choices=("000", "111", "centred", "upper"))
    parser.add_argument("--ppw", type=float, choices=(9., 13.5, 18.))
    capture(**vars(parser.parse_args()))
