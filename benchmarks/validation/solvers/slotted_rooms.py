"""Shared scene for the Helmholtz checks."""
import numpy as np

from auralis.engine.geometry import add_box, make_shoebox

DX = 0.1
FC = 343.0 / (9.0 * 1.5 * DX)          # wave_dx(FC) = DX
SRC, RCV = np.array([0.5, 0.4, 0.4]), np.array([1.7, 0.4, 0.4])


def rooms(gap, thick=0.2, alpha=0.05, x0=1.0):
    """Build two rooms with a full-height slot. Set gap to zero for a solid wall."""
    mat = {"absorption": np.full(7, alpha), "scattering": np.full(7, 0.1),
           "transmission": np.zeros(7)}
    sc = make_shoebox((2.0 + thick, 0.8, 0.8), wall_material=mat, floor_material=mat,
                      ceiling_material=mat)
    y0 = 0.4 - 0.5 * gap
    sc = add_box(sc, (thick, y0, 0.8), (x0, 0.0, 0.0), mat)
    return add_box(sc, (thick, 0.8 - y0 - gap, 0.8), (x0, y0 + gap, 0.0), mat)
