"""Check slit inertance against a static solution for a symmetric channel."""
import argparse
from pathlib import Path
from unittest.mock import patch

import numpy as np

from benchmarks.bras.seating import cr4_panel_links as links
from benchmarks.bras.seating.cr4_tablets import GAP
from benchmarks.bras.sources.room_driver import UNITS

PITCH = .525
MODES = ("zero", "plug", "thin")


def fractions(n, width, offset=0.):
    """Return open face fractions for one slit of relative width in a unit pitch."""
    if not 0 < width <= 1 or abs(offset) > (1-width)*n/2:
        raise ValueError("The opening must fit inside the pitch")
    centre = n/2+offset
    left, right = centre-n*width/2, centre+n*width/2
    i = np.arange(n)
    return np.maximum(0., np.minimum(right, i+1)-np.maximum(left, i))


def compliance(n, depth, active):
    """Eliminate all cells behind the active faces of a discrete half-channel."""
    if n < 2 or depth < 2:
        raise ValueError("Invalid channel dimensions")
    k = np.arange(n)
    # Rigid side walls give cosine modes at cell centres. Eliminate the interior
    # columns of each half-channel with the remote pressure held fixed.
    basis = np.cos((active[:, None]+.5)*k*np.pi/n)*np.sqrt(2/n)
    basis[:, 0] = 1/np.sqrt(n)
    mu = 4*np.sin(np.pi*k/(2*n))**2
    theta = np.arccosh(1+mu[1:]/2)
    ratio = (np.exp(-theta)*np.expm1(-2*theta*(depth-2))/np.expm1(-2*theta*(depth-1)))
    admittance = 1+mu
    admittance[0] = 1/(depth-1)
    admittance[1:] -= ratio
    return (basis/admittance) @ basis.T


def resistance(n, depth, conductance):
    """Return pressure drop per total unit flux between two constant-pressure planes."""
    if conductance.shape != (n,) or not np.all(np.isfinite(conductance) & (conductance >= 0)):
        raise ValueError("Invalid slit conductance")
    active = np.flatnonzero(conductance > 0)
    if not len(active):
        return np.inf
    green = compliance(n, depth, active)
    # Antisymmetry puts twice the terminal pressure across each link.
    system = green+np.diag(.5/conductance[active])
    flux = np.linalg.solve(system, np.ones(len(active)))
    return 2/flux.sum()


def excess(n, distance, width, offset=0., depth=None):
    """Return the equivalent extra duct length divided by pitch, for a plug of air."""
    if distance <= 0:
        raise ValueError("Expected distinct terminals")
    depth = n if depth is None else depth
    flow = fractions(n, width, offset)/distance
    return resistance(n, depth, flow)-(2*(depth-1)+distance)/n


def audit():
    """Compare the plug model with a sequence of finer meshes of a thin slit."""
    pitch = PITCH
    width = GAP/pitch
    print("Cells per pitch, link length in cells, offset in cells, excess length in metres")
    for n in (35, 105, 315, 945, 2835):
        print(n, 1, 0, f"{pitch*excess(n, 1, width):.6f}")
    for n in (7, 15):
        for distance in (2, 3):
            for offset in (0., .5):
                print(n, distance, offset, f"{pitch*excess(n, distance, width, offset):.6f}")


def footprint(offset, width):
    """Integrate linear interpolation weights over a slit, in units of one cell."""
    if abs(offset) > .5 or not 0 < width < 1:
        raise ValueError("Expected a slit narrower than one cell")
    a, b = offset-width/2, offset+width/2
    left = (min(a, 0.)**2-min(b, 0.)**2)/(2*width)
    right = (max(b, 0.)**2-max(a, 0.)**2)/(2*width)
    return np.array([left, 1-left-right, right])


def spread(slits, rotation, dx, origin):
    """Project the slit centre and width onto three adjacent columns per horizontal strip."""
    if round(PITCH/dx) != 7:
        raise ValueError("Expected the coarse seating grid")
    for lower, along, height in slits:
        centre = (rotation @ lower-origin)/dx
        slope = rotation @ along
        if abs(slope[1]) < .99:
            raise ValueError("Expected the CR4 row orientation")
        y = round(centre[1])
        weights = footprint(centre[1]-y, GAP*abs(slope[1])/dx)
        for z, wz in links.intervals(centre[2]+.5*height/dx, height/dx):
            for col, w in enumerate(weights):
                if w > 0:
                    j = y+col-1
                    x = centre[0]+(j-centre[1])*slope[0]/slope[1]
                    yield round(x), j, z, w*wz*GAP/dx, col, dx


def match(weights, distances, target):
    """Match the extra static length in pitch units using a common positive multiplier."""
    n = 7
    if weights.ndim != 2 or weights.shape[1] != 3 or distances.shape != weights.shape:
        raise ValueError("Expected three local columns per strip")
    if (np.any(weights < 0) or not np.allclose(weights.sum(1), 1.) or
            np.any(distances[weights > 0] < 2) or not np.isfinite(target) or target <= 0):
        raise ValueError("Invalid slit footprint or reference")
    green = compliance(n, n, np.arange(2, 5))
    # Approximate the staggered planes by their area-weighted separation.
    expected = target+(2*(n-1)+np.sum(weights*distances, axis=1))/n
    shape = weights/np.where(weights > 0, distances, 1)

    def evaluate(scale):
        g = shape*scale[:, None]
        matrix = np.eye(3)+2*g[:, :, None]*green
        flux = np.linalg.solve(matrix, (2*g)[:, :, None])[:, :, 0]
        return 2/flux.sum(1)

    lo, hi = np.zeros(len(weights)), np.full(len(weights), 16.)
    if np.any(evaluate(hi) >= expected):
        raise ValueError("Unreachable slit resistance")
    for _ in range(40):
        mid = (lo+hi)/2
        more = evaluate(mid) > expected
        lo, hi = np.where(more, mid, lo), np.where(more, hi, mid)
    np.testing.assert_allclose(evaluate(hi), expected, atol=1e-10, rtol=0)
    return shape*hi[:, None]


def assign(air, pieces, transmit, mode):
    """Compare identical air terminals with no flow, plug flow and a thin aperture."""
    parts = np.asarray(list(pieces))
    left, right, area, length = links.channels(air, parts[:, :4])
    if len(area) != len(parts) or mode not in MODES or transmit != (mode != "zero"):
        raise ValueError("Unexpected open cells or transmission setting")
    col = parts[:, 4].astype(int)
    # Each strip has a centre column and up to two neighbours in increasing order.
    strip = np.cumsum(np.r_[True, np.diff(col) <= 0])-1
    shape = strip[-1]+1, 3
    a, d = np.zeros(shape), np.zeros(shape)
    a[strip, col], d[strip, col] = area, length
    dx = parts[0, 5]
    if np.any(parts[:, 5] != dx) or np.any(a[:, 1] <= 0) or np.any(a.sum(1) > GAP/dx+1e-12):
        raise ValueError("Missing or repeated slit strip")
    weight = area/length
    if mode == "thin":
        target = excess(2835, 1, GAP/PITCH)
        total = a.sum(1, keepdims=True)
        wz = total*dx/GAP
        weight = (wz*match(a/total, d, target))[strip, col]
    if len(np.unique(np.r_[left, right])) != 2*len(area):
        raise ValueError("Separate apertures share an air terminal")
    if not np.all((weight > 0) & (weight < 1)):
        raise ValueError("Expected less than one additional face per cell")
    print(f"Static slit {mode}, links {len(area)}, strips {len(a)}, max {weight.max():.7f}")
    return left, right, weight if transmit else np.zeros_like(weight)


def run(chart, sofa, folder, checks, output, unit, mode):
    """Keep the original contact geometry and isolate one closure per capture."""
    def connect(air, pieces, transmit):
        return assign(air, pieces, transmit, mode)

    with patch.object(links, "raster", spread), patch.object(links, "make_links", connect):
        links.run(chart, sofa, folder, checks, output, unit, 9, mode != "zero")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    cmd = parser.add_subparsers(dest="action", required=True)
    cmd.add_parser("audit")
    capture = cmd.add_parser("capture")
    for name in ("chart", "sofa", "folder", "checks", "output"):
        capture.add_argument(name, type=Path)
    capture.add_argument("unit", choices=UNITS)
    capture.add_argument("mode", choices=MODES)
    args = vars(parser.parse_args())
    if args.pop("action") == "audit":
        audit()
    else:
        run(**args)
