"""Diffuse energy exchange between two rooms connected by an opening."""
from dataclasses import dataclass

import numpy as np


def _negative_side(height):
    """Fraction and first height moment of each triangle below the cutting plane."""
    a, b, c = np.sort(height, axis=1).T
    fraction = (c <= 0).astype(float)
    moment = fraction * height.mean(axis=1)
    # A cut separates a small triangle at one end and a quadrilateral at the other.
    # Both new vertices lie at zero height, so the triangle centroid is at h/3.
    for sign, tip, other in ((1, a, c), (-1, c, a)):
        mask = (a < 0) & (c > 0) & ((b >= 0) if sign == 1 else (b < 0))
        h = tip[mask]
        part = h**2 / ((h - other[mask]) * (h - b[mask]))
        fraction[mask] = (sign < 0) + sign * part
        moment[mask] = (sign < 0) * height[mask].mean(axis=1) + sign * part * h / 3
    return fraction, moment


@dataclass
class Rooms:
    """Volumes in m³, octave wall losses per metre and opening area in m²."""
    normal: np.ndarray
    offset: float
    volumes: np.ndarray
    losses: np.ndarray
    opening: float

    def side(self, point):
        """Return the room index for a position in metres outside the dividing plane."""
        height = np.dot(self.normal, point) - self.offset
        if abs(height) < 1e-7:
            raise ValueError("A source or receiver lies on the coupling plane")
        return int(height > 0)


def _assign_surfaces(walls, area, shares):
    """Replace clipped triangle areas with explicit exposed fractions on each side."""
    if not isinstance(shares, (list, tuple)):
        raise ValueError("surface_shares must be a sequence of triangle and fraction triples")
    seen = set()
    for row in shares:
        if not isinstance(row, (list, tuple)) or len(row) != 3:
            raise ValueError("Expected triangle index, negative share and positive share")
        i, left, right = row
        if type(i) is not int or not 0 <= i < len(area) or i in seen:
            raise ValueError("Invalid or repeated triangle index in surface_shares")
        seen.add(i)
        if (any(type(x) not in (int, float) for x in (left, right))
                or not (0 <= left <= 1 and 0 <= right <= 1 and left + right <= 1)):
            raise ValueError("Exposed fractions must be non-negative and sum to at most one")
        walls[:, i] = area[i] * np.array([left, right])


def partition(scene, normal, offset_m, opening_m2, *, surface_shares=None):
    """Split an opaque enclosure at a plane with a specified free opening in m²."""
    from .eyring import enclosure

    volume, _ = enclosure(scene)
    axis = np.asarray(normal, dtype=float)
    if axis.shape != (3,) or not np.isclose(np.linalg.norm(axis), 1., rtol=1e-7):
        raise ValueError("The coupling plane needs a unit normal")
    if not np.isfinite(offset_m) or not np.isfinite(opening_m2) or opening_m2 < 0:
        raise ValueError("Expected a finite plane offset and non-negative opening area")
    v = scene.tri_verts.astype(float)
    face = .5 * np.cross(v[:, 1] - v[:, 0], v[:, 2] - v[:, 0])
    area = np.linalg.norm(face, axis=1)
    height = v @ axis - offset_m
    fraction, moment = _negative_side(height)
    projected = face @ axis
    # The closing cap at height zero adds no volume to the divergence integral.
    signed = height.mean(axis=1) @ projected
    on_plane = np.all(height == 0, axis=1)
    fraction[on_plane] = projected[on_plane] * signed > 0
    left = moment @ projected
    volumes = np.sign(signed) * np.array([left, signed - left])
    if np.min(volumes) <= 0 or abs(abs(signed) - volume) > .05 * volume:
        raise ValueError("The coupling plane must divide the room into two valid volumes")
    walls = np.stack([fraction, 1 - fraction]) * area
    if surface_shares is not None:
        _assign_surfaces(walls, area, surface_shares)
    surfaces = walls.sum(axis=1)
    if np.any(surfaces <= 0) or opening_m2 > np.min(surfaces):
        raise ValueError("Invalid wall or opening area for coupled rooms")
    alpha = (walls @ scene.absorption[scene.tri_mat]) / surfaces[:, None]
    if np.any(alpha >= 1):
        raise ValueError("A fully absorbing zone cannot support a coupled diffuse tail")
    losses = -np.log1p(-alpha) * (surfaces / (4 * volumes))[:, None]
    return Rooms(axis, offset_m, volumes, losses, opening_m2)


def exchange(rooms, src, rcv, air, c, dt, bins, power=1.):
    """Integrate both decay modes per octave, in inverse square metres per bin."""
    from .eyring import energy

    i, j = rooms.side(src), rooms.side(rcv)
    v = rooms.volumes
    # Scaling energy density by sqrt(volume) makes the exchange matrix symmetric.
    link = rooms.opening / 4
    matrix = np.zeros((rooms.losses.shape[1], 2, 2))
    matrix[:, 0, 0] = rooms.losses[0] + air + link / v[0]
    matrix[:, 1, 1] = rooms.losses[1] + air + link / v[1]
    matrix[:, 0, 1] = matrix[:, 1, 0] = -link / np.sqrt(v[0] * v[1])
    rates, modes = np.linalg.eigh(matrix)
    factors = modes[:, i, :] * modes[:, j, :]
    response = sum(factors[:, k, None] * energy(
        np.sqrt(v[i] * v[j]), np.maximum(rates[:, k], 0.), c, dt, bins, power)
        for k in range(2))
    return np.maximum(response, 0.)
