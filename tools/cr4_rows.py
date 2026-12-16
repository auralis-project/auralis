"""Add idealized rigid row backs to the CR4 main floor for the wave calculation."""
from copy import copy
from functools import wraps

import numpy as np

from auralis.engine.fdtd import wall_frame_angle

# The BRAS simplification sheet gives these counts on each side of the main aisle.
COUNTS = [17] + [19]*5 + [20]*6 + [21]*6 + [20]*3 + [12]
DEPTH = .5
OPTIONS = ("raised", "floor")


def section(triangles, normal, offset):
    """Intersect the seating triangles with a vertical plane. Return runs along y."""
    points = []
    for t in triangles:
        signed = t @ normal - offset
        edges = np.flatnonzero((signed < 0) != (np.roll(signed, -1) < 0))
        if not len(edges):
            continue
        a, b = edges, (edges+1) % 3
        f = signed[a] / (signed[a]-signed[b])
        p = t[a] + f[:, None]*(t[b]-t[a])
        points.append(p[np.argsort(p[:, 1])])
    spans = []
    for start, end in sorted(points, key=lambda x: x[0, 1]):
        if spans and abs(start[1] - spans[-1][1][1]) < 1e-4:
            spans[-1][1] = end
        else:
            spans.append([start, end])
    return np.asarray(spans)


def runs(scene):
    """Cut 22 equally spaced sections through each half of the sloping audience area."""
    index = scene.mat_names.index("mat_CR4_seating")
    t = scene.tri_verts[scene.tri_mat == index].astype(float)
    t = t[t[:, :, 2].max(axis=1) <= 1.001]
    if abs(scene.triangle_areas()[scene.tri_mat == index].sum() - 557.42) > .02:
        raise ValueError("Unexpected seating area")
    for side in (-1, 1):
        mirror = np.array([1., side, 1.])
        half = t[t[:, :, 1].mean(axis=1)*side > 0] * mirror
        # The two front corners of the seating patch fix the direction of the rows.
        front = np.array([[3.1583, 2.0999, -.6797], [2.4713, 11.0001, -.7493]])
        for corner in front:
            if np.linalg.norm(half-corner, axis=2).min() > .001:
                raise ValueError("Missing CR4 front edge")
        dx, dy, _ = front[1]-front[0]
        width = np.hypot(dx, dy)/COUNTS[0]
        normal = np.array([dy, -dx, 0.])/np.hypot(dx, dy)
        coords = half @ normal
        pitch = np.ptp(coords)/len(COUNTS)
        if not .83 < pitch < .85:
            raise ValueError("Unexpected row pitch")
        for i, count in enumerate(COUNTS):
            spans = section(half, normal, coords.min() + (i+.5)*pitch)
            expected = 2 if i == len(COUNTS)-1 else 1
            if len(spans) != expected:
                raise ValueError(f"Unexpected seating sections in row {i+1}")
            for span in spans:
                # The patch widens between changes in seat count. Keep the spare space open.
                seats = count//expected
                delta = span[1]-span[0]
                ratio = seats*width/np.linalg.norm(delta[:2])
                if ratio > 1.001:
                    raise ValueError("Seat run exceeds the footprint")
                mid = span.mean(axis=0)
                yield i+1, seats, (mid + (span-mid)*ratio)*mirror


def row_scene(scene, mode):
    """Keep the original absorbing patch and add rigid vertical sheets in the wave mesh."""
    if mode not in OPTIONS:
        raise ValueError("Unknown row model")
    dz = np.array([0., 0., DEPTH])
    triangles = []
    for _, _, span in runs(scene):
        a, b = span + (dz if mode == "raised" else 0)
        triangles.extend([[a, b, b+dz], [a, b+dz, a+dz]])
    result = copy(scene)
    result.tri_verts = np.concatenate((scene.tri_verts, np.asarray(triangles, np.float32)))
    result.tri_mat = np.append(scene.tri_mat, np.full(len(triangles), scene.n_mats, np.int32))
    result.mat_names = [*scene.mat_names, "rigid_rows"]
    result.mat_phys = [*scene.mat_phys, None]
    result.mat_alpha_full = [*scene.mat_alpha_full, None]
    for field in ("absorption", "scattering", "transmission"):
        values = getattr(scene, field)
        setattr(result, field, np.vstack((values, np.zeros_like(values[:1]))))
    if abs(wall_frame_angle(result)-wall_frame_angle(scene)) > 1e-7:
        raise ValueError("Rows changed the wall frame")
    return result


def wave_with_rows(solve, mode):
    """Isolate the geometry change from ray tracing, room volume and image sources."""
    @wraps(solve)
    def wave(scene, *args, **kwargs):
        return solve(row_scene(scene, mode), *args, **kwargs)

    return wave
