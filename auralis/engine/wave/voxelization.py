"""Voxelize scenes and reuse grids between solves."""
from __future__ import annotations

import contextlib
import os
from dataclasses import dataclass, field
from typing import Tuple

import numpy as np


@dataclass
class VoxelGrid:
    solid: np.ndarray          # (nx, ny, nz) bool
    mat: np.ndarray            # (nx, ny, nz) int32, -1 = no boundary
    origin: np.ndarray         # center of cell (0, 0, 0)
    dx: float
    air: np.ndarray = field(default=None)   # bool, flooded from the source
    nrmq: np.ndarray = field(default=None)  # (nx, ny, nz, 3) uint8: |n| * 255
                                            # of the nearest triangle

    @property
    def shape(self):
        return self.solid.shape

    def index_of(self, pos) -> Tuple[int, int, int]:
        i = np.rint((np.asarray(pos, float) - self.origin) / self.dx)
        return tuple(int(v) for v in i)


# Grids of the previous runs, reused when a scene runs again with the same geometry and
# cell size (one FDTD per source would otherwise rebuild an identical grid). Copies are
# returned, so the reuse is bit-identical. AURALIS_FDTD_GRID_CACHE=0 turns it off.
_VOX_CACHE: dict = {}
_CONF_CACHE: dict = {}
_CACHE_SIZE = 2


def _cache_on():
    return os.environ.get("AURALIS_FDTD_GRID_CACHE", "1") != "0"


# Grids kept between the runs of one series (keep_grids): the FdtdGrid objects of the scene
# and of the empty open-domain pass, and their native sessions. The grid stays on the GPUs
# and each run only places its source and probes. A walking listener runs the same grid
# hundreds of times.
_KEEP = {"depth": 0, "grids": {}, "sessions": {}, "vox": {}, "airkey": {}}


@contextlib.contextmanager
def keep_grids():
    """Within this block, run_low_band keeps its grids (host and GPU) from one call to the
    next when nothing but the source and the probes changes; released on exit."""
    _KEEP["depth"] += 1
    try:
        yield
    finally:
        _KEEP["depth"] -= 1
        if _KEEP["depth"] == 0:
            release_kept_grids()


def release_kept_grids():
    """Destroy the kept native sessions and drop the kept grids."""
    import ctypes as ct
    for lib, handle, _grid in _KEEP["sessions"].values():
        try:
            fd = lib.aur_fdtd_session4m_destroy
            fd.restype = None
            fd.argtypes = [ct.c_void_p]           # a pointer: never let ctypes pass a C int
            fd(ct.c_void_p(handle))
        except Exception as exc:
            print("[Auralis] WARNING: FDTD session release failed (%s)" % exc)
    _KEEP["sessions"].clear()
    _KEEP["grids"].clear()
    _KEEP["vox"].clear()
    _KEEP["airkey"].clear()
    _KEEP.pop("mem_ok", None)


def _kept_grid(key, build):
    """build() once per key while keep_grids() is active; plain build() otherwise."""
    if _KEEP["depth"] <= 0:
        return build()
    g = _KEEP["grids"].get(key)
    if g is None:
        g = build()
        _KEEP["grids"][key] = g
    return g


def _cache_put(cache, key, value):
    cache.pop(key, None)
    cache[key] = value
    while len(cache) > _CACHE_SIZE:
        cache.pop(next(iter(cache)))


def _geometry_key(scene):
    import hashlib
    h = hashlib.sha1(np.ascontiguousarray(scene.tri_verts, dtype=np.float64).tobytes())
    h.update(np.ascontiguousarray(scene.tri_mat, dtype=np.int64).tobytes())
    return h.hexdigest()


def _air_key(air):
    import hashlib
    hit = _KEEP["airkey"].get(id(air)) if _KEEP["depth"] > 0 else None
    if hit is not None and hit[0] is air:
        return hit[1]
    key = hashlib.sha1(np.packbits(air.ravel()).tobytes()).hexdigest() + str(air.shape)
    if _KEEP["depth"] > 0:                     # the kept voxel grids are not modified
        _KEEP["airkey"][id(air)] = (air, key)
    return key


def _read_only(v):
    """Every array in v (nested tuples, lists, dicts) made read-only, in place."""
    if isinstance(v, np.ndarray):
        v.flags.writeable = False
    elif isinstance(v, (tuple, list)):
        for x in v:
            _read_only(x)
    elif isinstance(v, dict):
        for x in v.values():
            _read_only(x)


def cached_conformal(scene, vox, **kwargs):
    """conformal_corrections, reused across the runs of an identical grid (copies).

    The first run gets the cached arrays themselves, read-only: an in-place change raises
    instead of reaching the cache, and the face weights of a large grid (48 bytes per air
    cell) are not copied. Later runs get writable copies."""
    import copy
    from .conformal import conformal_corrections
    key = (_geometry_key(scene), float(vox.dx), tuple(np.round(vox.origin, 12)), vox.shape,
           _air_key(vox.air), tuple(sorted(kwargs.items())))
    from ..cachestats import count
    count("conformal", _cache_on() and key in _CONF_CACHE)
    if _cache_on() and key in _CONF_CACHE:
        return copy.deepcopy(_CONF_CACHE[key]) + (True,)
    out = conformal_corrections(scene, vox, **kwargs)
    if _cache_on():
        _read_only(out)
        _cache_put(_CONF_CACHE, key, out)
        out = (out[0], out[1], dict(out[2]))      # the caller may pop from its stats
    return out + (False,)


def voxelize(scene, dx: float, src_pos, margin_cells: int = 2,
             include_points=None, box=None) -> VoxelGrid:
    """Voxelize the scene.

    A cell within 0.87 dx of a triangle is solid, with the material of the nearest one. The
    air is the component connected to the source. box: (lo, hi) corners of the domain instead
    of the bounding box of the geometry and the points. The geometry is cut at the box,
    margin included."""
    tv = np.asarray(scene.tri_verts, dtype=np.float64)
    lo = tv.reshape(-1, 3).min(axis=0)
    hi = tv.reshape(-1, 3).max(axis=0)
    if box is not None:
        lo, hi = np.asarray(box[0], dtype=np.float64), np.asarray(box[1], dtype=np.float64)
    elif include_points is not None:
        # The domain must hold the source and receivers: in an open scene the
        # bounding box of the geometry alone can be flat or too small.
        pts = np.atleast_2d(np.asarray(include_points, dtype=np.float64))
        pad = 6.0 * dx
        lo = np.minimum(lo, pts.min(axis=0) - pad)
        hi = np.maximum(hi, pts.max(axis=0) + pad)
    lo = lo - margin_cells * dx
    hi = hi + margin_cells * dx
    n = np.maximum(np.ceil((hi - lo) / dx).astype(int) + 1, 4)
    origin = lo
    key = (_geometry_key(scene), float(dx), tuple(np.round(origin, 12)), tuple(int(v) for v in n))
    from ..cachestats import count
    count("voxels", key in _KEEP["vox"] or (_cache_on() and key in _VOX_CACHE))
    if _KEEP["depth"] > 0:
        # Within keep_grids() the voxel grid itself is reused when the source lies in its
        # air. No copy is needed: run_low_band does not modify it.
        kv = _KEEP["vox"].get(key)
        if kv is not None:
            si = kv.index_of(src_pos)
            if all(0 <= si[k] < kv.shape[k] for k in range(3)) and kv.air[si]:
                return kv
    hit = _VOX_CACHE.get(key) if _cache_on() else None
    if hit is not None:
        from . import gridnative
        cp = gridnative.copy                   # tens of GB on a large grid: on all threads
        g = VoxelGrid(solid=cp(hit["solid"]), mat=cp(hit["mat"]), origin=origin.copy(),
                      dx=dx, nrmq=cp(hit["nrmq"]))
        _flood_air(g, src_pos, hit["airs"])
        if _KEEP["depth"] > 0:
            _KEEP["vox"][key] = g
        return g
    from . import gridnative
    if gridnative.lib() is not None:
        solid, matid, nrmq = gridnative.voxelize_tris(tv, scene.tri_mat, origin, dx, n)
    else:
        solid, matid, nrmq = _voxelize_tris_python(tv, scene.tri_mat, origin, dx, n)
    g = VoxelGrid(solid=solid, mat=matid, origin=origin, dx=dx, nrmq=nrmq)
    airs = []
    if _cache_on():
        cp = gridnative.copy
        _cache_put(_VOX_CACHE, key, {"solid": cp(solid), "mat": cp(matid),
                                     "nrmq": cp(nrmq), "airs": airs})
    _flood_air(g, src_pos, airs)
    if _KEEP["depth"] > 0:
        _KEEP["vox"][key] = g
    return g


def _voxelize_tris_python(tv, tri_mat, origin, dx, n):
    """Python reference of the triangle loop of voxelize (native: gridnative)."""
    solid = np.zeros(tuple(n), dtype=bool)
    matid = np.full(tuple(n), -1, dtype=np.int32)
    best = np.full(tuple(n), np.inf, dtype=np.float32)
    nrmq = np.full(tuple(n) + (3,), 255, dtype=np.uint8)
    e1 = tv[:, 1] - tv[:, 0]
    e2 = tv[:, 2] - tv[:, 0]
    tn = np.cross(e1, e2)
    tn /= np.maximum(np.sqrt(_dot3(tn, tn))[:, None], 1e-30)
    tnq = np.minimum(np.abs(tn) * 255.0, 255.0).astype(np.uint8)

    rad = 0.5 * np.sqrt(3.0) * dx
    for t in range(len(tv)):
        a, b, c = tv[t]
        tlo = np.minimum(np.minimum(a, b), c) - rad
        thi = np.maximum(np.maximum(a, b), c) + rad
        i0 = np.maximum(np.floor((tlo - origin) / dx).astype(int), 0)
        i1 = np.minimum(np.ceil((thi - origin) / dx).astype(int) + 1, n)
        if np.any(i0 >= i1):
            continue
        gx = origin[0] + dx * np.arange(i0[0], i1[0])
        gy = origin[1] + dx * np.arange(i0[1], i1[1])
        gz = origin[2] + dx * np.arange(i0[2], i1[2])
        P = np.stack(np.meshgrid(gx, gy, gz, indexing="ij"),
                     axis=-1).reshape(-1, 3)
        d = _point_tri_dist(P, a, b, c).reshape(i1[0] - i0[0],
                                                i1[1] - i0[1],
                                                i1[2] - i0[2])
        sub = (slice(i0[0], i1[0]), slice(i0[1], i1[1]),
               slice(i0[2], i1[2]))
        hit = d <= rad
        upd = hit & (d < best[sub])
        solid[sub] |= hit
        matid[sub][upd] = int(tri_mat[t])
        nq = nrmq[sub]
        nq[upd] = tnq[t]
        nrmq[sub] = nq
        bb = best[sub]
        bb[upd] = d[upd]
        best[sub] = bb
    return solid, matid, nrmq


def _flood_air(g, src_pos, airs):
    """Set g.air to the air component connected to the source cell.

    A component already flooded that holds the source is reused as a copy. Otherwise it is
    flooded and remembered in `airs`."""
    from . import gridnative
    solid = g.solid
    n = solid.shape
    si = g.index_of(src_pos)
    if not all(0 <= si[k] < n[k] for k in range(3)) or solid[si]:
        raise ValueError("FDTD source inside a solid or outside the grid "
                         "(cell %s)" % (si,))
    for known in airs:
        if known[si]:
            g.air = gridnative.copy(known)
            return
    if gridnative.lib() is not None:
        g.air = gridnative.flood(solid, si)
        airs.append(gridnative.copy(g.air))
        return
    air = np.zeros_like(solid)
    air[si] = True
    open_ = ~solid
    while True:
        grown = air.copy()
        grown[1:, :, :] |= air[:-1, :, :]
        grown[:-1, :, :] |= air[1:, :, :]
        grown[:, 1:, :] |= air[:, :-1, :]
        grown[:, :-1, :] |= air[:, 1:, :]
        grown[:, :, 1:] |= air[:, :, :-1]
        grown[:, :, :-1] |= air[:, :, 1:]
        grown &= open_
        if grown.sum() == air.sum():
            break
        air = grown
    g.air = air
    airs.append(air.copy())


def _dot3(X, v):
    """Dot products over the last axis in a fixed order, (x0 v0 + x1 v1) + x2 v2.

    Never replace with @: BLAS sums in an order that depends on the array size and the CPU.
    The native grid builder (aur_grid.cpp) uses this exact order, so both agree bit for bit."""
    return (X[..., 0] * v[..., 0] + X[..., 1] * v[..., 1]) + X[..., 2] * v[..., 2]


def _point_tri_dist(P, a, b, c):
    """Point-triangle distance, vectorized over P (N, 3)."""
    ab = b - a
    ac = c - a
    ap = P - a
    d1 = _dot3(ap, ab)
    d2 = _dot3(ap, ac)
    bp = P - b
    d3 = _dot3(bp, ab)
    d4 = _dot3(bp, ac)
    cp = P - c
    d5 = _dot3(cp, ab)
    d6 = _dot3(cp, ac)

    va = d3 * d6 - d5 * d4
    vb = d5 * d2 - d1 * d6
    vc = d1 * d4 - d3 * d2
    denom = va + vb + vc
    denom = np.where(np.abs(denom) < 1e-30, 1e-30, denom)
    v = vb / denom
    w = vc / denom
    proj = a + np.outer(v, ab) + np.outer(w, ac)
    inside = (d1 >= 0) | True                     # in-plane projection
    r = P - proj
    face = np.sqrt(_dot3(r, r))

    def seg(p, q):
        pq = q - p
        t = np.clip(_dot3(P - p, pq) / float(_dot3(pq, pq)), 0.0, 1.0)
        r = P - (p + np.outer(t, pq))
        return np.sqrt(_dot3(r, r))

    inface = ((va >= 0) & (vb >= 0) & (vc >= 0))
    d = np.where(inface & inside, face,
                 np.minimum(np.minimum(seg(a, b), seg(b, c)), seg(c, a)))
    return d
