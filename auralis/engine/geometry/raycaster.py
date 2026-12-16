"""Trace rays with NumPy."""
from __future__ import annotations

import numpy as np

from ..acoustics.bands import N_BANDS
from .scene import SceneData

_EPS = 1e-4


class NumpyRaycaster:
    """Batched Moller-Trumbore over the whole triangle list, chunked to
    bound the working set. Slower than the BVH kernel, dependency-free."""

    MAX_PAIRS = 6_000_000

    def __init__(self, scene: SceneData):
        tv = scene.tri_verts.astype(np.float64)
        self.v0 = np.ascontiguousarray(tv[:, 0])
        self.e1 = np.ascontiguousarray(tv[:, 1] - tv[:, 0])
        self.e2 = np.ascontiguousarray(tv[:, 2] - tv[:, 0])
        ng = np.cross(self.e1, self.e2)
        nl = np.linalg.norm(ng, axis=1, keepdims=True)
        nl[nl == 0] = 1.0
        self.normals = ng / nl
        self.n_tris = len(self.v0)
        self.tri_mat = scene.tri_mat

    def _intersect_chunk(self, o, d, j0, j1, t_best, i_best, any_hit, t_max):
        """Rays (N,3) against triangles [j0:j1)."""
        v0 = self.v0[j0:j1]           # (M,3)
        e1 = self.e1[j0:j1]
        e2 = self.e2[j0:j1]
        # p = d x e2 -> (N,M,3)
        p = np.cross(d[:, None, :], e2[None, :, :])
        det = np.einsum('mk,nmk->nm', e1, p)
        inv = np.where(np.abs(det) > 1e-12, 1.0 / np.where(det == 0, 1.0, det), 0.0)
        tv = o[:, None, :] - v0[None, :, :]
        u = np.einsum('nmk,nmk->nm', tv, p) * inv
        q = np.cross(tv, e1[None, :, :])
        v = np.einsum('nk,nmk->nm', d, q) * inv
        t = np.einsum('mk,nmk->nm', e2, q) * inv
        ok = ((np.abs(det) > 1e-12)
              & (u >= -1e-6) & (u <= 1.0 + 1e-6)
              & (v >= -1e-6) & (u + v <= 1.0 + 1e-6)
              & (t > _EPS))
        if t_max is not None:
            ok &= t < t_max[:, None]
        t = np.where(ok, t, np.inf)
        if any_hit:
            return ok.any(axis=1)
        jrel = np.argmin(t, axis=1)
        tj = t[np.arange(len(o)), jrel]
        better = tj < t_best
        t_best[better] = tj[better]
        i_best[better] = jrel[better] + j0
        return None

    def cast_batch(self, origins, dirs, t_max=None):
        """Nearest hit for N rays. Returns (tri_idx int32 (-1 = miss), t)."""
        o = np.asarray(origins, dtype=np.float64).reshape(-1, 3)
        d = np.asarray(dirs, dtype=np.float64).reshape(-1, 3)
        n = len(o)
        t_best = np.full(n, np.inf)
        i_best = np.full(n, -1, dtype=np.int64)
        tm = None if t_max is None else np.asarray(t_max, dtype=np.float64).reshape(-1)
        chunk = max(1, int(self.MAX_PAIRS // max(n, 1)))
        for j0 in range(0, self.n_tris, chunk):
            self._intersect_chunk(o, d, j0, min(self.n_tris, j0 + chunk),
                                  t_best, i_best, False, tm)
        return i_best.astype(np.int32), t_best

    def occluded_batch(self, origins, dirs, t_max):
        """True where any triangle blocks the segment within t_max."""
        o = np.asarray(origins, dtype=np.float64).reshape(-1, 3)
        d = np.asarray(dirs, dtype=np.float64).reshape(-1, 3)
        tm = np.asarray(t_max, dtype=np.float64).reshape(-1)
        n = len(o)
        blocked = np.zeros(n, dtype=bool)
        chunk = max(1, int(self.MAX_PAIRS // max(n, 1)))
        for j0 in range(0, self.n_tris, chunk):
            live = ~blocked
            if not live.any():
                break
            hit = self._intersect_chunk(o[live], d[live], j0,
                                        min(self.n_tris, j0 + chunk),
                                        None, None, True, tm[live])
            idx = np.where(live)[0]
            blocked[idx[hit]] = True
        return blocked

    def cast(self, o, d, t_max=np.inf):
        """Single-ray convenience. Returns (tri, t, normal) or
        (-1, inf, None)."""
        i, t = self.cast_batch(np.asarray(o)[None], np.asarray(d)[None],
                               np.asarray([t_max]))
        if i[0] < 0:
            return -1, np.inf, None
        return int(i[0]), float(t[0]), self.normals[int(i[0])].copy()

    def segment_transmission(self, a, b, transmission_table):
        """Product of the per-band transmission of every surface crossed by the
        open segment a->b (the permeation model of Vercidium's ray-traced audio).
        Returns (product, number of crossings)."""
        a = np.asarray(a, dtype=np.float64)
        b = np.asarray(b, dtype=np.float64)
        d = b - a
        dist = float(np.linalg.norm(d))
        out = np.ones(N_BANDS, dtype=np.float64)
        if dist < 1e-6:
            return out, 0
        d /= dist
        o = a.copy()
        remaining = dist - _EPS
        crossings = 0
        for _ in range(256):
            if remaining <= _EPS:
                break
            tri, t, _n = self.cast(o, d, remaining)
            if tri < 0:
                break
            m = int(np.clip(self.tri_mat[tri], 0, len(transmission_table) - 1))
            out *= transmission_table[m]
            crossings += 1
            o = o + d * (t + _EPS)
            remaining -= (t + _EPS)
            if out.max() < 1e-7:
                break
        return out, crossings


# Planar patches for the image-source method.
