"""Find planes and measure distances to surfaces."""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .scene import SceneData


@dataclass
class Plane:
    normal: np.ndarray      # unit
    d: float                # plane: dot(n, x) = d
    material: int
    area: float
    tris: np.ndarray        # triangle indices belonging to this patch


def extract_planes(scene: SceneData, max_planes: int = 48, quant: float = 1e-3):
    """Group coplanar, same-material triangles into planar patches, the
    max_planes largest. Returns (planes, tri_plane), -1 = no patch."""
    tv = scene.tri_verts.astype(np.float64)
    e1 = tv[:, 1] - tv[:, 0]
    e2 = tv[:, 2] - tv[:, 0]
    ng = np.cross(e1, e2)
    area2 = np.linalg.norm(ng, axis=1)
    ok = area2 > 1e-12
    n = np.zeros_like(ng)
    n[ok] = ng[ok] / area2[ok, None]
    # canonical orientation so opposite windings merge
    flip = (n[:, 0] < -quant) | ((np.abs(n[:, 0]) <= quant) & (n[:, 1] < -quant)) \
        | ((np.abs(n[:, 0]) <= quant) & (np.abs(n[:, 1]) <= quant) & (n[:, 2] < 0))
    n[flip] *= -1.0
    d = np.einsum('ij,ij->i', n, tv[:, 0])

    keys = {}
    groups = []
    for i in range(scene.n_tris):
        if not ok[i]:
            continue
        key = (int(round(n[i, 0] / quant)), int(round(n[i, 1] / quant)),
               int(round(n[i, 2] / quant)), int(round(d[i] / (quant * 10))),
               int(scene.tri_mat[i]))
        g = keys.get(key)
        if g is None:
            keys[key] = len(groups)
            groups.append([i])
        else:
            groups[g].append(i)

    areas = 0.5 * area2
    planes = []
    for g in groups:
        idx = np.asarray(g, dtype=np.int64)
        a = float(areas[idx].sum())
        i0 = idx[0]
        planes.append(Plane(n[i0].copy(), float(d[i0]),
                            int(scene.tri_mat[i0]), a, idx))
    planes.sort(key=lambda p: -p.area)
    planes = planes[:max_planes]

    tri_plane = np.full(scene.n_tris, -1, dtype=np.int32)
    for pid, p in enumerate(planes):
        tri_plane[p.tris] = pid
    return planes, tri_plane


def surface_dims(scene: SceneData, quant: float = 1e-3, weld: float = 1e-4):
    """Per triangle (l, w) in metres of the surface it belongs to: a connected patch of
    coplanar, same-material triangles (sharing a vertex). l = its largest extent along
    its principal in-plane axis, w = area / l (the rectangle of the same area and
    length: exact for a rectangle, narrower for irregular shapes). For the
    reflection-based scattering of Christensen & Rindel (Forum Acusticum 2005)."""
    tv = scene.tri_verts.astype(np.float64)
    nt = len(tv)
    ng = np.cross(tv[:, 1] - tv[:, 0], tv[:, 2] - tv[:, 0])
    area2 = np.linalg.norm(ng, axis=1)
    ok = area2 > 1e-12
    n = np.zeros_like(ng)
    n[ok] = ng[ok] / area2[ok, None]
    flip = (n[:, 0] < -quant) | ((np.abs(n[:, 0]) <= quant) & (n[:, 1] < -quant)) \
        | ((np.abs(n[:, 0]) <= quant) & (np.abs(n[:, 1]) <= quant) & (n[:, 2] < 0))
    n[flip] *= -1.0
    d = np.einsum('ij,ij->i', n, tv[:, 0])
    key = np.concatenate([np.round(n / quant), np.round(d / (quant * 10))[:, None],
                          np.asarray(scene.tri_mat, dtype=np.float64)[:, None]],
                         axis=1).astype(np.int64)
    _, plane_id = np.unique(key, axis=0, return_inverse=True)
    plane_id = plane_id.reshape(-1)
    _, vid = np.unique(np.round(tv.reshape(-1, 3) / weld).astype(np.int64), axis=0,
                       return_inverse=True)
    vid = vid.reshape(nt, 3)
    parent = np.arange(nt)

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    first = {}
    for t in np.flatnonzero(ok):
        for v in vid[t]:
            k = (int(plane_id[t]), int(v))
            if k in first:
                a, b = find(t), find(first[k])
                if a != b:
                    parent[a] = b
            else:
                first[k] = t
    root = np.array([find(i) for i in range(nt)])
    tri_l = np.zeros(nt, dtype=np.float32)
    tri_w = np.zeros(nt, dtype=np.float32)
    for r in np.unique(root[ok]):
        idx = np.flatnonzero((root == r) & ok)
        p = tv[idx].reshape(-1, 3)
        nn = n[idx[0]]
        ref = np.array([1.0, 0.0, 0.0]) if abs(nn[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
        u = ref - nn * np.dot(ref, nn)
        u /= np.linalg.norm(u)
        v = np.cross(nn, u)
        q = np.unique(np.round(np.stack([p @ u, p @ v], axis=1) / weld), axis=0) * weld
        q -= q.mean(axis=0)              # shared corners counted once (else the axis tilts)
        _, vec = np.linalg.eigh(q.T @ q)
        ext = np.ptp(q @ vec, axis=0)
        l = float(max(ext.max(), 1e-6))
        a = float(0.5 * area2[idx].sum())
        tri_l[idx] = l
        tri_w[idx] = min(a / l, l)
    return tri_l, tri_w


def distance_to_surfaces(points, tri):
    """Minimal point-triangle distance (m) for each point."""
    pts = np.asarray(points, dtype=float).reshape(-1, 3)
    a, b, c = tri[:, 0], tri[:, 1], tri[:, 2]
    ab, ac = b - a, c - a
    out = np.empty(len(pts))
    for k, p in enumerate(pts):
        ap = p - a
        d1 = np.einsum("ij,ij->i", ab, ap)
        d2 = np.einsum("ij,ij->i", ac, ap)
        n = np.cross(ab, ac)
        nn = np.einsum("ij,ij->i", n, n)
        # barycentric projection, then clamp to the triangle
        bp = p - b
        d3 = np.einsum("ij,ij->i", ab, bp)
        d4 = np.einsum("ij,ij->i", ac, bp)
        cp = p - c
        d5 = np.einsum("ij,ij->i", ab, cp)
        d6 = np.einsum("ij,ij->i", ac, cp)
        va = d3 * d6 - d5 * d4
        vb = d5 * d2 - d1 * d6
        vc = d1 * d4 - d3 * d2
        denom = np.where(va + vb + vc == 0, 1.0, va + vb + vc)
        v_ = vb / denom
        w_ = vc / denom
        proj = a + ab * v_[:, None] + ac * w_[:, None]
        interior = (va >= 0) & (vb >= 0) & (vc >= 0) & (nn > 0)
        dist = np.where(interior, np.linalg.norm(p - proj, axis=1), np.inf)
        for s0, s1 in ((a, b), (b, c), (c, a)):
            seg = s1 - s0
            L = np.einsum("ij,ij->i", seg, seg)
            t = np.clip(np.einsum("ij,ij->i", p - s0, seg) / np.where(L > 0, L, 1.0), 0, 1)
            dist = np.minimum(dist, np.linalg.norm(p - (s0 + seg * t[:, None]), axis=1))
        out[k] = float(dist.min())
    return out
