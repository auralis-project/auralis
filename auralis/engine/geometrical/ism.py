"""Direct sound and low-order image sources, the paths the stochastic tracer leaves out."""

from __future__ import annotations

from collections import OrderedDict
from dataclasses import dataclass
from typing import List

import numpy as np

from ..propagation.air import air_energy_factor
from ..acoustics.bands import N_BANDS
from ..geometry import Plane, SceneData, extract_planes

_EPS = 1e-4


@dataclass
class AcousticEvent:
    """One deterministic arrival: time (s), per-band amps (energy =
    amps**2), unit direction from the receiver to the incoming wave."""
    time: float
    amps: np.ndarray
    direction: np.ndarray
    order: int
    kind: str
    emit_dir: np.ndarray = None   # unit vector: emission direction from
                                  # the real source (for directivity)
    bounces: object = None        # [(mat, cos_theta[, r2, c]), ...] -> R(theta, f)
    points: object = None         # reflection / diffraction points, source side first
    planes: object = None         # patch index of each reflection, source side first
    exact: bool = False           # long filter that keeps low-frequency detail
    wedge: object = None          # (phi, phi0, n, L, R0, Rn, c) of a diffracted event, or an
                                  # EdgePairWedge for a path over two edges
    incoherent: object = None     # per-band energy a rough ground sends to the diffuse field
    # complex factor of frequency on an exact event's spectrum, its modulus at the band centres
    # already in amps (a caustic's phase, a crossover, a transfer function)
    spectrum: object = None
    turbulent: object = None      # per-band energy that turbulence takes from the coherent path


def _unit(v):
    n = float(np.linalg.norm(v))
    return v / n if n > 0 else np.array([0.0, 0.0, 1.0])


def compute_direct(scene: SceneData, tracer, src, rcv, air_db_per_m,
                   speed_of_sound: float) -> AcousticEvent:
    """Direct arrival, damped by transmission through crossed surfaces:
    amp_b = sqrt(tau_b * air_b(d)) / d, zero on full occlusion."""
    src = np.asarray(src, dtype=np.float64)
    rcv = np.asarray(rcv, dtype=np.float64)
    d = float(np.linalg.norm(rcv - src))
    d = max(d, 1e-3)
    trans, _n = tracer.segment_transmission(src, rcv, scene.transmission)
    energy = np.asarray(trans, dtype=np.float64) * air_energy_factor(d, air_db_per_m)
    amps = np.sqrt(np.maximum(energy, 0.0)) / d
    emit = _unit(rcv - src)
    return AcousticEvent(time=d / speed_of_sound,
                         amps=amps.astype(np.float64),
                         direction=-emit,
                         order=0, kind="direct", emit_dir=emit)


def _mirror(point, plane: Plane):
    dist = float(np.dot(plane.normal, point) - plane.d)
    return point - 2.0 * dist * plane.normal


_PATCH_TOL = 1e-2   # m: > 5e-3 (cast tolerance in _validate_path) + float32 error
_LAST_LEG_THRESHOLD = 65536
_CONE_THRESHOLD = 1_000_000
_MIRROR_THRESHOLD = 8192


class MirrorCache:
    """Keep up to 32 MiB of endpoint visibility masks for one immutable plane list."""

    def __init__(self):
        self.masks = OrderedDict()
        self.planes = None

    def neighbours(self, planes, endpoint, normals, ds, patches, bounds):
        """Reuse only geometry. Filtering by material or air loss happens per pair."""
        if self.planes is not planes:
            self.masks.clear()
            self.planes = planes
        key = endpoint.tobytes()
        if key in self.masks:
            self.masks.move_to_end(key)
            return self.masks[key]
        mask = _neighbours(endpoint, normals, ds, patches, bounds)
        capacity = (32 * 1024**2) // mask.nbytes
        if capacity:
            while len(self.masks) >= capacity:
                self.masks.popitem(last=False)
            self.masks[key] = mask
        return mask


class _PatchTable:
    """In-plane inward edge normals of every patch triangle, to bound from
    below the distance between a point and a patch (cheap, vectorised)."""

    def __init__(self, scene, planes):
        # Keep each patch contiguous so many small reflectors share the same vector ops.
        groups = [pl.tris for pl in planes]
        self.offsets = np.cumsum([0] + [len(ids) for ids in groups])
        indices = np.concatenate(groups) if groups else np.empty(0, dtype=np.intp)
        self.vertices = scene.tri_verts[indices].astype(np.float64, copy=False)
        self.edges = np.empty_like(self.vertices)
        for start in range(0, len(indices), 65536):
            v = self.vertices[start:start + 65536]
            n = np.cross(v[:, 1] - v[:, 0], v[:, 2] - v[:, 0])
            n /= np.maximum(np.linalg.norm(n, axis=1, keepdims=True), 1e-300)
            for i in range(3):
                e = v[:, (i + 1) % 3] - v[:, i]
                m = np.cross(n, e)                             # in-plane, inward
                m /= np.maximum(np.linalg.norm(m, axis=1, keepdims=True), 1e-300)
                self.edges[start:start + len(v), i] = m

    def far_from(self, pid, pts, tol):
        """True where every triangle of patch `pid` is farther than tol."""
        start, stop = self.offsets[pid], self.offsets[pid + 1]
        v, en = self.vertices[start:stop], self.edges[start:stop]
        out = np.empty(len(pts), dtype=bool)
        step = max(1, int(2_000_000 // (9 * len(v))))
        for a in range(0, len(pts), step):
            rel = pts[a:a + step, None, None, :] - v[None, :, :, :]   # (m, t, 3, 3)
            outside = -np.einsum("mtij,tij->mti", rel, en).min(axis=2)
            out[a:a + step] = outside.min(axis=1) > tol
        return out


def compute_image_sources(scene: SceneData, planes: List[Plane],
                          tri_plane: np.ndarray, tracer, src, rcv,
                          max_order: int, air_db_per_m,
                          speed_of_sound: float,
                          adm_table=None,
                          min_amp: float = 1e-5,
                          spherical: bool = False,
                          all_first_order: bool = False,
                          mirror_cache=None) -> List[AcousticEvent]:
    """Check paths up to max_order and keep the same event order as the reference search."""
    src = np.asarray(src, dtype=np.float64)
    rcv = np.asarray(rcv, dtype=np.float64)
    if max_order <= 0:
        return []
    original = planes
    limit = len(planes)
    if all_first_order and np.any(tri_plane < 0):
        planes, tri_plane = extract_planes(scene, scene.n_tris)
    if not planes:
        return []
    refl = scene.reflectance()
    normals = np.array([pl.normal for pl in planes], dtype=np.float64)
    ds = np.array([pl.d for pl in planes], dtype=np.float64)
    mats = np.array([pl.material for pl in planes], dtype=np.int64)
    patches = _PatchTable(scene, planes)

    def neighbours(endpoint, bounds):
        if mirror_cache is None:
            return _neighbours(endpoint, normals[:limit], ds[:limit], patches, bounds)
        return mirror_cache.neighbours(original, endpoint, normals[:limit], ds[:limit],
                                       patches, bounds)

    n_pl = len(planes)
    k_air = (np.log(10.0) / 10.0) * np.asarray(air_db_per_m, dtype=np.float64)
    events: List[AcousticEvent] = []

    # frontier, BFS order: sequences (m, o), image chains (m, o, 3), reflectance
    seqs = np.zeros((1, 0), dtype=np.int64)
    chains = np.zeros((1, 0, 3))
    rprods = np.ones((1, N_BANDS))
    for order in range(1, max_order + 1):
        if order == 2 and n_pl > limit:
            # Drop extra parents before expanding the frontier to keep the quadratic cost
            # tied to the original limit. Surviving first-order IDs are in ascending order.
            n_pl = limit
            stop = np.searchsorted(seqs[:, 0], limit)
            if not stop:
                break
            seqs, chains, rprods = seqs[:stop], chains[:stop], rprods[:stop]
        m = len(seqs)
        cones = max_order == 3 and n_pl ** 3 >= _CONE_THRESHOLD
        if max_order == order == 2 and m * n_pl > _MIRROR_THRESHOLD:
            left = _mirror_bounds(src, normals[:n_pl], ds[:n_pl], patches)
            right = _mirror_bounds(rcv, normals[:n_pl], ds[:n_pl], patches)
            first = seqs[:, 0]
            parent, pid = _mirror_pairs(left, right, first, np.arange(n_pl),
                                        left[0][first], right[0])
        elif cones and order == 2:
            # A descendant can move the hit anywhere on the second patch. Bound
            # the entire patch through the first mirror, never just its centre.
            left = _mirror_bounds(src, normals[:n_pl], ds[:n_pl], patches)
            visible = neighbours(src, left)
            parent, pid = np.nonzero(visible[seqs[:, 0]])
        elif cones and order == 3:
            right = _mirror_bounds(rcv, normals[:n_pl], ds[:n_pl], patches)
            visible = neighbours(rcv, right)
            if m * n_pl > _MIRROR_THRESHOLD:
                parent, pid = _third_leg(seqs, chains, normals[:n_pl], ds[:n_pl], visible,
                                         left, right)
            else:
                parent, pid = _last_leg(chains[:, -1], rcv, normals[:n_pl], ds[:n_pl], patches,
                                        visible, seqs[:, -1])
        elif order == max_order and order > 1 and m * n_pl > _LAST_LEG_THRESHOLD:
            # Only the last bounce may depend on the receiver. A missed intermediate
            # patch can still have a valid descendant after another reflection.
            parent, pid = _last_leg(chains[:, -1], rcv, normals[:n_pl], ds[:n_pl], patches)
        else:
            parent = np.repeat(np.arange(m), n_pl)
            pid = np.tile(np.arange(n_pl), m)
        last = chains[parent, -1] if order > 1 else np.broadcast_to(src, (len(pid), 3))
        keep = np.ones(len(pid), dtype=bool)
        if order > 1:
            keep &= seqs[parent, -1] != pid
        dist = np.einsum("ij,ij->i", normals[pid], last) - ds[pid]
        # exact zero test of the reference: decide near-zero values in scalar
        near = keep & (np.abs(dist) < 1e-9)
        for i in np.flatnonzero(near):
            if float(np.dot(planes[pid[i]].normal, last[i]) - planes[pid[i]].d) == 0.0:
                keep[i] = False
        r2 = rprods[parent] * refl[mats[pid]]                   # same products as BFS
        keep &= ~(r2.max(axis=1) <= min_amp * min_amp)
        parent, pid, dist, r2, last = parent[keep], pid[keep], dist[keep], r2[keep], last[keep]
        img = last - 2.0 * dist[:, None] * normals[pid]
        seqs = np.concatenate([seqs[parent], pid[:, None]], axis=1)
        chains = np.concatenate([chains[parent], img[:, None, :]], axis=1)
        rprods = r2
        if len(seqs) == 0:
            break
        cand = _prefilter(seqs, chains, rprods, rcv, normals, ds, patches, k_air, min_amp)
        for i in np.flatnonzero(cand):
            seq = tuple(int(x) for x in seqs[i])
            final = src.copy()                                  # exact scalar chain
            for q in seq:
                final = _mirror(final, planes[q])
            ev = _validate_path(scene, planes, tri_plane, tracer,
                                src, rcv, seq, final, rprods[i],
                                air_db_per_m, speed_of_sound, min_amp,
                                adm_table, spherical)
            if ev is not None:
                events.append(ev)
    return events


def _intercepts(point, images, normals, offsets):
    """Return candidate plane intercepts, finite parameters and invalid segments."""
    d = images - point
    dist = np.linalg.norm(d, axis=1)
    with np.errstate(divide="ignore", invalid="ignore"):
        d = d / dist[:, None]
        denom = np.einsum("ij,ij->i", normals, d)
        t = (offsets - np.einsum("ij,ij->i", normals, point)) / denom
    finite = np.isfinite(t)
    bad = finite & ((t < _EPS - 1e-9) | (t > dist - _EPS + 1e-9))
    return point + d * np.where(finite, t, 0.0)[:, None], finite, bad


def _mirror_bounds(endpoint, normals, ds, patches):
    """Return reflected points and five inward half-spaces per finite mirror."""
    size = len(ds)
    offsets = patches.offsets[:size] * 3
    vertices = patches.vertices[:patches.offsets[size]].reshape(-1, 3)
    signed = normals @ endpoint - ds
    depth = abs(signed)
    forward = normals * np.where(signed < 0, -1., 1.)[:, None]
    images = endpoint - 2 * signed[:, None] * normals
    axis = np.eye(3)[np.argmin(abs(normals), axis=1)]
    u = np.cross(normals, axis)
    u /= np.linalg.norm(u, axis=1)[:, None]
    directions = [forward]
    # The validated hit is within 5 mm of the triangle. Expand both endpoints
    # of each segment to allow for casting and nearly coplanar patch triangles.
    pad = 2 * _PATCH_TOL
    counts = np.diff(patches.offsets[:size + 1]) * 3
    relative = vertices - np.repeat(images, counts, axis=0)
    for tangent in (u, np.cross(normals, u)):
        repeated = np.repeat(tangent, counts, axis=0)
        coords = np.einsum("ij,ij->i", relative, repeated)
        for sign in (-1, 1):
            bound = np.maximum.reduceat(sign * coords, offsets) + pad
            directions.append(forward * bound[:, None] - sign * tangent * depth[:, None])
    thresholds = []
    for i, direction in enumerate(directions):
        threshold = np.einsum("ij,ij->i", direction, images)
        if i == 0:
            threshold += depth
        threshold -= pad * np.linalg.norm(direction, axis=1)
        threshold[depth < 1e-7] = -np.inf
        thresholds.append(threshold)
    return images, directions, thresholds


def _neighbours(endpoint, normals, ds, patches, bounds=None):
    """Bound possible next patches seen through each finite mirror from an endpoint."""
    size = len(ds)
    offsets = patches.offsets[:size] * 3
    vertices = patches.vertices[:patches.offsets[size]].reshape(-1, 3)
    _, directions, thresholds = bounds or _mirror_bounds(endpoint, normals, ds, patches)
    visible = np.ones((size, size), dtype=bool)
    for direction, threshold in zip(directions, thresholds):
        for a in range(0, size, 64):
            block = slice(a, a + 64)
            support = direction[block] @ vertices.T
            maxima = np.maximum.reduceat(support, offsets, axis=1)
            visible[block] &= maxima >= threshold[block, None]
    np.fill_diagonal(visible, False)
    return visible


def _mirror_pairs(left, right, first, last, sources, receivers):
    """Return indices of image pairs inside both endpoint cones in row-major order."""
    # Test the dense product in small blocks, then test only survivors in reverse.
    rows, cols = [], []
    for start in range(0, len(first), 64):
        ids = first[start:start + 64]
        keep = np.ones((len(ids), len(last)), dtype=bool)
        for d, t in zip(left[1], left[2]):
            keep &= (d[ids] @ receivers.T) >= t[ids, None]
        i, j = np.nonzero(keep)
        if len(i):
            rows.append(i + start)
            cols.append(j)
    if not rows:
        return np.empty(0, dtype=np.intp), np.empty(0, dtype=np.intp)
    i, j = np.concatenate(rows), np.concatenate(cols)
    ids, points = last[j], sources[i]
    keep = np.ones(len(i), dtype=bool)
    for d, t in zip(right[1], right[2]):
        keep &= np.einsum("ij,ij->i", d[ids], points) >= t[ids]
    return i[keep], j[keep]


def _third_leg(seqs, chains, normals, ds, visible, left, right):
    """Unfold both image sets through the middle mirror and intersect their cones."""
    indices = np.argsort(seqs[:, 1], kind="stable")
    cuts = np.searchsorted(seqs[indices, 1], np.arange(1, len(normals)))
    keys = []
    for mid, parents in enumerate(np.split(indices, cuts)):
        last = np.flatnonzero(visible[:, mid])
        if not len(parents) or not len(last):
            continue
        n = normals[mid]
        images = right[0][last]
        receivers = images - 2 * (images @ n - ds[mid])[:, None] * n
        i, j = _mirror_pairs(left, right, seqs[parents, 0], last,
                             chains[parents, -1], receivers)
        keys.append(parents[i] * len(normals) + last[j])
    if not keys:
        return np.empty(0, dtype=np.intp), np.empty(0, dtype=np.intp)
    return np.divmod(np.sort(np.concatenate(keys)), len(normals))


def _last_leg(last, rcv, normals, ds, patches, visible=None, middle=None):
    """Cull final images one plane at a time and restore breadth-first candidate order."""
    keys = []
    if visible is not None:
        indices = np.argsort(middle, kind="stable")
        cuts = np.searchsorted(middle[indices], np.arange(1, len(normals)))
        groups = np.split(indices, cuts)
    for pid, normal in enumerate(normals):
        if visible is None:
            parents = None
        else:
            ids = np.flatnonzero(visible[pid])
            if not len(ids):
                continue
            parents = np.concatenate([groups[j] for j in ids])
        for start in range(0, len(last) if parents is None else len(parents), 65536):
            batch = slice(start, start + 65536)
            rows = last[batch] if parents is None else last[parents[batch]]
            n = np.broadcast_to(normal, rows.shape)
            dist = np.einsum("ij,ij->i", n, rows) - ds[pid]
            images = rows - 2.0 * dist[:, None] * n
            point = np.broadcast_to(rcv, rows.shape)
            p, finite, bad = _intercepts(point, images, n, ds[pid])
            # Parallel and coincident rays still need the scalar validation.
            sel = np.flatnonzero(finite & ~bad)
            if len(sel):
                bad[sel] = patches.far_from(pid, p[sel], _PATCH_TOL)
            keep = np.flatnonzero(~bad)
            if len(keep):
                index = start + keep
                keys.append((index if parents is None else parents[index]) * len(normals) + pid)
    if not keys:
        return np.empty(0, dtype=np.intp), np.empty(0, dtype=np.intp)
    return np.divmod(np.sort(np.concatenate(keys)), len(normals))


def _prefilter(seqs, chains, rprods, rcv, normals, ds, patches, k_air, min_amp):
    """Candidates the reference validation might accept (never drops a valid one)."""
    m, order = seqs.shape
    ok = np.ones(m, dtype=bool)
    L = np.linalg.norm(chains[:, -1] - rcv, axis=1)
    with np.errstate(divide="ignore", invalid="ignore"):
        amps = np.sqrt(np.maximum(rprods * np.exp(-np.multiply.outer(L, k_air)), 0.0)) \
            / L[:, None]
    ok &= ~(amps.max(axis=1) < min_amp * (1.0 - 1e-9))         # NaN (L = 0) kept
    point = np.broadcast_to(rcv, (m, 3)).copy()
    for k in range(order - 1, -1, -1):
        idx = np.flatnonzero(ok)
        if len(idx) == 0:
            break
        q = seqs[idx, k]
        p, finite, bad = _intercepts(point[idx], chains[idx, k], normals[q], ds[q])
        far = np.zeros(len(idx), dtype=bool)
        for pid in np.unique(q[finite & ~bad]):
            sel = np.flatnonzero((q == pid) & finite & ~bad)
            far[sel] = patches.far_from(int(pid), p[sel], _PATCH_TOL)
        ok[idx[bad | far]] = False
        point[idx] = p
    return ok


def compute_image_sources_reference(scene: SceneData, planes: List[Plane],
                                    tri_plane: np.ndarray, tracer, src, rcv,
                                    max_order: int, air_db_per_m,
                                    speed_of_sound: float,
                                    adm_table=None,
                                    min_amp: float = 1e-5,
                                    spherical: bool = False) -> List[AcousticEvent]:
    """Reference (one Python validation per candidate): the anchor of the
    vectorised compute_image_sources, which must return the same events."""
    src = np.asarray(src, dtype=np.float64)
    rcv = np.asarray(rcv, dtype=np.float64)
    if max_order <= 0 or not planes:
        return []

    refl = scene.reflectance()          # (n_mats, NB)
    events: List[AcousticEvent] = []

    # Breadth-first enumeration, no immediate repeats. A node is
    # (sequence tuple, image position, reflectance product).
    frontier = [((), src, np.ones(N_BANDS))]
    for _order in range(1, max_order + 1):
        nxt = []
        for seq, img, rprod in frontier:
            for pid, pl in enumerate(planes):
                if seq and seq[-1] == pid:
                    continue
                # the source (image) must be on the front side of the patch
                if float(np.dot(pl.normal, img) - pl.d) == 0.0:
                    continue
                img2 = _mirror(img, pl)
                r2 = rprod * refl[pl.material]
                if float(r2.max()) <= min_amp * min_amp:
                    continue
                nxt.append((seq + (pid,), img2, r2))
        for seq, img, rprod in nxt:
            ev = _validate_path(scene, planes, tri_plane, tracer,
                                src, rcv, seq, img, rprod,
                                air_db_per_m, speed_of_sound, min_amp,
                                adm_table, spherical)
            if ev is not None:
                events.append(ev)
        frontier = nxt
    return events


def _validate_path(scene, planes, tri_plane, tracer, src, rcv, seq,
                   final_image, rprod, air_db_per_m, c, min_amp,
                   adm_table=None, spherical=False):
    """Backtrack rcv -> ... -> src, casting real rays at every leg."""
    L = float(np.linalg.norm(final_image - rcv))
    if L < 1e-6:
        return None
    air_e = air_energy_factor(L, air_db_per_m)
    energy = rprod * air_e
    amps = np.sqrt(np.maximum(energy, 0.0)) / L
    if float(amps.max()) < min_amp:
        return None

    # image chain: images[k] = src mirrored across seq[0..k]
    images = []
    img = src.copy()
    for pid in seq:
        img = _mirror(img, planes[pid])
        images.append(img.copy())

    point = rcv.copy()
    first_leg_dir = None
    mu_list = []
    hits = []
    for k in range(len(seq) - 1, -1, -1):
        target = images[k]
        pl = planes[seq[k]]
        d = target - point
        dist = float(np.linalg.norm(d))
        if dist < 1e-6:
            return None
        d /= dist
        denom = float(np.dot(pl.normal, d))
        if abs(denom) < 1e-9:
            return None
        mu_list.append((pl.material, abs(denom)))
        t_plane = (pl.d - float(np.dot(pl.normal, point))) / denom
        if t_plane <= _EPS or t_plane >= dist - _EPS:
            return None
        tri, t_hit, _n = tracer.cast(point, d, dist)
        # the nearest surface along this leg must be the expected patch,
        # at the expected distance (no occluder in front of it)
        if tri < 0 or tri_plane[tri] != seq[k] or abs(t_hit - t_plane) > 5e-3:
            return None
        if first_leg_dir is None:
            first_leg_dir = d.copy()
        point = point + d * t_plane
        hits.append(point)
    # final leg: last reflection point -> real source, unoccluded
    d = src - point
    dist = float(np.linalg.norm(d))
    emit = np.array([0.0, 0.0, 1.0])
    if dist > _EPS * 10:
        d /= dist
        emit = -d                     # source -> first reflection point
        tri, t_hit, _n = tracer.cast(point + d * (_EPS * 4), d, dist - _EPS * 8)
        if tri >= 0:
            return None
    inc = None
    if adm_table is not None:
        from ..acoustics.reflection import band_R_mag, incoherent_energy
        if spherical:
            mu_list = [(m, mu, L, c) for m, mu in mu_list]
            inc = incoherent_energy(mu_list, adm_table)
            if inc is not None:
                inc = inc * np.maximum(air_e, 0.0) / (L * L)
        amps = band_R_mag(mu_list, adm_table) \
            * np.sqrt(np.maximum(air_e, 0.0)) / L
    return AcousticEvent(time=L / c, amps=amps.astype(np.float64),
                         direction=np.asarray(first_leg_dir, dtype=np.float64),
                         order=len(seq), kind="specular",
                         emit_dir=emit,
                         bounces=(list(mu_list) if adm_table is not None
                                  else None),
                         exact=bool(spherical and adm_table is not None),
                         incoherent=inc,
                         points=[p.copy() for p in hits[::-1]], planes=tuple(seq))
