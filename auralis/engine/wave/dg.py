"""Solve acoustic waves on tetrahedra with the discontinuous Galerkin method."""
from __future__ import annotations

import os
from dataclasses import dataclass
from functools import cached_property

import numpy as np
from scipy import sparse


class CellLimitError(ValueError):
    """The tetrahedral mesh exceeds the requested cell limit."""


def _tetgen():
    try:
        from meshpy import tet
    except ImportError as exc:
        raise ImportError("Tetrahedral meshing requires the optional meshpy package") from exc
    return tet


def _face_keys(faces):
    return [tuple(x) for x in np.sort(faces, axis=1)]


def _surface(vertices, tags):
    """Replace collinear fan triangles by splits on their shared surface edges."""
    edges = vertices[:, 1:] - vertices[:, :1]
    normals = np.cross(edges[:, 0], edges[:, 1])
    keep = np.linalg.norm(normals, axis=1) > 1e-14
    if keep.all():
        return vertices, tags
    if not keep.any():
        raise ValueError("DG cannot mesh a degenerate surface")
    candidates = np.unique(vertices[~keep].reshape(-1, 3), axis=0)
    pending = list(zip(vertices[keep], tags[keep]))
    faces, materials = [], []
    while pending:
        face, tag = pending.pop()
        for i in range(3):
            a, b, c = np.roll(face, -i, axis=0)
            d = b - a
            t = ((candidates - a) @ d) / (d @ d)
            distance = np.linalg.norm(candidates - a - t[:, None] * d, axis=1)
            mid = np.flatnonzero((t > 1e-10) & (t < 1 - 1e-10) & (distance < 1e-11))
            if len(mid):
                p = candidates[mid[0]]
                pending.extend([(np.array([a, p, c]), tag), (np.array([p, b, c]), tag)])
                break
        else:
            faces.append(face)
            materials.append(tag)
    print(f"[Auralis] DG retriangulated a surface with {(~keep).sum()} zero-area faces")
    return np.array(faces[::-1]), np.array(materials[::-1])


def _split_faces(xyz, tri, tags, length, max_cells):
    """Split long edges on both incident faces, retaining planar material boundaries."""
    if not np.isfinite(length) or length <= 0:
        raise ValueError("surface_edge must be positive in metres")
    cap = 4 * max_cells if max_cells is not None else None
    faces = xyz[tri]
    while True:
        delta = np.roll(faces, -1, axis=1) - faces
        squared = np.einsum("ijk,ijk->ij", delta, delta)
        keys = squared.argmax(axis=1)
        split = squared.max(axis=1) > length**2
        if not split.any():
            break
        if cap is not None and len(faces) + split.sum() > cap:
            raise CellLimitError("DG surface subdivision exceeds the cell limit")
        idx = np.flatnonzero(split)
        a, b, c = (faces[idx, (keys[idx] + j) % 3] for j in range(3))
        mid = (a + b) / 2
        faces = np.concatenate((faces[~split], np.stack((a, mid, c), axis=1),
                                np.stack((mid, b, c), axis=1)))
        tags = np.concatenate((tags[~split], tags[split], tags[split]))
    xyz, ids = np.unique(faces.reshape(-1, 3), axis=0, return_inverse=True)
    return xyz, ids.reshape(-1, 3), tags


@dataclass
class Mesh:
    """Nodes in metres, tetrahedra and exterior triangle material IDs."""
    points: np.ndarray
    cells: np.ndarray
    materials: dict
    _frame: tuple | None = None
    patches: tuple | None = None

    @classmethod
    def from_scene(cls, scene, max_volume, *, preserve_surface=False, max_cells=None,
                   surface_edge=None):
        """Mesh a closed manifold surface. max_volume is in cubic metres."""
        tet = _tetgen()
        if not np.isfinite(max_volume) or max_volume <= 0:
            raise ValueError("max_volume must be positive")
        vertices = np.asarray(scene.tri_verts, float)
        if not len(vertices) or not np.isfinite(vertices).all():
            raise ValueError("DG needs finite surface triangles")
        vertices, tags = _surface(vertices, np.asarray(scene.tri_mat, int))
        # Mesh in a surface frame so rotating a room does not change the
        # Delaunay tie breaks on coplanar and cospherical vertices.
        origin = vertices[0, 0].copy()
        edges = vertices[:, 1:] - vertices[:, :1]
        normals = np.cross(edges[:, 0], edges[:, 1])
        areas = np.linalg.norm(normals, axis=1)
        if np.any(areas <= 1e-14):
            raise ValueError("DG cannot mesh degenerate triangles")
        x = edges[0, 0] / np.linalg.norm(edges[0, 0])
        z = normals[0] / areas[0]
        axes = np.stack((x, np.cross(z, x), z))
        digits = 6 if scene.tri_verts.dtype == np.float32 else 12
        local = (vertices.reshape(-1, 3) - origin) @ axes.T
        if surface_edge is None:
            local = np.round(local, digits)
        else:
            # Dyadic coordinates keep repeated midpoints exactly coplanar.
            bits = 21 if digits == 6 else 40
            local = np.ldexp(np.rint(np.ldexp(local, bits)), -bits)
        xyz, ids = np.unique(local, axis=0, return_inverse=True)
        tri = ids.reshape(-1, 3)
        if surface_edge is not None:
            xyz, tri, tags = _split_faces(xyz, tri, tags, surface_edge, max_cells)
        edges = np.sort(tri[:, [[0, 1], [1, 2], [2, 0]]].reshape(-1, 2), axis=1)
        if (np.any(edges[:, 0] == edges[:, 1])
                or len(np.unique(np.sort(tri, axis=1), axis=0)) != len(tri)
                or np.any(np.unique(edges, axis=0, return_counts=True)[1] != 2)):
            raise ValueError("DG requires a closed manifold surface")
        graph = sparse.coo_matrix((np.ones(len(edges)), edges.T), shape=(len(xyz),)*2)
        count, labels = sparse.csgraph.connected_components(graph, directed=False)
        info = tet.MeshInfo()
        if count > 1:
            from scipy.spatial import ConvexHull
            holes = []
            for index in range(count):
                shell = xyz[labels == index]
                if (shell.min(0) == xyz.min(0)).all() and (shell.max(0) == xyz.max(0)).all():
                    continue
                hull = ConvexHull(shell)
                faces = xyz[tri[labels[tri[:, 0]] == index]]
                e = faces[:, 1:] - faces[:, :1]
                area = np.linalg.norm(np.cross(e[:, 0], e[:, 1]), axis=1).sum() / 2
                if not np.isclose(area, hull.area, rtol=1e-6, atol=1e-10):
                    raise ValueError("DG requires convex internal obstacles")
                holes.append(shell.mean(0).tolist())
            if len(holes) != count - 1:
                raise ValueError("DG requires one enclosing shell")
            info.set_holes(holes)
        info.set_points(xyz.tolist())
        info.set_facets(tri.tolist(), markers=(tags + 1).tolist())
        cap = "" if max_cells is None else f"S{max_cells}"
        options = tet.Options(("pYq1.4f" if preserve_surface else "pq1.4f") + cap)
        raw = tet.build(info, options=options, max_volume=float(max_volume))
        if max_cells is not None and len(raw.elements) > max_cells:
            raise CellLimitError(f"DG mesh exceeds {max_cells} tetrahedra")
        mesh = cls._read(raw, origin, axes)
        exterior = mesh.points[np.asarray(list(mesh.materials), int)]
        sides = exterior[:, 1:] - exterior[:, :1]
        area = np.linalg.norm(np.cross(sides[:, 0], sides[:, 1]), axis=1).sum()
        if not np.isclose(area, areas.sum(), rtol=1e-5):
            raise ValueError("DG mesh does not preserve the boundary area")
        return mesh

    @classmethod
    def _read(cls, raw, origin, axes):
        boundary = {face: int(tag) - 1 for face, tag in
                    zip(_face_keys(np.asarray(raw.faces)), raw.face_markers) if tag > 0}
        local = np.asarray(raw.points, float).copy()
        return cls(local @ axes + origin, np.asarray(raw.elements, int).copy(), boundary,
                   (local, origin, axes))

    def bisect(self, ranked, max_cells, preserve_surface=False, *, by_edge=False):
        """Bisect disjoint edge stars in priority order, preserving conformity."""
        from collections import defaultdict
        from itertools import combinations
        if self.patches is not None and not preserve_surface:
            raise ValueError("Projected DG walls require fixed boundary faces")
        local, origin, axes = self._frame or (self.points, np.zeros(3), np.eye(3))
        points = list(local)
        cells = self.cells.tolist()
        surface = self.materials.copy()
        incident = defaultdict(list)
        outer = defaultdict(list)
        for i, cell in enumerate(cells):
            for edge in combinations(sorted(cell), 2):
                incident[edge].append(i)
        for face in surface:
            for edge in combinations(face, 2):
                outer[edge].append(face)
        occupied = set()
        for i in ranked:
            if by_edge:
                candidates = [i]
            else:
                if i in occupied:
                    continue
                edges = combinations(sorted(cells[i]), 2)
                lengths = [(np.linalg.norm(local[a] - local[b]), a, b) for a, b in edges]
                candidates = [(a, b) for _, a, b in sorted(lengths, reverse=True)]
            for a, b in candidates:
                star = incident[a, b]
                if not star:
                    raise ValueError("DG cannot split a missing edge")
                if (len(cells) + len(star) > max_cells or not occupied.isdisjoint(star)
                        or (preserve_surface and (a, b) in outer)):
                    continue
                # Every tetrahedron sharing the edge must split at the same point.
                k = len(points)
                points.append((local[a] + local[b]) / 2)
                for j in star:
                    old = cells[j]
                    cells[j] = [k if x == a else x for x in old]
                    cells.append([k if x == b else x for x in old])
                for face in outer[a, b]:
                    tag = surface.pop(face)
                    for endpoint in (a, b):
                        child = tuple(sorted(k if x == endpoint else x for x in face))
                        surface[child] = tag
                occupied.update(star)
                break
        if not occupied:
            raise CellLimitError("DG cannot bisect within this cell limit or surface constraint")
        local = np.asarray(points)
        frame = local, origin, axes
        return Mesh(local @ axes + origin, np.asarray(cells), surface, frame, self.patches)

    def refine(self, selected, *, preserve_surface=False, max_cells=None):
        """Split marked cells to at most one eighth of their volume and close the mesh."""
        if self.patches is not None:
            raise ValueError("Use fixed surface bisection with projected walls")
        tet = _tetgen()
        marked = np.asarray(selected, bool)
        if marked.shape != (len(self.cells),) or not marked.any():
            raise ValueError("Select at least one tetrahedron for refinement")
        info = tet.MeshInfo()
        local, origin, axes = self._frame or (self.points, np.zeros(3), np.eye(3))
        info.set_points(local.tolist())
        info.set_elements(self.cells.tolist())
        info.faces.resize(len(self.materials))
        info.face_markers.setup()
        for i, (face, tag) in enumerate(self.materials.items()):
            info.faces[i] = list(face)
            info.face_markers[i] = tag + 1
        x = local[self.cells]
        volumes = abs(np.linalg.det(x[:, 1:] - x[:, :1])) / 6
        info.set_element_constraints({int(i): volumes[i] / 8 for i in np.flatnonzero(marked)})
        cap = "" if max_cells is None else f"S{max_cells}"
        options = tet.Options(("rYq1.4af" if preserve_surface else "rq1.4af") + cap)
        raw = tet.build(info, options=options, volume_constraints=True)
        if max_cells is not None and len(raw.elements) > max_cells:
            raise CellLimitError(f"DG mesh exceeds {max_cells} tetrahedra")
        return self._read(raw, origin, axes)


def _blocks(ids, values, n):
    """Assemble local square matrices on a common set of row and column indices."""
    row = np.broadcast_to(ids[:, :, None], values.shape)
    col = np.broadcast_to(ids[:, None, :], values.shape)
    return sparse.coo_matrix((values.ravel(), (row.ravel(), col.ravel())),
                             shape=(n, n)).tocsr()


class AcousticDG:
    """P1 symmetric interior penalty wave equation with passive real wall admittance."""

    def __init__(self, mesh, beta=0., c=343., *, blend_mass=False):
        """beta is normalized normal admittance, scalar or one value per material."""
        self.mesh = mesh
        self.c = float(c)
        beta = np.asarray(beta, float)
        if not np.isfinite(beta).all() or np.any(beta < 0) or not 0 < c < np.inf:
            raise ValueError("Need nonnegative wall admittance and positive sound speed")
        x = mesh.points[mesh.cells]
        jac = x[:, 1:] - x[:, :1]
        self.volume = vol = abs(np.linalg.det(jac)) / 6
        scale = np.linalg.norm(jac, axis=2).max(axis=1)**3
        if not len(vol) or not np.isfinite(vol).all() or np.any(6 * vol <= 1e-12 * scale):
            raise ValueError("Empty or degenerate tetrahedra")
        grad = np.linalg.inv(jac).transpose(0, 2, 1)
        self.grad = grad = np.concatenate((-grad.sum(axis=1, keepdims=True), grad), axis=1)
        self.ndof = n = 4 * len(vol)
        self.mass_blocks = vol[:, None, None] * (1 + np.eye(4)) / 20
        self.lump_fraction = .7 if blend_mass else 0.
        if blend_mass:
            # On the six-tet lattice the spherical averages of the leading
            # stiffness and mass errors are -1/20 and -1/6 in units of (kh)^2.
            lumped = vol[:, None, None] * np.eye(4) / 4
            self.mass_blocks = .3 * self.mass_blocks + .7 * lumped
        ids = np.arange(n).reshape(-1, 4)

        # Face number i is opposite local node i. The inward barycentric gradient
        # gives its normal regardless of the ordering returned by the mesher.
        faces = np.array([[j for j in range(4) if j != i] for i in range(4)])
        tri = mesh.cells[:, faces].reshape(-1, 3)
        perm = np.argsort(tri, axis=1)
        local = np.take_along_axis(np.tile(faces, (len(vol), 1)), perm, axis=1)
        keys, inv, count = np.unique(np.sort(tri, axis=1), axis=0,
                                     return_inverse=True, return_counts=True)
        if count.max() > 2:
            raise ValueError("Nonmanifold tetrahedral mesh")
        order = np.argsort(inv.ravel())
        start = np.cumsum(count) - count
        boundary = order[start[count == 1]]
        inside = start[count == 2]
        a, b = order[inside], order[inside + 1]
        i, j = a // 4, b // 4
        normal = -grad.reshape(-1, 3)
        norm = np.linalg.norm(normal, axis=1)
        area = 3 * vol.repeat(4) * norm
        normal /= norm[:, None]
        self.left, self.right = i, j
        self.normal, self.area = normal[a], area[a]
        self.traces = (local[a], local[b])
        self.boundary_area = area[boundary]
        self.boundary_cells = boundary // 4
        self.boundary_normals = normal[boundary]
        face_mass = (1 + np.eye(3)) / 12
        boundary_keys = _face_keys(keys[count == 1])
        if mesh.patches is None:
            tags = np.array([mesh.materials[f] for f in boundary_keys], dtype=int)
            self.wall_area = self.boundary_area
        else:
            triangles, tags, self.wall_area = mesh.patches
            lookup = dict(zip(boundary_keys, boundary))
            boundary = np.array([lookup[f] for f in _face_keys(triangles)])
        self.tags = tags
        adm = beta[tags] if beta.ndim else beta
        self.wall_dofs = np.take_along_axis(ids[boundary // 4], local[boundary], axis=1)
        s = np.eye(4)[local[boundary]]
        self.wall_blocks = np.zeros_like(self.mass_blocks)
        wall = (self.wall_area * adm)[:, None, None] * (s.transpose(0, 2, 1) @ face_mass @ s)
        np.add.at(self.wall_blocks, boundary // 4, wall)
        self.wall = _blocks(ids, self.wall_blocks, n)

    @cached_property
    def mass(self):
        """Assemble the discontinuous mass matrix only for callers using cell-local fields."""
        ids = np.arange(self.ndof).reshape(-1, 4)
        return _blocks(ids, self.mass_blocks, self.ndof)

    @cached_property
    def stiffness(self):
        """Continuous modes have no jumps and need no interior penalty matrix."""
        n, vol, grad = self.ndof, self.volume, self.grad
        ids = np.arange(n).reshape(-1, 4)
        k = _blocks(ids, vol[:, None, None] * (grad @ grad.transpose(0, 2, 1)), n)
        i, j = self.left, self.right
        a, b = self.traces
        face_mass = (1 + np.eye(3)) / 12
        select = np.eye(4)
        jump = np.concatenate((select[a], -select[b]), axis=2)
        avg = .5 * np.einsum("fij,fj->fi", np.concatenate((grad[i], grad[j]), axis=1),
                             self.normal)
        flux = jump.mean(axis=1)[:, :, None] * avg[:, None, :]
        # Bound each face consistency term by its share of the two volume energies.
        penalty = 2 * self.area * (1 / vol[i] + 1 / vol[j])
        loss = jump.transpose(0, 2, 1) @ face_mass @ jump
        form = penalty[:, None, None] * loss - flux - flux.transpose(0, 2, 1)
        indices = np.concatenate((ids[i], ids[j]), axis=1)
        return k + _blocks(indices, self.area[:, None, None] * form, n)

    @cached_property
    def _probe_bounds(self):
        """Return padded cell bounds in metres only for meshes used by probes."""
        # Keep each coordinate contiguous for the scan. Use a generous padding
        # for thin elements and face tolerances. Barycentric weights decide ties.
        a, b, c, d = self.mesh.points[self.mesh.cells].transpose(1, 2, 0)
        lo = np.minimum(np.minimum(a, b), np.minimum(c, d))
        hi = np.maximum(np.maximum(a, b), np.maximum(c, d))
        pad = .1 * (hi - lo).max(axis=0)
        return np.ascontiguousarray(lo - pad), np.ascontiguousarray(hi + pad)

    @cached_property
    def _probe_slabs(self):
        """Index padded cell bounds in 16 slabs per axis, using six bytes per cell."""
        lo, hi = self._probe_bounds
        limits = np.linspace(lo.min(axis=1), hi.max(axis=1), 17).T
        masks = np.empty((3, 16, (len(self.volume) + 7) // 8), np.uint8)
        for axis, edges in enumerate(limits):
            for i, (a, b) in enumerate(zip(edges, edges[1:])):
                masks[axis, i] = np.packbits((lo[axis] <= b) & (hi[axis] >= a))
        return limits, masks

    def _indexed_taps(self, points):
        """Evaluate sparse rows in probe and cell order, including shared face ties."""
        limits, masks = self._probe_slabs
        x, y, z = [np.searchsorted(e[1:-1], p) for e, p in zip(limits, points.T)]
        candidates = masks[0, x] & masks[1, y] & masks[2, z]
        # Thin or overlapping elements can put many cells in the same three slabs.
        # Split before expanding the packed bytes to keep scratch space bounded.
        if np.count_nonzero(candidates) > 32768:
            if len(points) == 1:
                return self._scan_taps(points)
            mid = len(points) // 2
            return sparse.vstack((self._indexed_taps(points[:mid]),
                                  self._indexed_taps(points[mid:])), format="csr")
        packed = np.flatnonzero(candidates)
        bits = np.flatnonzero(np.unpackbits(candidates.ravel()[packed]))
        rows, byte = np.divmod(packed[bits // 8], candidates.shape[1])
        ids = 8 * byte + bits % 8
        lo, hi = self._probe_bounds
        inside = np.ones(len(ids), bool)
        for axis in range(3):
            p = points[rows, axis]
            inside &= (lo[axis, ids] <= p) & (p <= hi[axis, ids])
        rows, ids = rows[inside], ids[inside]
        origin = self.mesh.points[self.mesh.cells[ids, 0]]
        v = np.einsum("tij,tj->ti", self.grad[ids], points[rows] - origin)
        v[:, 0] += 1
        keep = v.min(axis=1) >= -1e-10
        rows, ids = rows[keep], ids[keep]
        counts = np.bincount(rows, minlength=len(points))
        if not counts.all():
            point = points[np.flatnonzero(counts == 0)[0]]
            raise ValueError(f"Probe outside the tetrahedral mesh at {point}")
        columns = (4 * ids[:, None] + np.arange(4)).ravel()
        values = (v[keep] / counts[rows, None]).ravel()
        active = values != 0
        offsets = np.r_[0, np.cumsum(active)[4 * np.cumsum(counts) - 1]]
        return sparse.csr_matrix((values[active], columns[active], offsets),
                                 shape=(len(points), self.ndof))

    def taps(self, points):
        """Interpolate at positions in metres, averaging both traces on shared faces."""
        points = np.atleast_2d(np.asarray(points, float))
        if len(points) < 32 or points.shape[1:] != (3,):
            return self._scan_taps(points)
        # Limit the packed candidate matrix to about one MiB per block.
        block = min(256, max(1, (8 << 20) // len(self.volume)))
        if len(points) <= block:
            return self._indexed_taps(points)
        parts = [self._indexed_taps(points[i:i + block]) for i in range(0, len(points), block)]
        return sparse.vstack(parts, format="csr")

    def _scan_taps(self, points):
        """Scan padded bounds directly when building a slab index would cost more."""
        lo, hi = self._probe_bounds
        indices, data, offsets = [], [], [0]
        for point in points:
            x, y, z = point
            ids = np.flatnonzero((lo[0] <= x) & (x <= hi[0]) & (lo[1] <= y)
                                 & (y <= hi[1]) & (lo[2] <= z) & (z <= hi[2]))
            origin = self.mesh.points[self.mesh.cells[ids, 0]]
            v = np.einsum("tij,tj->ti", self.grad[ids], point - origin)
            v[:, 0] += 1
            keep = v.min(axis=1) >= -1e-10
            if not keep.any():
                raise ValueError(f"Probe outside the tetrahedral mesh at {point}")
            columns = (4 * ids[keep, None] + np.arange(4)).ravel()
            values = (v[keep] / keep.sum()).ravel()
            active = values != 0
            indices.append(columns[active])
            data.append(values[active])
            offsets.append(offsets[-1] + len(indices[-1]))
        shape = (len(points), self.ndof)
        if not data:
            return sparse.csr_matrix(shape)
        return sparse.csr_matrix((np.concatenate(data), np.concatenate(indices), offsets),
                                 shape=shape)

    def modes(self, count):
        """Rigid wall eigenfrequencies in Hz and pressure fields, excluding the DC mode."""
        if self.wall.nnz and self.wall.data.any():
            raise ValueError("Rigid modes require zero admittance")
        values, fields = self.basis(count + 1)
        return np.sqrt(np.maximum(values[1:], 0)) * self.c / (2 * np.pi), fields[:, 1:]

    def edge_scores(self, fields, eigenvalues):
        """Estimate relative eigenvalue reduction from each continuous P1 edge split."""
        eigenvalues = np.asarray(eigenvalues)
        if (fields.shape != (self.ndof, len(eigenvalues)) or not np.isfinite(eigenvalues).all()
                or np.any(eigenvalues <= 0)):
            raise ValueError("Provide one positive squared wavenumber per nonconstant mode")
        cells = self.mesh.cells
        i, j = np.triu_indices(4, 1)
        ends = np.stack((i, j), axis=1)
        edges, ids = np.unique(np.sort(cells[:, ends].reshape(-1, 2), axis=1),
                               axis=0, return_inverse=True)
        ids = ids.ravel()
        n = len(edges)
        v = self.volume
        z = self.lump_fraction
        # The new hat function has gradient 2 grad(N_i) on one child and
        # 2 grad(N_j) on the other. Integrate both halves against the old basis.
        g = self.grad
        cross = v[:, None, None] * ((g[:, i] + g[:, j]) @ g.transpose(0, 2, 1))
        mask = np.eye(4)[i] + np.eye(4)[j]
        moment = (1 - z) * (2 + mask) / 40 + z * mask / 8
        rows = np.repeat(ids, 4)
        cols = np.repeat(cells, 6, axis=0).ravel()

        def assemble(data):
            return sparse.coo_matrix((data.ravel(), (rows, cols)),
                                     shape=(n, len(self.mesh.points))).tocsr()

        k = assemble(cross)
        m = assemble(v[:, None, None] * moment)
        norm = (g * g).sum(axis=2)
        diag = np.bincount(ids, (2 * v[:, None] * (norm[:, i] + norm[:, j])).ravel())
        volume = np.bincount(ids, v.repeat(6))
        mass = volume * ((1 - z) / 10 + z / 4)
        _, nodes = np.unique(cells.ravel(), return_index=True)
        if len(nodes) != len(self.mesh.points):
            raise ValueError("DG edge scoring needs a mesh without unused nodes")
        score = np.zeros(n)
        for start in range(0, len(eigenvalues), 32):
            sl = slice(start, start + 32)
            u = fields[nodes, sl]
            lam = eigenvalues[sl]
            residual = k @ u - (m @ u) * lam
            pivot = diag[:, None] - mass[:, None] * lam
            if np.any(pivot <= 0):
                raise ValueError("DG edge estimator needs a finer grid for these modes")
            score += np.sum(residual**2 / (pivot * lam), axis=1)
            if z:
                # The lumped mass of the interpolated field decreases on bisection.
                delta = u[edges[:, 0]] - u[edges[:, 1]]
                score -= z * volume * np.sum(delta**2, axis=1) / 16
        return edges, score

    def refine_edges(self, fields, eigenvalues, max_cells, fraction=1.):
        """Bisect interior edges accounting for a fraction of positive predicted gains."""
        if not 0 < fraction <= 1:
            raise ValueError("fraction must lie in (0, 1]")
        edges, scores = self.edge_scores(fields, eigenvalues)
        surface = np.array(list(self.mesh.materials))
        if len(surface):
            a, b = np.triu_indices(3, 1)
            boundary = surface[:, np.stack((a, b), axis=1)].reshape(-1, 2)
            n = len(self.mesh.points)
            scores[np.isin(edges @ [n, 1], boundary @ [n, 1])] = 0.
        order = np.argsort(-scores, kind="stable")
        order = order[scores[order] > 0]
        if not len(order):
            raise CellLimitError("DG found no eligible interior edge with positive gain")
        total = np.cumsum(scores[order])
        selected = order[:np.searchsorted(total, fraction * total[-1]) + 1]
        return self.mesh.bisect(edges[selected], max_cells, preserve_surface=True, by_edge=True)

    def _band_scores(self, u, eigenvalues, width):
        """Give each occupied frequency interval of width Hz equal total marking weight."""
        k2 = np.asarray(eigenvalues)
        if (k2.shape != (u.shape[-1],) or not np.isfinite(k2).all() or np.any(k2 <= 0)
                or np.any(np.diff(k2) < 0)):
            raise ValueError("Provide sorted positive squared wavenumbers")
        bins = np.floor(self.c * np.sqrt(k2) / (2 * np.pi * width))
        cuts = np.r_[0, np.flatnonzero(np.diff(bins)) + 1, len(k2)]
        score = np.zeros(len(u))
        for first, last in zip(cuts[:-1], cuts[1:]):
            # One shift makes the sum invariant to rotations of this modal subspace.
            shift = k2[first:last].mean()
            band = np.zeros(len(u))
            for start in range(first, last, 32):
                stop = min(start + 32, last)
                values = np.full(stop - start, shift)
                band += self._scores(u[:, :, start:stop], values, continuous=True)
            total = band.sum()
            if not np.isfinite(total) or total <= 0:
                raise ValueError("Invalid DG band residual")
            score += band / total
        return score

    def _ranking(self, field, fraction, eigenvalues=None, *, continuous=False, band_hz=None):
        """Rank cells by the combined pressure and normal flux residuals."""
        if not 0 < fraction <= 1:
            raise ValueError("fraction must lie in (0, 1]")
        u = np.asarray(field).reshape(len(self.volume), 4, -1)
        if band_hz is not None:
            score = self._band_scores(u, eigenvalues, band_hz)
        elif continuous:
            # Limit temporary face and gradient arrays for large modal bases.
            score = np.zeros(len(u))
            for start in range(0, u.shape[2], 32):
                sl = slice(start, start + 32)
                k2 = None if eigenvalues is None else eigenvalues[sl]
                score += self._scores(u[:, :, sl], k2, continuous=True)
        else:
            score = self._scores(u, eigenvalues)
        order = np.argsort(-score)
        total = np.cumsum(score[order])
        if total[-1] == 0:
            return order[:0]
        return order[:np.searchsorted(total, fraction * total[-1]) + 1]

    def _scores(self, u, eigenvalues, continuous=False):
        """Integrate the residual of one group of pressure fields per cell."""
        i, j = self.left, self.right
        a, b = self.traces
        if not continuous:
            trace = u[i[:, None], a] - u[j[:, None], b]
        du = np.einsum("tik,tij->tjk", u, self.grad)
        flux = np.einsum("fjk,fj->fk", du[i] - du[j], self.normal)
        if eigenvalues is None:
            h = np.sqrt(self.area)[:, None]
            jump = 0. if continuous else np.mean(abs(trace)**2, axis=1)
            residual = (h * jump + h**3 * abs(flux)**2).sum(axis=1)
        else:
            # Weight flux jumps by the harmonic normal thickness. Using face
            # diameter in thin tetrahedra can overstate their volume contribution.
            height = 6 / (self.area * (1 / self.volume[i] + 1 / self.volume[j]))
            jump = 0.
            if not continuous:
                jump = ((abs(trace.sum(axis=1))**2 + (abs(trace)**2).sum(axis=1)) / 12).sum(1)
            residual = .5 * self.area * (jump / height + height * (abs(flux)**2).sum(1))
        score = np.bincount(np.r_[i, j], np.tile(residual, 2), minlength=len(u))
        if eigenvalues is not None:
            # The element Laplacian vanishes for P1. The strong Helmholtz
            # residual is k^2 times pressure, integrated with the element mass.
            k2 = np.asarray(eigenvalues)
            if k2.shape != (u.shape[-1],):
                raise ValueError("Provide one squared wavenumber per mode")
            mass = np.einsum("tik,tik->tk", u, self.mass_blocks @ u)
            score += np.cbrt(self.volume)**2 * (mass @ (k2**2))
            wall = self.boundary_cells
            normal = np.einsum("fjk,fj->fk", du[wall], self.boundary_normals)
            np.add.at(score, wall, 3 * self.volume[wall] * (abs(normal)**2).sum(axis=1))
        return score

    def mark(self, field, fraction=.5):
        """Mark cells carrying a fraction of the interface residual energy."""
        mask = np.zeros(len(self.volume), bool)
        mask[self._ranking(field, fraction)] = True
        return mask

    def adapt(self, field, fraction=.5, *, max_cells, preserve_surface=False,
              eigenvalues=None):
        """Refine the strongest residuals within a cell cap, including mesh closure."""
        ranked = self._ranking(field, fraction, eigenvalues)
        marked = np.zeros(len(self.volume), bool)
        marked[ranked] = True
        try:
            refined = self.mesh.refine(marked, preserve_surface=preserve_surface,
                                       max_cells=max_cells)
        except CellLimitError:
            reason = f"exceeds the {max_cells} cell limit"
        else:
            x = refined.points[refined.cells]
            jac = x[:, 1:] - x[:, :1]
            det = abs(np.linalg.det(jac))
            scale = np.linalg.norm(jac, axis=2).max(axis=1)**3
            if len(refined.cells) <= len(self.volume):
                reason = "did not increase the cell count"
            elif not np.all(det > 1e-12 * scale):
                reason = "produced degenerate tetrahedra"
            elif not np.isclose(det.sum() / 6, self.volume.sum(), rtol=1e-9, atol=1e-12):
                reason = "changed the enclosed volume"
            else:
                return refined
        print(f"[Auralis] WARNING: DG remeshing {reason}. Using local edge bisection.")
        return self.mesh.bisect(ranked, max_cells, preserve_surface)

    def _loads(self, ports, continuous):
        """Assemble dense static right-hand sides directly in the requested basis."""
        taps = self.taps(np.unique(ports, axis=0))
        if not continuous:
            return taps.T.toarray()
        # The sparse rows already follow the cell order of the dense sum.
        entries = taps.tocoo()
        loads = np.zeros((len(self.mesh.points), taps.shape[0]))
        nodes = self.mesh.cells.ravel()[entries.col]
        np.add.at(loads, (nodes, entries.row), entries.data)
        return loads

    def _dissection(self):
        """Order cell pressures by nested dissection of the face graph."""
        centers = self.mesh.points[self.mesh.cells].mean(axis=1)
        count = len(centers)
        graph = sparse.csr_matrix((np.ones(len(self.left), bool), (self.left, self.right)),
                                  shape=(count, count))
        graph = graph + graph.T

        def split(ids):
            if len(ids) < 96:
                return ids
            part = graph[ids][:, ids]
            xyz = centers[ids]
            xyz = xyz - xyz.mean(axis=0)
            # Smooth the longest principal coordinate along shared faces. With at most
            # four neighbours the update is a convex average, even at a wall.
            x = xyz @ np.linalg.eigh(xyz.T @ xyz)[1][:, -1]
            degree = part.getnnz(axis=1)
            for _ in range(24):
                x = x + .2 * (part @ x - degree * x)
            order = np.argsort(x, kind="stable")
            ranks = np.empty_like(order)
            ranks[order] = np.arange(len(ids))
            a, b = part.nonzero()
            lo, hi = ranks[a], ranks[b]
            keep = lo < hi
            lo, hi = lo[keep], hi[keep]
            # A face crosses every split from its lower endpoint up to the upper one.
            cuts = np.cumsum(np.bincount(lo, minlength=len(ids))
                             - np.bincount(hi, minlength=len(ids)))
            third = len(ids) // 3
            mid = third + np.argmin(cuts[third:-third]) + 1
            crossing = (lo < mid) & (hi >= mid)
            # Delay the smaller endpoint set so the two interiors are independent.
            left = np.unique(lo[crossing])
            right = np.unique(hi[crossing])
            border = np.zeros(len(ids), bool)
            border[left if len(left) <= len(right) else right] = True
            cells = ids[order]
            return np.concatenate((split(cells[:mid][~border[:mid]]),
                                   split(cells[mid:][~border[mid:]]), cells[border]))

        cells = split(np.arange(count))
        return (4 * cells[:, None] + np.arange(4)).ravel()

    def basis(self, count, ports=None, *, continuous=False, cuda_modes=False,
              nested_dissection=False):
        """Return the first count rigid modes including DC, orthonormal in volume."""
        from scipy.sparse.linalg import LinearOperator, eigsh, splu
        if (type(nested_dissection) is not bool
                or nested_dissection and (continuous or cuda_modes)):
            raise ValueError("DG nested_dissection needs discontinuous CPU modes")
        if continuous:
            # One pressure per vertex makes the interior jumps vanish.
            nodes = self.mesh.cells
            n = len(self.mesh.points)
            mass = _blocks(nodes, self.mass_blocks, n)
            gram = self.grad @ self.grad.transpose(0, 2, 1)
            stiffness = _blocks(nodes, self.volume[:, None, None] * gram, n)
        else:
            mass, stiffness = self.mass, self.stiffness
        size = mass.shape[0]
        if not 2 <= count < size:
            raise ValueError(f"DG mode count must lie between 2 and {size - 1}")
        if cuda_modes:
            from ..gpu.modal import modes
            values, fields = modes(stiffness, mass, count)
        else:
            shifted = (stiffness + .01 * mass).tocsc()
            if nested_dissection:
                order = self._dissection()
                restore = np.argsort(order)
                factor = splu(shifted[order][:, order], permc_spec="NATURAL")

                def solve(rhs):
                    return factor.solve(rhs[order])[restore]
            else:
                solve = splu(shifted).solve
            del shifted
            inverse = LinearOperator(mass.shape, matvec=solve, dtype=float)
            values, fields = eigsh(stiffness, k=count, M=mass, sigma=-.01, OPinv=inverse,
                                   v0=np.random.default_rng(42).standard_normal(size))
        if values[1] < 1e-8 or values[0] < -1e-7:
            raise ValueError("DG requires a connected, stable air volume")
        values[0] = 0.
        if ports is not None:
            # Include the static flexibility missing at the source and probes.
            if cuda_modes:
                solve = splu((stiffness + .01 * mass).tocsc()).solve
            from scipy.linalg import eigh
            loads = self._loads(ports, continuous)
            residual = solve(loads)
            for _ in range(2):
                residual -= fields @ (fields.T @ (mass @ residual))
            weights, vectors = eigh(residual.T @ (mass @ residual))
            keep = weights > max(1e-22, weights[-1] * 1e-11)
            if keep.any():
                extra = residual @ (vectors[:, keep] / np.sqrt(weights[keep]))
                high, rotation = eigh(extra.T @ (stiffness @ extra))
                values = np.r_[values, high]
                fields = np.column_stack((fields, extra @ rotation))
        if continuous:
            fields = fields[nodes.ravel()]
        return values, fields

    def _dynamics(self, basis, filters=None, *, cuda=False):
        """Project passive boundary admittances onto the modal pressure velocities."""
        values, fields = basis
        m = len(values)
        branches = []
        if filters is None and cuda:
            from ..gpu.modal import damping
            damp = self.c * damping(self.wall, fields)
        elif filters is None:
            damp = self.c * (fields.T @ (self.wall @ fields))
        else:
            damp = np.zeros((m, m))
            for tag in np.unique(self.tags):
                direct, residues, poles = filters[tag]
                if (np.any(poles <= 0) or not np.isfinite([residues, poles]).all()
                        or not np.isfinite(direct)
                        or direct + np.minimum(residues / poles, 0).sum() < -1e-12):
                    raise ValueError("DG requires passive wall branches")
                mask = self.tags == tag
                # Integrate linear traces exactly with three edge midpoints.
                trace = fields[self.wall_dofs[mask]]
                mids = .5 * (trace + np.roll(trace, 1, axis=1))
                scale = np.sqrt(self.c * self.wall_area[mask] / 3)
                trace = (mids * scale[:, None, None]).reshape(-1, m)
                gram = trace.T @ trace
                damp += direct * gram
                if not residues.any():
                    continue
                # Only pressure combinations visible on this material need states.
                eig, vec = np.linalg.eigh(gram)
                keep = eig > eig[-1] * 1e-13
                root = vec[:, keep] * np.sqrt(eig[keep])
                for residue, pole in zip(residues, poles):
                    if residue:
                        branches.append((root * np.sqrt(abs(residue)), np.sign(residue), pole))
        size = 2 * m + sum(b.shape[1] for b, _, _ in branches)
        state = np.zeros((size, size))
        velocity = slice(m, 2 * m)
        state[:m, velocity] = np.eye(m)
        state[velocity, :m] = -self.c**2 * np.diag(values)
        state[velocity, velocity] = -damp
        start = 2 * m
        for b, sign, pole in branches:
            section = slice(start, start + b.shape[1])
            state[velocity, section] = -sign * b
            state[section, velocity] = b.T
            state[section, section] = -pole * np.eye(b.shape[1])
            start = section.stop
        return state

    def impulse(self, sources, receivers, fs, seconds, basis, filters=None, *, cuda=False):
        """Modal pressure IRs (sources, samples, receivers) with free-field gain 1/r."""
        from scipy.linalg import expm
        from scipy.signal import butter, sosfilt
        values, fields = basis
        if fs <= 40 or round(seconds * fs) < 1 or self.c * np.sqrt(values[-1]) >= np.pi * fs:
            raise ValueError("Invalid DG sample rate or duration")
        m = len(values)
        state = self._dynamics(basis, filters, cuda=cuda)
        force = self.taps(sources) @ fields
        observe = self.taps(receivers) @ fields
        if cuda:
            from ..gpu.modal import propagate
            pressure = propagate(state, (4 * np.pi * self.c**2 / fs) * force,
                                 observe, fs, round(seconds * fs))
        else:
            step = expm(state / fs)
            size = len(step)
            y = np.zeros((size, len(force)))
            y[m:2 * m] = (4 * np.pi * self.c**2 / fs) * force.T
            pressure = np.empty((len(force), round(seconds * fs), len(observe)))
            # Sample a block of exact time steps per state update. The observation
            # operator is shared by all sources and all blocks, including the last.
            block = min(128, max(1, (8 << 20) // (8 * size * len(observe))))
            read = np.zeros((block, len(observe), size))
            read[0, :, :m] = observe
            for k in range(1, block):
                read[k] = read[k - 1] @ step
            advance = np.linalg.matrix_power(step, block)
            for k in range(0, pressure.shape[1], block):
                chunk = pressure[:, k:k + block]
                rows = read[:chunk.shape[1]].reshape(-1, size)
                chunk[:] = (y.T @ rows.T).reshape(chunk.shape)
                y = advance @ y
        # Remove the spatially constant static pressure from the integrated monopole.
        cut = float(os.environ.get("AURALIS_FDTD_SUBSONIC_HZ", "16"))
        if cut <= 0:
            return pressure
        return sosfilt(butter(4, cut, "highpass", fs=fs, output="sos"), pressure, axis=1)


def _wall_filters(scene, upper):
    """Fit the continuous material models or tabulated absorption up to upper Hz."""
    from ..acoustics.bands import CENTERS
    from .walls import _fit_random_cached
    from ..acoustics.reflection import exact_gamma, fit_admittance_complex
    filters = []
    freq = np.geomspace(30., 1.2 * upper, 48)
    for i, absorption in enumerate(scene.absorption):
        given = getattr(scene, "mat_gamma", None)
        full = getattr(scene, "mat_alpha_full", None)
        if given is not None and i < len(given) and given[i] is not None:
            gi, a, poles = given[i]
        elif scene.mat_phys and scene.mat_phys[i]:
            gi, a, poles = fit_admittance_complex(freq, exact_gamma(scene.mat_phys[i], freq))
        else:
            bands, alpha = full[i] if full and full[i] is not None else (CENTERS, absorption)
            gi, a, poles = _fit_random_cached(alpha, bands, upper)
        filters.append((gi, np.asarray(a), np.asarray(poles)))
    return filters


@dataclass(frozen=True)
class DGOptions:
    """Experimental closed room modal DG with a prescribed initial volume in m³."""
    max_volume: float
    modes: int = 32
    refinements: int = 1
    fraction: float = .5
    max_cells: int = 30000
    preserve_surface: bool = False
    residual_modes: bool = False
    dispersive_walls: bool = False
    surface_edge: float | None = None
    volume_residual: bool = False
    cut_cells: bool = False
    project_walls: bool = False
    continuous: bool = False
    blend_mass: bool = False
    cuda_modes: bool = False
    edge_layers: bool = False
    split_walls: bool = False
    edge_residual: bool = False
    crease_passes: int = 0
    match_wall_planes: bool = False
    snap_creases: bool = False
    tip_passes: int = 0
    partial_snap: bool = False
    panel_passes: int = 0
    residual_band_hz: float | None = None
    rim_passes: int = 0
    local_rim_radius: bool = False
    nested_dissection: bool = False

    def solve(self, scene, c, ports=None, *, seed=None):
        """Build the reduced basis, adapting the volume to pressure and flux jumps."""
        from ..acoustics.reflection import invert_paris
        if self.refinements < 0 or not 0 < self.fraction <= 1:
            raise ValueError("Invalid number of refinements or marking fraction")
        if type(self.max_cells) is not int or self.max_cells < 1:
            raise ValueError("max_cells must be a positive integer")
        meshing = {"preserve_surface": self.preserve_surface, "max_cells": self.max_cells}
        if self.blend_mass and not (self.continuous and self.cut_cells):
            raise ValueError("Mass blending requires continuous cut cells")
        if self.residual_band_hz is not None:
            width = self.residual_band_hz
            if (isinstance(width, bool) or not isinstance(width, (int, float))
                    or not np.isfinite(width) or width <= 0):
                raise ValueError("DG residual_band_hz must be finite and positive")
            if not (self.volume_residual and self.continuous and self.cut_cells
                    and self.refinements):
                raise ValueError("DG residual_band_hz needs continuous cut volume refinement")
        if self.edge_residual:
            if not (self.continuous and self.cut_cells and self.refinements):
                raise ValueError("DG edge_residual needs continuous cut cells and refinement")
            if self.volume_residual:
                raise ValueError("Choose either edge_residual or volume_residual")
        if self.tip_passes and not self.split_walls:
            raise ValueError("DG tip_passes requires split_walls")
        if self.partial_snap and not self.snap_creases:
            raise ValueError("DG partial_snap requires snap_creases")
        if self.snap_creases and not self.cut_cells:
            raise ValueError("DG snap_creases requires cut cells")
        if self.crease_passes and not self.cut_cells:
            raise ValueError("DG crease_passes requires cut cells")
        if self.panel_passes and not self.cut_cells:
            raise ValueError("DG panel_passes requires cut cells")
        if (self.rim_passes or self.local_rim_radius) and not self.cut_cells:
            raise ValueError("DG rim_passes requires cut cells")
        if self.split_walls and not self.cut_cells:
            raise ValueError("DG split_walls requires cut cells")
        if self.edge_layers and not self.cut_cells:
            raise ValueError("DG edge_layers requires cut cells")
        if self.match_wall_planes and not self.project_walls:
            raise ValueError("DG match_wall_planes requires project_walls")
        if self.project_walls and not self.cut_cells:
            raise ValueError("DG project_walls requires cut cells")
        if self.cut_cells:
            from .dg_cut import cut_mesh
            if self.surface_edge is not None:
                raise ValueError("DG surface_edge is incompatible with cut cells")
            mesh = cut_mesh(scene, self.max_volume, seed, self.max_cells,
                            project_walls=self.project_walls, edge_layers=self.edge_layers,
                            split_walls=self.split_walls, crease_passes=self.crease_passes,
                            match_wall_planes=self.match_wall_planes,
                            snap_creases=self.snap_creases, tip_passes=self.tip_passes,
                            partial_snap=self.partial_snap, panel_passes=self.panel_passes,
                            rim_passes=self.rim_passes, local_rim_radius=self.local_rim_radius)
        else:
            mesh = Mesh.from_scene(scene, self.max_volume, surface_edge=self.surface_edge,
                                   **meshing)
        beta = [invert_paris(x) for x in scene.absorption[:, 0]]
        for level in range(self.refinements + 1):
            if len(mesh.cells) > self.max_cells:
                raise CellLimitError(f"DG mesh exceeds {self.max_cells} tetrahedra")
            solver = AcousticDG(mesh, beta, c, blend_mass=self.blend_mass)
            loads = ports if level == self.refinements else None
            basis = solver.basis(self.modes, loads, continuous=self.continuous,
                                 cuda_modes=self.cuda_modes,
                                 nested_dissection=self.nested_dissection)
            if level < self.refinements:
                k2 = basis[0][1:] if self.volume_residual else None
                fields = basis[1][:, 1:]
                if self.edge_residual:
                    mesh = solver.refine_edges(fields, basis[0][1:], self.max_cells, self.fraction)
                elif self.cut_cells:
                    ranked = solver._ranking(fields, self.fraction, k2,
                                             continuous=self.continuous,
                                             band_hz=self.residual_band_hz)
                    mesh = mesh.bisect(ranked, self.max_cells, preserve_surface=True)
                else:
                    mesh = solver.adapt(fields, self.fraction, eigenvalues=k2, **meshing)
        return solver, basis

    def low_bands(self, scene, sources, receivers, cfg):
        """Produce precomputed bands for every point source and receiver probe."""
        from time import perf_counter

        from .fdtd import FdtdInfo, _first_order_filters, wave_dx
        from ..rendering.probes import (
            _decode_probes, _probe_spectrum, wave_probes, wave_source_pattern,
        )
        from ..pipeline import low_band_setup
        start = perf_counter()
        c, duration, fc = low_band_setup(scene, cfg)
        if cfg.fdtd_box is not None or cfg.fdtd_wall_frame or cfg.fdtd_refine_openings:
            raise ValueError("DG cannot use a cropped or reoriented FDTD grid or subcell links")
        if any(s.surface for s in sources):
            raise ValueError("DG requires point sources in the wave band")
        wall = "passive two-pole" if self.dispersive_walls else "real 125 Hz"
        method = "continuous P1" if self.continuous else "DG"
        print(f"[Auralis] Experimental {method} uses {wall} wall admittances in the wave band")
        plan = [(r, wave_probes(r, cfg, fc, c)) for r in receivers]
        probes = [p for _, points in plan for p in points]
        pos = [s.position if s.position_low is None else s.position_low for s in sources]
        # A directional source uses two extra loads in the same modal solve.
        # Match the spacing and frequency response of the FDTD dipole.
        dx = wave_dx(fc, c, cfg.fdtd_ppw)
        dipoles = {}
        for index, source in enumerate(sources):
            axis, weights = wave_source_pattern(source, cfg, fc)
            if axis is not None:
                if not np.linalg.norm(axis) > 0:
                    raise ValueError("DG needs a nonzero source direction")
                offset = axis * (dx / np.linalg.norm(axis))
                dipoles[index] = len(pos), weights
                pos.extend([pos[index] + offset, pos[index] - offset])
        ports = pos + probes if self.residual_modes else None
        solver, basis = self.solve(scene, c, ports, seed=pos[0])
        limit = float(c * np.sqrt(basis[0][self.modes - 1]) / (2 * np.pi))
        if limit < 1.5 * fc:
            raise ValueError(f"DG modes reach {limit:.1f} Hz, need at least {1.5*fc:.1f} Hz")
        filters = _wall_filters(scene, 1.5 * fc) if self.dispersive_walls else None
        ir = solver.impulse(pos, probes, cfg.fs, duration, basis, filters, cuda=self.cuda_modes)
        cells = len(solver.volume)
        engine = "fem" if self.continuous else "dg"
        info = FdtdInfo(fc, limit, float(solver.volume.max()**(1/3)), 1 / cfg.fs,
                        cells, cells, ir.shape[1], perf_counter() - start, engine,
                        order=1, absorber="impedance", conformal=True)
        out = {}
        for index, source in enumerate(sources):
            raw = ir[index]
            if index in dipoles:
                j, weights = dipoles[index]
                nfft = 1 << (2 * len(raw) - 1).bit_length()
                f = np.fft.rfftfreq(nfft, 1 / cfg.fs)
                a, b, inv = _first_order_filters(f, weights, 2 * dx, c)
                mono = np.fft.rfft(raw, nfft, axis=0)
                dip = np.fft.rfft(ir[j] - ir[j + 1], nfft, axis=0)
                spec = a[:, None] * mono + (b * inv)[:, None] * dip
                raw = np.fft.irfft(spec, nfft, axis=0)[:len(raw)]
            data = _probe_spectrum(raw, source, cfg, fc, len(plan))
            offset = 0
            low = {}
            for r, points in plan:
                arr = _decode_probes(data[:, offset:offset + len(points)], cfg, fc, c)
                low[r.name] = (arr[:, 0] if len(points) == 1 else arr, info, fc)
                offset += len(points)
            out[source.name] = (low, None)
        return out
