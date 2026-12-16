"""Build a tetrahedral air mesh from the triangles in a scene."""
from itertools import combinations, permutations

import numpy as np
from scipy import ndimage

from .dg import CellLimitError, Mesh


def _lattice(scene, h, seed, max_cells, edge_layers=False):
    """Classify a coarse lattice from a finer flood fill starting inside the room."""
    from .voxelization import voxelize
    lo, hi = scene.bbox()
    span = np.asarray(hi, float) - lo
    if not np.all(span > 0) or not np.isfinite(h) or h <= 0:
        raise ValueError("DG cuts need a positive spacing and a three-dimensional scene")
    if np.prod(np.maximum(span / h, 1)) > max_cells:
        raise CellLimitError("DG background grid too large for the cell limit")
    # Corner cuts remove a wedge of air between the first sample and the wall.
    # Leave 1.5 classification voxels at each end of the shortest grid step.
    if edge_layers:
        margin = .15
        size = np.maximum(2, np.ceil(span / h - 2 * margin).astype(int) + 1)
        step = span / (size - 1 + 2 * margin)
    else:
        margin = .5
        size = np.maximum(2, np.ceil(span / h).astype(int))
        step = span / size
    dx = step.min() / 10
    if np.prod(np.ceil(span / dx) + 5) > 40_000_000:
        raise CellLimitError("DG classification would exceed 40 million samples")
    vox = voxelize(scene, dx, seed)
    if any(np.take(vox.air, [0, -1], axis=axis).any() for axis in range(3)):
        raise ValueError("DG air reaches the outside of the scene")
    coords = np.indices(size + 2).reshape(3, -1).T
    points = lo + (coords - (1 - margin)) * step
    air = _sample(points, vox)
    # Each tetrahedron connects vertices along axes, face and body diagonals.
    links = np.zeros((3, 3, 3), bool)
    links[:2, :2, :2] = links[1:, 1:, 1:] = True
    labels, count = ndimage.label(air.reshape(size + 2), structure=links)
    if not count:
        raise ValueError("No interior samples. Use smaller DG cells")
    if count > 1:
        nearest = np.argmin(np.where(air, np.sum((points - seed)**2, axis=1), np.inf))
        connected = labels.ravel() == labels.ravel()[nearest]
        print(f"[Auralis] WARNING: DG dropped {int((air & ~connected).sum())} isolated samples")
        air = connected
    # All cubes use the same body diagonal and face diagonals.
    stride = np.array([(size[1] + 2) * (size[2] + 2), size[2] + 2, 1])
    start = np.indices(size + 1).reshape(3, -1).T @ stride
    offsets = np.array([[0, a, a + b, a + b + c] for a, b, c in permutations(stride)])
    return points, (start[:, None, None] + offsets).reshape(-1, 4), air, vox


def _connected(points, air, seed, a, b):
    """Keep the component linked to the air vertex nearest the seed."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components

    graph = coo_matrix((np.ones(len(a)), (a, b)), shape=(len(air), len(air)))
    _, labels = connected_components(graph, directed=False)
    nearest = np.argmin(np.where(air, np.sum((points - seed)**2, axis=1), np.inf))
    connected = air & (labels == labels[nearest])
    if not np.array_equal(connected, air):
        print(f"[Auralis] WARNING: removed {int((air & ~connected).sum())} isolated air nodes")
    return connected


def _tip_edges(points, cells, air, blocked):
    """Mark the longest clear side of air triangles with one obstructed side."""
    # Such a triangle wraps around a partition tip. Clipping its blocked edge
    # alone can leave a tetrahedron spanning the thickness of the wall.
    triangles = cells[:, list(combinations(range(4), 3))].reshape(-1, 3)
    triangles = triangles[air[triangles].all(axis=1)]
    pairs = triangles[:, [[0, 1], [1, 2], [0, 2]]]
    keys = pairs[:, :, 0] * len(points) + pairs[:, :, 1]
    wall = np.isin(keys, blocked[:, 0] * len(points) + blocked[:, 1])
    mark = wall.sum(axis=1) == 1
    clear = pairs[mark][~wall[mark]].reshape(-1, 2, 2)
    lengths = np.linalg.norm(points[clear[:, :, 0]] - points[clear[:, :, 1]], axis=2)
    selected = clear[np.arange(len(clear)), lengths.argmax(axis=1)]
    return np.unique(selected, axis=0)


def _split_walls(scene, points, cells, air, seed, max_cells, tip_passes=0, vox=None):
    """Split air edges that pass through a partition, sharing each cut across cells."""
    from ..geometry import NumpyRaycaster
    from ..native import NativeEngine, find_library

    i, j = np.triu_indices(4, 1)
    pairs = cells[:, np.stack((i, j), axis=1)].reshape(-1, 2)
    a, b = np.unique(pairs[air[pairs].all(axis=1)], axis=0).T
    if not len(a):
        return points, cells, air
    delta = points[b] - points[a]
    length = np.linalg.norm(delta, axis=1)
    direction = delta / length[:, None]
    engine = NativeEngine(scene) if find_library() else None
    if engine is None:
        print("[Auralis] WARNING: checking DG edges with NumPy without the native library")
    caster = engine or NumpyRaycaster(scene)
    try:
        index, dist = caster.cast_batch(points[a], direction, length)
        hit = index >= 0
        if not hit.any():
            return points, cells, air
    finally:
        if engine is not None:
            engine.close()

    # Classify the component again without links through the walls.
    air = _connected(points, air, seed, a[~hit], b[~hit])
    if tip_passes:
        marked = _tip_edges(points, cells, air, np.column_stack((a[hit], b[hit])))
        if len(marked):
            interior = cells[air[cells].any(axis=1)]
            mesh = Mesh(points, interior, {}).bisect(
                map(tuple, marked), max_cells, by_edge=True)
            air = np.r_[air, _sample(mesh.points[len(points):], vox)]
            return _split_walls(scene, mesh.points, np.sort(mesh.cells, axis=1), air,
                                seed, max_cells, tip_passes - 1, vox)
    # Put the shared solid vertex on the first face. The midpoint between
    # the first and last hits may be in air when there are two partitions.
    t = dist[hit] / length[hit]
    keep = air[a[hit]] & air[b[hit]]
    a, b = a[hit][keep], b[hit][keep]
    t = np.clip(t[keep], .001, .999)
    split = dict(zip(zip(a, b), range(len(points), len(points) + len(a))))
    print(f"[Auralis] DG split {len(split)} air edges through walls")
    if len(split) > max_cells:
        raise CellLimitError("DG partition cuts exceed the cell limit")
    new = points[a] + t[:, None] * (points[b] - points[a])
    points = np.vstack((points, new))
    air = np.r_[air, np.zeros(len(new), bool)]
    # The vertex order fixes the split order on each shared face.
    elements = []
    for cell in cells[air[cells].any(axis=1)].tolist():
        parts = [cell]
        for u, v in combinations(cell, 2):
            mid = split.get((u, v))
            if mid is None:
                continue
            children = []
            for part in parts:
                if u in part and v in part:
                    for end in (u, v):
                        children.append([mid if x == end else x for x in part])
                else:
                    children.append(part)
            parts = children
        elements.extend(parts)
        if len(elements) > max_cells:
            raise CellLimitError("DG partition cuts exceed the cell limit")
    return points, np.sort(elements, axis=1), air


def _pieces(cells, air):
    """Yield tetrahedra with cut vertices represented by directed edges."""
    for cell in cells.tolist():
        inside = [i for i in cell if air[i]]
        if not inside:
            continue
        outside = [i for i in cell if not air[i]]
        if len(inside) == 4:
            yield cell
        elif len(inside) == 1:
            a, = inside
            yield [a] + [(a, b) for b in outside]
        elif len(inside) == 2:
            a, b = inside
            c, d = outside
            yield [a, (a, c), (a, d), (b, d)]
            yield [a, (a, c), (b, c), (b, d)]
            yield [a, b, (b, c), (b, d)]
        else:
            a, b, c = inside
            d, = outside
            yield [a, b, c, (c, d)]
            yield [a, b, (b, d), (c, d)]
            yield [a, (a, d), (b, d), (c, d)]


def _sample(points, vox):
    """Classify lattice points in metres, including padding outside the voxel grid."""
    idx = np.rint((points - vox.origin) / vox.dx).astype(int)
    valid = np.all((idx >= 0) & (idx < vox.shape), axis=1)
    air = np.zeros(len(idx), bool)
    air[valid] = vox.air[tuple(idx[valid].T)]
    return air


def _cast_edges(scene, points, edges, vox):
    """Return wall hits and segment geometry for directed air-to-solid edges."""
    from ..geometry import NumpyRaycaster
    from ..native import NativeEngine, find_library
    a, b = np.asarray(edges).T
    start = points[a]
    delta = points[b] - start
    lengths = np.linalg.norm(delta, axis=1)
    direction = delta / lengths[:, None]
    caster = NativeEngine(scene) if find_library() else None
    if caster is None:
        print("[Auralis] WARNING: DG cuts use NumPy ray casting without the native library")
    try:
        index, dist = (caster or NumpyRaycaster(scene)).cast_batch(
            start, direction, lengths + vox.dx * 2)
    finally:
        if caster is not None:
            caster.close()
    return index, dist, start, delta, lengths


def _refine_panels(scene, points, cells, air, vox, passes, seed, max_cells, h):
    """Bisect near wall samples without two nearby cuts on the same material plane."""
    from scipy.spatial import cKDTree

    from ..geometry import extract_planes

    _, planes = extract_planes(scene, scene.n_tris, quant=1e-4)
    samples = [(points_on_wall, planes[index]) for points_on_wall, index, _ in
               _patches(scene, h / 2) if planes[index] >= 0]
    pairs = np.stack(np.triu_indices(4, 1), axis=1)
    for _ in range(passes):
        active = cells[air[cells].any(axis=1)]
        if len(active) > max_cells:
            raise CellLimitError("DG panel refinement exceeds the cell limit")
        # A thin panel can intercept an edge with air at both ends.
        edges = np.unique(active[:, pairs].reshape(-1, 2), axis=0)
        forward, reverse = air[edges].T
        directed = np.vstack((edges[forward], edges[reverse, ::-1]))
        edge_ids = np.r_[np.flatnonzero(forward), np.flatnonzero(reverse)]
        hits, dist, origin, delta, length = _cast_edges(scene, points, directed, vox)
        valid = (hits >= 0) & (dist <= length)
        positions = origin[valid] + delta[valid] * (dist[valid] / length[valid])[:, None]
        ids = planes[hits[valid]]
        # A zero-thickness sheet hit from both sides provides just one cut.
        unique, keep = np.unique(np.column_stack((ids, edge_ids[valid])), axis=0,
                                 return_index=True)
        keys, offsets = np.unique(unique[:, 0], return_index=True)
        groups = np.split(positions[keep], offsets[1:])
        trees = {key: cKDTree(group) for key, group in zip(keys, groups)}
        missing = []
        for samples_on_plane, key in samples:
            if key not in trees:
                missing.append(samples_on_plane)
            else:
                distances = trees[key].query(samples_on_plane, k=2, distance_upper_bound=h)[0]
                missing.append(samples_on_plane[~np.isfinite(distances[:, 1])])
        if not any(map(len, missing)):
            break
        centers = points[active].mean(axis=1)
        distance, nearest = cKDTree(centers).query(np.vstack(missing), distance_upper_bound=h)
        marked = np.unique(nearest[np.isfinite(distance)])
        if not len(marked):
            break
        chosen = active[marked][:, pairs]
        lengths = np.linalg.norm(points[chosen[:, :, 1]] - points[chosen[:, :, 0]], axis=2)
        ranked = np.unique(chosen[np.arange(len(chosen)), lengths.argmax(axis=1)], axis=0)
        mesh = Mesh(points, cells, {}).bisect(map(tuple, ranked), 2 * len(cells), by_edge=True)
        air = np.r_[air, _sample(mesh.points[len(points):], vox)]
        points, cells = mesh.points, np.sort(mesh.cells, axis=1)
    links = cells[air[cells].any(axis=1)][:, pairs].reshape(-1, 2)
    a, b = links[air[links].all(axis=1)].T
    return points, cells, _connected(points, air, seed, a, b)


def _refine_creases(scene, points, cells, air, vox, passes, seed, max_cells):
    """Bisect the longest edges of cells whose cuts meet different wall planes."""
    pairs = np.stack(np.triu_indices(4, 1), axis=1)
    sides = np.diff(scene.tri_verts.astype(float), axis=1)
    normals = np.cross(sides[:, 0], sides[:, 1])
    normals /= np.maximum(np.linalg.norm(normals, axis=1, keepdims=True), 1e-30)
    for _ in range(passes):
        counts = air[cells].sum(axis=1)
        if np.count_nonzero(counts) > max_cells:
            raise CellLimitError("DG crease refinement exceeds the cell limit")
        edges = cells[(counts > 0) & (counts < 4)][:, pairs]
        row, col = np.where(air[edges[:, :, 0]] != air[edges[:, :, 1]])
        crossing = edges[row, col]
        reverse = ~air[crossing[:, 0]]
        crossing[reverse] = crossing[reverse, ::-1]
        unique, inv = np.unique(crossing, axis=0, return_inverse=True)
        hits = _cast_edges(scene, points, unique, vox)[0]
        # An unresolved cut also warrants refinement. Opposite windings on a
        # planar surface must not trigger a split along a triangle seam.
        n = normals[hits]
        n[hits < 0] = 0
        n = n[inv.ravel()]
        start = np.r_[0, np.flatnonzero(np.diff(row)) + 1]
        cosine = np.abs((n * n[start][row]).sum(axis=1))
        marked = np.minimum.reduceat(cosine, start) < 1 - 1e-6
        if not marked.any():
            break
        chosen = edges[marked]
        lengths = np.linalg.norm(points[chosen[:, :, 1]] - points[chosen[:, :, 0]], axis=2)
        ranked = np.unique(chosen[np.arange(len(chosen)), lengths.argmax(axis=1)], axis=0)
        # Keep the solid neighbours until all cuts are finished. A midpoint
        # between two solid vertices can expose air in either adjacent cell.
        mesh = Mesh(points, cells, {}).bisect(map(tuple, ranked), 2 * len(cells), by_edge=True)
        air = np.r_[air, _sample(mesh.points[len(points):], vox)]
        points, cells = mesh.points, np.sort(mesh.cells, axis=1)

    # A bisected air edge can acquire a solid midpoint and disconnect the mesh.
    links = cells[air[cells].any(axis=1)][:, pairs].reshape(-1, 2)
    a, b = links[air[links].all(axis=1)].T
    return points, cells, _connected(points, air, seed, a, b)


def _intersections(scene, points, edges, vox):
    """Intersect each shared edge once and identify its wall material."""
    index, dist, start, delta, lengths = _cast_edges(scene, points, edges, vox)
    tags = scene.tri_mat[index].copy()
    missed = index < 0
    if missed.any():
        # A near miss at a seam has no unique triangle intersection. Locate
        # the first solid cell crossed and use its material with a warning.
        steps = np.ceil(lengths[missed].max() * 2 / vox.dx).astype(int)
        t = np.linspace(0, 1, steps + 1)
        samples = start[missed, None] + t[None, :, None] * delta[missed, None]
        idx = np.rint((samples - vox.origin) / vox.dx).astype(int)
        idx = np.clip(idx, 0, np.array(vox.shape) - 1)
        mat = vox.mat[tuple(idx.transpose(2, 0, 1))]
        hit = mat >= 0
        if not hit.any(axis=1).all():
            raise ValueError("DG cut crosses unresolved air. Decrease the cell size")
        first = hit.argmax(axis=1)
        tags[missed] = mat[np.arange(len(first)), first]
        dist[missed] = t[first] * lengths[missed]
    fraction = dist / lengths
    # Bound the thickness of cells cut close to a grid vertex.
    clipped = np.clip(fraction, .05, .95)
    print(f"[Auralis] WARNING: approximate DG boundary, {len(edges)} cuts, "
          f"{missed.sum()} voxel intersections, {(clipped != fraction).sum()} limited cuts")
    return start + clipped[:, None] * delta, tags, index


def _ridges(scene):
    """Index true crease segments by the two incident wall planes."""
    from collections import defaultdict

    from ..geometry import extract_planes

    planes, ids = extract_planes(scene, scene.n_tris, quant=1e-4)
    vertices, inv = np.unique(scene.tri_verts.reshape(-1, 3), axis=0, return_inverse=True)
    links = defaultdict(list)
    for (a, b, c), plane in zip(inv.reshape(-1, 3), ids):
        if plane >= 0:
            for i, j in ((a, b), (b, c), (c, a)):
                links[min(i, j), max(i, j)].append(plane)
    segments = defaultdict(list)
    for edge, pair in links.items():
        if len(pair) != 2 or pair[0] == pair[1]:
            continue
        i, j = sorted(pair)
        if abs(planes[i].normal @ planes[j].normal) < 1 - 1e-6:
            segments[i, j].append(edge)
    return ids, {k: vertices[np.asarray(v)].astype(float) for k, v in segments.items()}


def _refine_rims(scene, points, cells, air, vox, h, passes, seed, max_cells, local=False):
    """Bisect around creases bordering narrow wall faces before partition cuts."""
    from scipy.spatial import cKDTree

    ids, groups = _ridges(scene)
    valid = ids >= 0
    area = np.bincount(ids[valid], scene.triangle_areas()[valid])
    length = np.zeros_like(area)
    for pair, segments in groups.items():
        length[list(pair)] += np.linalg.norm(segments[:, 0] - segments[:, 1], axis=1).sum()
    # For a long thin rectangle, twice its area divided by its perimeter
    # approaches its width. Ignore coplanar seams in the imported triangles.
    narrow = 4 * area < h * length
    samples = []
    for (i, j), segments in groups.items():
        if narrow[i] or narrow[j]:
            for a, b in segments:
                n = int(np.ceil(4 * np.linalg.norm(b - a) / h))
                samples.append(np.linspace(a, b, n + 1))
    if not samples:
        return points, cells, air
    tree = cKDTree(np.vstack(samples))
    pairs = np.stack(np.triu_indices(4, 1), axis=1)
    for level in range(passes):
        active = cells[air[cells].any(axis=1)]
        if len(active) > max_cells:
            raise CellLimitError("DG rim refinement exceeds the cell limit")
        centers = points[active].mean(axis=1)
        if local:
            # Compatible edge splits and closer wall layers give uneven local sizes.
            delta = points[active] - centers[:, None]
            radius2 = np.sum(delta**2, axis=(1, 2)) / 4
            marked = tree.query(centers)[0]**2 < radius2
        else:
            # A bisection halves volume. Shrink the radius at the same linear scale.
            radius = h * 2**(-level / 3)
            marked = tree.query(centers, distance_upper_bound=radius)[0] < radius
        chosen = active[marked][:, pairs]
        if not len(chosen):
            break
        lengths = np.linalg.norm(points[chosen[:, :, 1]] - points[chosen[:, :, 0]], axis=2)
        ranked = np.unique(chosen[np.arange(len(chosen)), lengths.argmax(axis=1)], axis=0)
        mesh = Mesh(points, cells, {}).bisect(map(tuple, ranked), 2 * len(cells), by_edge=True)
        air = np.r_[air, _sample(mesh.points[len(points):], vox)]
        points, cells = mesh.points, np.sort(mesh.cells, axis=1)
    links = cells[air[cells].any(axis=1)][:, pairs].reshape(-1, 2)
    a, b = links[air[links].all(axis=1)].T
    return points, cells, _connected(points, air, seed, a, b)


def _quality(tets):
    """Signed sixfold volume and signed volume relative to the RMS edge cubed."""
    det = np.linalg.det(tets[:, 1:] - tets[:, :1])
    centered = tets - tets.mean(axis=1, keepdims=True)
    squared = (2 / 3) * np.sum(centered**2, axis=(1, 2))
    return det, det / np.maximum(squared, 1e-30)**1.5


def _snap_creases(scene, xyz, cells, faces, triangle, max_volume, partial=False):
    """Move boundary nodes towards shared wall edges without changing connectivity."""
    ids, segments = _ridges(scene)
    planes = np.r_[ids, -1][triangle]
    edges = np.unique(faces[:, [[0, 1], [1, 2], [0, 2]]].reshape(-1, 2), axis=0)
    pairs = np.sort(planes[edges], axis=1)
    groups = {}
    for pair, edge in zip(pairs, edges):
        if pair[0] != pair[1] and tuple(pair) in segments:
            groups.setdefault(tuple(pair), []).append(edge)
    proposals = []
    for key, group in groups.items():
        a, b = segments[key].transpose(1, 0, 2)
        direction = b - a
        ends = np.array(group)
        length = np.linalg.norm(xyz[ends[:, 0]] - xyz[ends[:, 1]], axis=1)
        # Compare both endpoints with finite segments, never their infinite lines.
        batch = max(1, 65536 // len(a))
        for start in range(0, len(ends), batch):
            chunk = ends[start:start + batch]
            nodes = chunk.ravel()
            origin = xyz[nodes, None]
            t = ((origin - a) * direction).sum(axis=2) / (direction**2).sum(axis=1)
            target = a + np.clip(t, 0., 1.)[:, :, None] * direction
            dist = np.linalg.norm(target - origin, axis=2)
            closest = dist.argmin(axis=1)
            rows = np.arange(len(nodes))
            distance = dist[rows, closest]
            near = 2 * np.arange(len(chunk)) + distance.reshape(-1, 2).argmin(axis=1)
            for i in near[distance[near] <= length[start:start + len(chunk)]]:
                proposals.append((distance[i], nodes[i], target[i, closest[i]].copy()))
    order = np.argsort(cells.ravel()) // 4
    offsets = np.r_[0, np.cumsum(np.bincount(cells.ravel(), minlength=len(xyz)))]
    det, quality = _quality(xyz[cells])
    # Every check compares with the original cell, even after a neighbouring
    # vertex moved. Keep a quarter of its volume and half its shape quality.
    def allowed(incident):
        volume, shape = _quality(xyz[cells[incident]])
        return (np.all(volume / det[incident] >= .25)
                and np.all(shape / quality[incident] >= .5)
                and np.all(abs(volume) <= 6 * max_volume * (1 + 1e-10)))

    moved = set()
    ranked = sorted(proposals, key=lambda x: (x[0], x[1]))
    for _, node, target in ranked:
        if node in moved:
            continue
        incident = order[offsets[node]:offsets[node + 1]]
        before = xyz[node].copy()
        xyz[node] = target
        if allowed(incident):
            moved.add(node)
        else:
            xyz[node] = before
    full = len(moved)
    if partial:
        # Keep every accepted projection fixed. Along a straight path signed
        # volume is affine and the cubed RMS edge length is convex. The feasible
        # interval therefore starts at zero for every incident tetrahedron.
        for _, node, target in ranked:
            if node in moved:
                continue
            incident = order[offsets[node]:offsets[node + 1]]
            before = xyz[node].copy()
            delta = target - before
            lo, hi = 0., 1.
            for _ in range(8):
                mid = (lo + hi) / 2
                xyz[node] = before + mid * delta
                if allowed(incident):
                    lo = mid
                else:
                    hi = mid
            xyz[node] = before + lo * delta
            if lo:
                moved.add(node)
        print(f"[Auralis] DG moved {len(moved) - full} more nodes partway to model edges")
    return full


def cut_mesh(scene, max_volume, seed, max_cells, *, project_walls=False,
             edge_layers=False, split_walls=False, crease_passes=0, match_wall_planes=False,
             snap_creases=False, tip_passes=0, partial_snap=False, wall_report=None,
             panel_passes=0, rim_passes=0, local_rim_radius=False):
    """Clip around seed in metres. Optional wall_report receives areas in m² per material."""
    if wall_report is not None and not match_wall_planes:
        raise ValueError("DG wall_report requires match_wall_planes")
    if partial_snap and not snap_creases:
        raise ValueError("DG partial_snap requires snap_creases")
    if type(tip_passes) is not int or not 0 <= tip_passes <= 3:
        raise ValueError("DG tip_passes must be an integer from 0 to 3")
    if tip_passes and not split_walls:
        raise ValueError("DG tip_passes requires split_walls")
    if match_wall_planes and not project_walls:
        raise ValueError("DG match_wall_planes requires project_walls")
    seed = np.asarray(seed, float)
    if seed.shape != (3,) or not np.isfinite(seed).all():
        raise ValueError("DG cuts require an interior seed in metres")
    if type(crease_passes) is not int or not 0 <= crease_passes <= 3:
        raise ValueError("DG crease_passes must be an integer from 0 to 3")
    if type(panel_passes) is not int or not 0 <= panel_passes <= 3:
        raise ValueError("DG panel_passes must be an integer from 0 to 3")
    if type(rim_passes) is not int or not 0 <= rim_passes <= 6:
        raise ValueError("DG rim_passes must be an integer from 0 to 6")
    if type(local_rim_radius) is not bool or (local_rim_radius and not rim_passes):
        raise ValueError("DG local_rim_radius must be boolean and needs positive rim_passes")
    h = np.cbrt(6 * max_volume)
    points, cells, air, vox = _lattice(scene, h, seed, max_cells, edge_layers)
    if rim_passes:
        points, cells, air = _refine_rims(
            scene, points, cells, air, vox, h, rim_passes, seed, max_cells, local_rim_radius)
    if crease_passes:
        points, cells, air = _refine_creases(
            scene, points, cells, air, vox, crease_passes, seed, max_cells)
    if panel_passes:
        points, cells, air = _refine_panels(
            scene, points, cells, air, vox, panel_passes, seed, max_cells, h)
    if split_walls:
        points, cells, air = _split_walls(scene, points, cells, air, seed, max_cells,
                                          tip_passes, vox)
    keys, elements, boundary = {}, [], []
    for piece in _pieces(cells, air):
        if len(elements) >= max_cells:
            raise CellLimitError(f"DG mesh exceeds {max_cells} tetrahedra")
        row = [keys.setdefault(vertex, len(keys)) for vertex in piece]
        elements.append(row)
        face = sorted(i for i, key in zip(row, piece) if isinstance(key, tuple))
        if len(face) == 3:
            boundary.append(face)
    edges = [key for key in keys if isinstance(key, tuple)]
    xyz = np.empty((len(keys), 3))
    tags = np.full(len(keys), -1)
    for vertex, i in keys.items():
        if isinstance(vertex, int):
            xyz[i] = points[vertex]
    cuts = [keys[e] for e in edges]
    xyz[cuts], tags[cuts], hits = _intersections(scene, points, edges, vox)
    faces = np.array(boundary)
    a, b, c = tags[faces].T
    materials = np.where(b == c, b, a)
    labels = {tuple(f): int(t) for f, t in zip(faces, materials)}
    triangle = None
    if match_wall_planes or snap_creases:
        triangle = np.full(len(keys), -1)
        triangle[cuts] = hits
    elements = np.array(elements)
    if snap_creases:
        count = _snap_creases(scene, xyz, elements, faces, triangle, max_volume,
                              partial=partial_snap)
        print(f"[Auralis] DG placed {count} boundary nodes on model edges")
        if not match_wall_planes:
            triangle = None
    patches = None
    if project_walls:
        patches = _wall_areas(scene, vox, xyz, faces, h, triangle, wall_report)
    return Mesh(xyz, elements, labels, patches=patches)


def _patches(scene, step):
    """Sample each triangle in equal-area pieces with edges at most step metres."""
    for index, tri in enumerate(scene.tri_verts.astype(float)):
        a, b, c = tri
        area = np.linalg.norm(np.cross(b - a, c - a)) / 2
        if not area:
            continue
        longest = max(np.linalg.norm(e) for e in (b - a, c - b, a - c))
        n = int(np.ceil(longest / step))
        # Two orientations of the small triangles on a barycentric lattice.
        for m, offset in ((n, 1/3), (n - 1, 2/3)):
            if m:
                i, j = np.tril_indices(m)
                u = (i - j + offset)[:, None] / n
                v = (j + offset)[:, None] / n
                yield a + u * (b - a) + v * (c - a), index, area / n**2


def _plane_faces(scene, faces, triangle, centers):
    """Index cut faces by the wall plane hit at two or more of their vertices."""
    from collections import defaultdict

    from scipy.spatial import cKDTree

    from ..geometry import extract_planes

    # Group coplanar triangles of the same material across tessellation seams.
    # A missed intersection has index -1 and must never vote for the last plane.
    _, planes = extract_planes(scene, scene.n_tris, quant=1e-4)
    hit = np.r_[planes, -1][triangle]
    groups = defaultdict(list)
    a, b, c = np.sort(hit[faces], axis=1).T
    for i in np.flatnonzero((b >= 0) & ((a == b) | (b == c))):
        groups[b[i]].append(i)
    trees = {key: (np.asarray(ids), cKDTree(centers[ids])) for key, ids in groups.items()}
    return planes, trees


def _wall_areas(scene, vox, xyz, faces, h, triangle=None, wall_report=None):
    """Transfer accessible surface area to nearby cut faces, keeping material IDs."""
    from scipy.spatial import cKDTree
    centers = xyz[faces].mean(axis=1)
    surface = cKDTree(centers)
    if triangle is not None:
        planes, trees = _plane_faces(scene, faces, triangle, centers)
    if wall_report is not None:
        areas = np.zeros((5, scene.n_mats))
    fallback_area = 0.
    shell = vox.air & ~ndimage.binary_erosion(vox.air)
    air = cKDTree(vox.origin + vox.dx * np.argwhere(shell))
    ids, weights = [], []
    for points, index, area in _patches(scene, 2 * vox.dx):
        tag = scene.tri_mat[index]
        # Surfaces buried behind other walls need no acoustic loss.
        near = air.query(points, distance_upper_bound=2.5 * vox.dx)[0]
        points = points[np.isfinite(near)]
        distance, face = surface.query(points, distance_upper_bound=1.5 * h)
        keep = np.isfinite(distance)
        if triangle is not None:
            unmatched = keep.sum()
            if planes[index] in trees:
                candidates, local = trees[planes[index]]
                dist, hit = local.query(points, distance_upper_bound=1.5 * h)
                matched = keep & np.isfinite(dist)
                face[matched] = candidates[hit[matched]]
                unmatched -= matched.sum()
            fallback_area += unmatched * area
            if wall_report is not None:
                # Separate missing cut planes from existing planes beyond the search radius.
                areas[0, tag] += (len(near) - len(points)) * area
                areas[1, tag] += (len(points) - keep.sum()) * area
                areas[2 if planes[index] not in trees else 3, tag] += unmatched * area
                areas[4, tag] += (keep.sum() - unmatched) * area
        ids.append(face[keep] * scene.n_mats + tag)
        weights.append(np.full(keep.sum(), area))
    if fallback_area:
        print(f"[Auralis] WARNING: DG used nearest faces for {fallback_area:.4g} m² "
              "without matching wall planes")
    if not ids or not any(len(i) for i in ids):
        raise ValueError("No accessible DG wall patches")
    keys, inverse = np.unique(np.concatenate(ids), return_inverse=True)
    total = np.bincount(inverse, np.concatenate(weights))
    if wall_report is not None:
        names = ("no_air", "no_face", "no_plane", "distant_plane", "matched")
        wall_report.update(zip(names, areas))
    print(f"[Auralis] WARNING: DG projected {total.sum():.2f} of "
          f"{scene.triangle_areas().sum():.2f} m² of imported triangles")
    return faces[keys // scene.n_mats], keys % scene.n_mats, total
