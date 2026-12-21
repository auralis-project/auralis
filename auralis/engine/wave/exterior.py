"""Exterior sound around a closed rigid mesh with constant triangular boundary elements."""

import os

import numpy as np


def panel_data(triangles):
    """Return centroids, outward normals and areas in square metres."""
    a, b, c = np.moveaxis(triangles, 1, 0)
    normal = np.cross(b - a, c - a)
    length = np.linalg.norm(normal, axis=1)
    if np.any(length == 0):
        raise ValueError("The device mesh contains a degenerate triangle")
    return triangles.mean(axis=1), normal / length[:, None], length / 2


def solid_angles(points, triangles):
    """Signed solid angles in steradians, positive inside an outward mesh."""
    a, b, c = (v[None] - points[:, None] for v in np.moveaxis(triangles, 1, 0))

    def dot(x, y):
        return np.einsum("...i,...i->...", x, y)

    la, lb, lc = (np.linalg.norm(v, axis=-1) for v in (a, b, c))
    den = la * lb * lc + dot(a, b) * lc + dot(b, c) * la + dot(c, a) * lb
    return 2 * np.arctan2(dot(a, np.cross(b, c)), den)


def _kernel(points, triangles, panels):
    centres, normals, area = panels
    delta = points[:, None] - centres
    r = np.linalg.norm(delta, axis=-1)
    # Integrate the singular static term exactly. The remainder is regular on each face.
    static = -solid_angles(points, triangles) / (4 * np.pi)
    proj = np.einsum("ijk,jk->ij", delta, normals)
    factor = proj * area / (4 * np.pi * np.where(r > 0, r, 1) ** 3)
    return r, static, factor


def _double_layer(kernel, k):
    r, static, factor = kernel
    z = 1j * k * r
    return static + factor * ((1 + z) * np.exp(-z) - 1)


def _interior_points(triangles, panels):
    """Interior CHIEF constraints suppress fictitious internal resonances."""
    centres, normals, areas = panels
    centre = np.average(centres, weights=areas, axis=0)
    # Use well separated panels so symmetric modes do not vanish at every point.
    chosen = [int(areas.argmax())]
    d = np.full(len(centres), np.inf)
    for _ in range(min(23, len(centres) - 1)):
        d = np.minimum(d, np.linalg.norm(centres - centres[chosen[-1]], axis=1))
        chosen.append(int(d.argmax()))
    points = np.vstack([centre, (centres[chosen] + centre) / 2])
    inside = solid_angles(points, triangles).sum(axis=1) > 2 * np.pi
    if not inside.any():
        points = centres[chosen] - 0.1 * np.sqrt(areas[chosen, None]) * normals[chosen]
        inside = solid_angles(points, triangles).sum(axis=1) > 2 * np.pi
    if not inside.any():
        raise ValueError("Cannot locate interior constraints. Check the mesh winding")
    return points[inside]


def rigid_mesh_response(
    triangles,
    sources,
    microphones,
    surface_faces,
    frequencies,
    speed_of_sound=343.0,
    engine="native",
):
    """Point pressure (sources, microphones, Hz) in free field, in the 1/d convention.

    Dense collocation for small, outward closed meshes. A nonnegative surface face
    selects the exterior pressure trace for a flush microphone. The direct Neumann
    equation is augmented by zero-field constraints inside the body.
    """
    from scipy.spatial.distance import cdist

    from ..gpu.memory import budget, fits

    if engine not in ("native", "gpu"):
        raise ValueError("Use native or gpu for the boundary solver")
    if engine == "gpu" and os.environ.get("AURALIS_GPU") == "0":
        raise RuntimeError("The GPU boundary solver is disabled by AURALIS_GPU=0")
    # Account for the dense pairwise geometry, temporary solid angles and solve workspace.
    n = len(triangles)
    need = {"host": 240 * n**2 + 40 * n * len(sources), "gpu": 128 * n**2}
    why = fits(need, budget(engine == "gpu"), engine == "gpu")
    if why:
        raise MemoryError(f"Dense boundary solve {why}. Use a local wave grid or a smaller mesh")
    panels = panel_data(triangles)
    centres = panels[0]
    constraints = _interior_points(triangles, panels)
    points = np.vstack((centres, constraints))
    boundary = _kernel(points, triangles, panels)
    np.fill_diagonal(boundary[1][: len(centres)], 0.0)
    receivers = _kernel(microphones, triangles, panels)
    incident = cdist(points, sources)
    direct = cdist(microphones, sources)
    flush = np.flatnonzero(surface_faces >= 0)
    result = np.empty((len(sources), len(microphones), len(frequencies)), complex)
    if engine == "gpu":
        import torch

        if not torch.cuda.is_available():
            raise RuntimeError("The GPU boundary solver requires CUDA PyTorch")
        boundary = tuple(torch.as_tensor(x, device="cuda") for x in boundary)
    for j, k in enumerate(2 * np.pi * np.asarray(frequencies) / speed_of_sound):
        rhs = _double_layer(receivers, k)
        rhs[flush] = 0
        rhs[flush, surface_faces[flush]] = 1
        # The transposed solve needs one right-hand side per microphone.
        if engine == "gpu":
            r, static, factor = boundary
            z = 1j * k * r
            mat = -static - factor * ((1 + z) * torch.exp(-z) - 1)
            mat.diagonal().add_(0.5)
            b = torch.as_tensor(rhs.T, device="cuda")
            transfer = (mat.conj() @ torch.linalg.solve((mat.mH @ mat).T, b)).cpu().numpy()
        else:
            mat = -_double_layer(boundary, k)
            mat[: len(centres)].flat[:: len(centres) + 1] += 0.5
            transfer = mat.conj() @ np.linalg.solve((mat.conj().T @ mat).T, rhs.T)
        pressure = np.exp(-1j * k * direct) / direct
        pressure[flush] = 0
        pressure += transfer.T @ (np.exp(-1j * k * incident) / incident)
        result[:, :, j] = pressure.T
    return result
