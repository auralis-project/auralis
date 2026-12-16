"""Audit CR2 against a fresh BRAS export and isolate vertex and face changes."""
import argparse
from collections import Counter
from hashlib import sha256
from pathlib import Path

import numpy as np

from auralis.io.obj import read_obj

REFERENCE = Path(__file__).resolve().parents[1] / "BRAS" / "CR2" / "CR2_RIR.obj"
AREAS = {"mat_CR2_ceiling": 51.62, "mat_CR2_concrete": 56.94, "mat_CR2_floor": 49.29,
         "mat_CR2_plaster": 34.93, "mat_CR2_windows": 9.75}


def mesh(path):
    """Return coordinates in metres, faces and the surface area of each BRAS material."""
    vertices, faces, labels = read_obj(path)
    if set(labels) != set(AREAS) or not np.isfinite(vertices).all():
        raise ValueError("Unexpected CR2 geometry or materials")
    if faces.min() < 0 or faces.max() >= len(vertices):
        raise ValueError("Invalid vertex index")
    x, y, z = vertices[faces].transpose(1, 0, 2)
    area = np.linalg.norm(np.cross(y-x, z-x), axis=1)/2
    areas = {name: area[np.asarray(labels) == name].sum() for name in AREAS}
    return vertices, faces, labels, areas


def volume(vertices, faces):
    """Check oriented edge balance at T-junctions and return the enclosed volume in m³."""
    points, index = np.unique(vertices, axis=0, return_inverse=True)
    edges = Counter()
    for face in index.reshape(-1)[faces]:
        for i, j in zip(face, np.roll(face, -1)):
            direction = points[j] - points[i]
            length2 = direction @ direction
            if length2 == 0:
                raise ValueError("Zero length edge")
            relative = points - points[i]
            t = (relative @ direction)/length2
            distance = np.linalg.norm(relative - t[:, None]*direction, axis=1)
            inside = np.flatnonzero((distance < 1e-8) & (t > 0) & (t < 1))
            chain = [i, *inside[np.argsort(t[inside])], j]
            edges.update(zip(chain, chain[1:]))
    if any(n != edges[j, i] for (i, j), n in edges.items()):
        raise ValueError("Unbalanced CR2 mesh edges")
    a, b, c = vertices[faces].transpose(1, 0, 2)
    return abs(np.einsum("ij,ij->", a, np.cross(b, c)))/6


def correspond(old, new):
    """Match vertex sets in both directions after accounting for a common scale."""
    if old.shape != new.shape or old.ndim != 2 or old.shape[1] != 3:
        raise ValueError("Expected equal vertex counts")
    extent = np.ptp(old, axis=0)
    if np.any(extent <= 0):
        raise ValueError("Expected a three-dimensional mesh")
    factor = np.mean(np.ptp(new, axis=0)/extent)
    distance = np.linalg.norm(old[:, None, :]*factor - new, axis=2)
    nearest = np.argmin(distance, axis=1)
    if len(set(nearest)) != len(old) or not np.array_equal(
            np.argmin(distance, axis=0)[nearest], np.arange(len(old))):
        raise ValueError("No one-to-one vertex correspondence")
    matched = new[nearest]
    residual = np.max(np.linalg.norm(matched-old*factor, axis=1))
    if residual > .00002:
        raise ValueError("Vertex difference exceeds 20 micrometres after scaling")
    return matched, factor, residual


def validate_export(vertices, areas):
    """Check all five source areas and the height independently of acoustic results."""
    if (len(np.unique(vertices, axis=0)) != 262 or abs(vertices[:, 2].max()-2.988) > 1e-5
            or any(abs(areas[name]-value) > .005 for name, value in AREAS.items())):
        raise ValueError("Expected the CR2 dodecahedron export in metres")


def audit(path, output=None):
    """Replace coordinates alone in a separate control OBJ, keeping every face and label."""
    a, f, labels, before = mesh(REFERENCE)
    b, g, _, after = mesh(path)
    validate_export(b, after)
    original, source = volume(a, f), volume(b, g)
    if abs(source-146.1) > .05:
        raise ValueError("Unexpected BRAS volume")
    print(f"Volume {original:.5f} and {source:.5f} m³")
    print(f"Area {sum(before.values()):.5f} and {sum(after.values()):.5f} m²")
    x, inverse = np.unique(a, axis=0, return_inverse=True)
    y = np.unique(b, axis=0)
    matched, factor, residual = correspond(x, y)
    print(f"{len(x)} vertices, {len(f)} and {len(g)} triangles")
    print(f"Scale {factor:.9f}, largest residual {residual*1e6:.2f} micrometres")
    if output is not None:
        if output.resolve() in (REFERENCE.resolve(), path.resolve()):
            raise ValueError("Use a separate control file")
        points = iter(matched[inverse.reshape(-1)])
        lines = REFERENCE.read_text().splitlines()
        for i, line in enumerate(lines):
            if line.startswith("v "):
                lines[i] = "v %.6f %.6f %.6f" % tuple(next(points))
        output.write_text("\n".join(lines)+"\n")
        v, faces, names, control = mesh(output)
        np.testing.assert_array_equal(np.unique(v, axis=0), y)
        if not np.array_equal(faces, f) or labels != names:
            raise ValueError("Face or material mismatch in control")
        for key in AREAS:
            print(f"{key} {before[key]:.5f} {control[key]:.5f} {after[key]:.5f}")


def use_mesh(room, man, path):
    """Return the input fingerprint and replace the room mesh for this run only."""
    if room != "CR2":
        raise ValueError("The CR2 mesh option requires CR2")
    path = Path(path).resolve()
    vertices, faces, _, _ = mesh(path)
    if len(np.unique(vertices, axis=0)) != 262 or abs(vertices[:, 2].max()-2.988) > 1e-5:
        raise ValueError("Unexpected CR2 vertices")
    if abs(volume(vertices, faces)-146.1) > .05:
        raise ValueError("Unexpected CR2 volume")
    man["geometry"] = {"obj": str(path)}
    return sha256(path.read_bytes()).hexdigest()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("export", type=Path)
    parser.add_argument("control", type=Path)
    args = parser.parse_args()
    audit(args.export, args.control)
