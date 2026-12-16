"""Build triangle scenes and simple rooms."""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import List

import numpy as np

from ..acoustics.bands import N_BANDS
from ..acoustics.materials import build_tables, get_preset


@dataclass
class SceneData:
    """Triangle soup (n_tris, 3, 3) with per-triangle material indices
    and (n_mats, N_BANDS) absorption / scattering / transmission tables."""
    tri_verts: np.ndarray
    tri_mat: np.ndarray
    absorption: np.ndarray
    scattering: np.ndarray
    transmission: np.ndarray
    mat_phys: list = None      # poromat specs per material (or None)
    mat_names: List[str] = field(default_factory=list)

    def __post_init__(self):
        self.tri_verts = np.ascontiguousarray(self.tri_verts, dtype=np.float32)
        self.tri_mat = np.ascontiguousarray(self.tri_mat, dtype=np.int32)
        n = len(self.tri_verts)
        if self.tri_mat.shape != (n,):
            raise ValueError("tri_mat must be (n_tris,)")
        for name in ("absorption", "scattering", "transmission"):
            a = np.ascontiguousarray(getattr(self, name), dtype=np.float32)
            if a.ndim != 2 or a.shape[1] != N_BANDS:
                raise ValueError("%s must be (n_mats, %d)" % (name, N_BANDS))
            setattr(self, name, a)
        if not self.mat_names:
            self.mat_names = ["mat_%d" % i for i in range(self.n_mats)]

    @property
    def n_tris(self) -> int:
        return int(len(self.tri_verts))

    @property
    def n_mats(self) -> int:
        return int(self.absorption.shape[0])

    def triangle_areas(self) -> np.ndarray:
        e1 = self.tri_verts[:, 1] - self.tri_verts[:, 0]
        e2 = self.tri_verts[:, 2] - self.tri_verts[:, 0]
        return 0.5 * np.linalg.norm(np.cross(e1, e2), axis=1)

    def bbox(self):
        v = self.tri_verts.reshape(-1, 3)
        return v.min(axis=0), v.max(axis=0)

    def reflectance(self) -> np.ndarray:
        """(n_mats, N_BANDS) reflected-energy fraction, clamped >= 0."""
        return np.clip(1.0 - self.absorption - self.transmission, 0.0, 1.0)

    @staticmethod
    def from_materials(tri_verts, tri_mat, materials, mat_names=None) -> "SceneData":
        """Scene from triangles, their material indices and one material dict per index."""
        a, s, t = build_tables(materials)
        return SceneData(np.asarray(tri_verts), np.asarray(tri_mat), a, s, t,
                         mat_names=list(mat_names or []))


# Procedural helpers.

def _quad(a, b, c, d):
    return [(a, b, c), (a, c, d)]


def box_triangles(size, origin=(0, 0, 0), inward=True):
    """12 triangles of an axis-aligned box; inward=True -> normals point
    inside. Returns (12, 3, 3) float32 and one face name per triangle."""
    lx, ly, lz = size
    ox, oy, oz = origin
    v = np.array([
        [ox,      oy,      oz],
        [ox + lx, oy,      oz],
        [ox + lx, oy + ly, oz],
        [ox,      oy + ly, oz],
        [ox,      oy,      oz + lz],
        [ox + lx, oy,      oz + lz],
        [ox + lx, oy + ly, oz + lz],
        [ox,      oy + ly, oz + lz],
    ], dtype=np.float32)
    if inward:
        faces = [
            ((0, 1, 2, 3), "floor"),      # z = oz,   normal +z
            ((7, 6, 5, 4), "ceiling"),    # z = oz+lz normal -z
            ((4, 5, 1, 0), "wall_y0"),    # y = oy    normal +y
            ((2, 6, 7, 3), "wall_y1"),
            ((1, 5, 6, 2), "wall_x1"),
            ((3, 7, 4, 0), "wall_x0"),
        ]
    else:
        faces = [
            ((3, 2, 1, 0), "bottom"),
            ((4, 5, 6, 7), "top"),
            ((0, 1, 5, 4), "side_y0"),
            ((3, 7, 6, 2), "side_y1"),
            ((2, 6, 5, 1), "side_x1"),
            ((0, 4, 7, 3), "side_x0"),
        ]
    tris, names = [], []
    for (a, b, c, d), name in faces:
        tris += _quad(v[a], v[b], v[c], v[d])
        names += [name, name]
    return np.asarray(tris, dtype=np.float32), names


def make_shoebox(size=(10.0, 7.0, 3.0),
                 wall_material="plaster",
                 floor_material=None,
                 ceiling_material=None) -> SceneData:
    """Simple rectangular room. Materials given as preset names or dicts."""
    def resolve(m):
        return get_preset(m) if isinstance(m, str) else m

    wall = resolve(wall_material)
    floor = resolve(floor_material) if floor_material else wall
    ceil = resolve(ceiling_material) if ceiling_material else wall
    mats = [floor, ceil, wall]
    names = ["floor", "ceiling", "walls"]

    tris, face_names = box_triangles(size, inward=True)
    mat_of_face = {"floor": 0, "ceiling": 1}
    tri_mat = np.array([mat_of_face.get(n, 2) for n in face_names], dtype=np.int32)
    return SceneData.from_materials(tris, tri_mat, mats, names)


def add_box(scene: SceneData, size, origin, material, name="obstacle") -> SceneData:
    """Return a new SceneData with an outward-facing box appended."""
    mat = get_preset(material) if isinstance(material, str) else material
    tris, _ = box_triangles(size, origin, inward=False)
    mat_idx = scene.n_mats
    tri_verts = np.concatenate([scene.tri_verts, tris], axis=0)
    tri_mat = np.concatenate([scene.tri_mat,
                              np.full(len(tris), mat_idx, dtype=np.int32)])
    absorption = np.concatenate([scene.absorption, mat["absorption"][None]], axis=0)
    scattering = np.concatenate([scene.scattering, mat["scattering"][None]], axis=0)
    transmission = np.concatenate([scene.transmission, mat["transmission"][None]], axis=0)
    return SceneData(tri_verts, tri_mat, absorption, scattering, transmission,
                     mat_names=scene.mat_names + [name])
