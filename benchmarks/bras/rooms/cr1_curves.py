"""Run the published coupled-room protocol at the middle source positions."""
import argparse
from pathlib import Path

import numpy as np

from benchmarks.bras.rooms.coupled_check import opening
from benchmarks.bras.rooms.room_protocol import room_inputs, run
from auralis import Room
from auralis.engine.ir_synthesis import _n_samples
from auralis.engine.fdtd import keep_grids
from auralis.engine.project import build_scene

# Table 1 at https://docs.treble.tech/validation/rooms/CR1, in percent.
TABLE = {
    "concrete": [6, 12, 6, 5, 4, 3, 3, 3],
    "paintedConcrete": [1, 1, 1, 2, 2, 2, 2, 2],
    "tablesEquipment": [2, 6, 17, 26, 27, 25, 25, 25],
    "absorber": [4, 6, 20, 26, 47, 47, 43, 40],
    "door": [18, 16, 12, 10, 9, 9, 9, 9],
}
PAIRS = [f"LS{s}-MP{m}" for s in (1, 2) for m in (3, 4)]


def door_faces(vertices):
    """Identify both layers of the wider door leaf, excluding floor triangles."""
    x, y, z = vertices.transpose(2, 0, 1)
    keep = ((x.min(1) > .52) & (x.max(1) < 1.37) & (y.min(1) > -1.33)
            & (y.max(1) < .045) & (z.max(1) > .06))
    a, b, c = vertices[keep].transpose(1, 0, 2)
    area = np.linalg.norm(np.cross(b-a, c-a), axis=1).sum() / 2
    if keep.sum() != 23 or not np.isclose(area, 10.47955, atol=.0001):
        raise ValueError("Unexpected door geometry")
    return np.flatnonzero(keep)


def leaf_shares(vertices):
    """Assign the exposed backs of both bonded panels to the laboratory."""
    ids = door_faces(vertices)
    v = vertices.astype(float)
    broad = [232, 233, 234]
    inset = [317, 318, 319]
    if not set(broad + inset).issubset(ids):
        raise ValueError("Missing laboratory door faces")
    area = np.cross(v[:, 1] - v[:, 0], v[:, 2] - v[:, 0]) / 2
    normal = area[225] / np.linalg.norm(area[225])
    tangent = np.cross(normal, [0., 0., 1.])
    sizes = []
    for group in (broad, inset):
        points = v[group].reshape(-1, 3)
        if np.ptp(points @ normal) > 1e-5 or np.any(area[group] @ normal >= 0):
            raise ValueError("Unexpected door back orientation")
        uv = np.column_stack((points @ tangent, points[:, 2]))
        if sizes and (np.any(uv < lower - 1e-5) or np.any(uv > upper + 1e-5)):
            raise ValueError("The inset extends beyond the backing panel")
        lower, upper = uv.min(axis=0), uv.max(axis=0)
        sizes.append(float(np.prod(upper - lower)))
        np.testing.assert_allclose(sizes[-1], -area[group].sum(axis=0) @ normal, atol=1e-5)
    # Each panel has one material, so its aggregate area suffices for diffuse losses.
    exposed = 1 - sizes[1] / sizes[0]
    return [[i, exposed, 0.] for i in broad] + [[i, 1., 0.] for i in inset]


def inputs():
    """Override absorption in memory and retain the original face scattering."""
    base, man, measured = room_inputs("CR1")
    man["duration"] = 9.
    scene = build_scene(man, str(base))
    faces = door_faces(scene.tri_verts)
    materials = man["materials"]
    overrides = []
    for name in ("paintedConcrete", "tablesEquipment"):
        key = "mat_CR1_" + name
        selected = faces[scene.tri_mat[faces] == scene.mat_names.index(key)]
        materials[key + "_door"] = materials[key].copy()
        overrides.append({"material": key + "_door", "triangles": selected.tolist()})
    if sum(len(row["triangles"]) for row in overrides) != len(faces):
        raise ValueError("Unexpected door material")
    man["geometry"]["surface_materials"] = overrides
    for name, material in materials.items():
        alpha = [v / 100 for v in TABLE[name.split("_")[-1]]]
        material["absorption"] = alpha[1:]
        material["absorption_full"] = {"f": [63, 125, 250, 500, 1000, 2000, 4000, 8000],
                                       "alpha": alpha}
    room = Room.from_manifest(man, base_dir=str(base))
    np.testing.assert_array_equal(room.face_layer, build_scene(man, str(base)).tri_mat)
    return base, man, measured


def simulate(folder, seeds, smooth, signed, unit="mid", coupled=False, leaf=False):
    """Retain four absolute pressure signals in source-major order at 44.1 kHz."""
    folder.mkdir(exist_ok=True, parents=True)
    with keep_grids():
        for seed in seeds:
            base, man, measured = inputs()
            if unit != "mid":
                for pair in man["pairs"]:
                    x, y, _ = pair["source"]
                    pair["source"] = [x, y, {"low": .462, "high": 1.023}[unit]]
            cfg = {"seed": seed, "fdtd_signed_wall_fit": signed, "fdtd_smooth_apertures": smooth,
                   "infer_materials": False, "ism_order": 3,
                   "max_planes": int(build_scene(man, str(base)).n_tris)}
            if coupled or leaf:
                cfg["coupled_tail"] = opening(base, 3)
            if leaf:
                vertices = build_scene(man, str(base)).tri_verts
                cfg["coupled_tail"]["surface_shares"] = leaf_shares(vertices)
            path = folder / f"cr1-{int(smooth)}-{int(signed)}-{seed}.json"
            results = run("CR1", path, cfg, inputs=(base, man, measured), workers=2)
            baked = {f"{p.source}-{p.receiver}": p.bake_result for p in results}
            if sorted(baked) != PAIRS:
                raise ValueError("Unexpected pairs")
            pressure = []
            for name in PAIRS:
                b = baked[name]
                if (b.fs != 44100 or len(b.ambi) != _n_samples(9000, .001, b.fs)
                        or b.ir_scale <= 0):
                    raise ValueError("Invalid response length or gain")
                pressure.append(b.ambi[:, 0].astype(float) / b.ir_scale)
            np.save(path.with_suffix(".npy"), np.stack(pressure), allow_pickle=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("seeds", type=int, nargs="+")
    parser.add_argument("--unit", choices=("low", "mid", "high"), default="mid")
    parser.add_argument("--smooth", action="store_true")
    parser.add_argument("--signed", action="store_true")
    parser.add_argument("--coupled", action="store_true")
    parser.add_argument("--leaf", action="store_true", help="Coupled tail with exposed panels")
    simulate(**vars(parser.parse_args()))
