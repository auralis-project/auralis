"""Check the CR2 geometry control and the unchanged room and transfer scores."""
import csv
from hashlib import sha256
from pathlib import Path
import sys

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
from cr2_geometry import AREAS, REFERENCE, correspond, mesh, use_mesh, validate_export, volume
from cr2_mesh_scores import omissions, room_rows


def test_vertex_correspondence():
    points = np.array([[0., 0, 0], [1, 0, 0], [0, 2, 0], [0, 0, 3]])
    scaled = points*1.003
    matched, factor, residual = correspond(points, scaled[::-1])
    np.testing.assert_array_equal(matched, scaled)
    assert factor == pytest.approx(1.003)
    assert residual < 1e-14
    with pytest.raises(ValueError, match="counts"):
        correspond(points, scaled[1:])
    with pytest.raises(ValueError, match="micrometres"):
        correspond(points, scaled*[1, 1, 1.01])
    scaled[0] = scaled[1]
    with pytest.raises(ValueError, match="one-to-one"):
        correspond(points, scaled)


def test_volume_at_junction():
    points = np.array([[0., 0, 0], [1, 0, 0], [0, 2, 0], [0, 0, 3], [.5, 0, 0]])
    faces = np.array([[0, 2, 4], [4, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]])
    assert volume(points, faces) == pytest.approx(1)
    with pytest.raises(ValueError, match="Unbalanced"):
        volume(points, faces[1:])


def test_geometry_guard(tmp_path):
    vertices, faces, labels, areas = mesh(REFERENCE)
    assert len(faces) == 508
    assert sum(areas.values()) == pytest.approx(201.56495)
    with pytest.raises(ValueError, match="export"):
        validate_export(vertices, areas)
    path = tmp_path / "control.obj"
    points = iter(vertices*(2.988/vertices[:, 2].max()))
    lines = REFERENCE.read_text().splitlines()
    for i, line in enumerate(lines):
        if line.startswith("v "):
            lines[i] = "v %.6f %.6f %.6f" % tuple(next(points))
    path.write_text("\n".join(lines)+"\n")
    v, f, names, control = mesh(path)
    np.testing.assert_array_equal(f, faces)
    assert names == labels
    validate_export(v, AREAS)
    with pytest.raises(ValueError, match="export"):
        validate_export(v, control)
    man = {}
    with pytest.raises(ValueError, match="requires CR2"):
        use_mesh("CR4", man, path)
    with pytest.raises(ValueError, match="vertices"):
        use_mesh("CR2", man, REFERENCE)
    assert not man
    assert use_mesh("CR2", man, path) == sha256(path.read_bytes()).hexdigest()
    assert man["geometry"] == {"obj": str(path.resolve())}


def test_omitting_the_only_advantage():
    sim = np.zeros((7, 10, 17, 4))
    chart = {"EDT": {key: np.zeros(17) for key in ("treble", "treble_sd", "bras", "bras_sd")}}
    chart["EDT"]["treble"][0] = 1
    chart["EDT"]["treble_sd"][:] = 1
    rows = list(omissions("rot18", "source", sim, sim[0], chart))
    assert [row[-2:] for row in rows] == [(16, 17), (16, 17)]


def test_spread_of_averages():
    sim = np.zeros((14, 10, 17, 4))
    sim[:7, :5] = 1
    sim[7:, 5:] = 1
    chart = {"EDT": {key: np.zeros(17) for key in ("treble", "treble_sd", "bras", "bras_sd")}}
    rows = list(room_rows("source", sim, np.zeros_like(sim[0]), chart))
    values = {row[3]: row[9] for row in rows if row[0] == "all"}
    assert values["first"] == values["repeat"] == .5
    assert values["ensemble"] == 0
    with pytest.raises(ValueError, match="predictions"):
        list(room_rows("source", sim[:-1], sim[0], chart))


@pytest.mark.parametrize("suffix", [".csv", "_transfer.csv"])
def test_mesh_archive(suffix):
    data = Path(__file__).resolve().parents[1] / "tools" / "data"

    def read(name):
        with (data / (name+suffix)).open(newline="") as stream:
            return list(csv.DictReader(stream))

    base = [r for r in read("driver_resonance") if r.get("room", "CR2") == "CR2"
            and r["grid"] in ("", "treble", "rot9", "rot18")]
    rows = read("cr2_mesh")
    assert len(rows) == (3672 if suffix == ".csv" else 2192)
    original = [r for r in rows if r["layout"] in ("", "original")
                and r.get("band", "all") == "all" and (not r["seed"] or r["seed"].isdigit())]
    fields = sorted(set(base[0]) & set(original[0]))
    assert sorted(tuple(r[k] for k in fields) for r in original) == sorted(
        tuple(r[k] for k in fields) for r in base)
    for name in ("original", "vertices", "source", "positions", "sofa"):
        subset = [r for r in rows if r["layout"] == name and r["grid"] == "rot9"]
        assert len(subset) == (612 if suffix == ".csv" else 364)
    for name in ("original", "source"):
        subset = [r for r in rows if r["layout"] == name and r["grid"] == "rot18"]
        assert len(subset) == (288 if suffix == ".csv" else 182)
