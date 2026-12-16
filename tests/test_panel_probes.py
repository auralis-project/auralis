"""Check continuous interpolation comparisons across tetrahedral meshes."""
from pathlib import Path

import numpy as np
import pytest

from auralis.engine.dg import AcousticDG, Mesh


def test_shared_face_and_reordered_cells(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "tools"))
    from panel_probes import compare, weights

    points = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [0, 0, -1]], float)
    cells = np.array([[0, 1, 2, 3], [4, 2, 0, 1]])
    faces = {(a, b, d): 0 for a, b in [(0, 1), (0, 2), (1, 2)] for d in (3, 4)}
    ports = {"face": [.25, .25, 0.]}
    first = weights(AcousticDG(Mesh(points, cells, faces)), ports)["face"]
    second = weights(AcousticDG(Mesh(points, cells[::-1], faces)), ports)["face"]
    assert first == {(0, 0, 0): .5, (1, 0, 0): .25, (0, 1, 0): .25}
    assert compare(first, second) == (0., 0.)
    with pytest.raises(ValueError, match="Ambiguous"):
        weights(AcousticDG(Mesh(np.vstack([points, points[0]]), cells, faces)), ports)


def test_midpoint_change(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "tools"))
    from panel_probes import compare

    for offset in (0, 1000):
        before = {(offset - 1, 0, 0): .5, (offset + 1, 0, 0): .5}
        after = {(offset, 0, 0): 1.}
        assert compare(before, after) == (2., 1.)
        assert compare(after, before) == (2., 1.)


def test_unchanged_pairs(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "tools"))
    import panel_probes

    monkeypatch.setattr(panel_probes, "STEPS", {"CR4": 2.})
    names = ["LS1", "LS2"] + [f"MP{i}.{j}" for i in range(1, 6) for j in range(3)]
    rows = [{"room": "CR4", "passes": level, "port": name,
             "weight_l1": float(name in ("MP5.1", "LS1"))}
            for level in range(1, 4) for name in names]
    responses = [{"room": "CR4", "passes": level, "pair": f"LS2-MP{i}",
                  "loss": loss, "shift_db": i}
                 for level in range(1, 4) for loss in ("plane", "uniform") for i in range(1, 6)]
    assert list(panel_probes.unchanged(rows, responses)) == [
        ["CR4", level, 4, 2.5, 2.5] for level in range(1, 4)]
    with pytest.raises(ValueError, match="duplicate"):
        list(panel_probes.unchanged(rows + rows[:1], responses))
    with pytest.raises(ValueError, match="Incomplete"):
        list(panel_probes.unchanged(rows, responses[1:]))
