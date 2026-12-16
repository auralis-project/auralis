"""Verify that the partial projection comparison uses paired, finished runs."""
import json

import pytest

from benchmarks.validation.mesh.partial_rooms import MODES, SETTINGS, compare, panel_rows, read_run


def write_run(path, room="CR2", passes=0, partial=False, **changes):
    data = {
        **SETTINGS, "room": room, "crease_passes": passes, "modes": MODES[room],
        "cells": 1200., "wave_mae_db": 2., "mae": {"T30": .2, "EDT": .3, "C50": 1., "Ts": 5.},
        **changes,
    }
    lines = ["[Auralis] DG placed 10 boundary nodes on model edges"]
    if partial:
        data["partial_snap"] = True
        lines.extend(["[Auralis] DG moved 3 more nodes partway to model edges",
                      "[Auralis] WARNING: DG used nearest faces for 4e-05 m² "
                      "without matching wall planes"])
    lines.append("[Auralis] WARNING: DG projected 8.91 of 9.00 m² of imported triangles")
    path.write_text("\n".join([*lines, json.dumps(data), "EXIT 0", ""]))
    return path


def test_paired_projection_logs(tmp_path):
    paths = [write_run(tmp_path / f"{room}_{passes}_{partial}", room, passes, partial)
             for room in MODES for passes in (0, 3) for partial in (False, True)]
    rows = compare(paths[::-1])
    assert len(rows) == 12
    assert rows[0] == ["CR2", 0, 0, 1200, 10, 9., 0, 8.91, 0., 2., .2, .3, 1., 5.]
    assert rows[1][6:9] == [3, 8.91, 4e-5]
    with pytest.raises(ValueError, match="Duplicate"):
        compare(paths + paths[:1])
    with pytest.raises(ValueError, match="Missing"):
        compare(paths[:-1])
    write_run(paths[1], partial=True, cells=1201)
    with pytest.raises(ValueError, match="Different mesh"):
        compare(paths)


def test_reject_incomplete_or_mixed_runs(tmp_path):
    path = write_run(tmp_path / "log", partial=True)
    text = path.read_text()
    path.write_text(text.replace("EXIT 0", "EXIT 1"))
    with pytest.raises(ValueError, match="completed"):
        read_run(path)
    path.write_text(text.replace("DG moved", "missing"))
    with pytest.raises(ValueError, match="diagnostics"):
        read_run(path)
    with pytest.raises(ValueError, match="match_wall_planes"):
        read_run(write_run(path, match_wall_planes=False))
    with pytest.raises(ValueError, match="invalid error"):
        read_run(write_run(path, wave_mae_db=None))
    with pytest.raises(ValueError, match="invalid error"):
        read_run(write_run(path, wave_mae_db=float("nan")))


def test_panel_logs(tmp_path):
    paths = [write_run(tmp_path / f"{room}_{n}", room, panel_passes=n)
             for room in MODES for n in (1, 2, 3)]
    assert panel_rows(paths[::-1])[0] == ["CR2", 1, 1200, 10, 9., 8.91, 0., 2., .2, .3, 1., 5.]
    with pytest.raises(ValueError, match="comparison group"):
        compare(paths)
    with pytest.raises(ValueError, match="Missing"):
        panel_rows(paths[1:])
    with pytest.raises(ValueError, match="duplicate"):
        panel_rows(paths + paths[:1])
    write_run(paths[0], passes=3, panel_passes=1)
    with pytest.raises(ValueError, match="Mixed"):
        panel_rows(paths)
