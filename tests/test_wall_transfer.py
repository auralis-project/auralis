"""Check the pairing and fixed grid of the wall transfer experiment."""

import csv
from pathlib import Path

import numpy as np
import pytest


def test_wall_transfer(tmp_path, monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "tools"))
    from transfer_check import HZ, PAIRS, load
    from wall_transfer import GROUPS, METHODS, report, scores

    ref = np.tile(HZ - HZ.mean(), (len(PAIRS), 1))
    paths = []
    for room, materials in GROUPS:
        for i, method in enumerate(METHODS):
            path = tmp_path / f"{room}_{materials}_{method}.npz"
            data = {
                "room": room,
                "materials": materials,
                "fc": 710 if room == "CR2" else 355,
                "ppw": 9,
                "layout": "table",
                "hz": HZ,
                "pairs": PAIRS,
                "bras": ref,
                "auralis": (1 + i) * ref,
                "aligned": method == "aligned",
                "wall": "" if method in ("fdtd", "aligned") else method,
            }
            np.savez(path, **data)
            paths.append(path)
    runs = scores(paths[::-1])
    output = tmp_path / "report.csv"
    report(runs, output)
    with output.open() as stream:
        rows = list(csv.DictReader(stream))
    assert len(rows) == 250
    assert rows[-1]["pair"] == "LS2-MP5"
    assert float(rows[-1]["mae_db"]) == pytest.approx(4 * np.mean(abs(ref)))
    with pytest.raises(ValueError, match="room or materials"):
        load(paths[-1])
    with pytest.raises(ValueError, match="Duplicate"):
        scores(paths + paths[:1])
    with pytest.raises(ValueError, match="Missing"):
        scores(paths[1:])
    for field, value, message in (
        ("bras", -ref, "Different recordings"),
        ("ppw", 18, "resolution"),
        ("wall", "both", "combination"),
        ("fc", 710, "crossover"),
    ):
        np.savez(paths[-1], **{**data, field: value})
        with pytest.raises(ValueError, match=message):
            scores(paths)
    fine = paths[-10:-8] + paths[-5:-3]
    with pytest.raises(ValueError, match="subgrid"):
        scores(fine, fine=True)
    for path in fine:
        with np.load(path) as src:
            fields = dict(src)
        np.savez(path, **fields, subgrid_cap=1_500_000_000)
    report(scores(fine, fine=True), output)
    assert len(output.read_text().splitlines()) == 41
