"""Check source file integrity, linear convolution and reference invariance."""
import csv
from hashlib import sha256
from pathlib import Path
import sys
from zipfile import ZipFile

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
import rs_source as source


def test_response_reader(tmp_path, monkeypatch):
    row = b"P000T000,0,1,-0.5"
    monkeypatch.setattr(source, "ROW_HASH", sha256(row).hexdigest())
    data = row + b"\r\nP000T001,0,0,0\r\n"
    csv_path = tmp_path / source.IR_NAME
    csv_path.write_bytes(data)
    path = tmp_path / "source.zip"
    with ZipFile(path, "w") as archive:
        archive.writestr("speaker/" + source.IR_NAME, data)
    for file in (path, csv_path):
        np.testing.assert_array_equal(source.read_response(file), [0, 1, -.5])
    csv_path.write_bytes(b"P000T001,0,1,-0.5\n")
    with pytest.raises(ValueError, match="original"):
        source.read_response(csv_path)
    with ZipFile(path, "w") as archive:
        archive.writestr("other.csv", data)
    with pytest.raises(ValueError, match="Expected one"):
        source.read_response(path)


def test_peak_alignment_and_no_wrap():
    impulse = np.zeros(9)
    impulse[[0, -1]] = 1
    apply = source.source_filter(np.array([1., -4., 2.]), "measured")
    np.testing.assert_array_equal(apply(impulse), [-1, .5, 0, 0, 0, 0, 0, .25, -1])
    np.testing.assert_array_equal(impulse, [1, 0, 0, 0, 0, 0, 0, 0, 1])


def test_phase_control():
    h = np.array([0., 1., 3., 1., -2., 0.])
    impulse = np.zeros(len(h))
    impulse[len(h)//2] = 1
    actual = source.source_filter(h, "zero")(impulse)
    np.testing.assert_allclose(np.fft.rfft(np.fft.ifftshift(actual)), abs(np.fft.rfft(h/3)))
    for bad in (np.zeros(2), np.array([np.nan, 1])):
        with pytest.raises(ValueError, match="response"):
            source.source_filter(bad, "measured")
    with pytest.raises(ValueError, match="phase"):
        source.source_filter(h, "unknown")


def test_source_scores_keep_every_reference():
    data = ROOT / "tools" / "data"

    def key(row):
        return tuple(row[k] for k in ("pair", "mode", "window", "band", "reference"))

    with (data / "rs_source.csv").open() as stream:
        filtered = list(csv.DictReader(stream))
    for scene, modes in source.MODES.items():
        with (data / f"{scene.lower()}_scores.csv").open() as stream:
            flat = {key(r): r for r in csv.DictReader(stream) if r["mode"] in modes}
        assert {k[1] for k in flat} == set(modes)
        for phase in ("measured", "zero"):
            rows = [r for r in filtered if r["scene"] == scene and r["phase"] == phase]
            assert len(rows) == len(flat)
            assert {key(r) for r in rows} == set(flat)
            for row in rows:
                for name, value in flat[key(row)].items():
                    if name not in ("auralis_r", "auralis_db"):
                        assert row[name] == value
                assert -1 <= float(row["auralis_r"]) <= 1
                assert np.isfinite(float(row["auralis_db"]))
