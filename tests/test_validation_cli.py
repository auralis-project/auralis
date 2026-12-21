"""Check validation reports, baseline comparisons and optional measurement inputs."""

import json

import numpy as np
import pytest

from auralis.cli import main


def test_baseline(tmp_path, capsys):
    first = tmp_path / "run.json"
    assert main(["validate", "--suite", "sphere", "-o", str(first)]) == 0
    run = json.loads(capsys.readouterr().out)
    assert run == json.loads(first.read_text())
    assert run["cases"]["sphere"]["errors"]["relative_l2"] < 0.1
    run["cases"]["sphere"]["errors"]["relative_l2"] += 0.25
    first.write_text(json.dumps(run))
    assert main(["validate", "--suite", "sphere", "--previous", str(first)]) == 0
    current = json.loads(capsys.readouterr().out)
    assert current["cases"]["sphere"]["delta"]["relative_l2"] == pytest.approx(-0.25)


def test_all(capsys):
    from auralis.engine.native import find_library

    if not find_library():
        pytest.skip("Build the native library to validate ray tracing and motion")
    assert main(["validate"]) == 0
    cases = json.loads(capsys.readouterr().out)["cases"]
    for name in ("bras", "hutubs"):
        assert cases[name]["status"] == "skipped"
        assert "--" + name in cases[name]["reason"]
    for name, tol in {
        "free": 0.001,
        "cylinder": 1e-6,
        "wedge": 0.002,
        "shoebox": 0.01,
        "piston": 0.005,
        "doppler": 4.0,
        "reciprocity": 1e-6,
    }.items():
        assert max(cases[name]["errors"].values()) < tol


def test_wav_pair(tmp_path, capsys):
    from auralis.engine.rendering.wavio import write_wav

    file = tmp_path / "room.wav"
    rng = np.random.default_rng(42)
    response = rng.normal(size=48000) * np.exp(-np.arange(48000) / 4000)
    write_wav(str(file), response, 48000)
    assert main(["validate", "--suite", "bras", "--bras", str(file), str(file)]) == 0
    errors = json.loads(capsys.readouterr().out)["cases"]["bras"]["errors"]
    assert max(errors.values()) == 0
    file.unlink()
    assert main(["validate", "--suite", "bras", "--bras", str(file), str(file)]) == 1
    assert json.loads(capsys.readouterr().out)["cases"]["bras"]["status"] == "failed"


def test_sofa_pair(tmp_path, capsys):
    pytest.importorskip("sofar")
    from auralis import Device

    head = Device.sphere(0.0875)
    head.add_microphone("left", [0.0, 0.0875, 0.0])
    head.add_microphone("right", [0.0, -0.0875, 0.0])
    sofa = tmp_path / "head.sofa"
    head.compute_drtf(12, 24000, taps=128).save(sofa)
    assert main(["validate", "--suite", "hutubs", "--hutubs", str(sofa)]) == 0
    errors = json.loads(capsys.readouterr().out)["cases"]["hutubs"]["errors"]
    assert max(errors.values()) < 0.01
    prediction = tmp_path / "other.sofa"
    head.compute_drtf(8, 24000, taps=128).save(prediction)
    assert (
        main(
            [
                "validate",
                "--suite",
                "hutubs",
                "--hutubs",
                str(sofa),
                "--prediction",
                str(prediction),
            ]
        )
        == 1
    )
    error = json.loads(capsys.readouterr().out)["cases"]["hutubs"]["reason"]
    assert "direction" in error


def test_gpu_disabled(monkeypatch, capsys):
    monkeypatch.setenv("AURALIS_GPU", "0")
    assert main(["validate", "--suite", "sphere", "--engine", "gpu"]) == 1
    assert "AURALIS_GPU=0" in json.loads(capsys.readouterr().out)["cases"]["sphere"]["reason"]


def test_room_report(tmp_path, capsys, monkeypatch):
    from types import SimpleNamespace

    from auralis.simulation import Simulation

    class Pair(dict):
        source, receiver, engine_used = "LS1", "MP1", "native"

    class Pairs(list):
        def __init__(self, pairs):
            super().__init__(pairs)
            self.meta = {"wave_failed": []}

    pair = Pair(T30=[1.0] * 7, C50=[3.0] * 7, Ts_ms=[80.0] * 7, EDT=[0.8] * 7)
    scene = SimpleNamespace(
        engine_overrides={},
        run=lambda progress: Pairs([pair]),
        _pairs=lambda: [(SimpleNamespace(name="LS1"), SimpleNamespace(name="MP1"))],
    )
    monkeypatch.setattr(Simulation, "from_manifest", lambda _: scene)
    file = tmp_path / "report.csv"
    file.write_text(
        "paire,bande,T30_ref,C50_ref,Ts_ref,EDT_ref\n"
        + "".join(
            f"LS1-MP1,{b},1.25,4,81,1.3\n" for b in ("125", "250", "500", "1k", "2k", "4k", "8k")
        )
    )
    args = ["validate", "--suite", "bras", "--bras-room", "scene.json", str(file)]
    assert main(args) == 0
    data = json.loads(capsys.readouterr().out)["cases"]["bras"]
    assert data["errors"] == {"t30_s": 0.25, "c50_db": 1.0, "ts_ms": 1.0, "edt_s": 0.5}
    file.write_text(file.read_text().split("LS1-MP1,8k")[0])
    assert main(args) == 1
