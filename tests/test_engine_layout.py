"""Check engine imports and compare results with a reference checkout."""
from dataclasses import asdict
from importlib import import_module
import os
from pathlib import Path
import pickle
import subprocess
import sys

import numpy as np
import pytest


def test_engine_imports():
    from auralis.engine._compat import ALIASES

    for old, new in ALIASES.items():
        previous = import_module("auralis.engine." + old)
        current = import_module("auralis.engine." + new)
        assert previous is current, old


def test_engine_imports_are_lazy():
    code = """
import sys
import auralis.engine
assert "auralis.engine.wave.dg" not in sys.modules
from auralis.engine.wave import dg
import auralis.engine.dg as previous
assert dg is previous
"""
    root = Path(__file__).resolve().parents[1]
    subprocess.run([sys.executable, "-c", code], check=True, cwd=root)


def _response(wave):
    from auralis.engine import BakeConfig, ReceiverDef, SourceDef, bake, make_shoebox

    room = make_shoebox((4., 3., 2.8))
    source = SourceDef("source", np.array([.85, 1.1, 1.45]))
    receiver = ReceiverDef("receiver", np.array([2.6, 1.75, 1.32]))
    config = BakeConfig(n_rays=1000, ism_order=2, seed=132, engine="python", n_threads=1,
                        max_time=.2, fdtd=wave, fdtd_fcross=215., ambisonic_order=2)
    result = asdict(bake(room, source, receiver, config))
    del result["timings"]
    return result


def _check_exact(expected, actual):
    assert type(expected) is type(actual)
    if isinstance(expected, dict):
        assert expected.keys() == actual.keys()
        for key in expected:
            _check_exact(expected[key], actual[key])
    elif isinstance(expected, (list, tuple)):
        assert len(expected) == len(actual)
        for a, b in zip(expected, actual):
            _check_exact(a, b)
    elif isinstance(expected, (np.ndarray, np.generic, float)):
        a, b = np.asarray(expected), np.asarray(actual)
        assert a.dtype == b.dtype and a.shape == b.shape
        assert a.tobytes() == b.tobytes()
    else:
        assert expected == actual


@pytest.mark.parametrize("wave", [False, True], ids=["rays", "hybrid"])
def test_reference_checkout(tmp_path, wave):
    """Compare two checkouts in separate processes so they do not share caches."""
    root = os.environ.get("AURALIS_REFERENCE")
    if not root:
        pytest.skip("Set AURALIS_REFERENCE to a reference checkout")
    reference = Path(root).resolve()
    current = Path(__file__).resolve().parents[1]
    assert reference != current
    outputs = []
    for folder in (reference, current):
        assert (folder / "auralis" / "engine").is_dir()
        output = tmp_path / f"response-{len(outputs)}"
        env = dict(os.environ, PYTHONPATH=os.pathsep.join([str(folder), *sys.path]),
                   OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
        subprocess.run([sys.executable, __file__, str(output), str(int(wave))],
                       cwd=folder, env=env, check=True)
        outputs.append(pickle.loads(output.read_bytes()))
    _check_exact(*outputs)


if __name__ == "__main__":
    Path(sys.argv[1]).write_bytes(pickle.dumps(_response(bool(int(sys.argv[2])))))
