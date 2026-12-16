# -*- coding: utf-8 -*-
"""Check the build plan and native library discovery."""

import importlib.util
import json
import os
import sys

import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from auralis.engine import native  # noqa: E402


def _load_setup():
    pytest.importorskip("setuptools.command.build", reason="setuptools >= 62.4 needed")
    spec = importlib.util.spec_from_file_location("auralis_setup", os.path.join(ROOT, "setup.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)          # setup() itself only runs as __main__
    return mod


def test_setup_platform_tag_matches_engine():
    assert _load_setup().platform_tag() == native.platform_tag()


@pytest.mark.parametrize("cuda, emu, nvcc, expect", [
    ("", "", None, (True, False, False)),
    ("", "", "/x/nvcc", (True, True, True)),
    ("0", "", "/x/nvcc", (True, False, False)),
    ("1", "", None, (True, True, True)),
    ("", "1", None, (True, False, True)),
    ("1", "0", "/x/nvcc", (True, True, False)),
])
def test_build_plan(monkeypatch, cuda, emu, nvcc, expect):
    S = _load_setup()
    monkeypatch.setattr(S, "IS_WIN", False)
    monkeypatch.setenv("AURALIS_BUILD_CUDA", cuda)
    monkeypatch.setenv("AURALIS_BUILD_EMU", emu)
    plan = S.plan_build(nvcc)
    got = tuple(plan[n][0] for n in ("libauralis", "libauralis_cuda", "libauralis_cuda_emu"))
    assert got == expect
    # a library left out always says why
    for wanted, _, reason in plan.values():
        assert wanted or reason
    # forcing a library makes its failure fail the install
    assert plan["libauralis_cuda"][1] == (cuda == "1")


def test_build_plan_rejects_bad_value(monkeypatch):
    S = _load_setup()
    monkeypatch.setenv("AURALIS_BUILD_CUDA", "maybe")
    with pytest.raises(SystemExit):
        S.plan_build(None)


def test_build_report_read(monkeypatch, tmp_path):
    monkeypatch.setattr(native, "lib_dir", lambda: str(tmp_path))
    assert native.build_report() is None
    rep = {"libraries": {"libauralis": {"status": "built", "detail": "OK"}}}
    (tmp_path / "build_report.json").write_text(json.dumps(rep))
    assert native.build_report() == rep
