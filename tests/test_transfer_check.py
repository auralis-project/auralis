"""Logarithmic transfer plots, gain removal and independent microphone identification."""
import re
from pathlib import Path

import numpy as np
import pytest

from tools.transfer_check import HZ, PAIRS, compare, read_plot


def plot(path, title, values):
    parts = [f"<svg><!-- CR2 {title} --><!-- Treble --><!-- BRAS -->",
             "<!-- Frequency [Hz] --><!-- SPL [dB] -->"]
    for axis, ticks in [("x", [40, 60, 100, 150, 200]), ("y", [-20, -10, 0])]:
        for i, t in enumerate(ticks):
            x, y = (np.log(t), 0) if axis == "x" else (0, 100 - 2 * t)
            parts.append(f'<g id="{axis}tick_{i}"><!-- {t} -->'
                         f'<path d="M {x} {y}" clip-path="a"/></g>')
    for color, gain in [("39bd9d", -3), ("18160f", -5)]:
        points = " ".join(f"L {np.log(f)} {100 - 2 * (v + gain)}"
                          for f, v in zip(np.arange(39, 202), np.pad(values, 1)))
        parts.append(f'<path d="{points}" clip-path="a" '
                     f'style="stroke: #{color}; stroke-width: 2;"/>')
    path.write_text("".join(parts) + "</svg>")
    return path


def test_transfer_identity_and_level(tmp_path):
    ref = np.random.default_rng(42).standard_normal((10, len(HZ)))
    ref -= ref.mean(axis=1, keepdims=True)
    plots = [plot(tmp_path / "a.svg", "LS1 MP4", ref[3]),
             plot(tmp_path / "b.svg", "LS1 MP5", ref[9])]
    name, series = read_plot(plots[1])
    assert name == "LS1-MP5"
    for key in ("treble", "bras"):
        np.testing.assert_allclose(series[key], ref[9], atol=1e-12)
    path = tmp_path / "run.npz"
    np.savez(path, hz=HZ, pairs=PAIRS, auralis=ref, bras=ref, layout="table", ppw=9.)
    rows = list(compare([path], plots))
    assert len(rows) == 37
    for row in rows:
        if row[4] in ("plot", "sofa"):
            assert row[5] < 1e-12 and row[7] > .99999
        if row[4] == "title":
            assert row[3] == "LS1-MP5" and row[5] > .5
    with pytest.raises(ValueError, match="Duplicate"):
        list(compare([path, path], plots))
    with pytest.raises(ValueError, match="does not match"):
        list(compare([path], plots[::-1]))
    np.savez(path, hz=HZ, pairs=PAIRS[::-1], auralis=ref, bras=ref, layout="table", ppw=9.)
    with pytest.raises(ValueError, match="positions"):
        list(compare([path], plots))


def test_transfer_log_interpolation(tmp_path):
    # A straight line on the plot has equal dB increments for equal frequency ratios.
    values = np.log(HZ)
    path = plot(tmp_path / "plot.svg", "LS1 MP4", values)
    text = path.read_text()
    for points in re.findall(r'd="(L [^"]+)"', text):
        segments = points.split("L ")[1:]
        path.write_text(text.replace(points, "L " + "L ".join(segments[1:-1:10])))
        text = path.read_text()
    _, curves = read_plot(path)
    for result in curves.values():
        np.testing.assert_allclose(result, values - values.mean(), atol=1e-12)


def test_quarter_grid_matches_integer_frequencies(tmp_path, monkeypatch):
    from tools.transfer_check import load

    hz = np.linspace(40, 200, 641)
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "tools"))
    from room_curves import low_spectrum
    from transfer_run import quarter_spectrum

    ir = np.random.default_rng(42).standard_normal(41001)
    spectrum = quarter_spectrum(ir, 8000)
    path = tmp_path / "fine.npz"
    data = np.tile(spectrum, (10, 1))
    np.savez(path, hz=hz, pairs=PAIRS, auralis=data, bras=data, layout="table",
             ppw=18., aligned=True)
    with pytest.raises(ValueError, match="frequencies"):
        load(path)
    key, result, _ = load(path, hz)
    assert key == ("aligned", "table", 18.)
    integer = result[0, ::4]
    np.testing.assert_allclose(integer - integer.mean(), low_spectrum(ir, 8000), atol=1e-10)
