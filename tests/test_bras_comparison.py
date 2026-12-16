"""Check the BRAS comparison coverage and the two readings of the CR2 definition panel."""
import io
from pathlib import Path
import sys

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
import bras_comparison as audit
import room_definition as panel


def test_rebuild_comparison():
    rows = audit.compare()
    out = io.StringIO()
    audit.write(rows, out)
    assert out.getvalue() == (audit.DATA / "bras_comparison.csv").read_text()
    for ref in audit.REFS:
        subset = audit.select(rows, reference=ref)
        counts = {"spectrum": 52, "mean": 15, "spread": 14, "transfer": 12,
                  "panel_mean": 2, "panel_spread": 4, "title": 6 if ref == "plot" else 0}
        for group, n in counts.items():
            assert len(audit.select(subset, group=group)) == n
    for row in rows:
        direction = 1 if row["metric"] == "correlation" else -1
        assert row["margin"] == direction*(row["auralis"] - row["treble"])
        assert 0 <= row["wins"] <= row["runs"]
    assert all(r["margin"] < 0 for r in audit.select(rows, group="title"))
    spread = audit.select(rows, group="spread", reference="plot", ddof="0")
    assert {(r["scene"], r["metric"]) for r in spread if r["margin"] < 0} == {
        ("CR2", "Ts"), ("CR2", "C50"), ("CR4", "EDT"), ("CR4", "Ts")}


def test_seed_integrity():
    def score(rows):
        return audit.score("CR1", "mean", "LS1", "Ts", "plot", rows, "a", "t", seeds=("1", "2"))

    first = dict(seed="1", a=2, t=2)
    second = dict(seed="2", a=1, t=2)
    assert score([first, second])["wins"] == 1
    for batch in ([first], [first, first], [first, dict(second, t=3)],
                  [first, dict(second, a="nan")]):
        with pytest.raises(ValueError):
            score(batch)


def test_energy_identity_and_averaging():
    clarity = np.random.default_rng(42).normal(-2, 4, (10, 17))
    d50 = panel.definition(clarity)
    assert panel.definition(0) == .5
    assert np.all(panel.residual(clarity.mean(0), clarity.std(0), d50.mean(0)) == 0)
    assert panel.residual(0, 0, .6) == pytest.approx(.1)
    x = np.stack([clarity, clarity, clarity, d50, (1+d50)/2], axis=-1)
    panel.check(x)
    with pytest.raises(ValueError, match="order"):
        panel.check(x[..., [0, 1, 2, 4, 3]])
    with pytest.raises(AssertionError):
        panel.check(x[..., [0, 1, 2, 4, 4]])


def test_spread_bands_recover_full_curve():
    from driver_spread import split

    results = audit.compare()
    table = audit.read(audit.DATA, "driver_spread")
    assert len(table) == 42
    for row in audit.select(results, group="spread", ddof="0"):
        ref = "chart" if row["reference"] == "plot" else "sofa"
        parts = audit.select(table, room=row["scene"], metric=row["metric"], reference=ref)
        assert [p["band"] for p in parts] == ["below", "above", "all"]
        for model in ("auralis", "treble"):
            column = model + "_mae"
            combined = sum(float(p[column])*int(p["count"]) for p in parts[:2])/17
            assert combined == pytest.approx(row[model], abs=1e-12)
            assert float(parts[-1][column]) == pytest.approx(row[model], abs=1e-12)
    # Opposite deviations at each position cancel only when averaging before the spread.
    raw = np.zeros((10, 17, 1))
    raw[::2] = 2
    sim = np.stack((raw, 2-raw))
    curves = {"EDT": {"bras_sd": np.ones(17), "treble_sd": np.ones(17)}}
    for row in split("CR2", sim, raw, curves):
        assert row["auralis_mae"] == 0
        assert row["ensemble_mae"] == 1
