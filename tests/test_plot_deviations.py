"""Check the decimal precision and variance constraints in the two published room plots."""
from pathlib import Path
import sys

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
from offset_summary import read as read_scores
from plot_deviations import DATA, TOLERANCE, audit, decimal_step, distance, read, uncertainty


def test_step_uses_only_means_and_axis_precision():
    assert decimal_step([(.0230000001, .01), (-2.651, .01)]) == .01
    with pytest.raises(ValueError):
        decimal_step([])
    with pytest.raises(ValueError):
        distance(1, -1, .01, 0)
    with pytest.raises(ValueError):
        distance(1, 0, 0, 0)


@pytest.mark.parametrize("ddof", [0, 1])
def test_valid_samples_and_parity(ddof):
    rng = np.random.default_rng(814)
    for x in rng.integers(-500, 300, size=(100, 10))*.01:
        assert distance(x.mean(), x.std(ddof=ddof), .01, ddof) < 1e-12
    # Zero total implies an even sum of squares. One cannot be the total squared norm.
    assert distance(0, np.sqrt(1/(10-ddof)), 1, ddof) > .1
    assert distance(-.1, 0, 1, ddof) == pytest.approx(np.sqrt(.9/(10-ddof)))


def test_archive_reconstructs_both_treble_error_conventions():
    data = list(read(DATA))
    scores = read_scores(DATA.parent)
    assert len(data) == 272
    for row in scores:
        if row["reference"] != "chart" or row["model"] != "treble":
            continue
        def values(source):
            return np.array([[mean, sd] for room, key, src, hz, mean, sd, scale in data
                             if (room, key, src) == (row["room"], row["metric"], source)])
        delta = abs(values("treble")-values("bras"))
        assert delta.shape == (17, 2)
        delta[:, 1] *= np.sqrt((10-int(row["ddof"]))/10)
        np.testing.assert_allclose(delta.mean(0), [float(row["mean_mae"]), float(row["sd_mae"])],
                                   rtol=0, atol=1e-14)


def test_deviation_audit_and_rounding_margins():
    rows = list(audit(read(DATA)))
    assert {(r[0], r[4]) for r in rows} == {
        ("EDT", .001), ("Ts", .1), ("C50", .01), ("Definition", .01)}
    assert max(r[-2] for r in rows) <= TOLERANCE
    assert sum(r[-1] <= TOLERANCE for r in rows) == 11
    assert sum(r[-1] <= 10*TOLERANCE for r in rows) == 104
    margins = list(uncertainty(rows, read_scores(DATA.parent)))
    assert len(margins) == 28
    assert [(r, s, k, stat) for r, s, k, stat, m, b in margins if abs(m) <= b] == [
        ("CR4", "chart", "Definition", "mean"), ("CR4", "chart", "Ts", "spread"),
        ("CR4", "chart", "Definition", "spread"), ("CR4", "sofa", "Definition", "spread")]
