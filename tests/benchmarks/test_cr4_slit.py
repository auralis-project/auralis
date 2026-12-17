"""Cross-check the slit response against a direct two-sided Laplace solve."""

import numpy as np
import pytest

from benchmarks.treble import DATA
from benchmarks.bras.seating.cr4_slit import (
    GAP, PITCH, assign, excess, footprint, fractions, match, resistance, spread,
)

from benchmarks.bras.seating.cr4_slit_scores import CASES, check_slit
from benchmarks.bras.grids.offset_summary import read, room_errors
from benchmarks.bras.grids.spacing_summary import SEEDS


def direct(n, depth, conductance):
    """Solve both sides from scratch with a unit imposed potential difference."""
    index = np.arange(2*depth*n).reshape(2*depth, n)
    matrix = np.zeros((index.size, index.size))

    def face(i, j, weight):
        matrix[i, i] += weight
        matrix[j, j] += weight
        matrix[i, j] -= weight
        matrix[j, i] -= weight

    for x, y in np.ndindex(index.shape):
        if x > 0:
            w = conductance[y] if x == depth else 1.
            face(index[x-1, y], index[x, y], w)
        if y > 0:
            face(index[x, y-1], index[x, y], 1.)
    rhs = np.zeros(index.size)
    rhs[:n] = 1.
    for i in index[[0, -1]].ravel():
        matrix[i] = 0.
        matrix[i, i] = 1.
    pressure = np.linalg.solve(matrix, rhs).reshape(index.shape)
    # Flux is conserved. At the slit we avoid subtracting nearly equal inlet pressures.
    drop = pressure[depth-1] - pressure[depth]
    return 1 / np.sum(conductance * drop)


@pytest.mark.parametrize("n,depth", [(5, 2), (6, 5), (9, 7)])
def test_cosine_elimination_and_blank_duct(n, depth):
    rng = np.random.default_rng(42)
    for width in (.1, .7, 1.):
        weights = fractions(n, width)*rng.random(n)
        assert resistance(n, depth, weights) == pytest.approx(direct(n, depth, weights),
                                                              abs=1e-12)
    assert np.isinf(resistance(n, depth, np.zeros(n)))
    for length in (1, 2, 3):
        expected = (2*(depth-1) + length) / n
        assert direct(n, depth, np.full(n, 1/length)) == pytest.approx(expected, abs=1e-12)
        assert excess(n, length, 1., depth=depth) == pytest.approx(0., abs=1e-12)


def test_refinement_and_invariance_to_sides():
    values = [PITCH*excess(n, 1, GAP/PITCH) for n in (35, 105, 315, 945, 2835)]
    assert np.all(np.diff(values) < 0)
    assert values[-1] == pytest.approx(.672149, abs=1e-6)
    assert abs(values[-2]-values[-1]) < .002
    for offset in (-.5, 0., .5):
        assert excess(7, 2, GAP/PITCH, offset) == pytest.approx(excess(7, 2, GAP/PITCH, -offset))
    with pytest.raises(ValueError):
        fractions(7, .8, 1.)


def test_projection_and_reconstructed_length():
    offsets = np.linspace(-.5, .5, 51)
    weights = np.array([footprint(x, .626) for x in offsets])
    np.testing.assert_allclose(weights.sum(1), 1.)
    np.testing.assert_allclose(weights[:, 2]-weights[:, 0], offsets, atol=1e-14)
    np.testing.assert_allclose(weights, weights[::-1, ::-1], atol=1e-14)
    target = excess(945, 1, GAP/PITCH)
    for span in (2, 3):
        result = match(weights, np.full_like(weights, span), target)
        assert np.all(result >= 0) and np.max(result) < 1
        for row in result[::5]:
            full = np.pad(row, 2)
            assert direct(7, 7, full)-(12+span)/7 == pytest.approx(target, abs=1e-10)


def test_same_terminals_for_the_three_flows():
    air = np.ones((11, 12, 14), bool)
    air[5] = False
    slit = np.array([.36, .37, .21]), np.array([0., 1., 0.]), .5
    pieces = list(spread([slit], np.eye(3), .072, np.zeros(3)))
    assert sum(p[3] for p in pieces)*.072**2 == pytest.approx(GAP*.5)
    results = [assign(air, pieces, mode != "zero", mode) for mode in ("zero", "plug", "thin")]
    for left, right, w in results[1:]:
        np.testing.assert_array_equal(left, results[0][0])
        np.testing.assert_array_equal(right, results[0][1])
        assert np.all((w > 0) & (w < 1))
    assert np.all(results[0][2] == 0)
    assert results[1][2].sum() < results[2][2].sum()


def test_log_rejects_wrong_flow(tmp_path):
    path = tmp_path / "capture.log"
    case = "rigid_rows\n"+"CR4 panels slots, count 860, area 206.44237 m2\n"*4
    line = "Static slit thin, links 16962, strips 6486, max 0.8529997\n"
    path.write_text(case+2*line)
    check_slit(path, "thin")
    with pytest.raises(ValueError):
        check_slit(path, "plug")
    path.write_text(case+line)
    with pytest.raises(ValueError):
        check_slit(path, "thin")


def test_archived_slit_controls_and_seed_counts():
    from benchmarks.treble.bras_coverage import FRESH, join, series

    curves = read(DATA, study="cr4_slit")
    baseline = join(series(DATA), series(DATA, new=True))
    for ref in ("chart", "sofa"):
        for ddof in ("0", "1"):
            args = "CR4", ref, ddof, SEEDS+FRESH
            data = dict(room_errors(curves, *args))
            control = dict(room_errors(baseline, *args))
            assert set(data) == {"treble", *CASES}
            for key, values in control.items():
                assert data[key] == values
    limits = read(DATA, "_limits", "cr4_slit")
    assert len(limits) == len(CASES)*16*7
    assert len(read(DATA, "_bands", "cr4_slit")) == len(CASES)*4*17
