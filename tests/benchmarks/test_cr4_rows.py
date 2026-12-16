"""Check CR4 row geometry, protocol separation and the original room scores."""
import csv

import numpy as np
import pytest

from benchmarks.treble import DATA as TREBLE_DATA
from auralis.engine.project import build_scene
from benchmarks.bras.seating.cr4_rows import COUNTS, DEPTH, row_scene, runs, section, wave_with_rows
from benchmarks.bras.rooms.room_curves import chart_inputs
from benchmarks.bras.sources.room_driver import HEIGHTS


def test_section_merges_shared_edges_and_keeps_gaps():
    a, b, c, d = np.array([[0, 0, 0], [1, 0, 1], [1, 2, 1], [0, 2, 0]], float)
    triangles = np.array([[a, c, b], [c, a, d]])
    both = np.concatenate((triangles, triangles + [0, 3, 0]))
    spans = section(both[::-1], np.array([1., 0., 0.]), .25)
    np.testing.assert_array_equal(spans[:, :, 1], [[0, 2], [3, 5]])
    np.testing.assert_array_equal(spans[:, :, 2], np.full((2, 2), .25))


def test_rows_follow_main_floor_and_leave_the_other_solvers_unchanged():
    base, man, _ = chart_inputs("CR4")
    scene = build_scene(man, str(base))
    vertices = scene.tri_verts.copy()
    indices = scene.tri_mat.copy()
    absorption = scene.absorption.copy()
    paths = list(runs(scene))
    assert len(paths) == 46
    assert sum(count for _, count, _ in paths) == 860
    for i, count in enumerate(COUNTS, 1):
        assert sum(n for j, n, _ in paths if i == j) == 2*count
    for left, right in zip(paths[:23], paths[23:]):
        assert left[:2] == right[:2]
        np.testing.assert_allclose(left[2]*[1, -1, 1], right[2], atol=1e-5, rtol=0)
        width = np.linalg.norm(np.diff(left[2][:, :2], axis=0))/left[1]
        assert width == pytest.approx(.525, abs=.001)

    # No row crosses the line of sight from any of the three driver heights.
    for z in HEIGHTS["CR4"]:
        gaps = []
        for pair in man["pairs"]:
            start = np.array([*pair["source"][:2], z])
            ray = np.array(pair["receiver"]) - start
            for _, _, (a, b) in paths:
                matrix = np.stack((ray[:2], (a-b)[:2]), axis=1)
                u, t = np.linalg.solve(matrix, (a-start)[:2])
                if 0 <= u <= 1 and 0 <= t <= 1:
                    gaps.append((start + u*ray - (a + t*(b-a)))[2] - 2*DEPTH)
        assert len(gaps) == 50 and min(gaps) > .24

    def solver(mesh, *, label):
        assert label == "wave"
        return mesh

    raised = wave_with_rows(solver, "raised")(scene, label="wave")
    floor = row_scene(scene, "floor")
    np.testing.assert_array_equal(scene.tri_verts, vertices)
    np.testing.assert_array_equal(scene.tri_mat, indices)
    np.testing.assert_array_equal(scene.absorption, absorption)
    np.testing.assert_array_equal(raised.tri_verts[:len(vertices)], vertices)
    np.testing.assert_array_equal(raised.absorption[:-1], absorption)
    assert not raised.absorption[-1].any()
    assert raised.n_tris - scene.n_tris == 92
    assert np.all(raised.tri_mat[scene.n_tris:] == scene.n_mats)
    assert raised.triangle_areas()[scene.n_tris:].sum() == pytest.approx(225.792, abs=.001)
    high = raised.tri_verts[scene.n_tris:]
    low = floor.tri_verts[scene.n_tris:]
    np.testing.assert_allclose(high, low + [0, 0, DEPTH], atol=2e-7, rtol=0)
    with pytest.raises(ValueError, match="row model"):
        row_scene(scene, "unknown")
    scene.tri_mat[scene.tri_mat == scene.mat_names.index("mat_CR4_seating")] = 0
    with pytest.raises(ValueError, match="area"):
        row_scene(scene, "raised")


def test_reference_and_band_totals():
    def read(name):
        with (TREBLE_DATA / name).open(newline="") as stream:
            return list(csv.DictReader(stream))

    table = read("cr4_rows.csv")
    rows = [r for r in table if r["seed"] == "" or r["seed"].isdigit()]
    assert len(table) == (3*31+1)*16*3
    dropped = {r["seed"][5:] for r in table if r["seed"].startswith("omit-")}
    assert dropped == {r["seed"] for r in rows if r["seed"]}
    assert {r["seed"] for r in table if r["seed"].isalpha()} == {"first", "repeat", "ensemble"}
    bands = read("cr4_rows_bands.csv")
    assert len(rows) == (3*14+1)*16*3
    assert len(bands) == 3*17*4
    reference = [r for r in read("driver_resonance.csv")
                 if r["room"] == "CR4" and r["grid"] in ("", "rot9")]
    patch = [r for r in rows if r["layout"] in ("", "patch") and r["band"] == "all"]
    fields = sorted(set(reference[0]) & set(patch[0]))
    assert len(fields) == 11
    assert [[r[k] for k in fields] for r in patch] == [[r[k] for k in fields] for r in reference]
    for layout in ("patch", "raised", "floor"):
        for metric in ("EDT", "Ts", "C50", "D50"):
            part = [r for r in bands if r["layout"] == layout and r["metric"] == metric]
            assert len({r["hz"] for r in part}) == 17
            for ref in ("chart", "sofa"):
                full = [r for r in rows if r["layout"] == layout and r["metric"] == metric
                        and r["reference"] == ref and r["band"] == "all" and r["ddof"] == "0"]
                assert len({r["seed"] for r in full}) == len(full) == 14
                ensemble, = [r for r in table if r["layout"] == layout and r["metric"] == metric
                             and r["reference"] == ref and r["band"] == "all" and r["ddof"] == "0"
                             and r["seed"] == "ensemble"]
                error = np.mean([abs(float(r["ensemble_sd"])-float(r[ref+"_sd"])) for r in part])
                assert float(ensemble["sd_mae"]) == pytest.approx(error, abs=1e-12)
                for field in ("mean_mae", "sd_mae"):
                    col = field if ref == "chart" else "sofa_" + field
                    expected = np.mean([float(r[col]) for r in part])
                    actual = np.mean([float(r[field]) for r in full])
                    assert actual == pytest.approx(expected, abs=1e-12)


def test_ensemble_retains_positions():
    from benchmarks.bras.seating.cr4_row_scores import room_stats
    from benchmarks.bras.sources.driver_grid import SEEDS, REPEAT

    sim = np.zeros((14, 10, 17, 4))
    sim[:7, :5] = 2.
    sim[7:, 5:] = 2.
    panel = dict(bras=np.ones(17), treble=np.ones(17),
                 bras_sd=np.zeros(17), treble_sd=np.zeros(17))
    rows = list(room_stats("raised", sim, np.ones_like(sim[0]), {"EDT": panel}, SEEDS+REPEAT))
    spread = {r[3]: r[9] for r in rows if r[0] == "all" and r[6:8] == ["chart", 0]}
    assert spread["ensemble"] == 0.
    assert spread["omit-1234"] == pytest.approx(1/13)
    assert spread["first"] == spread["repeat"] == spread[1234] == 1.
    with pytest.raises(ValueError, match="series"):
        list(room_stats("raised", sim[:7], sim[0], {"EDT": panel}, SEEDS))


def test_raised_predictions_and_frequency_sensitivity():
    data = TREBLE_DATA
    with (data / "cr4_rows.csv").open(newline="") as stream:
        scores = [r for r in csv.DictReader(stream)
                  if r["band"] == "all" and r["reference"] == "chart" and r["ddof"] == "0"]
    with (data / "cr4_rows_bands.csv").open(newline="") as stream:
        bands = [r for r in csv.DictReader(stream) if r["layout"] == "raised"]
    for metric, survives in (("EDT", 14), ("Ts", 16), ("C50", 16), ("D50", 13)):
        rows = [r for r in scores if r["metric"] == metric]
        ref, = (r for r in rows if r["model"] == "treble")
        raised = [r for r in rows if r["layout"] == "raised"]
        full, = (r for r in raised if r["seed"] == "ensemble")
        assert float(full["mean_mae"]) < float(ref["mean_mae"])
        assert float(full["sd_mae"]) < float(ref["sd_mae"])
        omissions = [float(r["sd_mae"]) for r in raised if r["seed"].startswith("omit-")]
        assert len(omissions) == 14 and max(omissions) < float(ref["sd_mae"])
        part = [r for r in bands if r["metric"] == metric]
        margin = [abs(float(r["treble_sd"]) - float(r["chart_sd"]))
                  - abs(float(r["ensemble_sd"]) - float(r["chart_sd"])) for r in part]
        assert sum(sum(margin) - m > 0 for m in margin) == survives
        assert (sum(margin) - margin[0] < 0) == (metric in ("EDT", "Ts"))
