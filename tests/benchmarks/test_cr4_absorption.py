"""Check the seating area, absorption and matched CR4 wave comparisons."""
from statistics import fmean

import numpy as np
import pytest

from benchmarks.treble import DATA
from auralis.engine.project import build_scene
from benchmarks.bras.seating.cr4_absorption import filter_areas, shared_scene
from benchmarks.bras.seating.cr4_absorption_scores import MODES, check_material
from benchmarks.bras.seating.cr4_rows import row_scene
from benchmarks.bras.grids.offset_summary import read, room_errors
from benchmarks.bras.rooms.room_curves import FREQ, chart_inputs
from benchmarks.bras.grids.spacing_summary import SEEDS


def model():
    base, man, _ = chart_inputs("CR4")
    return build_scene(man, str(base))


def test_absorption_is_shared_only_on_the_main_floor_and_both_faces():
    scene = model()
    before = row_scene(scene, "raised")
    k = scene.mat_names.index("mat_CR4_seating")
    indices = scene.tri_mat.copy()
    freq, alpha = [x.copy() for x in scene.mat_alpha_full[k]]
    octave = scene.absorption.copy()
    changed = shared_scene(scene, "raised")
    np.testing.assert_array_equal(changed.tri_verts, before.tri_verts)
    np.testing.assert_array_equal(changed.absorption[:-1], octave)
    np.testing.assert_array_equal(scene.tri_mat, indices)
    np.testing.assert_array_equal(scene.absorption, octave)
    np.testing.assert_array_equal(scene.mat_alpha_full[k][1], alpha)
    np.testing.assert_array_equal(changed.mat_alpha_full[k][1], alpha)
    np.testing.assert_array_equal(changed.mat_alpha_full[-1][0], freq)
    assert changed.mat_names[:-1] == scene.mat_names
    assert changed.mat_phys[-1] is None
    main = (indices == k) & (scene.tri_verts[:, :, 2].max(1) <= 1.001)
    assert main.sum() == 30
    assert np.any((indices == k) & ~main)
    np.testing.assert_array_equal(changed.tri_mat[:scene.n_tris],
                                  np.where(main, scene.n_mats, indices))
    assert np.all(changed.tri_mat[scene.n_tris:] == scene.n_mats)
    floor = scene.triangle_areas()[main].astype(float).sum()
    backs = 2*changed.triangle_areas()[scene.n_tris:].astype(float).sum()
    assert floor/(floor+backs) == pytest.approx(.467409766, abs=1e-7)
    np.testing.assert_allclose(changed.mat_alpha_full[-1][1]*(floor+backs), alpha*floor,
                               atol=1e-10, rtol=0)
    np.testing.assert_allclose(changed.absorption[-1]*(floor+backs), octave[k]*floor, rtol=2e-7)
    with pytest.raises(ValueError, match="raised"):
        shared_scene(scene, "floor")
    scene.mat_alpha_full[k] = None
    with pytest.raises(ValueError, match="tabulated"):
        shared_scene(scene, "raised")


@pytest.mark.parametrize("ppw", [9, 18])
def test_fitted_equivalent_areas(ppw):
    target, rigid, shared = filter_areas(model(), ppw, np.array(FREQ[:6]))
    assert target[1] == pytest.approx(.09*396.318, abs=.001)
    assert np.all(rigid > 0) and np.all(shared > 0)
    assert np.max(abs(rigid-shared)/rigid) < .008


def test_material_check_rejects_mixed_and_missing_runs(tmp_path):
    path = tmp_path / "capture.log"
    line = "Shared seating: floor 396.318032, backs 451.584731, scale 0.467409766\n"
    path.write_text(line*4)
    check_material(path, True)
    with pytest.raises(ValueError):
        check_material(path, False)
    for bad in (line*3, line*4+"rigid_rows", (line*4).replace("0.467409766", "0.5")):
        path.write_text(bad)
        with pytest.raises(ValueError):
            check_material(path, True)
    path.write_text("rigid_rows")
    check_material(path, False)


@pytest.mark.parametrize("suffix", ["", "_bands", "_limits"])
def test_rigid_controls_match_both_source_studies(suffix):
    current = read(DATA, suffix, "cr4_absorption")
    for previous, tag in (("wave_spacing", ""), ("driver_coherence", "-coherence")):
        rows = read(DATA, suffix, previous)
        modes = {"", "18-000"} if tag else {"", "9-000", "18-000"}

        def controls(rows, remove):
            result = []
            for row in rows:
                name = row["origin"]
                if row["room"] != "CR4" or (name and not name.endswith(remove)):
                    continue
                key = name.removesuffix(remove)
                if key in modes:
                    result.append(dict(row, origin=key))
            # The fixed Treble rows occur alongside the first grid of each study.
            return sorted(tuple(r.items()) for r in result)

        assert controls(current, tag) == controls(rows, "")


def test_seating_scores_cover_both_grids_sources_and_series():
    rows = read(DATA, study="cr4_absorption")
    bands = read(DATA, "_bands", "cr4_absorption")
    limits = read(DATA, "_limits", "cr4_absorption")
    assert len(rows) == 16*(1+8*len(SEEDS))
    assert len(bands) == 8*4*len(FREQ)
    assert len(limits) == 8*4*2*2*3
    for ref in ("chart", "sofa"):
        errors = dict(room_errors(rows, "CR4", ref, "0", SEEDS))
        target, = errors.pop("treble")
        assert set(errors) == set(MODES) | {m+"-coherence" for m in MODES}
        for mode, series in errors.items():
            for i, vector in enumerate(zip(*series)):
                key = ("EDT", "Ts", "C50", "D50")[i % 4]
                stat = "mean" if i < 4 else "spread"
                selected = [r for r in limits if r["origin"] == mode and r["metric"] == key
                            and r["reference"] == ref and r["stat"] == stat]
                assert [r["series"] for r in selected] == ["initial", "repeat", "all"]
                for r, group in zip(selected, (vector[:28], vector[28:], vector)):
                    assert target[i]-fmean(group) == pytest.approx(float(r["margin"]), abs=1e-12)


def test_paired_change_and_expected_output(capsys):
    from benchmarks.bras.seating.seating_summary import effect, summary

    x = np.arange(len(SEEDS), dtype=float).tolist()
    y = [v+2 for v in x]
    assert effect(x, y) == (2., 0.)
    assert effect(y, x) == (-2., 0.)
    with pytest.raises(ValueError):
        effect(x, y[:-1])
    summary(DATA)
    out = capsys.readouterr().out
    assert out.count("Both rooms shared") == 4
    assert out.count("Both rooms rigid") == 4
    assert out.count("Minimum transfer gains") == 2


def test_position_scores_match_correlations_over_bands_and_runs():
    from benchmarks.bras.rooms.room_spread import bounds
    from benchmarks.bras.seating.seating_summary import position_scores

    rng = np.random.default_rng(82)
    y = rng.normal(size=(10, 17))
    rows, products, weights = [], [], []
    for seed in SEEDS:
        x = rng.normal(size=y.shape)+.5*y+np.arange(17)
        lo, hi = bounds(x.mean(0), x.std(0), y.mean(0), y.std(0))
        paired = np.sqrt(np.mean((x-y)**2))
        rows.append(dict(room="CR4", origin="test", metric="C50", reference="sofa", ddof="0",
                         seed=seed, lower=lo, upper=hi, paired=paired))
        products.extend(np.mean((x-x.mean(0))*(y-y.mean(0)), axis=0))
        weights.extend(x.std(0)*y.std(0))
    rms, corr = position_scores(rows, "test", "C50")
    assert rms == pytest.approx(fmean(r["paired"] for r in rows))
    assert corr == pytest.approx(sum(products)/sum(weights), abs=1e-12)
    with pytest.raises(ValueError):
        position_scores(rows[:-1], "test", "C50")
    for row in rows:
        row.update(lower=1., upper=1., paired=1.)
    with pytest.raises(ValueError):
        position_scores(rows, "test", "C50")
