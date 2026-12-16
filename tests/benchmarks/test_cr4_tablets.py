"""Check the panel geometry, ray clearance and archived CR4 comparisons."""
from statistics import fmean

import numpy as np
import pytest

from benchmarks.treble import DATA
from auralis.engine.project import build_scene
from benchmarks.bras.seating.cr4_panel_links import openings
from benchmarks.bras.seating.cr4_tablet_scores import FOLDERS, check_log
from benchmarks.bras.seating.cr4_tablets import GAP, panel_scene, panels
from benchmarks.bras.grids.offset_summary import read, room_errors
from benchmarks.bras.rooms.room_curves import FREQ, chart_inputs
from benchmarks.bras.sources.room_driver import HEIGHTS
from benchmarks.bras.grids.spacing_summary import SEEDS


@pytest.mark.parametrize("layout,count,area,hits", [
    ("slots", 860, 206.44237, 141), ("folded", 1720, 309.66355, 270)])
def test_panels_and_direct_clearance(layout, count, area, hits):
    base, manifest, _ = chart_inputs("CR4")
    scene = build_scene(manifest, str(base))
    model = panel_scene(scene, "raised", layout=layout)
    assert model.n_tris == scene.n_tris+2*count
    assert np.all(model.tri_mat[scene.n_tris:] == scene.n_mats)
    np.testing.assert_array_equal(model.tri_verts[:scene.n_tris], scene.tri_verts)
    np.testing.assert_array_equal(model.absorption[:-1], scene.absorption)
    assert not model.absorption[-1].any()
    assert model.triangle_areas()[scene.n_tris:].sum() == pytest.approx(area, abs=.001)
    slits = list(openings(scene, layout))
    assert len(slits) == 814*(count//860)
    assert sum(h*GAP for _, _, h in slits) == pytest.approx(18.315 if count == 860 else 27.4725)
    sheets = list(panels(scene, layout))
    assert len(sheets) == count
    edge = np.stack([e for e, h in sheets])
    a, b = edge.transpose(1, 0, 2)
    height = np.array([h for e, h in sheets])
    np.testing.assert_allclose(np.linalg.norm((b-a)[:, :2], axis=1), .48, atol=.001)
    if layout == "folded":
        offset = a[1::2]-a[::2]
        np.testing.assert_allclose(np.linalg.norm(offset[:, :2], axis=1), .125)
        np.testing.assert_allclose(offset[:, 2], .25)
        assert np.all(offset[:, 0] > 0)

    gaps = []
    for z in HEIGHTS["CR4"]:
        for pair in manifest["pairs"]:
            start = np.array([*pair["source"][:2], z])
            ray = np.array(pair["receiver"])-start
            matrix = np.stack((np.broadcast_to(ray, a.shape), a-b), axis=2)
            u, t = np.linalg.solve(matrix[:, :2], (a-start)[:, :2, None])[:, :, 0].T
            cross = (u >= 0) & (u <= 1) & (t >= 0) & (t <= 1)
            gaps.extend((z+u*ray[2]-a[:, 2]+t*(a-b)[:, 2]-height)[cross])
    assert len(gaps) == hits and min(gaps) > .24


def test_reject_incomplete_or_mixed_runs(tmp_path):
    path = tmp_path / "run.log"
    case = "rigid_rows\n"+"CR4 panels folded, count 1720, area 309.66355 m2\n"*4
    link = "Slit links 41793, terminals 81713, max load 0.5939199, transmit 1\n"
    path.write_text(case+2*link)
    check_log(path, "18-open")
    for mode in ("18-zero", "18-folded", "9-open", "18-000"):
        with pytest.raises(ValueError):
            check_log(path, mode)
    for bad in (case+link, case+2*link+"WARNING:", case+2*link.replace("41793", "41794")):
        path.write_text(bad)
        with pytest.raises(ValueError):
            check_log(path, "18-open")


@pytest.mark.parametrize("suffix", ["", "_bands", "_limits"])
def test_identical_controls(suffix):
    def controls(name):
        return [r for r in read(DATA, suffix, name)
                if r["room"] == "CR4" and r["origin"] in ("", "9-000", "18-000")]

    prior = controls("wave_spacing")
    assert prior and prior == controls("cr4_tablets")


def test_complete_series_and_error_margins():
    rows = read(DATA, study="cr4_tablets")
    bands = read(DATA, "_bands", "cr4_tablets")
    limits = read(DATA, "_limits", "cr4_tablets")
    assert len(rows) == 16*(1+len(FOLDERS)*len(SEEDS))
    assert len(bands) == len(FOLDERS)*4*len(FREQ)
    assert len(limits) == len(FOLDERS)*8*2*3
    for ref in ("chart", "sofa"):
        errors = dict(room_errors(rows, "CR4", ref, "0", SEEDS))
        target, = errors.pop("treble")
        assert set(errors) == set(FOLDERS)
        for mode, series in errors.items():
            for i, vector in enumerate(zip(*series)):
                key = ("EDT", "Ts", "C50", "D50")[i % 4]
                stat = "mean" if i < 4 else "spread"
                selected = [r for r in limits if r["origin"] == mode and r["metric"] == key
                            and r["reference"] == ref and r["stat"] == stat]
                assert [r["series"] for r in selected] == ["initial", "repeat", "all"]
                for r, group in zip(selected, (vector[:28], vector[28:], vector)):
                    assert target[i]-fmean(group) == pytest.approx(float(r["margin"]), abs=1e-12)
