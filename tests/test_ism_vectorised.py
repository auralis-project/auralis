# -*- coding: utf-8 -*-
"""Vectorised image sources against the per-candidate reference: the same events, bit for bit."""

import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from auralis.engine import make_shoebox  # noqa: E402
from auralis.engine.air import air_attenuation_db_per_m, speed_of_sound  # noqa: E402
from auralis.engine.geometry import NumpyRaycaster, add_box, extract_planes  # noqa: E402
from auralis.engine.ism import (compute_image_sources,  # noqa: E402
                                compute_image_sources_reference)
from auralis.engine.reflection import build_admittance_table  # noqa: E402


def _same(a, b):
    return len(a) == len(b) and all(
        x.time == y.time and np.array_equal(x.amps, y.amps)
        and np.array_equal(x.direction, y.direction) and x.order == y.order
        and np.array_equal(x.emit_dir, y.emit_dir) and x.bounces == y.bounces
        for x, y in zip(a, b))


def _tracers(scene):
    out = [NumpyRaycaster(scene)]
    try:
        from auralis.engine.native import NativeEngine, is_available
        if is_available():
            out.append(NativeEngine(scene))
    except Exception:
        pass
    return out


def test_patch_table_matches_per_plane_normals():
    from auralis.engine.ism import _PatchTable

    scene = make_shoebox((9., 6., 3.2))
    scene.tri_verts[:] = scene.tri_verts @ np.array([[1., .3, .2], [.1, 1., .4], [.2, .5, 1.]])
    planes, _ = extract_planes(scene)
    # Split a patch across the batch boundary and reverse the plane order.
    planes[0].tris = np.resize(planes[0].tris, 65537)
    table = _PatchTable(scene, planes[::-1])
    for pid, plane in enumerate(planes[::-1]):
        v = scene.tri_verts.astype(np.float64)[plane.tris]
        n = np.cross(v[:, 1] - v[:, 0], v[:, 2] - v[:, 0])
        n /= np.maximum(np.linalg.norm(n, axis=1, keepdims=True), 1e-300)
        edges = []
        for i in range(3):
            m = np.cross(n, v[:, (i + 1) % 3] - v[:, i])
            m /= np.maximum(np.linalg.norm(m, axis=1, keepdims=True), 1e-300)
            edges.append(m)
        a, b = table.offsets[pid:pid + 2]
        assert table.vertices[a:b].tobytes() == v.tobytes()
        assert table.edges[a:b].tobytes() == np.stack(edges, axis=1).tobytes()


def test_vectorised_ism_equals_the_reference(monkeypatch):
    from auralis.engine import ism
    monkeypatch.setattr(ism, "_CONE_THRESHOLD", 0)
    monkeypatch.setattr(ism, "_MIRROR_THRESHOLD", 0)
    sc = make_shoebox((9.0, 6.0, 3.2), wall_material="plaster", floor_material="carpet")
    sc = add_box(sc, (1.2, 2.5, 1.8), (4.0, 1.5, 0.0), "concrete")   # occluder
    sc = add_box(sc, (0.6, 0.6, 3.2), (2.0, 4.2, 0.0), "wood_panel")  # column
    planes, tp = extract_planes(sc, 48)
    c = speed_of_sound(20.0)
    air = air_attenuation_db_per_m()
    adm = build_admittance_table(sc.absorption, getattr(sc, "mat_phys", None))
    rng = np.random.default_rng(11)
    lo, hi = np.array([0.3, 0.3, 0.3]), np.array([8.7, 5.7, 2.9])
    pts = rng.uniform(lo, hi, size=(40, 3))
    inside_box = ((pts[:, 0] > 3.9) & (pts[:, 0] < 5.3) & (pts[:, 1] > 1.4) & (pts[:, 1] < 4.1)
                  & (pts[:, 2] < 1.9)) | ((pts[:, 0] > 1.9) & (pts[:, 0] < 2.7)
                                          & (pts[:, 1] > 4.1) & (pts[:, 1] < 4.9))
    pts = pts[~inside_box]
    n_events = 0
    for tracer in _tracers(sc):
        for order, step in ((1, 1), (2, 2), (3, 7)):
            for i in range(0, len(pts) - 1, step):
                for table in (None, adm):
                    ref = compute_image_sources_reference(sc, planes, tp, tracer, pts[i],
                                                          pts[i + 1], order, air, c,
                                                          adm_table=table)
                    new = compute_image_sources(sc, planes, tp, tracer, pts[i], pts[i + 1],
                                                order, air, c, adm_table=table)
                    assert _same(ref, new), (type(tracer).__name__, order, i)
                    n_events += len(ref)
        if hasattr(tracer, "close"):
            tracer.close()
    assert n_events > 1000           # the comparison is not vacuous


def test_all_first_order_only_extends_first_bounce():
    scene = make_shoebox((8.0, 5.0, 3.0))
    src, rcv = [1.3, 2.2, 1.4], [6.8, 3.1, 1.5]
    air = air_attenuation_db_per_m()
    for tracer in _tracers(scene):
        full = extract_planes(scene, scene.n_tris)
        first = compute_image_sources_reference(scene, *full, tracer, src, rcv, 1, air, 343.0)
        assert len(first) == 6
        for limit in (0, 3, 6):
            small = extract_planes(scene, limit)
            args = (scene, *small, tracer, src, rcv, 3, air, 343.0)
            ref = compute_image_sources_reference(*args)
            assert _same(compute_image_sources(*args), ref)
            extended = compute_image_sources(*args, all_first_order=True)
            assert _same(extended, first + [e for e in ref if e.order > 1])


def test_last_leg_matches_full_frontier(monkeypatch):
    import pickle
    from auralis.engine import ism

    scene = make_shoebox((8., 5., 3.))
    scene = add_box(scene, (.3, 1., 1.), (3., 1., 0.), "concrete")
    tracer = NumpyRaycaster(scene)
    air = air_attenuation_db_per_m()
    table = build_admittance_table(scene.absorption, getattr(scene, "mat_phys", None))
    for limit, order in ((3, 2), (6, 3), (scene.n_tris, 2)):
        planes, ids = extract_planes(scene, limit)
        for src in ([1., 1., 1.], [1., 1., 1. + 1e-12], [1., 3., 1.4]):
            args = scene, planes, ids, tracer, src, [7., 4., 1.5], order, air, 343.
            options = dict(adm_table=table, all_first_order=True, spherical=True)
            monkeypatch.setattr(ism, "_LAST_LEG_THRESHOLD", np.inf)
            old = compute_image_sources(*args, **options)
            monkeypatch.setattr(ism, "_LAST_LEG_THRESHOLD", 0)
            new = compute_image_sources(*args, **options)
            assert old and pickle.dumps(new, protocol=5) == pickle.dumps(old, protocol=5)


def test_third_order_cones_preserve_paths(monkeypatch):
    import pickle
    from auralis.engine import ism

    scene = make_shoebox((8., 5., 3.))
    for x in (2., 4., 6.):
        scene = add_box(scene, (.3, 1., 1.), (x, 1., 0.), "concrete")
    transform = np.array([[1., .3, .2], [.1, 1., .4], [.2, .5, 1.]])
    scene.tri_verts[:] = scene.tri_verts @ transform
    tracer = NumpyRaycaster(scene)
    air = air_attenuation_db_per_m()
    table = build_admittance_table(scene.absorption, getattr(scene, "mat_phys", None))
    for limit in (0, 6, scene.n_tris):
        planes, ids = extract_planes(scene, limit)
        for src in ([1., 1., 1.], [1., 3., 1.4]):
            args = (scene, planes, ids, tracer, src @ transform, [7., 4., 1.5] @ transform,
                    3, air, 343.)
            options = dict(adm_table=table, all_first_order=True, spherical=True)
            monkeypatch.setattr(ism, "_CONE_THRESHOLD", np.inf)
            monkeypatch.setattr(ism, "_MIRROR_THRESHOLD", np.inf)
            old = compute_image_sources(*args, **options)
            monkeypatch.setattr(ism, "_CONE_THRESHOLD", 0)
            monkeypatch.setattr(ism, "_MIRROR_THRESHOLD", 0)
            new = compute_image_sources(*args, **options)
            assert old and pickle.dumps(new, protocol=5) == pickle.dumps(old, protocol=5)
            if limit == scene.n_tris:
                assert any(e.order == 3 for e in old)


def test_endpoint_masks_follow_geometry_and_position(monkeypatch):
    import pickle
    from auralis.engine import ism

    scene = make_shoebox((9., 6., 3.2))
    scene = add_box(scene, (.8, 1., 1.), (4., 1., 0.), "concrete")
    tracer = NumpyRaycaster(scene)
    cache = ism.MirrorCache()
    air = air_attenuation_db_per_m()
    monkeypatch.setattr(ism, "_CONE_THRESHOLD", 0)
    monkeypatch.setattr(ism, "_MIRROR_THRESHOLD", 0)
    for limit in (6, scene.n_tris):
        planes, ids = extract_planes(scene, limit)
        src = np.array([1., 2., 1.])
        for i in range(2):
            src[0] += i
            for j in range(2):
                args = scene, planes, ids, tracer, src, [7., 2. + j, 1.], 3, air, 343.
                ref = compute_image_sources_reference(*args)
                actual = compute_image_sources(*args, mirror_cache=cache)
                assert ref and pickle.dumps(actual, protocol=5) == pickle.dumps(ref, protocol=5)
        assert len(cache.masks) == 4
        assert all(mask.shape == (len(planes), len(planes)) for mask in cache.masks.values())


def test_last_leg_chunk_boundaries():
    from auralis.engine.ism import _last_leg, _PatchTable

    scene = make_shoebox((8., 5., 3.))
    planes, _ = extract_planes(scene, 6)
    patches = _PatchTable(scene, planes)
    normals = np.array([pl.normal for pl in planes])
    ds = np.array([pl.d for pl in planes])
    last = np.tile([1., 2., 1.], (65538, 1))
    parents, ids = _last_leg(last, np.array([6., 3., 1.]), normals, ds, patches)
    np.testing.assert_array_equal(parents, np.repeat(np.arange(len(last)), 6))
    np.testing.assert_array_equal(ids, np.tile(np.arange(6), len(last)))
