"""Keep the sphere mesh and screen controls independent of local data."""

import numpy as np

from benchmarks.rigid_sphere import directions, extract_edges, scene_for, scores, shadow


def test_controls():
    for name, count in (("1", 120), ("2", 0), ("3", 0), ("screen", 4)):
        assert len(extract_edges(scene_for(name))) == count
    points = directions(48)
    assert shadow(points, False).sum() == 12
    assert shadow(points, True).sum() == 10
    silence = np.zeros((377, 48))
    rows = list(scores(points, {"shape": "2"}, silence, silence, silence))
    assert len(rows) == 24
    assert all(r["silent"] == r["count"] and r["relative_error"] == 1 for r in rows)
