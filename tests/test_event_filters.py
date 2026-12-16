"""Check exact reuse of event spectra and fractional delays between output channels."""
import numpy as np
import pytest

from auralis.engine import ir_synthesis as ir
from auralis.engine import pipeline as pipe
from auralis.engine.geometry import make_shoebox


@pytest.mark.parametrize("layout", ["binaural", "stereo"])
@pytest.mark.parametrize("spherical", [False, True])
def test_event_reuse(monkeypatch, layout, spherical):
    scene = make_shoebox((4, 3, 2.5), wall_material="concrete")
    src = pipe.SourceDef("s", np.array([1.13, 1.24, 1.22]))
    rec = pipe.ReceiverDef("r", np.array([2.8, 2.0, 1.35]))
    cfg = pipe.BakeConfig(engine="python", max_time=.12, n_rays=128, ism_order=1,
                          ambisonic_order=2, output_layout=layout,
                          spherical_reflection=spherical, diffraction=False)
    calls = []
    correction = ir.event_correction

    def track(*args):
        calls.append(args[0].time)
        return correction(*args)

    monkeypatch.setattr(ir, "event_correction", track)
    with monkeypatch.context() as old:
        old.setattr(pipe, "EventFilters", lambda: None)
        place = ir.place_fir
        old.setattr(ir, "place_fir", lambda buf, h, t, phases=None: place(buf, h, t))
        ref = pipe.bake(scene, src, rec, cfg)
    first = calls.copy()
    calls.clear()
    result = pipe.bake(scene, src, rec, cfg)
    assert calls and first == calls + calls
    for name in ("ir", "ambi", "hist", "hist_total", "dirs", "dirs4", "metrics", "stats"):
        np.testing.assert_equal(getattr(result, name), getattr(ref, name))


def test_filter_budget():
    from auralis.engine.ism import AcousticEvent
    ev = AcousticEvent(.1, np.ones(7), np.array([0., 0., 1.]), 0, "direct", exact=True)
    filters = ir.EventFilters(budget=1)
    args = (ev, None, np.fft.rfftfreq(512), 48000, None)
    np.testing.assert_equal(filters(*args), ir.event_correction(*args))
    assert not filters.filters
