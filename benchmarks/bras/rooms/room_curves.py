"""Score public third-octave room curves with matched source and absorption settings."""
import argparse
import json
from pathlib import Path
import re
import xml.etree.ElementTree as ET

import numpy as np

from benchmarks.bras.rooms.room_protocol import room_inputs, run

# Octave absorption in percent, from Table 1 at docs.treble.tech/validation/rooms/CR2
# and CR4. The CR2 ceiling entry "10" at 250 Hz is consistent with 10% in BRAS.
TABLE = {
    "CR2": {"ceiling": [7, 8, 10, 5, 5, 5, 6, 5], "concrete": [8, 9, 8, 6, 6, 6, 4, 4],
            "floor": [8, 7, 9, 7, 7, 6, 4, 3], "plaster": [8, 3, 5, 4, 4, 5, 4, 3],
            "windows": [22, 17, 7, 5, 6, 13, 6, 5]},
    "CR4": {"brickwall": [16, 19, 10, 20, 8, 21, 16, 21], "concrete": [4, 8, 7, 7, 7, 3, 5, 7],
            "parquet": [8, 6, 4, 3, 5, 7, 10, 7], "seating": [16, 9, 24, 29, 30, 27, 35, 30],
            "windows": [12, 14, 7, 5, 5, 8, 5, 5]},
}
FREQ = [100, 125, 160, 200, 250, 315, 400, 500, 630, 800, 1000, 1250, 1600,
        2000, 2500, 3150, 4000]
KEYS = ["EDT", "Ts", "C50"]


def read_chart(path, *, spread=False, include_d80=False):
    """Recover mean curves using tick labels and the two solid paths in each SVG panel."""
    source = path.read_text()
    root = ET.fromstring(source, parser=ET.XMLParser(
        target=ET.TreeBuilder(insert_comments=True)))
    axes = [g for g in root.iter() if g.get("id", "").startswith("axes_")]
    if len(axes) != 4 or "Treble mean" not in source:
        raise ValueError("Unexpected chart")
    out = {}
    # The CR2 caption says D50 but the panel says D80. Keep that ambiguity explicit.
    keys = KEYS + (["D50"] if "<!-- D50 -->" in source else [])
    if include_d80:
        if "<!-- D80 -->" not in source or "D50" in keys:
            raise ValueError("Expected a D80 axis")
        keys.append("D80")
    if spread and not all(f"{name} std" in source for name in ("Treble", "BRAS")):
        raise ValueError("Missing standard deviation legend")
    for key, ax in zip(keys, axes):
        if not any(el.tag is ET.Comment and el.text.strip().startswith(key) for el in ax.iter()):
            raise ValueError(f"Unexpected panel for {key}")
        ticks = []
        xticks = []
        for g in ax.iter():
            if spread and g.get("id", "").startswith("xtick_"):
                grid = next((x.get("d") for x in g.iter() if x.get("clip-path")), None)
                if grid:
                    xticks.append(float(grid.split()[1]))
            if g.get("id", "").startswith("ytick_"):
                tick = next(x.text for x in g.iter() if x.tag is ET.Comment)
                line = next(x.get("d") for x in g.iter() if x.get("d"))
                ticks.append([float(line.split()[2]), float(tick.replace("−", "-"))])
        y, value = np.asarray(ticks).T
        scale = np.polyfit(y, value, 1)
        np.testing.assert_allclose(np.polyval(scale, y), value, atol=1e-5)
        out[key] = {}
        bounds = {"bras": [], "treble": []}
        abscissa = None
        for p in ax.iter():
            style = p.get("style", "")
            dashed = spread and "stroke-dasharray:" in style
            if p.get("clip-path") and (dashed or "stroke-width: 2;" in style):
                xy = np.array(re.findall(r"[ML] ([\d.]+) ([-\d.]+)", p.get("d")), float)
                # The plots have a logarithmic frequency axis.
                f = np.log(FREQ)
                np.testing.assert_allclose(xy[:, 0], np.polyval(np.polyfit(f, xy[:, 0], 1), f),
                                           atol=.1)
                name = {"39bd9d": "treble", "18160f": "bras"}[style.split("#")[1][:6]]
                values = np.polyval(scale, xy[:, 1])
                if abscissa is None:
                    abscissa = xy[:, 0]
                np.testing.assert_allclose(xy[:, 0], abscissa, rtol=0, atol=1e-5)
                if dashed:
                    bounds[name].append(values)
                elif name in out[key]:
                    raise ValueError(f"Duplicate mean curve for {key} {name}")
                else:
                    out[key][name] = values
        if set(out[key]) != {"bras", "treble"}:
            raise ValueError("Missing mean curves")
        if spread:
            # Check the absolute frequencies against the six octave grid lines.
            np.testing.assert_allclose(abscissa[1::3], xticks, rtol=0, atol=1e-4)
            for name, paths in bounds.items():
                if len(paths) != 2:
                    raise ValueError(f"Expected two dashed curves for {key} {name}")
                a, b = paths
                if not np.allclose((a + b) / 2, out[key][name], rtol=0, atol=1e-5):
                    raise ValueError(f"Asymmetric spread for {key} {name}")
                out[key][name + "_sd"] = abs(a - b) / 2
    return out


def thirds(ir, fs, *, include_d80=False):
    """Use third-octave power masks with a six percent transition and broadband onset."""
    from auralis.engine.rirmetrics import _onset, _rt_from_edc, schroeder_db
    k = _onset(ir, fs)
    n = 1 << (len(ir) + fs - 1).bit_length()
    f = np.fft.rfftfreq(n, 1 / fs)
    spectrum = np.fft.rfft(ir, n)
    result = []
    for fc in FREQ:
        lo, hi = fc * 2 ** (-1 / 6), fc * 2 ** (1 / 6)
        d = np.minimum(f / lo - 1, 1 - f / hi)
        mask = np.sin(np.pi / 4 * (1 + np.clip(d / .06, -1, 1)))
        x = np.fft.irfft(spectrum * mask, n)[:len(ir)]
        e = x[k:] ** 2
        e50 = e[:round(.05 * fs)].sum()
        result.append([_rt_from_edc(schroeder_db(x), fs, -.5, -10),
                       1000 * (np.arange(len(e)) * e).sum() / (fs * e.sum()),
                       10 * np.log10(e50 / (e.sum() - e50)), e50 / e.sum()])
        if include_d80:
            result[-1].append(e[:round(.08 * fs)].sum() / e.sum())
    return np.asarray(result, float)


def low_spectrum(ir, fs):
    """Return relative levels on a common 1 Hz grid between 40 and 200 Hz."""
    n = fs * int(np.ceil(len(ir) / fs))
    mag = abs(np.fft.rfft(ir, n))[40 * (n // fs):201 * (n // fs):n // fs]
    db = 20 * np.log10(np.maximum(mag, 1e-20))
    return db - db.mean()


def chart_inputs(room):
    """Apply the published absorption table, keeping BRAS values for unlisted surfaces."""
    base, man, measured = room_inputs(room)
    for name, percent in TABLE[room].items():
        mat = man["materials"][f"mat_{room}_{name}"]
        alpha = [x / 100 for x in percent]
        mat["absorption"] = alpha[1:]
        mat["absorption_full"] = dict(f=[63, 125, 250, 500, 1000, 2000, 4000, 8000],
                                      alpha=alpha)
    return base, man, measured


def apply_positions(man, src):
    """Use Cartesian BRAS emitter and receiver coordinates in metres at zero origins."""
    for name in ("SourcePosition", "ListenerPosition"):
        if not np.array_equal(src[name][...], np.zeros((1, 3))):
            raise ValueError(f"Expected zero origin at {name}")
    positions = {}
    for key, prefix, count in (("EmitterPosition", "LS", 2), ("ReceiverPosition", "MP", 5)):
        field = src[key]
        if (field.attrs["Type"] not in (b"cartesian", "cartesian")
                or field.attrs["Units"] not in (b"metre", "metre")
                or field.shape != (count, 3, 1) or not np.isfinite(field[...]).all()):
            raise ValueError(f"Unexpected BRAS coordinates at {key}")
        for i, point in enumerate(field[:, :, 0], 1):
            positions[f"{prefix}{i}"] = point.tolist()
    for pair in man["pairs"]:
        source, receiver = pair["label"].split("-")
        pair["source"] = positions[source]
        pair["receiver"] = positions[receiver]


def plane_limit(base, man):
    """Return a plane budget large enough for every triangle in this scene."""
    from auralis.engine.project import build_scene
    return int(build_scene(man, str(base)).n_tris)


def compare(room, chart, output, sofa, dense=False, workers=1, ppw=None,
            octave_scattering=False, eyring_tail=False, seed=None, sofa_positions=False,
            all_planes=False, third_order=False, anisotropic=False, smooth_apertures=False,
            signed_wall_fit=False):
    """Score each simulation against the plotted mean and check the measurement analysis."""
    import h5py
    base, man, measured = chart_inputs(room)
    curves = read_chart(chart)
    with h5py.File(sofa) as src:
        if sofa_positions:
            apply_positions(man, src)
        fs = int(np.asarray(src["Data.SamplingRate"]).flat[0])
        ir = src["Data.IR"]
        if ir.shape[:3] != (1, 5, 2):
            raise ValueError(f"Expected ten BRAS positions, got {ir.shape}")
        raw = {f"LS{s+1}-MP{r+1}": ir[0, r, s].astype(float)
               for s in range(2) for r in range(5)}
    engine = {}
    if dense:
        # Halve the receiver radius and quadruple the ray count for the same
        # expected detection count. Keep the published crossover and all wall data.
        engine = dict(fdtd_ppw=13.5, rcv_radius=.15, n_rays=1200000)
    if dense or all_planes or third_order:
        engine["max_planes"] = plane_limit(base, man)
    if third_order:
        engine["ism_order"] = 3
    if anisotropic:
        engine.update(fdtd_conformal_aniso=True, fdtd_wall_order4=False)
    if signed_wall_fit:
        engine["fdtd_signed_wall_fit"] = True
    if smooth_apertures:
        engine["fdtd_smooth_apertures"] = True
    if seed is not None:
        engine["seed"] = seed
    if eyring_tail:
        engine["eyring_tail"] = True
    if octave_scattering:
        engine["octave_scattering"] = True
    if ppw is not None:
        if not np.isfinite(ppw) or ppw <= 0:
            raise ValueError("Grid resolution must be positive")
        engine["fdtd_ppw"] = ppw
    results = run(room, output, engine, inputs=(base, man, measured), workers=workers)
    baked = {f"{p.source}-{p.receiver}": p.bake_result for p in results}
    if raw.keys() != baked.keys():
        raise ValueError("Missing or unexpected pair")
    sim, ref, spectra = [], [], {}
    for pair, measured_ir in raw.items():
        b = baked[pair]
        omni = b.ambi[:, 0].astype(float)
        sim.append(thirds(omni, b.fs))
        ref.append(thirds(measured_ir, fs))
        spectra[pair] = float(np.mean(abs(low_spectrum(omni, b.fs)
                                          - low_spectrum(measured_ir, fs))))
    scores = {}
    for i, key in enumerate(curves):
        x = curves[key]
        x["auralis"] = np.mean(sim, axis=0)[:, i]
        x["reanalysis"] = np.mean(ref, axis=0)[:, i]
        scores[key] = {k: float(np.mean(abs(v - x["bras"]))) for k, v in x.items()
                       if k != "bras"}
        scores[key]["paired"] = float(np.mean(abs(x["auralis"] - x["reanalysis"])))
        scores[key]["position_mae"] = float(np.mean(abs(np.array(sim) - ref)[:, :, i]))
        scores[key]["spread_mae"] = float(np.mean(abs(np.std(sim, axis=0)
                                                      - np.std(ref, axis=0))[:, i]))
    data = json.loads(output.read_text())
    # Keep matched third octaves for spatial checks without rerunning the solver.
    data["thirds"] = {"pairs": list(raw), "hz": FREQ, "metrics": KEYS + ["D50"],
                      "auralis": np.asarray(sim).tolist(), "measured": np.asarray(ref).tolist()}
    data["spectrum_mae_db"] = spectra
    if sofa_positions:
        data["summary"]["positions"] = "sofa"
    data["summary"].update(materials="table", chart_mae=scores)
    output.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
    print(json.dumps(scores))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("room", choices=list(TABLE))
    parser.add_argument("chart", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("sofa", type=Path)
    parser.add_argument("--octave-scattering", action="store_true")
    parser.add_argument("--eyring-tail", action="store_true")
    parser.add_argument("--sofa-positions", action="store_true")
    parser.add_argument("--seed", type=int)
    parser.add_argument("--dense", action="store_true")
    parser.add_argument("--all-planes", action="store_true",
                        help="include all image planes at the configured reflection orders")
    parser.add_argument("--third-order", action="store_true",
                        help="include all image planes through the third reflection")
    walls = parser.add_mutually_exclusive_group()
    walls.add_argument("--anisotropic", action="store_true",
                       help="use anisotropic face apertures with second-order wall stencils")
    walls.add_argument("--smooth-apertures", action="store_true",
                       help="enable directional apertures with eight volume sweeps")
    parser.add_argument("--signed-wall-fit", action="store_true")
    parser.add_argument("--ppw", type=float, help="override grid points per wavelength")
    parser.add_argument("--workers", type=int, default=1)
    compare(**vars(parser.parse_args()))
