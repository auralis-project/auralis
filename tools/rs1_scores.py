"""Identify the measurements in both RS1 plots and check the saved results."""
import argparse
import csv
import hashlib
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "BRAS"))
import bras_simple as bench

# File name, SHA-256, x at 1 and 2 kHz, y at 0 and 40 dB.
PANELS = {
    "Absorbing": ("fig6a.jpg", "3549b641c8a004f9dce5117824c121aed0c7049f039776b11dfa9cd6af90c4d0",
                  505.7, 643, 182.5, 56.5),
    "Diffuse": ("fig6b.jpg", "057f84be95039f8d04d5f99940a72d53a79f5e23087449ec10c69e7e6b1e56b9",
                466, 592, 168, 52),
}
PAIRS = ("LS1-MP1", "LS2-MP1", "LS3-MP1", "LS2-MP4")
FS = 44100
FREQ = np.fft.rfftfreq(1 << 17, 1 / FS)
BAND = (FREQ >= 160) & (FREQ <= 2000)
GRID = FREQ[BAND]


def measurement(rgb, x1, x2, zero, top):
    """Read the blue trace in dB from the upper panel. Reject missing columns."""
    x = np.arange(int(np.floor(x1 + np.log2(.16) * (x2-x1))), x2+1)
    y = np.arange(int(top), int(2*zero-top)+1)
    red, _, blue = rgb[y[:, None], x].astype(float).transpose(2, 0, 1)
    weight = np.clip((blue-red-34) / 100, 0, 1)
    if np.any(weight.sum(0) == 0):
        raise ValueError("Missing blue stroke")
    centre = (y @ weight) / weight.sum(0)
    freq = 1000 * 2 ** ((x-x1) / (x2-x1))
    return np.interp(GRID, freq, (zero-centre) * 40 / (zero-top))


def chart(folder, state):
    """Read the original Figure 6 JPEG and check its identity."""
    from PIL import Image

    name, digest, *axes = PANELS[state]
    path = folder / name
    if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
        raise ValueError(f"Expected original {name}")
    with Image.open(path) as image:
        return measurement(np.asarray(image.convert("RGB")), *axes)


def transfer(ir, window, anchor=None):
    """Return complex pressure over 160 to 2000 Hz for 30 ms from emission or after arrival."""
    if window == "origin":
        tf = np.fft.rfft(ir[:round(.03*FS)], 1 << 17)
    elif window == "arrival":
        index = bench.direct_index(ir, FS, hint=anchor)
        _, tf = bench.windowed_tf(ir, FS, index, t_win=.03)
    else:
        raise ValueError("Unknown window")
    return tf[BAND]


def spectrum(ir, window, anchor=None):
    """Return the windowed level in dB over the comparison band."""
    return 20 * np.log10(np.abs(transfer(ir, window, anchor)) + 1e-15)


def tiers(folder, state, pair, record):
    """Yield each pressure trace and band mask after checking positions and settings."""
    src, mic, _, _ = record
    src = bench.scene1_source_point(src, pair, bench.GENELEC_WOOFER_DZ)
    for prefix, fc, mask in [("LF_", 1600, GRID < 700), ("", 4000, GRID >= 700)]:
        path = folder / f"{prefix}{state}_{pair}.npz"
        with np.load(path, allow_pickle=False) as data:
            if (data["fs"] != FS or data["fc"] != fc or data["win"] != .03
                    or str(data["diffuse_phase"]) != "low"):
                raise ValueError(f"Unexpected RS1 settings in {path.name}")
            np.testing.assert_array_equal(data["src"], src)
            np.testing.assert_array_equal(data["mic"], mic)
            ir = data["ir"]
            if ir.shape != (round(.045*FS),) or not np.isfinite(ir).all() or not ir.any():
                raise ValueError(f"Invalid pressure in {path.name}")
            yield ir, mask


def prediction(folder, state, pair, record, window):
    """Combine the two original wave grids in dB at 700 Hz."""
    result = np.empty_like(GRID)
    for ir, mask in tiers(folder, state, pair, record):
        result[mask] = spectrum(ir, window)[mask]
    return result


def candidates(rigid, other):
    """Include all matched positions and hold the Figure 3 rigid pair fixed as a check."""
    common = sorted(rigid.keys() & other.keys())
    yield from ((pair, pair) for pair in common)
    if "LS2-MP4" in rigid:
        for pair in sorted(other):
            if pair != "LS2-MP4":
                yield "LS2-MP4", pair


def compare(folder, plots, scene):
    """Check all common pairs and the separate positions named in Figures 3 to 5."""
    records = {s: bench.fix_scene1_positions(bench.load_sofa(scene, s), s)
               for s in ("Rigid", *PANELS)}
    rigid = records["Rigid"]
    for state in PANELS:
        plotted = chart(plots, state)
        other = records[state]
        for a, b in candidates(rigid, other):
            _, _, first, fs = rigid[a]
            _, _, second, fs2 = other[b]
            if fs != FS or fs2 != FS:
                raise ValueError("Unexpected SOFA sample rate")
            for window in ("arrival", "origin"):
                # The BRAS harness uses the rigid arrival as a hint only at the same position.
                hint = bench.direct_index(first, FS) if a == b else None
                ref = spectrum(first, window) - spectrum(second, window, hint)
                row = dict(state=state, rigid_pair=a, other_pair=b, window=window,
                           plot_sofa_r=bench.pearson(plotted, ref), auralis_sofa_r="",
                           auralis_plot_r="")
                if a in PAIRS and b in PAIRS:
                    sim = (prediction(folder, "Rigid", a, rigid[a], window)
                           - prediction(folder, state, b, other[b], window))
                    row.update(auralis_sofa_r=bench.pearson(sim, ref),
                               auralis_plot_r=bench.pearson(sim, plotted))
                yield row


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("folder", "plots", "scene", "output"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    rows = list(compare(args.folder, args.plots, args.scene))
    with args.output.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
