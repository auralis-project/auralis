"""Read the two RS6 spectra and score the same pixels against the plot and SOFA."""
import argparse
import csv
from hashlib import sha256
from pathlib import Path

import numpy as np

from benchmarks.bras.objects.rs6_curves import (
    CONTROLS, FS, GRID, MODES, PAIRS, body, positions, spacing,
)

HASH = "e0fb5d62698afdcd7fdb7ea58121a588300b8393a4971f441dc086060e6fcea6"
X = np.arange(59, 570)
F = 100 * 10 ** ((X - 88.25) / 370.3)


def lines(rgb):
    """Locate blue and grey centres in a panel. Flag unresolved grey pixels."""
    y = np.arange(len(rgb))[:, None]
    red, green, blue = rgb.astype(float).transpose(2, 0, 1)
    ink = np.clip((240 - green) / 160, 0, 1)
    ink[(y > 104) & (X < 166)] = 0  # legend
    colour = np.clip((blue - red - 10) / 42, 0, 1)
    weight = ink * colour
    if np.any(weight.sum(0) == 0):
        raise ValueError("Missing blue curve")
    measured = (y * weight).sum(0) / weight.sum(0)
    # JPEG chroma bleeds across neighbouring lines. Use neutral dark pixels
    # outside the core of the blue stroke and fall back to its centre on overlap.
    grey = ink * np.clip((39 - (blue - red)) / 25, 0, 1)
    grey[abs(y - measured) < 1.5] = 0
    grey[grey < .24] = 0
    known = grey.sum(0) > .45
    predicted = measured.copy()
    predicted[known] = (y * grey).sum(0)[known] / grey.sum(0)[known]
    return measured, predicted, known


def chart(path):
    """Read the original figure at one point per column, in dB."""
    from PIL import Image

    if sha256(path.read_bytes()).hexdigest() != HASH:
        raise ValueError("Expected the original RS6 figure 2 JPEG")
    rgb = np.asarray(Image.open(path).convert("RGB"))
    for top, zero in ((35, 46.25), (273, 284.5)):
        a, t, known = lines(rgb[top:top+151, 59:570])
        yield (zero-top-a)/3.7, (zero-top-t)/3.7, known


def spectrum(x, window):
    """Return magnitude in dB at the image frequencies."""
    if window == "origin":
        x = x[:round(.04*FS)]
        grid = np.fft.rfftfreq(131072, 1/FS)
        tf = np.fft.rfft(x, 131072)
    else:
        grid, tf = body.B.windowed_tf(x, FS, body.B.direct_index(x, FS), t_win=window)
    return np.interp(F, grid, 20 * np.log10(np.maximum(abs(tf), 1e-15)))


def metrics(x, y):
    """Return Pearson correlation and centred RMS shape error in dB."""
    if not np.all(np.isfinite([x, y])) or min(np.std(x), np.std(y)) == 0:
        raise ValueError("Spectra must have finite variation")
    delta = x - y
    return np.corrcoef(x, y)[0, 1], np.std(delta)


def load(folder, mode):
    """Check that the simulated positions, grid frequency and sampling rate agree."""
    src, mics, fc = positions(mode)
    with np.load(folder / f"{mode}.npz", allow_pickle=False) as data:
        np.testing.assert_array_equal(data["src"], src)
        np.testing.assert_array_equal(data["mics"], mics)
        if data["fs"] != FS or data["fc"] != fc:
            raise ValueError("Unexpected frequencies")
        check_grid = mode in GRID + CONTROLS
        if ("mode" in data or check_grid) and str(data.get("mode")) != mode:
            raise ValueError("Unexpected RS6 configuration")
        if check_grid and ("dx" not in data or not np.isclose(
                data["dx"], spacing(mode, fc), rtol=0, atol=1e-12)):
            raise ValueError("Unexpected grid spacing")
        ir = data["ir"]
    if ir.shape != (3087, 2) or not np.isfinite(ir).all() or not np.all(ir.any(axis=0)):
        raise ValueError("Invalid pressure")
    return ir.T


def compare(folder, image, scene, *, modes=None, filter_ir=None):
    """Score both microphones with and without unresolved chart columns."""
    if modes is None:
        modes = MODES
    recordings = body.R.load_sofa5(str(scene))
    for i, (blue, grey, known) in enumerate(chart(image)):
        src, mic, raw, fs = recordings[PAIRS[i]]
        expected, mics, _ = positions("reference")
        np.testing.assert_allclose(src, expected, atol=1e-6)
        np.testing.assert_allclose(mic, mics[i], atol=1e-6)
        if fs != FS:
            raise ValueError("Unexpected SOFA sample rate")
        for mode in modes:
            ir = load(folder, mode)[i]
            if filter_ir is not None:
                ir = filter_ir(ir)
            for window in ("origin", .03, .04):
                sim = spectrum(ir, window)
                sofa = spectrum(raw, window)
                for name, mask in (("all", F > 0), ("benchmark", F >= 160),
                                   ("resolved", (F >= 160) & known)):
                    for ref, target in (("plot", blue), ("sofa", sofa)):
                        def score(x):
                            return metrics(x[mask], target[mask])
                        r, rms = score(sim)
                        t, trms = score(grey)
                        yield dict(pair=PAIRS[i], mode=mode, window=window, band=name,
                                   reference=ref, count=int(mask.sum()), auralis_r=r,
                                   treble_r=t, auralis_db=rms, treble_db=trms,
                                   plot_sofa_db=metrics(blue[mask], sofa[mask])[1])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("folder", "image", "scene", "output"):
        parser.add_argument(key, type=Path)
    args = parser.parse_args()
    rows = list(compare(args.folder, args.image, args.scene))
    with args.output.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
