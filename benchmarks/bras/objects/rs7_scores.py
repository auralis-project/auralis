"""Read the published RS7 vector spectra and compare them with pressure and SOFA."""
import argparse
import csv
from hashlib import sha256
from pathlib import Path
import xml.etree.ElementTree as ET

import numpy as np

from benchmarks.bras.objects.rs7_curves import FS, MODES, seats, setup

HASHES = (
    "67678db04d015ce50f5ca0e7dc163ef10492ad789c93aa4f6c394e76f4ede0ef",
    "cd65edf33c0bc06658a2f1c2de0f3b1d150c36cfa1188fda1a75b3ca5e208ba9",
    "94be398981606182f1dbc36fcabb7003af4a88ec56e7f3d7ece2129ca078a1a7",
    "f0b4f24321a73bdba8a3e1577a104f432888afba61d7be4ed1ae3b5959449592",
)
F = np.arange(100, 1401, 4)


def curve(root, colour):
    """Read one clipped SVG line, ignoring the legend and translucent copies."""
    paths = [p for p in root.iter() if p.get("clip-path") and
             f"stroke: {colour};" in p.get("style", "") and
             "stroke-opacity" not in p.get("style", "")]
    if len(paths) != 1:
        raise ValueError("Expected one opaque response curve")
    points = paths[0].get("d").replace("M", " ").replace("L", " ")
    x, y = np.asarray(points.split(), float).reshape(-1, 2).T
    # Matplotlib repeats the clipped endpoint outside the axes.
    if not (x[0] <= 108 and x[-1] >= 777.6 and np.all(np.diff(x) >= 0)):
        raise ValueError("Unexpected SVG range or direction")
    grid = 108 + 669.6 * np.log(F / 100) / np.log(14)
    return 20 - (np.interp(grid, x, y) - 69.12) * 65 / 443.52


def charts(folder):
    """Return BRAS and Treble levels in dB at each of the four LS1 microphones."""
    measured, predicted = [], []
    for i, digest in enumerate(HASHES, 1):
        data = (folder / f"mp{i}.svg").read_bytes()
        if sha256(data).hexdigest() != digest:
            raise ValueError(f"Expected RS7 LS1 MP{i} original SVG")
        root = ET.fromstring(data)
        measured.append(curve(root, "#18160f"))
        predicted.append(curve(root, "#39bd9d"))
    return np.array(measured), np.array(predicted)


def spectrum(x, window):
    """Evaluate levels at 4 Hz intervals for an emission or arrival window in ms."""
    if window == "full":
        if len(x) != FS // 4:
            raise ValueError("Expected 250 ms SOFA response")
        tf = np.fft.rfft(x)
    elif window in ("70", "80"):
        tf = np.fft.rfft(x[:round(FS * int(window) / 1000)], FS // 4)
    elif window == "arrival":
        _, tf = seats.B.windowed_tf(x, FS, seats.B.direct_index(x, FS),
                                     t_win=.080, nfft=FS // 4)
    else:
        raise ValueError("Invalid RS7 window")
    return 20 * np.log10(np.maximum(abs(tf[F // 4]), 1e-15))


def metrics(x, y):
    """Return correlation and centred RMS difference in dB."""
    if not np.all(np.isfinite([x, y])) or min(np.std(x), np.std(y)) == 0:
        raise ValueError("Expected finite spectra with nonzero variation")
    return np.corrcoef(x, y)[0, 1], np.std(x-y)


def load(folder, source, mode):
    """Check acquisition order, sampling rate and configuration before comparison."""
    src, mics, fc, _, _ = setup(source, mode)
    with np.load(folder / f"{mode}-{source}.npz", allow_pickle=False) as data:
        if (data["fs"] != FS or data["fc"] != fc or data["mode"] != mode
                or data["source"] != source):
            raise ValueError("Unexpected RS7 configuration")
        np.testing.assert_array_equal(data["src"], src)
        np.testing.assert_array_equal(data["mics"], mics)
        ir = data["ir"]
    if ir.shape != (round(.11*FS), 4) or not np.isfinite(ir).all() or not ir.any(0).all():
        raise ValueError("Invalid pressure")
    return ir.T


def compare(folder, plots, scene, *, modes=None, filter_ir=None):
    """Score LS1 against both references and reserve LS2 for a SOFA-only check."""
    if modes is None:
        modes = MODES
    black, green = charts(plots)
    recordings = seats.R.load_sofa5(str(scene))
    for source in (1, 2):
        expected, mics, _, _, _ = setup(source, "reference")
        runs = {mode: load(folder, source, mode) for mode in modes}
        if filter_ir is not None:
            runs = {mode: [filter_ir(ir) for ir in signals] for mode, signals in runs.items()}
        for j, mic in enumerate(mics):
            pair = f"LS{source}-MP{j+1}"
            src, pos, raw, fs = recordings[pair]
            np.testing.assert_allclose(src, expected, atol=1e-6)
            np.testing.assert_allclose(pos, mic, atol=1e-6)
            if fs != FS:
                raise ValueError("Unexpected SOFA sample rate")
            full = spectrum(raw, "full")
            if source == 1 and metrics(black[j], full)[1] > .02:
                raise ValueError(f"{pair} plotted measurement disagrees with SOFA")
            for window in ("70", "80", "arrival"):
                targets = {"full": full, "matched": spectrum(raw, window)}
                if source == 1:
                    targets["plot"] = black[j]
                for mode, signals in runs.items():
                    sim = spectrum(signals[j], window)
                    for name, mask in (("article", F >= 100), ("benchmark", F >= 160)):
                        for ref, target in targets.items():
                            r, rms = metrics(sim[mask], target[mask])
                            t, trms, gap = "", "", ""
                            if source == 1:
                                t, trms = metrics(green[j, mask], target[mask])
                                gap = metrics(black[j, mask], target[mask])[1]
                            yield dict(pair=pair, mode=mode, window=window, band=name,
                                       reference=ref, count=int(mask.sum()), auralis_r=r,
                                       treble_r=t, auralis_db=rms, treble_db=trms,
                                       plot_reference_db=gap)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("folder", "plots", "scene", "output"):
        parser.add_argument(key, type=Path)
    args = parser.parse_args()
    rows = list(compare(args.folder, args.plots, args.scene))
    with args.output.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
