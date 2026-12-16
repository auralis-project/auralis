"""Compare CR2 frequency responses with labelled SVG paths and all ten BRAS recordings."""
import argparse
import csv
import re
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np

HZ = np.arange(40, 201)
PAIRS = [f"LS{s}-MP{r}" for s in (1, 2) for r in range(1, 6)]


def axis(root, key):
    """Recover log Hz or linear dB from the labelled major grid lines."""
    xy = []
    for group in root.iter():
        if not group.get("id", "").startswith(key + "tick_"):
            continue
        label = next((e.text for e in group.iter() if e.tag is ET.Comment), None)
        if label is None:
            continue
        path = next(e.get("d") for e in group.iter() if e.get("clip-path"))
        pixel = float(path.split()[1 if key == "x" else 2])
        xy.append((pixel, float(label.replace("−", "-"))))
    pixel, labels = np.asarray(xy).T
    if key == "x":
        np.testing.assert_array_equal(labels, [40, 60, 100, 150, 200])
        labels = np.log(labels)
    elif len(labels) < 3 or labels.min() >= 0:
        raise ValueError("Missing SPL grid lines")
    fit = np.polyfit(pixel, labels, 1)
    np.testing.assert_allclose(np.polyval(fit, pixel), labels, atol=1e-5, rtol=0)
    return fit


def read_plot(path, hz=HZ):
    """Read the two light-theme paths on the supplied Hz grid and remove their mean gains."""
    parser = ET.XMLParser(target=ET.TreeBuilder(insert_comments=True))
    root = ET.parse(path, parser=parser).getroot()
    labels = [e.text.strip() for e in root.iter() if e.tag is ET.Comment]
    names = [s[4:].replace(" ", "-") for s in labels if s.startswith("CR2 LS")]
    if (len(names) != 1 or names[0] not in PAIRS
            or not {"Treble", "BRAS", "Frequency [Hz]", "SPL [dB]"}.issubset(labels)):
        raise ValueError("Expected a labelled CR2 transfer function")
    fx, fy = axis(root, "x"), axis(root, "y")
    curves = {}
    for p in root.iter():
        style = p.get("style", "")
        if not p.get("clip-path") or "stroke-width: 2;" not in style:
            continue
        key = {"39bd9d": "treble", "18160f": "bras"}[style.split("#")[1][:6]]
        points = re.findall(r"[ML] ([-.\d]+) ([-.\d]+)", p.get("d"))
        x, y = np.asarray(points, float).T
        if key in curves or np.any(np.diff(x) < 0):
            raise ValueError("Duplicate or unordered response path")
        freq = np.exp(np.polyval(fx, x))
        if freq[0] > HZ[0] + 1e-5 or freq[-1] < HZ[-1] - 1e-5:
            raise ValueError("Response path does not cover 40 to 200 Hz")
        # SVG segments are straight in log frequency, including across narrow dips.
        db = np.interp(np.log(hz), np.log(freq), np.polyval(fy, y))
        curves[key] = db - db.mean()
    if set(curves) != {"treble", "bras"}:
        raise ValueError("Missing transfer function")
    return names[0], curves


def metrics(x, y):
    """Return absolute and RMS errors in dB and Pearson correlation of relative levels."""
    delta = x - y
    return np.mean(abs(delta)), np.sqrt(np.mean(delta**2)), np.corrcoef(x, y)[0, 1]


def load(path, hz=HZ, *, room="CR2", materials="table"):
    """Validate one run and its positional ordering."""
    with np.load(path) as data:
        if (str(data.get("room", "CR2")) != room
                or str(data.get("materials", "table")) != materials):
            raise ValueError("Unexpected room or materials")
        if data["pairs"].tolist() != PAIRS or not np.array_equal(data["hz"], hz):
            raise ValueError("Mismatched positions or frequencies")
        sim, ref = data["auralis"], data["bras"]
        for array in (sim, ref):
            if (array.shape != (10, len(hz)) or not np.isfinite(array).all()
                    or np.any(np.ptp(array, axis=1) == 0)
                    or np.any(abs(array.mean(axis=1)) > 1e-8)):
                raise ValueError("Expected ten mean-free finite spectra")
        layout = str(data["layout"])
        if layout not in ("table", "sofa", "woofer") or ("step" in data) == ("ppw" in data):
            raise ValueError("Unexpected layout or grid")
        wall = str(data.get("wall", ""))
        options = [bool(data.get("aligned")), bool(wall), bool(data.get("control")), "step" in data]
        if sum(options) > 1 or wall not in ("", "aniso", "fourth", "both"):
            raise ValueError("Unexpected combination of solver options")
        method = "aligned" if data.get("aligned", False) else "fdtd"
        if data.get("wall", ""):
            method = str(data["wall"])
        if data.get("control", False):
            method = "control"
        if "step" in data:
            method = "fem"
        fc = 250 if method in ("control", "fem") else (710 if room == "CR2" else 355)
        if data.get("fc", fc) != fc:
            raise ValueError("Unexpected crossover frequency")
        resolution = float(data["step"] if method == "fem" else data["ppw"])
        if not np.isfinite(resolution) or resolution <= 0:
            raise ValueError("Invalid grid resolution")
        return (method, layout, resolution), sim, ref


def compare(paths, plots, quarter=False):
    """Report every pair and test the plotted measurement identities independently."""
    hz = np.linspace(40, 200, 641) if quarter else HZ
    runs = {}
    raw = None
    for path in paths:
        key, sim, ref = load(path, hz)
        if key in runs:
            raise ValueError(f"Duplicate run for {key}")
        if raw is not None and not np.array_equal(raw, ref):
            raise ValueError("Different BRAS recordings across runs")
        runs[key] = sim
        raw = ref
    if not runs:
        raise ValueError("Need at least one Auralis run")
    if len(plots) != 2:
        raise ValueError("Need both CR2 plots")
    for path, pair in zip(plots, ("LS1-MP4", "LS2-MP5")):
        title, curves = read_plot(path, hz)
        i = PAIRS.index(pair)
        candidates = [metrics(x, curves["bras"]) for x in raw]
        if np.argmin(np.array(candidates)[:, 0]) != i or candidates[i][2] < .99:
            raise ValueError(f"Plotted measurement does not match {pair}")
        for name, result in zip(PAIRS, candidates):
            yield ["identity", "", "", name, pair, *result]
        for target, ref in [("plot", curves["bras"]), ("sofa", raw[i])]:
            yield ["treble", "", "", pair, target, *metrics(curves["treble"], ref)]
        for key, sim in sorted(runs.items()):
            yield [*key, pair, "plot", *metrics(sim[i], curves["bras"])]
            if title != pair:
                yield [*key, title, "title", *metrics(sim[PAIRS.index(title)], curves["bras"])]
    for key, sim in sorted(runs.items()):
        for pair, x, y in zip(PAIRS, sim, raw):
            yield [*key, pair, "sofa", *metrics(x, y)]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--quarter", action="store_true", help="use 0.25 Hz spacing")
    parser.add_argument("mp4", type=Path)
    parser.add_argument("mp5", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("runs", type=Path, nargs="+")
    args = parser.parse_args()
    rows = list(compare(args.runs, [args.mp4, args.mp5], args.quarter))
    with args.output.open("w") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["method", "layout", "resolution", "pair", "target",
                         "mae_db", "rmse_db", "correlation"])
        for row in rows:
            writer.writerow([*row[:5], *np.round(row[5:], 7)])
