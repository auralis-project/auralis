"""Compare RS1 spectra and check the differences in the unlabelled plots."""
import argparse
import csv
from hashlib import sha256
from pathlib import Path
import warnings

import numpy as np

from benchmarks.bras.objects.rs1_polar import predictions, read_polar
from benchmarks.bras.objects.rs1_scores import BAND, FS, GRID, bench, chart, spectrum

HASHES = {
    3: "8f93869c9810527857f223550a26583e0cf1534852dce879d27a6b0aef095909",
    4: "24c2bfd5532e8d88c592089b990eec299f63fb369d75b71cf86d074b18c28962",
    5: "9a84366c30b1ac88acad18735017eebd0d61d62182ea27dd9605299833cf06c0",
    7: "851986299107c82d0f97e7e52503b02b3add9390abf19f87d4ae39fe76915efe",
    8: "c6de1a0bcad9f2c212244742a3f7723d455d4cf4879a27448fb6291d296ef0ff",
    9: "40054c0240d4bf24c70af2362a44222e64e81c8b7ef35f10c4ed095172ff712a",
}

# The plot titles and captions disagree for Figures 5 and 8c. Check titles against SOFA.
# Each box gives y at +5 and -40 dB and the top of the legend, in pixels.
SINGLE = (366.65, 464.5, 230, (42.5, 233.25, 176))
PANELS = (
    ("3", "Rigid", "LS2-MP4", *SINGLE),
    ("4", "Absorbing", "LS2-MP1", *SINGLE),
    ("5", "Diffuse", "LS2-MP4", *SINGLE),
    ("7a", "Rigid", "LS1-MP1", 526.5, 675.75, 271, (75.75, 271.25, 204)),
    ("7b", "Rigid", "LS2-MP1", 526.5, 675.75, 271, (369.25, 564.75, 497)),
    ("7c", "Rigid", "LS3-MP1", 526.5, 675.75, 271, (661.5, 857.25, 789)),
    ("8a", "Absorbing", "LS2-MP1", 490, 629, 252, (70.5, 252.5, 190)),
    ("8b", "Absorbing", "LS2-MP2", 490, 629, 252, (343.5, 525.5, 462)),
    ("8c", "Absorbing", "LS2-MP3", 490, 629, 252, (615.5, 797.5, 734)),
    ("9a", "Diffuse", "LS1-MP1", 486.5, 624.5, 252, (70, 250.75, 188)),
    ("9b", "Diffuse", "LS1-MP2", 486.5, 624.5, 252, (341.25, 522, 458)),
    ("9c", "Diffuse", "LS1-MP3", 486.5, 624.5, 252, (611.25, 792, 728)),
)


def strokes(rgb, x1, x2, right, box):
    """Read blue and black levels in dB. Mark bins with separately visible strokes."""
    top, bottom, legend = box
    x = np.arange(int(np.floor(x1 + np.log2(.16)*(x2-x1))), int(np.ceil(x2))+1)
    # Both borders carry ticks. Including even the short ticks biases the black curve.
    y = np.arange(int(top)+9, int(bottom)-8)
    r, g, b = rgb[y[:, None], x].astype(float).transpose(2, 0, 1)
    hidden = (y[:, None] >= legend) & (x <= right)
    colour = np.clip((b-r-24)/90, 0, 1)
    colour[hidden] = 0
    valid = colour.sum(0) > 0
    if valid.mean() < .95:
        raise ValueError("Missing blue stroke")
    centre = np.interp(x, x[valid], (y @ colour[:, valid])/colour[:, valid].sum(0))
    # Blue ink removes about two thirds of white luminance. Subtract that contribution.
    ink = 1 - (.3*r + .59*g + .11*b)/255 - .66*np.clip((b-r)/189, 0, 1)
    ink[hidden | (ink < .24)] = 0
    known = ink.sum(0) > .38
    if not valid.all() or not known.all():
        warnings.warn(f"Interpolating {(~valid).sum()} hidden blue columns and using the "
                      f"blue centre for {(~known).sum()} unresolved black columns", stacklevel=2)
    black = centre.copy()
    black[known] = (y @ ink[:, known])/ink[:, known].sum(0)
    resolved = known & valid & (abs(black-centre) > 1.5)
    if resolved.mean() < .1:
        raise ValueError("Too few distinct strokes")
    f = 1000 * 2 ** ((x-x1)/(x2-x1))

    def level(z):
        return np.interp(GRID, f, 5 - 45*(z-top)/(bottom-top))

    return level(centre), level(black), np.interp(GRID, f, resolved.astype(float)) > .999


def panels(folder):
    """Return all twelve panels, including the repeated absorber plot."""
    from PIL import Image

    images = {}
    for number, digest in HASHES.items():
        path = folder / f"fig{number}.jpg"
        if sha256(path.read_bytes()).hexdigest() != digest:
            raise ValueError(f"Expected original {path.name}")
        with Image.open(path) as image:
            images[number] = np.asarray(image.convert("RGB"))
    return {label: strokes(images[int(label[0])], *axes) for label, _, _, *axes in PANELS}


def identify(blue, recordings, pair):
    """Compare the blue curve to every microphone and speaker before using simulations."""
    results = {}
    for window in ("origin", "arrival", "full"):
        scores = {}
        for candidate, (_, _, ir, fs) in recordings.items():
            if fs != FS:
                raise ValueError("Unexpected SOFA sample rate")
            if window == "full":
                ref = 20 * np.log10(abs(np.fft.rfft(ir, 1 << 17)[BAND]) + 1e-15)
            else:
                ref = spectrum(ir, window)
            scores[candidate] = bench.pearson(blue, ref)
        if max(scores, key=scores.get) != pair:
            raise ValueError(f"Plot title disagrees with SOFA for {pair} using {window}")
        results[window] = scores
    return results


def metrics(levels, target, mask):
    """Return correlation and centred RMS in dB, with one common offset for both tiers."""
    error = (levels-target)[mask]
    centred = error - np.mean(error)
    low = GRID[mask] < 700

    def rms(values):
        return np.sqrt(np.mean(values**2)) if values.size else None

    return (bench.pearson(levels[mask], target[mask]), np.std(error),
            rms(centred[low]), rms(centred[~low]))


def panel_scores(plots, records, runs):
    """Compare each response against the blue trace and the same-window recording."""
    for label, state, pair, *_ in PANELS:
        blue, black, resolved = plots[label]
        scores = identify(blue, records[state], pair)
        for window, models in runs[state, pair].items():
            sofa = spectrum(records[state][pair][2], window)
            ranking = scores[window]
            runner = max(ranking.keys() - {pair}, key=ranking.get)
            for subset, mask in (("all", np.ones(len(GRID), bool)), ("resolved", resolved)):
                for name, target in (("plot", blue), ("sofa", sofa)):
                    tr, td, tl, th = metrics(black, target, mask)
                    for model, sim in models.items():
                        ar, ad, al, ah = metrics(sim, target, mask)
                        yield dict(figure=label, state=state, pair=pair, window=window,
                                   subset=subset, count=int(mask.sum()), reference=name,
                                   model=model, auralis_r=ar, treble_r=tr, auralis_db=ad,
                                   treble_db=td, auralis_low_db=al, treble_low_db=tl,
                                   auralis_high_db=ah, treble_high_db=th,
                                   plot_sofa_r=ranking[pair], runner_up=runner,
                                   runner_up_r=ranking[runner], full_r=scores["full"][pair])


def pair_scores(folder, records, runs):
    """Score paired differences on every shared position and the Figures 3 and 4 hypothesis."""
    for state in ("Absorbing", "Diffuse"):
        blue = chart(folder, state)
        pairs = [(p, p) for p in sorted(records["Rigid"].keys() & records[state].keys())]
        if state == "Absorbing":
            pairs.append(("LS2-MP4", "LS2-MP1"))
        for a, b in pairs:
            first, second = records["Rigid"][a][2], records[state][b][2]
            hint = bench.direct_index(first, FS) if a == b else None
            for window, rigid in runs["Rigid", a].items():
                ref = spectrum(first, window) - spectrum(second, window, hint)
                for model, pressure in runs[state, b][window].items():
                    diff = rigid[model] - pressure
                    yield dict(state=state, rigid_pair=a, other_pair=b, window=window,
                               model=model, auralis_sofa_r=bench.pearson(diff, ref),
                               rms_db=np.sqrt(np.mean((diff-ref)**2)),
                               plot_sofa_r=bench.pearson(blue, ref),
                               auralis_plot_r=bench.pearson(diff, blue))


def attribution(folder, images):
    """Check all published rigid minus treated combinations against the two blue differences."""
    for state in ("Absorbing", "Diffuse"):
        blue = chart(folder, state)
        for a, first, pair, *_ in PANELS:
            if first != "Rigid":
                continue
            for b, second, other, *_ in PANELS:
                if second != state:
                    continue
                delta = images[a][0] - images[b][0]
                yield dict(state=state, rigid_figure=a, other_figure=b, rigid_pair=pair,
                           other_pair=other, correlation=bench.pearson(blue, delta),
                           centred_db=np.std(blue-delta))


def compare(folder, plots, scene, source, full=None):
    """Return the labelled panel and paired difference scores, with no simulation fitting."""
    polar = read_polar(source)
    images = panels(plots)
    records, runs = {}, {}
    for state in ("Rigid", "Absorbing", "Diffuse"):
        records[state] = bench.fix_scene1_positions(bench.load_sofa(scene, state), state)
        for pair, record in records[state].items():
            runs[state, pair] = dict(predictions(folder, pair, state, record, polar))
    if full is not None:
        for _, surface, pair, *_ in PANELS:
            if surface != "Diffuse":
                continue
            for state in ("Rigid", "Diffuse"):
                filename = f"{state}_{pair}.npz"
                if (folder / filename).samefile(full / filename):
                    raise ValueError(f"Expected a separate full domain run for {filename}")
                record = records[state][pair]
                for window, models in predictions(full, pair, state, record, polar):
                    for name, value in models.items():
                        runs[state, pair][window]["full_" + name] = value
    return (list(panel_scores(images, records, runs)), list(pair_scores(plots, records, runs)),
            list(attribution(plots, images)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("folder", "plots", "scene", "source", "output"):
        parser.add_argument(key, type=Path)
    parser.add_argument("--full", type=Path, help="Additional full-width diffuser runs")
    args = parser.parse_args()
    tables = compare(args.folder, args.plots, args.scene, args.source, args.full)
    args.output.mkdir(parents=True, exist_ok=True)
    names = ("rs1_panels.csv", "rs1_pairs.csv", "rs1_attribution.csv")
    for name, rows in zip(names, tables):
        with (args.output / name).open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
