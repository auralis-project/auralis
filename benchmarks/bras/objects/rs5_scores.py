"""Compare RS5 spectra on the logarithmic frequency grid of the published figures."""
import argparse
import csv
from hashlib import sha256
from pathlib import Path

import numpy as np

from benchmarks.bras.objects.rs5_curves import FC, FS, GRID, MICS, MODES, edge, setup

HASHES = {
    4: "eb926753c873d2c9f85bf1c3450d6ce6553861e55a47ef5c177495cb41bf5bb7",
    5: "b3b0ab35f6e715d3cd702087ec352197055769754284ef24288bf921e3ac8ca8",
    6: "ba9e4abda8d2c06fa2af4d45b06f937900d8c0074a748ee048976093309e059a",
}
# Source, then zero level and pixels per 10 dB from top to bottom.
PANELS = {
    4: (2, [(360.5, 141.4), (1175.5, 212.1), (1991.5, 212.1)]),
    5: (3, [(360.5, 141.4), (1196, 206), (2066, 188.8)]),
    6: (1, [(360.5, 141.4), (1175.5, 169.7), (1991.5, 169.5)]),
}
X = np.arange(680, 4850)
F = 125 * 2 ** ((X - 1578) / 853)


def read_lines(panel):
    """Return black and green stroke centres in pixels and a black visibility mask."""
    red, green, blue = panel.transpose(2, 0, 1)
    dark = red < 50
    colour = (red == 57) & (green == 189) & (blue == 157)
    if not colour.any(axis=0).all():
        raise ValueError("Missing simulation stroke")
    seen = dark.any(axis=0)
    if seen.mean() < .95:
        raise ValueError("Too many obscured measurement pixels")

    def centre(mask):
        return (mask.argmax(0) + len(mask) - 1 - mask[::-1].argmax(0)) / 2

    # The green line hides the black trace at crossings.
    measured = np.interp(np.arange(len(seen)), np.flatnonzero(seen), centre(dark)[seen])
    predicted = centre(colour)
    # A title or a tick inside the crop produces jumps at unrelated columns.
    if max(np.max(abs(np.diff(y))) for y in (measured, predicted)) > 70:
        raise ValueError("Discontinuous RS5 stroke, check panel bounds")
    return measured, predicted, seen


def charts(folder):
    """Map original figure columns to the two relative spectra in dB."""
    from PIL import Image

    for n, (source, scales) in PANELS.items():
        path = folder / f"fig{n}.png"
        if sha256(path.read_bytes()).hexdigest() != HASHES[n]:
            raise ValueError(f"Expected original RS5 figure {n}")
        rgb = np.asarray(Image.open(path).convert("RGB"))
        for j, (top, bottom) in enumerate(((350, 1050), (1130, 1900), (1950, 2670))):
            panel = rgb[top:bottom, 680:4850].copy()
            if j == 0:
                legend = slice(3600, None) if n == 5 else slice(None, 550)
                panel[385:, legend] = 255
            a, t, seen = read_lines(panel)
            zero, scale = scales[j]
            yield source, j, (zero-top-a)*10/scale, (zero-top-t)*10/scale, seen


def spectrum(x, window):
    """Return level in dB with a fixed end time or a gate relative to onset."""
    if window == "origin":
        grid = np.fft.rfftfreq(131072, 1/FS)
        tf = np.fft.rfft(x[:round(.025*FS)], 131072)
    else:
        grid, tf = edge.B.windowed_tf(x, FS, edge.B.direct_index(x, FS), t_win=window)
    return np.interp(F, grid, 20 * np.log10(np.maximum(abs(tf), 1e-15)))


def metrics(x, y):
    """Return shape correlation and RMS error in dB after removing the level offset."""
    if not np.all(np.isfinite([x, y])) or min(np.std(x), np.std(y)) == 0:
        raise ValueError("Expected finite spectra with nonzero variation")
    return np.corrcoef(x, y)[0, 1], np.std(x-y)


def load(folder, source, mode):
    """Check all three receiver positions and the wave settings before scoring."""
    _, src, mics, _ = setup(source, mode)
    with np.load(folder / f"{mode}-{source}.npz", allow_pickle=False) as data:
        if (data["fs"] != FS or data["fc"] != FC or str(data.get("mode")) != mode
                or data["source"] != source):
            raise ValueError("Unexpected RS5 configuration")
        np.testing.assert_array_equal(data["src"], src)
        np.testing.assert_array_equal(data["mics"], mics)
        if mode in GRID and ("dx" not in data or not np.isclose(
                data["dx"], edge.E_WALL / 2, rtol=0, atol=1e-12)):
            raise ValueError("Unexpected grid spacing")
        ir = data["ir"]
    if ir.shape != (round(.055*FS), 3) or not np.isfinite(ir).all() or not ir.any(0).all():
        raise ValueError("Invalid pressure")
    return ir.T


def compare(folder, plots, scene, *, modes=None, filter_ir=None, pressure_loader=load):
    """Score each microphone against the plotted measurement and the SOFA recording."""
    if modes is None:
        modes = MODES
    recordings = edge.load_sofa5(str(scene))
    for source, j, black, green, seen in charts(plots):
        pair = f"LS{source}-MP{MICS[j]}"
        src, mic, raw, fs = recordings[pair]
        _, expected, mics, _ = setup(source, "reference")
        np.testing.assert_allclose(src, expected, atol=1e-6)
        np.testing.assert_allclose(mic, mics[j], atol=1e-6)
        if fs != FS:
            raise ValueError("Unexpected SOFA sample rate")
        for mode in modes:
            ir = pressure_loader(folder, source, mode)[j]
            if filter_ir is not None:
                ir = filter_ir(ir)
            for window in ("origin", .025, .030):
                sim = spectrum(ir, window)
                sofa = spectrum(raw, window)
                for name, mask in (("chamber", F >= 100), ("all", F > 0),
                                   ("resolved", (F >= 100) & seen),
                                   ("benchmark", (F >= 160) & (F <= 1500))):
                    gap_r, gap_db = metrics(black[mask], sofa[mask])
                    for ref, target in (("plot", black), ("sofa", sofa)):
                        r, rms = metrics(sim[mask], target[mask])
                        t, trms = metrics(green[mask], target[mask])
                        yield dict(pair=pair, mode=mode, window=window, band=name,
                                   reference=ref, count=int(mask.sum()), auralis_r=r,
                                   treble_r=t, auralis_db=rms, treble_db=trms,
                                   plot_sofa_r=gap_r, plot_sofa_db=gap_db)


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
