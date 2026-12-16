"""Check the effect of the measured Genelec response on RS5, RS6 and RS7 spectra."""
import argparse
import csv
from hashlib import sha256
from pathlib import Path
from zipfile import ZipFile

import numpy as np

ROW_HASH = "9e13c97f7d4a1427688abb7581e94d381c43957e5eab769d49015e2bc32af26d"
IR_NAME = "Genelec8020c_1x1_64442_IR_front_pole.csv"
FS = 44100
MODES = {
    "RS5": ("chamber", "aligned", "shifted"),
    "RS6": ("wide", "wide_direct", "wide_aligned", "wide_shifted", "wide_chamber", "wide_far",
            "wide_far_chamber", "wide_chamber_omni", "wide_far_chamber_aligned",
            "wide_far_chamber_shifted", "wide_outer_chamber"),
    "RS7": ("pitch", "shift"),
}


def read_response(path):
    """Read the frontal 4096 samples from the original BRAS ZIP or its IR CSV."""
    if path.suffix.lower() == ".zip":
        with ZipFile(path) as archive:
            names = [name for name in archive.namelist() if Path(name).name == IR_NAME]
            if len(names) != 1:
                raise ValueError(f"Expected one {IR_NAME}")
            with archive.open(names[0]) as stream:
                row = stream.readline(65536)
    else:
        with path.open("rb") as stream:
            row = stream.readline(65536)
    row = row.rstrip(b"\r\n")
    if sha256(row).hexdigest() != ROW_HASH:
        raise ValueError("Expected the original BRAS Genelec P000T000 impulse response")
    return np.fromstring(row.split(b",", 1)[1].decode("ascii"), sep=",")


def source_filter(response, phase):
    """Make a linear convolution filter. Keep the simulation time origin and duration."""
    if not np.isfinite(response).all() or not np.any(response):
        raise ValueError("Invalid source response")
    kernel = response / np.max(np.abs(response))
    if phase == "measured":
        offset = int(np.argmax(np.abs(kernel)))
    elif phase == "zero":
        # Retain the same DFT magnitudes and centre the even impulse about zero lag.
        kernel = np.fft.fftshift(np.fft.irfft(abs(np.fft.rfft(kernel)), n=len(kernel)))
        offset = len(kernel) // 2
    else:
        raise ValueError("Unknown source phase")

    def apply(pressure):
        return np.convolve(pressure, kernel)[offset:offset+len(pressure)]

    return apply


def compare(response, inputs):
    """Score only the simulated signals through the loudspeaker, before time gating."""
    from benchmarks.bras.objects import rs5_scores
    from benchmarks.bras.objects import rs6_scores
    from benchmarks.bras.objects import rs7_scores

    for name, module in (("RS5", rs5_scores), ("RS6", rs6_scores), ("RS7", rs7_scores)):
        if module.FS != FS:
            raise ValueError("Expected 44.1 kHz pressure")
        for phase in ("measured", "zero"):
            apply = source_filter(response, phase)
            for row in module.compare(*inputs[name], modes=MODES[name], filter_ir=apply):
                yield dict(scene=name, phase=phase, **row)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("response", type=Path, help="BRAS Genelec ZIP or frontal IR CSV")
    parser.add_argument("output", type=Path)
    for name in MODES:
        parser.add_argument("--" + name.lower(), type=Path, nargs=3, required=True,
                            metavar=("RUNS", "PLOTS", "SCENE"), dest=name)
    args = parser.parse_args()
    inputs = {name: getattr(args, name) for name in MODES}
    rows = list(compare(read_response(args.response), inputs))
    keys = list(dict.fromkeys(key for row in rows for key in row))
    with args.output.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=keys, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
