"""Evaluate the RS1 direct and reflected paths with the measured vertical source responses."""
from contextlib import ExitStack
from hashlib import sha256
from pathlib import Path
from zipfile import ZipFile

import numpy as np

from benchmarks.bras.objects.rs1_scores import BAND, GRID, bench, tiers, transfer
from benchmarks.bras.objects.rs_source import IR_NAME

POLAR_HASH = "e45d9c953a471f6b00b13cbf351f78be55a193c9178d67ab860e295987ad899c"


def read_polar(path):
    """Read the BRAS front pole IRs up to 61 degrees either side of the axis at 44.1 kHz."""
    with ExitStack() as stack:
        if path.suffix.lower() == ".zip":
            archive = stack.enter_context(ZipFile(path))
            names = [name for name in archive.namelist() if Path(name).name == IR_NAME]
            if len(names) != 1:
                raise ValueError(f"Expected one {IR_NAME}")
            stream = stack.enter_context(archive.open(names[0]))
        else:
            stream = stack.enter_context(path.open("rb"))
        rows = []
        for row in stream:
            if row.startswith((b"P000T", b"P180T")) and int(row[5:8]) <= 61:
                rows.append(row.rstrip(b"\r\n"))
                if len(rows) == 123:
                    break
    if sha256(b"\n".join(rows)).hexdigest() != POLAR_HASH:
        raise ValueError("Expected the BRAS Genelec vertical impulse responses")
    polar = {}
    for row in rows:
        angle = int(row[5:8]) * (-1 if row.startswith(b"P180") else 1)
        polar[angle] = np.fromstring(row[9:].decode("ascii"), sep=",")
    return polar


def pattern(polar, angle):
    """Interpolate complex pressure at a signed elevation in degrees above the speaker axis."""
    lo, hi = int(np.floor(angle)), int(np.ceil(angle))
    if lo not in polar or hi not in polar:
        raise ValueError("Angle outside the source data")
    h = polar[lo] + (angle-lo) * (polar[hi]-polar[lo])
    return np.fft.rfft(h, 1 << 17)[BAND]


def components(src, mic, state, pair, polar):
    """Return free-field pressure and source weights for two directions in the vertical plane."""
    if abs(src[1]-mic[1]) > 1e-6 or mic[0] <= src[0]:
        raise ValueError("Expected a receiver in the forward vertical plane")
    woofer = bench.scene1_source_point(src, pair, bench.GENELEC_WOOFER_DZ)
    tilt = bench.SCENE1_LS_ELEV_DEG[int(pair[2])]
    image = mic.copy()
    image[2] = 2 * bench.SCENE1_LIFT[state.lower()] - mic[2]
    k = 2 * np.pi * GRID / bench.C_SCENE1

    def path(origin, target):
        distance = np.linalg.norm(target-origin)
        return np.exp(-1j*k*distance) / distance

    def response(target):
        x, _, z = target - src
        angle = np.degrees(np.arctan2(z, x)) - tilt
        return pattern(polar, angle)

    # The measured phase refers to the BRAS point. Remove the woofer offset once
    # when replacing propagation by that of the measured source.
    direct = path(woofer, mic)
    scattered_ratio = path(src, image) / path(woofer, image)
    return (direct, path(src, mic), scattered_ratio, response(mic), response(image),
            pattern(polar, 0))


def models(pressure, paths):
    """Return levels in dB. Approximate the scattered field by the specular departure angle."""
    direct, nominal, ratio, front, bounce, axis = paths
    scattered = pressure - direct
    magnitude = abs(front)*direct + abs(bounce)*scattered
    complex_field = front*nominal + bounce*ratio*scattered
    fields = {
        "flat": pressure,
        "axial": pressure*axis,
        "magnitude": magnitude,
        "relative": magnitude/abs(axis),
        "complex": complex_field,
        "complex_relative": complex_field/axis,
        "direct_only": front*nominal/axis + scattered,
    }
    return {name: 20*np.log10(abs(value) + 1e-15) for name, value in fields.items()}


def predictions(folder, pair, state, record, polar):
    """Combine the two FDTD tiers before applying any source weights to the gated fields."""
    paths = components(*record[:2], state, pair, polar)
    signals = list(tiers(folder, state, pair, record))
    for window in ("origin", "arrival"):
        pressure = np.empty_like(GRID, dtype=complex)
        for ir, mask in signals:
            pressure[mask] = transfer(ir, window)[mask]
        yield window, models(pressure, paths)
