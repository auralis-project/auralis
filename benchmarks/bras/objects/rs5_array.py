"""Evaluate three-dimensional Genelec radiation with reciprocal RS5 wave probes."""
import argparse
from contextlib import ExitStack
import csv
from hashlib import sha256
from itertools import product
from pathlib import Path
from zipfile import ZipFile

import numpy as np

from benchmarks.bras.objects.rs5_curves import FC, FS, GRID, MICS, edge, run_low_band, setup
from benchmarks.bras.objects.rs_source import IR_NAME

CONE_HASH = "90be837f7cdd25d8efe64286859a848794200f588aed805030d2bc2dfa3f3250"
N = 4096
FREQ = np.fft.rfftfreq(N, 1 / FS)
MODELS = ("omni", "dipole", "magnitude", "complex")
DOMAINS = GRID + ("far",)
C = edge.C_SCENE5
DX = edge.E_WALL / 2
DURATION = .055
SOURCES = (1, 2, 3)
WOOFER = np.array([0., 0., edge.GENELEC_WOOFER_DZ])
LATTICE = list(product((-.12, -.06, 0.), (-.06, 0., .06), (-.09, 0., .09)))
OFFSETS = np.vstack([WOOFER, LATTICE])
DIPOLE = WOOFER + np.array([[DX, 0., 0.], [-DX, 0., 0.]])


def geometry(mode, mp):
    """Return a reciprocal source and probes for all three speaker positions in metres."""
    if mode not in DOMAINS or mp not in MICS:
        raise ValueError("Unexpected grid or microphone")
    scene, _, mics, options = setup(1, "aligned" if mode == "far" else mode)
    if mode == "far":
        # Extend the floor and the box by 80 cells on each side, preserving the grid phase.
        for axis in (0, 1):
            floor = scene.tri_verts[:2, :, axis]
            floor += np.where(floor == floor.min(), -1., 1.)
            options["domain_box"][0][axis] -= 1.
            options["domain_box"][1][axis] += 1.
    options.pop("src_axis")
    options.pop("src_first_order")
    points = []
    for source in SOURCES:
        _, ref, _, _ = setup(source, "reference")
        points.extend(ref + np.vstack([OFFSETS, DIPOLE]))
    return scene, np.array(mics[MICS.index(mp)]), np.array(points), options


def simulate(folder, mode, mp):
    """Compute one common 55 ms wave field per microphone and grid on a GPU."""
    scene, src, probes, options = geometry(mode, mp)
    ir, info = run_low_band(scene, src, probes, fs=FS, duration=DURATION, f_cross=FC,
                            speed_of_sound=C, order=4, engine="gpu", conformal=True,
                            conformal_aniso=True, max_cells=550_000_000, **options)
    print(info)
    if (info.engine != "gpu" or info.missing or info.f_cross != FC
            or not np.isclose(info.dx, DX, rtol=0, atol=1e-12)
            or not np.isfinite(ir).all() or not ir.any(axis=0).all()):
        raise ValueError("Expected finite GPU wave responses at all probes")
    folder.mkdir(exist_ok=True, parents=True)
    np.savez(folder / f"array-{mode}-{mp}.npz", ir=ir, src=src, probes=probes, mp=mp,
             fs=FS, dx=info.dx, fc=FC, mode=mode, box=options["domain_box"],
             pml=options["pml_cells"])


def load(folder, mode, mp):
    """Check all coordinates, the grid and the duration before returning probe pressures."""
    _, src, probes, options = geometry(mode, mp)
    with np.load(folder / f"array-{mode}-{mp}.npz", allow_pickle=False) as data:
        if (str(data["mode"]) != mode or data["fs"] != FS or data["fc"] != FC
                or data["mp"] != mp or data["pml"] != options["pml_cells"]
                or not np.isclose(data["dx"], DX, rtol=0, atol=1e-12)):
            raise ValueError("Unexpected RS5 array settings")
        for key, expected in (("src", src), ("probes", probes), ("box", options["domain_box"])):
            np.testing.assert_array_equal(data[key], expected)
        ir = data["ir"]
    if (ir.shape != (round(DURATION*FS), len(probes)) or not np.isfinite(ir).all()
            or not ir.any(axis=0).all()):
        raise ValueError("Invalid probe responses")
    return dict(zip(SOURCES, np.split(ir.T, len(SOURCES))))


def read_cone(path):
    """Read the BRAS speaker IRs over the forward 60 degree cone at 44.1 kHz."""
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
        angles = []
        for row in stream:
            phi, theta = int(row[1:4]), int(row[5:8])
            if theta > 60:
                break
            if phi % 15 == 0 and theta % 3 == 0:
                rows.append(row.rstrip(b"\r\n"))
                angles.append((phi, theta))
                if len(rows) == 481:
                    break
    if sha256(b"\n".join(rows)).hexdigest() != CONE_HASH:
        raise ValueError("Expected the original BRAS Genelec cone")
    ir = np.stack([np.fromstring(row[9:].decode("ascii"), sep=",") for row in rows])
    return np.array(angles), ir


def directions(angles):
    """Unit vectors for front-pole angles in degrees, with phi zero pointing up."""
    phi, theta = np.deg2rad(angles).T
    return np.column_stack([np.cos(theta), np.sin(theta)*np.sin(phi),
                            np.sin(theta)*np.cos(phi)])


def propagation(unit, freq):
    """Complex spherical pressure ratios at the 2 m measurement radius."""
    radius = 2.
    distance = np.linalg.norm(radius*unit[:, None] - OFFSETS, axis=2)
    k = (2*np.pi/C) * freq[:, None, None]
    return (radius/distance) * np.exp(-1j*k*(distance-radius))


def solve(unit, train, freq, relative):
    """Fit the speaker on alternating rings. Return weights and errors on unused rings."""
    if not train.any() or train.all() or relative.shape != (len(freq), len(unit)):
        raise ValueError("Expected both fitting and validation angles")
    h = propagation(unit, freq)
    woofer = h[:, :, 0]
    target = np.stack([abs(relative)*woofer/abs(woofer), relative], axis=2)
    prior = np.zeros((1, len(OFFSETS), 1))
    prior[:, 0] = 1.
    ridge = .01**2 * train.sum() * np.eye(len(OFFSETS))
    a = h[:, train]
    adj = a.conj().transpose(0, 2, 1)
    w = prior + np.linalg.solve(adj @ a + ridge, adj @ (target[:, train] - a @ prior))
    error = (h @ w - target)[:, ~train]
    return w, np.sqrt(np.mean(abs(error)**2, axis=1))


def filters(angles, ir):
    """Return relative filters, axial pressure and errors on unused directions."""
    from auralis.engine.fdtd import _first_order_filters

    if (ir.shape != (len(angles), N) or not np.isfinite(ir).all()
            or np.any(angles[0] != 0) or not ir[0].any()):
        raise ValueError("Expected an on-axis impulse followed by the angular samples")
    unit = directions(angles)
    train = angles[:, 1] % 6 == 0
    data = np.fft.rfft(ir, axis=1).T
    axis = data[:, :1]
    direct = np.argmax(abs(ir[0]))
    model = np.zeros((len(FREQ), len(OFFSETS)+2, len(MODELS)), complex)
    model[:, 0] = 1.
    bands = setup(1, "aligned")[3]["src_first_order"]
    a, b, inv = _first_order_filters(FREQ, bands, 2*DX, C)
    model[:, 0, 1] = a
    model[:, -2, 1] = b*inv
    model[:, -1, 1] = -b*inv
    # Taper to the axial woofer outside the propagation band.
    high = 1.5*FC
    bins = np.flatnonzero((FREQ >= 20) & (FREQ < 2*FC))
    if np.any(abs(axis[bins]) < 1e-12):
        raise ValueError("Zero reference in speaker data")
    checks = []
    for i in range(0, len(bins), 32):
        idx = bins[i:i+32]
        w, error = solve(unit, train, FREQ[idx], data[idx]/axis[idx])
        checks.extend(zip(FREQ[idx], *error.T))
        fade = np.clip((2*FC-FREQ[idx]) / (2*FC-high), 0., 1.)[:, None, None]
        model[idx, :-2, 2:] += fade * (w - model[idx, :-2, 2:])
    # Keep the axial IR separate to avoid wrapping its late tail before the onset.
    kernels = np.fft.fftshift(np.fft.irfft(model, n=N, axis=0), axes=0)
    return kernels, ir[0]/abs(ir[0, direct]), checks


def combine(pressure, kernels, axial):
    """Apply the filters by linear convolution before finding the broadband onset."""
    size = 1 << (N + len(axial) + pressure.shape[1] - 3).bit_length()
    field = np.fft.rfft(pressure, size, axis=1).T
    weights = np.fft.rfft(kernels, size, axis=0)
    spectrum = np.einsum("fi,fij->jf", field, weights) * np.fft.rfft(axial, size)
    ir = np.fft.irfft(spectrum, n=size, axis=1)
    start = N//2 + np.argmax(abs(axial))
    return dict(zip(MODELS, ir[:, start:start+pressure.shape[1]]))


def compare(folder, plots, scene, source, grids=DOMAINS):
    """Compare every array and the first-order controls using the original RS5 masks."""
    from benchmarks.bras.objects.rs5_scores import compare as score

    kernels, axial, checks = filters(*read_cone(source))
    runs = {}
    for grid in grids:
        for mp in MICS:
            for ls, pressure in load(folder, grid, mp).items():
                for model, ir in combine(pressure, kernels, axial).items():
                    runs[grid, model, ls, mp] = ir

    def responses(folder, ls, mode):
        grid, model = mode.split("_")
        return [runs[grid, model, ls, mp] for mp in MICS]

    modes = [f"{grid}_{model}" for grid in grids for model in MODELS]
    rows = list(score(folder, plots, scene, modes=modes, pressure_loader=responses))
    return rows, checks


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    commands = parser.add_subparsers(dest="action", required=True)
    run = commands.add_parser("run")
    run.add_argument("mode", choices=DOMAINS)
    run.add_argument("mp", type=int, choices=MICS)
    score = commands.add_parser("score")
    for key in ("plots", "scene", "source"):
        score.add_argument(key, type=Path)
    args = parser.parse_args()
    if args.action == "run":
        simulate(args.folder, args.mode, args.mp)
        return
    rows, checks = compare(args.folder, args.plots, args.scene, args.source)
    with (args.folder / "rs5_array.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    with (args.folder / "rs5_pattern.csv").open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["hz", "magnitude_rms", "complex_rms"])
        writer.writerows(checks)


if __name__ == "__main__":
    main()
