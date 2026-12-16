"""Evaluate the RS5 screen with normal-incidence absorption and a moving mass sheet."""
import argparse
import csv
from hashlib import sha256
from pathlib import Path

import numpy as np

from benchmarks.bras.objects.rs5_array import (
    C, DURATION, DX, FC, FS, MICS, SOURCES, combine, filters, geometry, read_cone, setup,
)

from auralis.engine import fdtd, reflection
from auralis.engine.poromat import RHO0

MASS = 18.56
TABLE_HASH = "0fb6fb8d3365614d649c83e6435415a86ebf2208c0c75fec98cac25c877956c2"
NY, NZ = 96, 42
PATCHES = NY * NZ


def material(path):
    """Fit the discrete admittance from the BRAS normal-incidence tube measurements."""
    content = path.read_bytes().replace(b"\r\n", b"\n")
    if sha256(content.strip()).hexdigest() != TABLE_HASH:
        raise ValueError("Expected the BRAS MDF25mmB absorption table")
    hz, alpha, _ = np.loadtxt(path, delimiter=",")
    use = hz <= 1.5*FC
    r = np.sqrt(1-alpha[use])
    target = (1-r)/(1+r)
    dt = fdtd._LAMBDA4*DX/C
    with reflection.wall_closure("order4"):
        model = reflection.fit_admittance_complex(
            hz[use], target.astype(complex), l_max=.6/dt, dt=dt, lam=fdtd._LAMBDA4)
    if fdtd.wall_passivity(*model, dt)[0] < 0:
        raise ValueError("Non-passive panel fit")
    return model


def absorption_errors(path):
    """Return normal-incidence absorption RMS errors of the original and new wall models."""
    from auralis.engine.bands import CENTERS

    fitted = material(path)
    scene, _, _, _ = geometry("far", MICS[0])
    original = fdtd._fit_random_cached(scene.absorption[1], CENTERS, 1.5*FC)
    hz, alpha, _ = np.loadtxt(path, delimiter=",")
    use = hz <= 1.5*FC
    dt = fdtd._LAMBDA4*DX/C
    errors = []
    with reflection.wall_closure("order4"):
        for model in (original, fitted):
            r = reflection.wall_R_discrete(hz[use], *model, dt, fdtd._LAMBDA4)
            errors.append(np.sqrt(np.mean((1-abs(r)**2-alpha[use])**2)))
    return tuple(errors)


def faces(scene):
    """Return matched pairs of pressure probes beside the sheet and patch area in m²."""
    screen = scene.tri_verts[2:].reshape(-1, 3)
    lo, hi = screen.min(0), screen.max(0)
    dy, dz = (hi-lo)[1:] / [NY, NZ]
    y = lo[1] + (np.arange(NY)+.5)*dy
    z = lo[2] + (np.arange(NZ)+.5)*dz
    x = [lo[0]-DX, hi[0]+DX]
    probes = np.stack(np.meshgrid(x, y, z, indexing="ij"), axis=-1).reshape(-1, 3)
    return probes, dy*dz


def inputs(index, forward, material_path):
    """Use one fixed 2 m clearance domain for both propagation directions."""
    scene, src, receivers, options = geometry("far", MICS[index])
    scene.mat_gamma = [None, material(material_path)]
    if forward:
        _, src, receivers, settings = setup(SOURCES[index], "aligned")
        for key in ("src_axis", "src_first_order"):
            options[key] = settings[key]
    probes, area = faces(scene)
    return scene, np.array(src), np.vstack([receivers, probes]), options, area


def simulate(folder, index, material_path):
    """Capture the two face pressures in reciprocal and forward runs on the same GPU."""
    folder.mkdir(exist_ok=True, parents=True)
    # The indexed open-box solve supports the full set of surface probes.
    with fdtd.keep_grids():
        for forward in (False, True):
            scene, src, probes, options, area = inputs(index, forward, material_path)
            ir, info = fdtd.run_low_band(
                scene, src, probes, fs=FS, duration=DURATION, f_cross=FC,
                speed_of_sound=C, order=4, wall_order4=True, engine="gpu",
                conformal=True, conformal_aniso=True, max_cells=550_000_000, **options)
            print(info)
            if (info.engine != "gpu" or info.missing or info.f_cross != FC
                    or not np.isclose(info.dx, DX, rtol=0, atol=1e-12)
                    or not np.isfinite(ir).all() or not ir.any(axis=0).all()):
                raise ValueError("Expected all RS5 screen probes on the GPU")
            name = f"ls{SOURCES[index]}" if forward else f"mp{MICS[index]}"
            np.savez(folder / f"{name}.npz", ir=ir.T, src=src, probes=probes, area=area,
                     fs=FS, dx=info.dx, fc=FC, box=options["domain_box"],
                     pml=options["pml_cells"], gamma=np.hstack(scene.mat_gamma[1]),
                     pattern=options.get("src_first_order", []))


def load(folder, index, forward, material_path):
    """Check all coordinates and wall coefficients. Return traces and pressure jumps."""
    scene, src, probes, options, area = inputs(index, forward, material_path)
    name = f"ls{SOURCES[index]}" if forward else f"mp{MICS[index]}"
    with np.load(folder / f"{name}.npz", allow_pickle=False) as data:
        if (data["fs"] != FS or data["fc"] != FC or data["pml"] != options["pml_cells"]
                or not np.isclose(data["dx"], DX, rtol=0, atol=1e-12)):
            raise ValueError("Unexpected sheet simulation settings")
        for key, expected in (("src", src), ("probes", probes), ("area", area),
                              ("box", options["domain_box"]),
                              ("pattern", options.get("src_first_order", []))):
            np.testing.assert_array_equal(data[key], expected)
        np.testing.assert_allclose(data["gamma"], np.hstack(scene.mat_gamma[1]),
                                   rtol=1e-7, atol=1e-10)
        ir = data["ir"]
    if (ir.shape != (len(probes), round(DURATION*FS)) or not np.isfinite(ir).all()
            or not ir.any(axis=1).all()):
        raise ValueError("Invalid pressure traces")
    direct = ir[:-2*PATCHES].copy()
    front, back = np.split(ir[-2*PATCHES:], 2)
    return direct, front-back, area


def responses(forward, reverse, area, mass=MASS):
    """Integrate products of face jumps. Inputs are source by patch by time, mass in kg/m²."""
    if (forward.ndim != 3 or reverse.ndim != 3 or forward.shape[1:] != reverse.shape[1:]
            or forward.shape[1] != PATCHES or forward.shape[-1] == 0
            or not np.isfinite([area, mass]).all()
            or min(area, mass) <= 0):
        raise ValueError("Expected matched panel jumps, positive patch area and surface mass")
    n = forward.shape[-1]
    size = 1 << (2*n-2).bit_length()
    parity = np.indices((NY, NZ)).sum(axis=0).ravel() % 2
    total = np.zeros((2, len(forward), len(reverse), size//2+1), complex)
    for start in range(0, PATCHES, 64):
        sl = slice(start, start+64)
        a = np.fft.rfft(forward[:, sl], size)
        b = np.fft.rfft(reverse[:, sl], size)
        for group in range(2):
            pick = parity[sl] == group
            # The Green functions propagate in sequence, without complex conjugation.
            total[group] += np.einsum("spf,rpf->srf", a[:, pick], b[:, pick])
    signal = np.fft.irfft(total, size)[..., :2*n-1]
    return -RHO0 * (2*area) / (4*np.pi*mass) * signal


def radiation(x, mass=MASS):
    """Add the local plane-wave load on both faces by a bilinear first-order filter."""
    from scipy.signal import lfilter

    if not np.isfinite(mass) or mass <= 0:
        raise ValueError("Expected positive surface mass")
    factor = RHO0*C/(FS*mass)
    return lfilter([1., -1.], [1.+factor, factor-1.], x)


def taper(jump, src, probes):
    """Suppress pressure earlier than the shortest travel time, allowing 1 ms pre-onset."""
    points = probes[-2*PATCHES:].reshape(2, PATCHES, 3)
    start = np.linalg.norm(points-src, axis=-1).min(axis=0)/C
    time = np.arange(jump.shape[1])/FS
    ramp = np.clip((time[None, :] - start[:, None] + .003)/.002, 0., 1.)
    return (.5-.5*np.cos(np.pi*ramp))*jump


def pressures(folder, material_path, source):
    """Keep the original directivity for each baseline and a common sheet velocity estimate."""
    from benchmarks.bras.objects.rs_source import source_filter

    kernels, axis, _ = filters(*read_cone(source))
    apply = source_filter(axis, "measured")
    forward, reverse, incoming, outgoing = [], [], [], []
    for i in range(len(SOURCES)):
        field, jump, area = load(folder, i, True, material_path)
        forward.append(field)
        incoming.append(jump)
        field, jump, patch = load(folder, i, False, material_path)
        if patch != area:
            raise ValueError("Inconsistent patch area")
        reverse.append([combine(probes, kernels, axis) for probes in np.split(field, 3)])
        outgoing.append(jump)
    halves = responses(np.stack(incoming), np.stack(outgoing), area)
    # A finite bandwidth can produce weak signals before the geometric arrival.
    for direction, jumps in ((True, incoming), (False, outgoing)):
        for i, x in enumerate(jumps):
            _, src, probes, _, _ = inputs(i, direction, material_path)
            jumps[i] = taper(x, src, probes)
    tapered = responses(np.stack(incoming), np.stack(outgoing), area).mean(axis=0)
    result = {}
    for i, ls in enumerate(SOURCES):
        for j, mp in enumerate(MICS):
            base = {"forward": apply(forward[i][j]), **reverse[j][i]}
            even, odd = halves[:, i, j]
            full = (even+odd)/2
            n = len(base["forward"])
            for state, delta in (("opaque", np.zeros_like(full)), ("mass", full),
                                 ("loaded", radiation(full)), ("taper", tapered[i, j]),
                                 ("even", even), ("odd", odd)):
                contribution = apply(delta)[:n]
                for model in ("forward", "dipole", "magnitude", "complex"):
                    result[model+"_"+state, ls, mp] = base[model] + contribution
    return result


def calibration(runs, plots, scene):
    """Shift the horizontal origin and the pixels per 10 dB by one pixel in either direction."""
    from benchmarks.bras.objects.rs5_scores import F, PANELS, charts, edge, metrics, spectrum

    data = edge.load_sofa5(str(scene))
    scales = dict(PANELS.values())
    # Drop the last column for every shift so both neighbouring pixels exist.
    keep = np.flatnonzero(F >= 100)[:-1]
    for ls, j, black, green, _ in charts(plots):
        pair = f"LS{ls}-MP{MICS[j]}"
        level = scales[ls][j][1]
        sim = spectrum(runs["complex_mass", ls, MICS[j]], .025)[keep]
        sofa = spectrum(data[pair][2], .025)[keep]
        for offset in (-1, 0, 1):
            for change in (-1, 0, 1):
                scale = level/(level+change)
                model = green[keep+offset]*scale
                chart = black[keep+offset]*scale
                for name, target in (("plot", chart), ("sofa", sofa)):
                    r, db = metrics(sim, target)
                    t, tdb = metrics(model, target)
                    yield dict(pair=pair, reference=name, column_shift=offset,
                               scale_change=change, auralis_r=r, treble_r=t,
                               auralis_db=db, treble_db=tdb)


def compare(folder, material_path, source, plots, scene):
    """Score the same arrival windows, bands and pairs as the opaque screen study."""
    from benchmarks.bras.objects.rs5_scores import compare as score

    runs = pressures(folder, material_path, source)

    def receiver_set(folder, ls, mode):
        return [runs[mode, ls, mp] for mp in MICS]

    modes = sorted({key[0] for key in runs})
    rows = list(score(folder, plots, scene, modes=modes, pressure_loader=receiver_set))
    return rows, list(calibration(runs, plots, scene))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("material_path", type=Path)
    commands = parser.add_subparsers(dest="action", required=True)
    run = commands.add_parser("run")
    run.add_argument("index", type=int, choices=range(len(SOURCES)))
    score = commands.add_parser("score")
    for key in ("source", "plots", "scene"):
        score.add_argument(key, type=Path)
    args = parser.parse_args()
    if args.action == "run":
        simulate(args.folder, args.index, args.material_path)
        return
    old, new = absorption_errors(args.material_path)
    print(f"Normal-incidence absorption RMS error from {old:.6f} to {new:.6f}")
    scores, checks = compare(args.folder, args.material_path, args.source, args.plots, args.scene)
    for name, rows in (("rs5_sheet", scores), ("rs5_calibration", checks)):
        with (args.folder / f"{name}.csv").open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)


if __name__ == "__main__":
    main()
