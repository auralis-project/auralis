"""Check RS1 scattering with reciprocal wave probes along each tilted loudspeaker."""
import argparse
import csv
from pathlib import Path

import numpy as np

from benchmarks.bras.objects.rs1_scores import FS, GRID, bench, spectrum, transfer
from benchmarks.bras.objects.rs1_polar import components, models, pattern, read_polar
from benchmarks.bras.objects.rs1_panels import pair_scores, panel_scores, panels
from benchmarks.bras.objects.rs1_polar import predictions as original
from BRAS.RS6.rs6_diffraction_object import MDF_AB, MDF_FB

MODES = ("short", "clear", "tube", "shift", "rigid", "rigid_shift", "absorbing", "absorbing_shift")
C = bench.C_SCENE1
DX = .121 / 12
FC = 2500
DURATION = .045
OFFSETS = np.arange(-4, 5) * .03
WOOFER = bench.GENELEC_WOOFER_DZ


def surface(mode):
    """Return the floor for a grid experiment."""
    if mode.startswith("rigid"):
        return "Rigid"
    if mode.startswith("absorbing"):
        return "Absorbing"
    return "Diffuse"


def setup(mode):
    """Build the floor with twelve cells per pitch and a common grid for all pairs."""
    if mode not in MODES:
        raise ValueError("Unknown RS1 domain")
    # Keep the lateral extent fixed when adding clearance above the highest probe.
    left = 3.505 - 190*DX
    if mode.endswith("shift"):
        left -= DX/2
    top = 2.838 + .12 + 6*DX
    pml = 14
    if mode != "short":
        top += C/160
        pml = int(np.ceil(C/(4*160*DX)))
    box = ([left, .465, 0.], [9.398, 5.505, top])
    # The rigid floor continues through the absorbing layer.
    scene = bench.scene01(surface(mode), (0., 11., -.3, 6.27), diffuse_full=True)
    if mode in ("tube", "shift"):
        scene.mat_alpha_full = [None, (MDF_FB, MDF_AB)]
    return scene, box, pml


def probes(records, mp):
    """Return pairs, a reciprocal source at the microphone and the probe locations in metres."""
    pairs = sorted(pair for pair in records if pair.endswith(f"-MP{mp}"))
    if not pairs:
        raise ValueError("Missing RS1 microphone")
    source = records[pairs[0]][1]
    points = []
    for pair in pairs:
        src, mic, _, fs = records[pair]
        np.testing.assert_array_equal(mic, source)
        if fs != FS:
            raise ValueError("Unexpected SOFA sample rate")
        for dz in [WOOFER, *OFFSETS]:
            points.append(bench.scene1_source_point(src, pair, dz))
    return pairs, source, np.array(points)


def solve(scene, box, pml, source, points):
    """Return all wave traces in the given open box on the same GPU grid."""
    ir, info = bench.run_low_band(
        scene, source, points, fs=FS, duration=DURATION, f_cross=FC, speed_of_sound=C,
        ppw=C/(1.5*FC*DX), engine="gpu", order=4, max_cells=550_000_000,
        conformal=True, conformal_aniso=True, domain_box=box, pml_cells=pml)
    print(info)
    if (info.engine != "gpu" or info.missing or not np.isclose(info.dx, DX)
            or not np.isfinite(ir).all() or not ir.any(axis=0).all()):
        raise ValueError("Expected finite GPU wave responses at all probes")
    return ir


def simulate(folder, mode, mp, records):
    """Simulate all speaker probes for one microphone in one GPU wave solve."""
    scene, box, pml = setup(mode)
    pairs, source, points = probes(records, mp)
    ir = solve(scene, box, pml, source, points)
    folder.mkdir(exist_ok=True, parents=True)
    np.savez(folder / f"{mode}-{mp}.npz", ir=ir, pairs=pairs, src=source, probes=points,
             fs=FS, dx=DX, fc=FC, mode=mode, box=box, pml=pml)


def recordings(scene, state):
    """Load RS1 microphone and source locations with the documented heights."""
    return bench.fix_scene1_positions(bench.load_sofa(scene, state), state)


def load(folder, mode, mp, records):
    """Check all coordinates, the grid and the duration before returning probe pressures."""
    pairs, source, points = probes(records, mp)
    _, box, pml = setup(mode)
    with np.load(folder / f"{mode}-{mp}.npz", allow_pickle=False) as data:
        if (str(data["mode"]) != mode or data["fs"] != FS or data["fc"] != FC
                or data["pml"] != pml or not np.isclose(data["dx"], DX, rtol=0, atol=1e-12)):
            raise ValueError("Unexpected RS1 simulation settings")
        for key, expected in (("src", source), ("pairs", pairs), ("probes", points),
                              ("box", box)):
            np.testing.assert_array_equal(data[key], expected)
        ir = data["ir"]
    if (ir.shape != (round(DURATION*FS), len(points))
            or not np.isfinite(ir).all() or not ir.any(axis=0).all()):
        raise ValueError("Invalid probe responses")
    return dict(zip(pairs, np.split(ir.T, len(pairs))))


def propagation(angles, grid, radius=2.):
    """Return complex path ratios for point sources along the vertical relative to centre."""
    u = np.sin(np.deg2rad(angles))[:, None]
    z = np.r_[WOOFER, OFFSETS]
    d = np.sqrt(radius**2 - 2*radius*z*u + z*z)
    k = (2*np.pi/C) * grid[:, None, None]
    return (radius/d) * np.exp(-1j*k*(d-radius))


def equivalent_sources(polar):
    """Recover two line arrays from the speaker alone. Reserve odd angles for validation."""
    angles = np.arange(-61, 62)
    measured = np.stack([pattern(polar, a) for a in angles], axis=1)
    axis = measured[:, 61:62]
    if np.any(abs(axis) < 1e-12):
        raise ValueError("Invalid on-axis transfer function")
    response = measured/axis
    train = angles % 2 == 0
    count = train.sum()
    # Penalise departures from the measured frontal signal placed at the woofer.
    # This limits the currents when the array is small compared with the wavelength.
    prior = np.zeros((1, 1 + len(OFFSETS), 1))
    prior[:, 0] = 1.
    ridge = .01**2 * count * np.eye(prior.shape[1])
    chunks, checks = [], []
    for i in range(0, len(GRID), 128):
        sl = slice(i, i+128)
        h = propagation(angles, GRID[sl])
        rel = response[sl]
        magnitude = abs(rel) * h[:, :, 0] / abs(h[:, :, 0])
        target = np.stack([magnitude, rel], axis=2)
        a = h[:, train]
        adj = a.conj().transpose(0, 2, 1)
        w = prior + np.linalg.solve(adj @ a + ridge, adj @ (target[:, train] - a @ prior))
        chunks.append(w * axis[sl, :, None])
        checks.append((h @ w - target)[:, ~train])
    weights = np.concatenate(chunks)
    error = np.sqrt(np.mean(abs(np.concatenate(checks))**2, axis=(0, 1)))
    return weights, error


def predictions(ir, paths, weights, window):
    """Compare equivalent sources with the single-angle approximation over 160 to 2000 Hz."""
    pressure = np.stack([transfer(trace, window) for trace in ir], axis=1)
    baseline = models(pressure[:, 0], paths)
    levels = {m: baseline[m] for m in ("flat", "magnitude", "complex")}
    fields = np.einsum("fi,fij->fj", pressure, weights)
    for name, field in zip(("array_magnitude", "array_complex"), fields.T):
        levels[name] = 20 * np.log10(abs(field) + 1e-15)
    return levels


def forward(folder, records, speaker, polar):
    """Check reciprocity at the woofer by simulating a loudspeaker in its original direction."""
    mode = "tube"
    scene, box, pml = setup(mode)
    pairs = sorted(pair for pair in records if pair.startswith(f"LS{speaker}-"))
    if not pairs:
        raise ValueError("Missing RS1 speaker")
    src = bench.scene1_source_point(records[pairs[0]][0], pairs[0], WOOFER)
    points = np.array([records[p][1] for p in pairs])
    ir = solve(scene, box, pml, src, points)
    for pair, trace in zip(pairs, ir.T):
        mp = int(pair[-1])
        reverse = load(folder, mode, mp, records)[pair][0]
        wave_error = np.linalg.norm(trace-reverse) / np.linalg.norm(reverse)
        paths = components(*records[pair][:2], "Diffuse", pair, polar)
        for window in ("origin", "arrival"):
            def levels(x):
                return models(transfer(x, window), paths)["magnitude"]
            db = np.std(levels(trace) - levels(reverse))
            print(pair, window, "relative waveform error", wave_error, "centred dB", db)


def results(folder, records, polar, modes):
    """Return all spectra keyed by floor and pair, using one source array across all scenes."""
    weights, error = equivalent_sources(polar)
    print("RMS pressure errors relative to axis on odd angles (magnitude, complex)", error)
    for mode in modes:
        state = surface(mode)
        for mp in range(1, 4 if state == "Absorbing" else 5):
            for pair, ir in load(folder, mode, mp, records[state]).items():
                paths = components(*records[state][pair][:2], state, pair, polar)
                yield (mode, pair), {w: predictions(ir, paths, weights, w)
                                     for w in ("origin", "arrival")}


def all_scores(records, polar, baseline, runs):
    """Compare every position with SOFA, including the ones without a published plot."""
    for state, group in records.items():
        modes = [m for m in MODES if surface(m) == state]
        for pair, record in group.items():
            previous = dict(original(baseline, pair, state, record, polar))
            for window in ("origin", "arrival"):
                target = spectrum(record[2], window)
                for mode in modes:
                    for model, sim in runs[mode, pair][window].items():
                        old = previous[window].get(model)
                        yield dict(state=state, pair=pair, mode=mode, model=model, window=window,
                                   auralis_r=bench.pearson(sim, target),
                                   auralis_db=np.std(sim-target),
                                   original_r="" if old is None else bench.pearson(old, target),
                                   original_db="" if old is None else np.std(old-target))


def tables(folder, records, polar, baseline, plots):
    """Compare both complete grids, keeping the smaller diffuser-only checks separate."""
    runs = dict(results(folder, records, polar, MODES))
    images = panels(plots)
    singles, pairs = [], []
    for mode in ("tube", "shift", "clear", "short"):
        suffix = "_shift" if mode == "shift" else ""
        chosen = {"Rigid": "rigid"+suffix, "Absorbing": "absorbing"+suffix, "Diffuse": mode}
        group = {(state, p): runs[key, p] for state, key in chosen.items() for p in records[state]}
        for row in panel_scores(images, records, group):
            if row["figure"] == "8a" or (mode in ("clear", "short") and row["state"] != "Diffuse"):
                continue
            keys = ("figure", "state", "pair", "model", "window", "subset", "reference",
                    "auralis_r", "auralis_db", "treble_r", "treble_db")
            singles.append(dict(mode=mode, **{k: row[k] for k in keys}))
        if mode in ("tube", "shift"):
            pairs.extend(dict(mode=mode, **row) for row in pair_scores(plots, records, group))
    return {"scatter": singles, "scatter_pairs": pairs,
            "scatter_sofa": list(all_scores(records, polar, baseline, runs))}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("scene", type=Path)
    parser.add_argument("folder", type=Path)
    commands = parser.add_subparsers(dest="action", required=True)
    run = commands.add_parser("run")
    run.add_argument("mode", choices=MODES)
    run.add_argument("mp", type=int, choices=range(1, 5))
    check = commands.add_parser("forward")
    check.add_argument("speaker", type=int, choices=range(1, 4))
    check.add_argument("source", type=Path)
    report = commands.add_parser("score")
    for key in ("plots", "source", "baseline", "output"):
        report.add_argument(key, type=Path)
    args = parser.parse_args()
    if args.action == "run":
        simulate(args.folder, args.mode, args.mp, recordings(args.scene, surface(args.mode)))
        return
    if args.action == "forward":
        forward(args.folder, recordings(args.scene, "Diffuse"), args.speaker,
                read_polar(args.source))
        return
    records = {s: recordings(args.scene, s) for s in ("Rigid", "Absorbing", "Diffuse")}
    data = tables(args.folder, records, read_polar(args.source), args.baseline, args.plots)
    args.output.mkdir(parents=True, exist_ok=True)
    for name, rows in data.items():
        with (args.output / f"rs1_{name}.csv").open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)


if __name__ == "__main__":
    main()
