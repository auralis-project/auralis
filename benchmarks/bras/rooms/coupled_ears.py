"""Compare CR1 late-field models with the two neutral-head BRAS responses."""
import argparse
import csv
import json
from dataclasses import replace
from pathlib import Path

import numpy as np

from benchmarks.bras.rooms.coupled_check import inputs, opening
from benchmarks.validation.rendering.spatial_check import bench


def setup():
    """Load the measured head and horizontal source aiming in the RIR mesh frame."""
    base, man, _ = inputs(3, "fitted")
    folder = "CR1 coupled rooms (laboratory and reverberation chamber)"
    bench.ROOMS["CR1"] = (folder, str(base), "")
    measured, positions, head, fs = bench.measured("CR1")
    if set(measured) != {"LS1", "LS2"} or fs != man["fs"]:
        raise ValueError("Unexpected CR1 binaural measurements")
    # Corresponding wall vertices in the BRIR and RIR meshes differ by this translation.
    offset = np.array([-.000262, -.012, .050])
    head = head + offset
    table = json.loads((base.parent / "RS5/genelec8020_directivity.json").read_text())["table"]
    pattern = bench.Directivity(table)
    for name in sorted(positions):
        position = positions[name] + offset
        # The zero head angle faces the active speaker separately in each measurement.
        direction = head - position
        direction[2] = 0.
        direction /= np.linalg.norm(direction)
        source = bench.SourceDef(name, position, directivity=pattern, forward=direction)
        receiver = bench.ReceiverDef("MP1", head, forward=-direction)
        yield base, man, source, receiver, measured[name], fs


def metrics(ir, fs):
    """Return spatial metrics above the wave crossover, relative to each signal's onset."""
    result = bench.analyse(ir, fs, bench.LT.onset(ir, fs))
    octaves = np.isin(bench.OCT, [1000, 2000, 4000])
    thirds = (np.array(bench.THIRDS) >= 800) & (np.array(bench.THIRDS) <= 5000)
    return [np.asarray(result[key])[octaves] for key in ("iacc_e", "iacc_l")] + [
        np.asarray(result[key])[thirds] for key in ("ild_full_db", "coh_late")] + [
        np.asarray(result["iacc_windows"])[octaves, i] for i in range(3)]


def compare(seeds, directional=False):
    """Reuse the same wave band for all tail models, renderers and random seeds."""
    for base, man, src, rcv, measured, fs in setup():
        scene = bench.build_scene(man, str(base))
        cfg = replace(bench.build_config(man), hrtf_path=bench.LT.HRTF, ambisonic_order=1)
        low, error = bench.source_low_bands(scene, src, [rcv], cfg)
        if error or rcv.name not in low:
            raise RuntimeError(error or "Missing wave response")
        reference = metrics(measured, fs)
        for seed in seeds:
            modes = ("directional",) if directional else ("full", "single", "coupled")
            for mode in modes:
                rooms = opening(base, 3) if mode in ("coupled", "directional") else None
                if directional:
                    rooms["trace_directions"] = True
                for spatial in (False, True):
                    option = replace(cfg, seed=seed, eyring_tail=mode == "single",
                                     coupled_tail=rooms,
                                     hrtf_perceptual_mixing=spatial, hrtf_entropy=spatial,
                                     hrtf_octave_moments=spatial)
                    result = bench.bake_pair(scene, src, rcv, option, low, own_wave_pass=False)
                    # The normalised Genelec table assumes a flat on-axis response.
                    sim = bench.LT.chain(result.ir, fs, [1.])
                    errors = [np.mean(np.abs(x - y)) for x, y in zip(metrics(sim, fs), reference)]
                    if not np.isfinite(errors).all():
                        raise ValueError("Missing or non-finite interaural measurement")
                    yield [src.name, seed, mode, int(spatial), *np.round(errors, 7)]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--seeds", nargs="+", type=int, default=[1234, 1235, 1236])
    parser.add_argument("--directional", action="store_true")
    args = parser.parse_args()
    with args.output.open("w") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["source", "seed", "mode", "octave_covariance", "iacc_e", "iacc_l",
                         "ild_db", "coherence", "iacc_80_200", "iacc_200_500", "iacc_500_1000"])
        for row in compare(args.seeds, args.directional):
            writer.writerow(row)
            stream.flush()
