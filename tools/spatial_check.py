"""Compare measured-head rendering options on the BRAS binaural scenes."""
import argparse
import json
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "BRAS/CR2"))
import binaural_validation as bench  # noqa: E402


def reflection_options(room, order):
    """Keep the binaural renderer fixed and extend the reflector set through order three."""
    opts = dict(hrtf_entropy=True, hrtf_octave_moments=True, hrtf_frame_energy=True)
    if order == 1:
        opts["all_first_order"] = True
    elif order in (2, 3):
        _, base, filename = bench.ROOMS[room]
        manifest = json.loads((Path(base) / filename).read_text())
        if bench.build_config(manifest).ism_order != 2:
            raise ValueError("Expected a second-order manifest")
        opts["max_planes"] = int(bench.build_scene(manifest, base).n_tris)
        if order == 3:
            opts["ism_order"] = 3
    elif order != 0:
        raise ValueError("Expected reflection order zero through three")
    return opts


def compare(room, output, covariance=False, mixed=False, perceptual=False, seeds=None,
            entropy=False, octaves=False, frames=False, first_order=False, second_order=False,
            sector_scale=1, octave_scattering=False, third_order=False):
    """Report mean absolute error across speakers, frequencies and listening windows."""
    output.mkdir(exist_ok=True, parents=True)
    if list(output.glob(f"{room}_*_sim.wav")):
        raise ValueError("Use a fresh output directory to avoid stale simulations")
    records = []
    variants = ({}, {"hrtf_smooth": True}, {"hrtf_smooth": True, "hrtf_late_power": True},
                    {"hrtf_late_power": True}, {"hrtf_spectral_coherence": True},
                    {"hrtf_spectral_coherence": True, "hrtf_late_power": True})
    if covariance:
        variants = ({"hrtf_covariance": True},)
    if mixed:
        variants = ({"hrtf_covariance_mixed": True},)
    if perceptual:
        variants = ({"hrtf_perceptual_mixing": True},)
    if first_order or second_order or third_order:
        order = 3 if third_order else 2 if second_order else 1
        variants = (reflection_options(room, order),)
    elif frames:
        base = {"hrtf_entropy": True, "hrtf_octave_moments": True}
        variants = (base, dict(base, hrtf_frame_energy=True),
                    dict(base, hrtf_perceptual_mixing=True),
                    dict(base, hrtf_perceptual_mixing=True, hrtf_frame_energy=True))
    elif octaves:
        base = dict(hrtf_entropy=True, hrtf_perceptual_mixing=True)
        variants = (base, dict(base, hrtf_octave_moments=True))
    elif entropy:
        variants = ({"hrtf_entropy": True},
                    {"hrtf_entropy": True, "hrtf_perceptual_mixing": True})
    elif seeds and not (covariance or mixed or perceptual):
        variants = ({}, {"hrtf_covariance": True}, {"hrtf_perceptual_mixing": True})
    if sector_scale != 1:
        if not (first_order or second_order or third_order):
            raise ValueError("--sector-scale needs an explicit reflection order")
        variants = [dict(option, hrtf_sector_scale=sector_scale) for option in variants]
    if octave_scattering:
        variants = [dict(option, octave_scattering=True) for option in variants]
    if seeds:
        variants = [dict(seed=seed, **option) for seed in seeds for option in variants]
    for options in variants:
        bench.ENGINE = options
        result = bench.run_room(room, str(output), False)
        error = bench.errors(result, "published")
        row = {k: float(np.nanmean(np.abs(error[k]))) for k in (
            "itd_xcorr_us", "ild_direct_db", "ild_full_db", "iacc_e", "iacc_l", "coh_late")}
        windows = [np.subtract(result["published"][key]["iacc_windows"], ref["iacc_windows"])
                   for key, ref in result["measured"].items()]
        row["iacc_windows"] = np.nanmean(np.abs(windows), axis=(0, 1)).tolist()
        records.append(dict(room=room, options=options, errors=row))
        print(json.dumps(records[-1]), flush=True)
        (output / f"{room}.json").write_text(json.dumps(records, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("room", choices=list(bench.ROOMS))
    parser.add_argument("output", type=Path)
    parser.add_argument("--scenes", help="BRAS scene descriptions folder")
    parser.add_argument("--sector-scale", type=int, choices=(1, 2, 4), default=1)
    parser.add_argument("--octave-scattering", action="store_true",
                        help="trace each octave separately with the same rays per octave")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--covariance", action="store_true")
    mode.add_argument("--mixed", action="store_true")
    mode.add_argument("--perceptual", action="store_true")
    mode.add_argument("--entropy", action="store_true")
    mode.add_argument("--frames", action="store_true")
    mode.add_argument("--first-order", action="store_true",
                      help="evaluate all first reflections with octave and frame weighting")
    mode.add_argument("--second-order", action="store_true",
                      help="evaluate both reflection orders on all planes")
    mode.add_argument("--third-order", action="store_true",
                      help="evaluate three reflection orders on all planes")
    mode.add_argument("--octaves", action="store_true")
    parser.add_argument("--seeds", type=int, nargs="+", help="repeat with paired random seeds")
    args = parser.parse_args()
    if args.scenes:
        bench.SCENES = args.scenes
    compare(args.room, args.output, args.covariance, args.mixed, args.perceptual, args.seeds,
            args.entropy, args.octaves, args.frames, args.first_order, args.second_order,
            args.sector_scale, args.octave_scattering, args.third_order)
