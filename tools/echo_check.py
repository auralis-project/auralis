"""Check first reflection times against external beacon positions and echo annotations."""
import argparse
import csv
import json
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from auralis.engine.geometry import NumpyRaycaster, extract_planes, make_shoebox  # noqa: E402
from auralis.engine.ism import compute_image_sources  # noqa: E402

# dEchorate dimensions, sound speed and nonuniform linear arrays.
# See dechorate/__init__.py and dechorate/main_geometry_from_measurements.py.
SIZE = (5.705, 5.965, 2.355)
C = 346.98


def evaluate(positions, annotations):
    """Report absolute time errors in ms, using raw positions before echo calibration."""
    scene = make_shoebox(SIZE)
    planes, ids = extract_planes(scene, 6)
    tracer = NumpyRaycaster(scene)
    sources, receivers = [], []
    with positions.open() as stream:
        for row in csv.DictReader(stream):
            pos = np.array([float(row[k]) for k in "xyz"]) + [0, 0, SIZE[2]]
            if row["type"] == "dir":
                sources.append(pos)
            elif row["type"] == "array":
                theta = np.radians(float(row["theta"]))
                axis = np.array([np.cos(theta), np.sin(theta), 0])
                for cm in (-12.25, -8.25, -3.25, 3.25, 13.25):
                    receivers.append(pos + .01 * cm * axis)
    observed = np.loadtxt(annotations, delimiter=",")
    if observed.shape != (7, 120) or (len(sources), len(receivers)) != (4, 30):
        raise ValueError("Expected 7 annotations for 4 sources and 30 microphones")
    predicted = []
    for r in receivers:
        for s in sources:
            echoes = compute_image_sources(scene, planes, ids, tracer, s, r, 1, np.zeros(7), C)
            if len(echoes) != 6:
                raise RuntimeError("Missing or duplicate first reflection")
            predicted.append([np.linalg.norm(s - r) / C] + sorted(e.time for e in echoes))
    # Rank within each response. This checks timing, independent of surface labels.
    error = 1000 * (np.asarray(predicted).T - np.sort(observed, axis=0))
    if not np.all(np.isfinite(error)) or observed.min() <= 0:
        raise ValueError("Missing annotation")
    for group, values in (("direct", error[0]), ("first", error[1:])):
        print(json.dumps(dict(group=group, count=values.size, mae_ms=np.mean(abs(values)),
                              p90_ms=np.percentile(abs(values), 90))))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("positions", type=Path)
    parser.add_argument("annotations", type=Path)
    evaluate(**vars(parser.parse_args()))
