"""Recover angular moments and binaural power from synthetic directional fields."""
import argparse
import copy
import json

import numpy as np

from auralis.engine.diffuse import covariance, entropy_density
from auralis.engine.hrtf_sofa import load_hrtf
from auralis.engine.late_field import _fibonacci, _quadrature, sh_orthonormal
from benchmarks.validation.rendering.head_check import ild


def moments(directions):
    coef = sh_orthonormal(directions)
    coef[:, 9:16] = 0.
    return coef


def coherence(left, right, cross, fs):
    """Complex interaural coherence from 500 Hz to 8 kHz in octaves."""
    f = np.fft.rfftfreq(1024, 1 / fs)
    result = []
    for fc in (500, 1000, 2000, 4000, 8000):
        band = (f >= fc / np.sqrt(2)) & (f < fc * np.sqrt(2))
        normal = np.sqrt(left[:, band].sum(1) * right[:, band].sum(1))
        result.append(cross[:, band].sum(1) / np.maximum(normal, 1e-20))
    return np.array(result)


def check(path, sector_scale=1):
    head = copy.copy(load_hrtf(path, 44100))
    rng = np.random.default_rng(42)
    test, train = np.split(rng.permutation(len(head.units)), [len(head.units) // 5])
    h = np.fft.rfft(head.ir[test], 1024)
    h *= np.exp(-2j * np.pi * head.delay[test, :, None] * np.fft.rfftfreq(1024))
    spectra = abs(h[:, 0])**2, abs(h[:, 1])**2, h[:, 0] * h[:, 1].conj()
    directions = head.units[test]
    head.ir, head.units, head.delay = head.ir[train], head.units[train], head.delay[train]
    # A cached full-head integral would include the directions held out here.
    head._sector_spectra = None
    points, weights = _quadrature(sector_scale)
    target = _fibonacci(256)
    grid = sh_orthonormal(points)
    basis = np.array([[1., 0, 0], [0, 0, 1], [0, -1, 0]])
    for entropy in (False, True):
        if entropy:
            density = entropy_density(moments(target), grid, weights)
        else:
            density = np.maximum(0., moments(target) @ grid.T)
        power = density * weights
        power /= power.sum(axis=1, keepdims=True)
        err = np.linalg.norm(power @ points - target, axis=1)
        for count in (1, 2, 8, 32):
            if count == 1:
                coef, ref = moments(directions), spectra
            else:
                random = np.random.default_rng(count)
                index = random.integers(len(test), size=(256, count))
                mix = random.dirichlet(np.ones(count), len(index))

                def combine(values):
                    return np.einsum("nk,nkf->nf", mix, values[index])

                coef = combine(moments(directions))
                ref = tuple(combine(s) for s in spectra)
            pred = covariance(coef, basis, head, 1024, entropy=entropy, sector_scale=sector_scale)
            level = [ild(np.sqrt(np.stack(s[:2], axis=1)), head.fs) for s in (ref, pred)]
            corr = [coherence(*s, head.fs) for s in (ref, pred)]
            print(json.dumps(dict(entropy=entropy, mean_direction_error=err.mean(),
                                  **({"sector_scale": sector_scale} if sector_scale != 1 else {}),
                                  arrivals=count, ild_db=abs(level[0] - level[1]).mean(),
                                  coherence=abs(corr[0] - corr[1]).mean(), held_out=len(test))))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("head")
    parser.add_argument("--sector-scale", type=int, choices=(1, 2, 4), default=1)
    args = parser.parse_args()
    check(args.head, args.sector_scale)
