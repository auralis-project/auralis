"""Measure spatial errors for simultaneous arrivals with complementary octave spectra."""
import argparse
import copy
import json

import numpy as np

from benchmarks.validation.rendering.diffuse_check import covariance, load_hrtf, moments


def check(path, sector_scale=1):
    head = copy.copy(load_hrtf(path, 44100))
    rng = np.random.default_rng(42)
    test, train = np.split(rng.permutation(len(head.units)), [len(head.units) // 5])
    pair = test[:len(test) // 2 * 2].reshape(-1, 2)
    ir = np.fft.rfft(head.ir[pair], 1024)
    h = abs(ir)**2
    coef = moments(head.units[pair].reshape(-1, 3)).reshape(len(pair), 2, -1)
    head.ir, head.units, head.delay = head.ir[train], head.units[train], head.delay[train]
    head._sector_spectra = None
    basis = np.array([[1., 0, 0], [0, 0, 1], [0, -1, 0]])
    freq = np.fft.rfftfreq(1024, 1 / head.fs)
    def estimate(target):
        return covariance(target, basis, head, 1024, entropy=True, sector_scale=sector_scale)

    broad = estimate(coef.mean(axis=1))
    for contrast in (0, 6, 12, 24):
        ratio = 10**(contrast / 10)
        weights = np.array([ratio, 1]) / (ratio + 1)
        errors = []
        for parity in (0, 1):
            w = weights[::-1] if parity else weights
            exact = np.einsum("s,nsbf->bnf", w, h)
            pred = estimate(np.einsum("s,nsk->nk", w, coef))
            for fc in (500, 1000, 2000, 4000, 8000):
                mask = (freq >= fc / np.sqrt(2)) & (freq < fc * np.sqrt(2))

                def level(values):
                    l, r = (x[:, mask].sum(axis=1) for x in values[:2])
                    return 10 * np.log10(l / r)

                errors.append([abs(level(x) - level(exact)) for x in (broad, pred)])
        mean = np.mean(errors, axis=(0, 2))
        print(json.dumps(dict(contrast_db=contrast, pairs=len(pair), broad_db=mean[0],
                              **({"sector_scale": sector_scale} if sector_scale != 1 else {}),
                              octave_db=mean[1])), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("head")
    parser.add_argument("--sector-scale", type=int, choices=(1, 2, 4), default=1)
    args = parser.parse_args()
    check(args.head, args.sector_scale)
