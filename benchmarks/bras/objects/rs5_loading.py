"""Test delayed radiation loading between patches of the RS5 mass sheet."""
import argparse
import csv
from pathlib import Path

import numpy as np

from benchmarks.bras.objects.rs5_array import C, FS, MICS, SOURCES, combine, filters, read_cone
from benchmarks.bras.objects.rs5_scores import compare
from benchmarks.bras.objects.rs5_sheet import (
    MASS, NY, NZ, RHO0, calibration, faces, inputs, load, responses,
)

from benchmarks.bras.objects.rs_source import source_filter


def inverse_distance(x, y):
    """Primitive of 1/r over a rectangle from the origin, continuous on both axes."""
    a = np.arcsinh(np.divide(y, np.abs(x), out=np.zeros_like(x+y), where=x != 0))
    b = np.arcsinh(np.divide(x, np.abs(y), out=np.zeros_like(x+y), where=y != 0))
    return x*a+y*b


def patch_kernel(shape, spacing, fs=FS, c=C, mass=MASS, divisions=1):
    """Return two-face pressure load per unit inertia, by patch separation and sample lag."""
    ny, nz = shape
    dy, dz = spacing
    if min(ny, nz, dy, dz, fs, c, mass) <= 0 or not np.isfinite([dy, dz, fs, c, mass]).all():
        raise ValueError("Expected positive dimensions, rate, speed and surface mass")
    if type(divisions) is not int or divisions < 1:
        raise ValueError("Expected a positive number of subdivisions")
    d = divisions
    i, j = np.indices((ny, 2*nz))
    last = int(np.ceil(np.hypot(ny*dy, 2*nz*dz)*fs/c))
    kernel = np.zeros((ny, 2*nz, last+2))
    # Integrate 1/r exactly even on the self patch. Its weighted mean radius is area / integral.
    for u, v in np.ndindex(d, d):
        a, b = (i-.5+u/d)*dy, (j-.5+v/d)*dz
        x, y = a+dy/d, b+dz/d
        integral = (inverse_distance(x, y)-inverse_distance(a, y)
                    - inverse_distance(x, b)+inverse_distance(a, b))
        if np.any(integral <= 0):
            raise ValueError("Invalid patch integral")
        weight = RHO0*integral/(np.pi*mass)
        delay = dy*dz*fs/(d*d*integral*c)
        lag = np.floor(delay).astype(int)
        kernel[i, j, lag] += weight*(1-(delay-lag))
        kernel[i, j, lag+1] += weight*(delay-lag)
    return kernel


def max_load(kernel):
    """Largest absolute row sum for the panel extended by its rigid floor image."""
    from scipy.signal import convolve

    ny, nz, _ = kernel.shape
    y, z = np.abs(np.arange(1-ny, ny)), np.abs(np.arange(1-nz, nz))
    weights = kernel.sum(axis=-1)[y[:, None], z[None, :]]
    return float(convolve(weights, np.ones((ny, nz)), mode="valid").max())


def radiation_steps(jump, kernel, count, workers=1):
    """Yield successive causal corrections to the pressure jump with a rigid floor image."""
    from scipy.fft import irfftn, next_fast_len, rfftn

    if jump.ndim != 4 or kernel.ndim != 3 or count < 1:
        raise ValueError("Expected sources by width, height and time and a delayed kernel")
    sources, ny, nz, n = jump.shape
    if (kernel.shape[:2] != (ny, 2*nz) or not np.isfinite(jump).all()
            or np.any(kernel < 0) or not np.isfinite(kernel).all()):
        raise ValueError("Unexpected patch grid or pressure")
    if max_load(kernel) >= 1:
        raise ValueError("Radiation iteration may fail to converge")
    # Circulant embedding for a linear convolution on the finite panel and its image.
    size = 2*ny, 4*nz, next_fast_len(n+kernel.shape[-1]-1, real=True)
    y = np.abs(np.arange(2*ny)-ny)
    z = np.abs(np.arange(4*nz)-2*nz)
    full = np.zeros((2*ny, 4*nz, kernel.shape[-1]))
    full[1:, 1:] = kernel[y[1:, None], z[None, 1:]]
    spectrum = rfftn(np.fft.ifftshift(full, axes=(0, 1)), size, workers=workers)
    del full
    term = jump
    for _ in range(count):
        result = np.empty_like(jump, dtype=float)
        for i in range(sources):
            extended = np.concatenate([term[i, :, ::-1], term[i]], axis=1)
            field = rfftn(extended, size, workers=workers)
            field *= spectrum
            # Radiation opposes panel acceleration. Keep only the original causal record.
            signal = irfftn(field, size, workers=workers, overwrite_x=True)
            result[i] = -signal[:ny, nz:2*nz, :n]
            del signal, field
        yield result
        term = result


def pressures(folder, material, source, workers):
    """Compute the mass response and the changes from successive radiation terms."""
    kernels, axis, _ = filters(*read_cone(source))
    apply = source_filter(axis, "measured")
    incident, reciprocal, opaque = [], [], {}
    scene, _, _, _, area = inputs(0, True, material)
    points, _ = faces(scene)
    yz = points.reshape(2, NY, NZ, 3)[0, :, :, 1:]
    dy, dz = yz[1, 1]-yz[0, 0]
    np.testing.assert_allclose(dy*dz, area, rtol=1e-12, atol=0)
    np.testing.assert_allclose(yz[0, 0, 1], dz/2, rtol=0, atol=1e-12)
    for i, mic in enumerate(MICS):
        _, jump, patch = load(folder, i, True, material)
        incident.append(jump)
        field, reverse, other = load(folder, i, False, material)
        if patch != area or other != area:
            raise ValueError("Inconsistent patch area")
        reciprocal.append(reverse)
        for ls, block in zip(SOURCES, np.split(field, 3)):
            opaque[ls, mic] = combine(block, kernels, axis)["complex"]
    incident, reciprocal = np.stack(incident), np.stack(reciprocal)
    n = incident.shape[-1]
    pressure = {}
    delta = responses(incident, reciprocal, area).mean(axis=0)

    def store(name):
        for i, ls in enumerate(SOURCES):
            for j, mp in enumerate(MICS):
                x = opaque[ls, mp]
                pressure[name, ls, mp] = x+apply(delta[i, j])[:len(x)]

    store("mass")
    mass_term = delta
    for divisions in (1, 4, 8):
        kernel = patch_kernel((NY, NZ), (dy, dz), divisions=divisions)
        print("Subdivisions", divisions, "row bound", max_load(kernel), flush=True)
        delta = mass_term.copy()
        changes = radiation_steps(incident.reshape(len(SOURCES), NY, NZ, n), kernel, 8, workers)
        for step, change in enumerate(changes, 1):
            diff = responses(change.reshape(incident.shape), reciprocal, area).mean(axis=0)
            print("Correction", step, "relative norm", np.linalg.norm(diff)/np.linalg.norm(delta),
                  flush=True)
            delta += diff
            if step == 8 or (divisions == 8 and step in (1, 3)):
                store(f"q{divisions}-step{step}")
    return pressure


def run(folder, material, source, plots, scene, output, workers):
    """Repeat the published windows, frequency masks and calibration checks for each order."""
    runs = pressures(folder, material, source, workers)

    def receiver_set(folder, ls, mode):
        return [runs[mode, ls, mp] for mp in MICS]

    modes = sorted({key[0] for key in runs})
    rows = list(compare(folder, plots, scene, modes=modes, pressure_loader=receiver_set))
    checks = []
    for mode in modes:
        subset = {("complex_mass", ls, mp): runs[mode, ls, mp] for ls in SOURCES for mp in MICS}
        checks.extend(dict(mode=mode, **row) for row in calibration(subset, plots, scene))
    output.mkdir(parents=True, exist_ok=True)
    for suffix, data in [("", rows), ("_calibration", checks)]:
        with (output / f"rs5_loading{suffix}.csv").open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=data[0], lineterminator="\n")
            writer.writeheader()
            writer.writerows(data)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("folder", "material", "source", "plots", "scene", "output"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--workers", type=int, default=1)
    run(**vars(parser.parse_args()))
