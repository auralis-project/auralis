"""Track how the sound at the two ears varies together during late reflections."""
from __future__ import annotations

import numpy as np

from ..propagation.air import air_subbands
from ..acoustics.bands import CENTERS, band_masks
from .late_field import _quadrature, sh_orthonormal


def _sectors(head, length, scale):
    """Integrate measured autospectra and cross spectra over solid angle sectors."""
    from .hrtf_sofa import solid_angle_weights
    cached = getattr(head, "_sector_spectra", None)
    if cached is not None and cached[0] == (length, scale):
        return cached[1:]
    points, _ = _quadrature(scale)
    weights = solid_angle_weights(head.units)
    omega = 2 * np.pi * np.fft.rfftfreq(length)
    kernels = np.zeros((len(points), 4, len(omega)))
    area = np.zeros(len(points))
    for a in range(0, len(weights), 512):
        sl = slice(a, a + 512)
        sector = (head.units[sl] @ points.T).argmax(axis=1)
        h = np.fft.rfft(head.ir[sl], length)
        h *= np.exp(-1j * head.delay[sl, :, None] * omega)
        cross = h[:, 0] * h[:, 1].conj()
        values = np.stack((abs(h[:, 0]) ** 2, abs(h[:, 1]) ** 2,
                           cross.real, cross.imag), axis=1)
        np.add.at(kernels, sector, weights[sl, None, None] * values)
        np.add.at(area, sector, weights[sl])
    head._sector_spectra = (length, scale), points, area, kernels
    return points, area, kernels


def entropy_density(coef, harmonics, weights):
    """Recover a nonnegative density from first, second and fourth order moments."""
    # Degree three is unobserved. A small dual penalty keeps the solution
    # finite for a single arrival between quadrature points.
    select = np.r_[1:9, 16:25]
    y = np.ascontiguousarray(harmonics[:, select])
    prior = weights / weights.sum()
    density = np.empty((len(coef), len(y)))
    penalty = 1 / (4 * np.pi * len(y))

    eye = penalty * np.eye(len(select))

    def dual(x):
        log = y @ x
        shift = log.max()
        p = prior * np.exp(log - shift)
        norm = p.sum()
        cost = shift + np.log(norm) + .5 * penalty * (x @ x) - target @ x
        return cost, p / norm

    for row, target in zip(density, coef[:, select]):
        x = np.zeros(len(select))
        # A finer grid lowers the dual penalty. Inconsistent moments in weak
        # bands can then require many damped steps before Newton steps converge.
        for _ in range(640):
            cost, p = dual(x)
            mean = p @ y
            grad = mean + penalty * x - target
            if np.max(np.abs(grad)) < 1e-7:
                break
            # The Hessian of the log partition function is a covariance.
            centered = y - mean
            hess = centered.T @ (p[:, None] * centered) + eye
            step = np.linalg.solve(hess, grad)
            descent = 1e-4 * (grad @ step)
            rate = 1.
            while dual(x - rate * step)[0] > cost - rate * descent and rate > 1e-10:
                rate *= .5
            x -= rate * step
        else:
            raise RuntimeError("Angular entropy solve did not converge")
        log = y @ x
        row[:] = np.exp(log - log.max())
    return density


def covariance(coef, basis, head, length, *, entropy=False, sector_scale=1):
    """Return LL, RR and complex LR spectra per frame, with delays in the head frame."""
    _, weights = _quadrature(sector_scale)
    points, area, kernels = _sectors(head, length, sector_scale)
    front, up, right = np.asarray(basis)
    world = points @ np.stack((front, -right, up))
    # A finite harmonic expansion can have negative lobes. Positive plane-wave
    # powers guarantee a positive semidefinite covariance at every frequency.
    y = sh_orthonormal(world)
    if entropy:
        density = entropy_density(coef, y, weights)
    else:
        density = np.maximum(0., coef @ y.T)
    total = density @ area
    if np.any(total <= 0):
        raise ValueError("No late-field power on measured HRTF directions")
    spectra = (density / total[:, None]) @ kernels.reshape(len(points), -1)
    ll, rr, real, imag = spectra.reshape(len(coef), 4, -1).transpose(1, 0, 2)
    return ll, rr, real + 1j * imag


def square_root(ll, rr, lr):
    """Principal Hermitian square root, including rank-one and silent bins."""
    det = np.sqrt(np.maximum(ll * rr - abs(lr) ** 2, 0.))
    scale = np.sqrt(ll + rr + 2 * det)
    scale = np.where(scale > 0, scale, 1.)
    return (ll + det) / scale, (rr + det) / scale, lr / scale


def _frame_weights(centers, window, n, spb, count):
    """Integrate linearly interpolated bin energies under each squared synthesis window."""
    from scipy.sparse import csr_matrix

    hop = len(window) // 2
    # Match the endpoint extension of np.interp used for the pressure envelope.
    u = np.clip(np.arange(n) / spb - .5, 0, count - 1)
    lo = u.astype(int)
    frac = u - lo
    power = window**2
    offsets, columns, weights = [0], [], []
    for center in centers:
        start = center - hop
        a, b = max(0, start), min(n, center + hop)
        w = power[a - start:b - start]
        index = lo[a:b] - lo[a]
        left = np.bincount(index, w * (1 - frac[a:b]))
        right = np.bincount(index, w * frac[a:b])
        values = np.r_[left, 0.] + np.r_[0., right]
        size = min(len(values), count - lo[a])
        columns.append(lo[a] + np.arange(size))
        weights.append(values[:size])
        offsets.append(offsets[-1] + size)
    return csr_matrix((np.concatenate(weights), np.concatenate(columns), offsets),
                      shape=(len(centers), count))


def _frame_density(coef, power, weights):
    """Average angular moments by frame energy, using isotropy in silent frames."""
    energy = weights @ power
    moments = weights @ (coef * power[:, None])
    active = energy > 0
    moments[active] /= energy[active, None]
    moments[~active, 0] = 1 / np.sqrt(4 * np.pi)
    return moments


def render(hist, coef, basis, head, bin_dt, n, rng, air_model, *, entropy=False,
           frame_energy=False, sector_scale=1):
    """Render pressure for n samples with the echogram energy matched in expectation."""
    fs = head.fs
    length = 1 << (max(round(.04 * fs), head.n_taps * 2) - 1).bit_length()
    hop = length // 2
    centers = np.arange(0, n + hop, hop)
    spb = fs * bin_dt
    bins = np.minimum((centers / spb).astype(int), hist.shape[1] - 1)

    # Independent Gaussian frames require a partition of squared windows.
    window = np.sin(np.pi * (np.arange(length) + .5) / length)
    weights = _frame_weights(centers, window, n, spb, hist.shape[1]) if frame_energy else None

    def factors(density, power):
        frames = (density[bins] if weights is None else
                  _frame_density(density, power, weights))
        ll, rr, lr = covariance(frames, basis, head, length, entropy=entropy,
                                sector_scale=sector_scale)
        lr[:, [0, -1]] = lr[:, [0, -1]].real
        return square_root(ll, rr, lr)

    common = None
    if coef.ndim == 2:
        common = factors(coef, hist.sum(axis=0) if frame_energy else None)
    freq = np.fft.rfftfreq(length, 1 / fs)
    masks = band_masks(freq, fs)
    out = np.zeros((2, n))
    samples = np.arange(n)
    for b, power in enumerate(hist):
        if not power.any():
            continue
        left, right, cross = common if common is not None else factors(coef[b], power)
        rates = np.zeros(len(freq))
        if air_model is not None:
            sub = air_subbands(freq, masks[b], CENTERS[b], air_model, n / fs)
            for active, rate in sub or ():
                rates[active] = rate
        filt = masks[b] * np.exp(-np.outer(centers / fs, rates))
        x, y = np.fft.rfft(rng.standard_normal((2, len(centers), length))) * filt
        signals = np.stack((left * x + cross * y, cross.conj() * x + right * y))
        frames = np.fft.irfft(signals, length) * window
        band = np.zeros((2, n + 3 * hop))
        for i, start in enumerate(centers):
            band[:, start:start + length] += frames[:, i]
        envelope = np.interp(samples, (np.arange(len(power)) + .5) * spb, power)
        out += band[:, hop:hop + n] * np.sqrt(np.maximum(envelope, 0.) / spb)
    return out


def blend(early, late, volume, fs, c):
    """Equal-power transition between one and two expected image arrivals per sample."""
    # A spherical shell of thickness c/fs contains 4 pi (ct)^2 c/(V fs)
    # images for a rectangular room. In other rooms this is an estimate.
    t = np.arange(early.shape[-1]) / fs
    count = 4 * np.pi * c**3 * t**2 / (volume * fs)
    phase = np.clip(count - 1., 0., 1.) * (np.pi / 2)
    return early * np.cos(phase) + late * np.sin(phase)


def mixing_window(scene, distance, c):
    """Estimate the mixing onset and fade duration in seconds for a closed room."""
    from scipy.spatial import ConvexHull, QhullError
    try:
        hull = ConvexHull(scene.tri_verts.reshape(-1, 3))
    except QhullError as exc:
        raise ValueError("Perceptual mixing needs a three-dimensional room") from exc
    # The 95th percentile model starts at the direct arrival. The fade
    # covers one mean free path in the convex enclosure.
    delay = (.0117 * hull.volume + 50.1) / 1000
    return distance / c + delay, 4 * hull.volume / (hull.area * c)


def crossfade(early, late, start, duration, fs):
    """Mix independent stereo tails at constant expected power."""
    t = np.arange(early.shape[-1]) / fs
    phase = np.clip((t - start) / duration, 0., 1.) * (np.pi / 2)
    return early * np.cos(phase) + late * np.sin(phase)
