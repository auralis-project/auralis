"""Evaluate correlations between the three driver responses without using any room target."""
import numpy as np

from benchmarks.bras.rooms.room_curves import FREQ
from auralis.engine.rirmetrics import _onset, _rt_from_edc, schroeder_db


def covariance(theta, mid, high, low):
    """Integrate complex driver cross products over angle, with unit trace per frequency."""
    theta, mid, high, low = map(np.asarray, (theta, mid, high, low))
    if (theta.ndim != 1 or low.ndim != 1 or mid.shape != (len(theta), len(low))
            or high.shape != mid.shape or not np.all((theta >= 0) & (theta <= 180))
            or not np.any((theta > 0) & (theta < 180))):
        raise ValueError("Invalid source polar grid")
    u = np.stack((np.broadcast_to(low, mid.shape), mid, high))
    w = np.sin(np.deg2rad(theta))
    c = np.einsum("itf,jtf,t->fij", u, u.conj(), w/w.sum())
    total = np.trace(c, axis1=1, axis2=2).real
    if not np.isfinite(c).all() or np.any(total <= 0):
        raise ValueError("Missing source power")
    return c / total[:, None, None]


def intensity(z, matrix):
    """Mean squared complex amplitude of the sum over directions at one frequency."""
    # With receiver transfer z_i and driver pressure u_i the field is sum(z_i u_i).
    # Clipping below zero is only for roundoff near exact cancellation.
    energy = np.einsum("it,ij,jt->t", z, matrix, z.conj()).real
    if energy.min() < -1e-12 * np.max(abs(z))**2:
        raise ValueError("Negative radiated energy")
    return np.maximum(energy, 0.)


def spectral_sum(pressure, centers, matrices, quarter=False, fs=44100, *, method=None):
    """Return relative levels in dB using interpolated source matrices at 40 to 200 Hz."""
    step = 4 if quarter else 1
    hz = np.linspace(40, 200, 160 * step + 1)
    n = fs * step * int(np.ceil(pressure.shape[-1] / (fs * step)))
    indices = np.arange(40 * step, 200 * step + 1) * (n // (fs * step))
    z = np.fft.rfft(pressure, n)[:, :, indices]
    if method is None:
        # Interpolate in log frequency exactly as for independent power weights.
        c = np.empty((len(hz), 3, 3), complex)
        for i, j in np.ndindex(3, 3):
            c[:, i, j] = np.interp(np.log(hz), np.log(centers), matrices[:, i, j])
    else:
        c = method(hz, centers, matrices)
    energy = np.einsum("irf,fij,jrf->rf", z, c, z.conj()).real
    if np.any(energy < -1e-12*np.max(abs(z))**2):
        raise ValueError("Negative transfer energy")
    db = 10*np.log10(np.maximum(energy, 1e-40))
    return db - db.mean(axis=1, keepdims=True)


def parameters(energy, k, fs):
    """Return EDT in seconds, centre time in ms, C50 in dB and D50 as a fraction."""
    e = energy[k:]
    early, total = e[:round(.05*fs)].sum(), e.sum()
    edt = _rt_from_edc(schroeder_db(np.sqrt(energy)), fs, -.5, -10)
    if edt is None or not 0 < early < total:
        raise ValueError("Missing decay or early energy")
    return (edt, 1000*(np.arange(len(e))*e).sum()/(fs*total),
            10*np.log10(early/(total-early)), early/total)


def envelopes(pressure, centers, matrices, fs=44100):
    """Compute analytic band energies with and without the source cross terms."""
    c = matrices[[list(centers).index(f) for f in FREQ]]
    power = c.diagonal(axis1=1, axis2=2).real
    size = pressure.shape[-1]
    n = 1 << (size + fs - 1).bit_length()
    f = np.fft.rfftfreq(n, 1/fs)
    result = np.empty((2, pressure.shape[1], len(FREQ), 4))
    for j, pair in enumerate(pressure.transpose(1, 0, 2)):
        k = _onset(np.sqrt(np.average(pair**2, axis=0, weights=power.mean(axis=0))), fs)
        spectrum = np.fft.rfft(pair, n)
        for i, fc in enumerate(FREQ):
            lo, hi = fc * 2 ** (-1/6), fc * 2 ** (1/6)
            d = np.minimum(f/lo - 1, 1 - f/hi)
            band = spectrum * np.sin(np.pi/4 * (1 + np.clip(d/.06, -1, 1)))
            # The masks remove DC and Nyquist. Keep the positive half of the spectrum.
            z = 2*np.fft.ifft(band, n)[:, :size]
            diagonal = np.sum(power[i, :, None]*abs(z)**2, axis=0)
            result[0, j, i] = parameters(.5*diagonal, k, fs)
            result[1, j, i] = parameters(.5*intensity(z, c[i]), k, fs)
    if not np.isfinite(result).all():
        raise ValueError("Nonfinite room parameters")
    return result
