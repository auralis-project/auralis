"""Filter noise and mix directional sound on a CUDA device."""
import numpy as np


def _cupy():
    from ..native import gpu_available
    if not gpu_available():
        raise RuntimeError("CUDA synthesis needs an enabled Auralis GPU")
    try:
        import cupy as cp
    except ImportError as exc:
        raise RuntimeError("CUDA synthesis needs CuPy for the installed CUDA toolkit") from exc
    return cp


def filtered_noise(spec, nfft, n, fs, subbands):
    """Return original and air-filtered noise, keeping the CPU random draws and masks."""
    cp = _cupy()
    shape = spec.shape[:-1] + (n,)
    frames = int(np.prod(shape[:-1]))
    spectrum = cp.asarray(spec, dtype=cp.complex128).reshape(frames, -1)
    times = cp.arange(n, dtype=cp.float64) / fs
    plain = cp.zeros((frames, n), dtype=cp.float64)
    air = cp.zeros_like(plain)
    # Bound the transform batch. Large Ambisonic sets and long IRs may need several.
    block = max(1, min(32, (64 << 20) // (8 * frames * nfft)))
    for start in range(0, len(subbands), block):
        masks, rates = zip(*subbands[start:start + block])
        active = cp.asarray(np.stack(masks))[:, None, :]
        buf = cp.where(active, spectrum[None, :, :], 0.)
        x = cp.fft.irfft(buf, nfft, axis=-1)[..., :n]
        gain = cp.exp(-cp.asarray(rates)[:, None] * times)
        plain += x.sum(axis=0)
        air += (x * gain[:, None, :]).sum(axis=0)
    return plain.get().reshape(shape), air.get().reshape(shape)


class DirectionalMix:
    """Accumulate the conditional Ambisonic covariance without expanding bins on the CPU."""

    def __init__(self, bins, weights, factors, initial):
        cp = _cupy()
        self.bins = cp.asarray(bins, dtype=cp.int64)
        self.weights = cp.asarray(weights, dtype=cp.float64, order="C")
        self.factors = cp.asarray(factors, dtype=cp.float64, order="C")
        self.out = cp.asarray(initial.T, dtype=cp.float64, order="C")
        # Use the same multiply and add rounding as the NumPy reference.
        self.kernel = cp.ElementwiseKernel(
            "raw int64 bins, raw float64 b, raw float64 L, raw float64 w, "
            "raw float64 noise, raw float64 gain, int64 n, int64 channels",
            "float64 dst",
            """
            const long long t = i % n;
            const long long row = bins[t] * channels + i / n;
            double acc = __dmul_rn(b[row], w[t]);
            for (int j = 0; j < channels; ++j) {
                acc = __dadd_rn(acc, __dmul_rn(L[row * channels + j], noise[j * n + t]));
            }
            dst = __dadd_rn(dst, __dmul_rn(gain[t], acc));
            """, "auralis_directional_mix")

    def add(self, w, noise, gain):
        """Add one octave of directional channels using the supplied W realization."""
        cp = _cupy()
        channels, n = self.out.shape
        self.kernel(self.bins, self.weights, self.factors, cp.asarray(w, order="C"),
                    cp.asarray(noise, order="C"), cp.asarray(gain, order="C"),
                    n, channels, self.out)

    def result(self):
        """Return samples by channel in the original host layout."""
        return self.out.get().T
