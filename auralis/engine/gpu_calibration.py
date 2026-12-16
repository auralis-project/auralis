"""Calibrate the wave solver in free space on a CUDA device."""
import numpy as np


def calibration_trace(grid, pulse, src, rec, steps):
    """Return one empty-grid pressure trace, preserving NumPy's operation order."""
    from .gpu_noise import _cupy
    cp = _cupy()
    n = grid.n_air
    if (grid.n_faces or grid.n_rfaces or grid.n_links or grid.pml_axes
            or len(grid.i2) + len(grid.i4) != n):
        raise ValueError("CUDA calibration requires a bare calibration grid")
    fourth = np.zeros(n, bool)
    fourth[grid.i4] = True
    args = (cp.asarray(grid.nb, dtype=cp.int64), cp.asarray(grid.nb2, dtype=cp.int64),
            cp.asarray(fourth), cp.asarray(grid.c_now, dtype=cp.float64),
            cp.asarray(grid.c_old, dtype=cp.float64), cp.asarray(grid.c_nb, dtype=cp.float64),
            float(grid.c4_c), float(grid.c4_nb), float(grid.c4_nb2))
    kernel = cp.ElementwiseKernel(
        "raw float64 p, float64 old, raw int64 nb, raw int64 far_nb, bool fourth, "
        "float64 cn, float64 co, float64 cb, float64 c4, float64 b4, float64 b42",
        "float64 next_pressure",
        """
        const long long base = i * 6;
        double near_sum = p[nb[base]];
        for (int j = 1; j < 6; ++j)
            near_sum = __dadd_rn(near_sum, p[nb[base + j]]);
        if (fourth) {
            double far_sum = p[far_nb[base]];
            for (int j = 1; j < 6; ++j)
                far_sum = __dadd_rn(far_sum, p[far_nb[base + j]]);
            double a = __dadd_rn(__dmul_rn(c4, p[i]), __dmul_rn(b4, near_sum));
            next_pressure = __dsub_rn(__dadd_rn(a, __dmul_rn(b42, far_sum)), old);
        } else {
            double a = __dadd_rn(__dmul_rn(cn, p[i]), __dmul_rn(cb, near_sum));
            next_pressure = __dadd_rn(a, __dmul_rn(co, old));
        }
        """, "auralis_calibration")
    p0, p1, p2 = (cp.zeros(n + 1, dtype=cp.float64) for _ in range(3))
    si, sw = src
    ri, rw = rec
    source = cp.asarray(si)
    receiver = cp.asarray(ri)
    drive = cp.asarray(np.asarray(pulse[:steps])[:, None] * sw)
    samples = cp.empty((steps, len(ri)), dtype=cp.float64)
    for k in range(steps):
        kernel(p1, p0[:n], *args, p2[:n])
        if k < len(drive):
            p2[source] += drive[k]
        samples[k] = p2[receiver]
        p0, p1, p2 = p1, p2, p0
    return np.array([row @ rw for row in samples.get()])
