"""Compute acoustic modes on a CUDA device."""
import numpy as np

_BUFFER_BYTES = 128 << 20


def _cupy():
    from ..native import gpu_available
    if not gpu_available():
        raise RuntimeError("CUDA modes need an enabled Auralis GPU")
    try:
        import cupy as cp
    except ImportError as exc:
        raise RuntimeError("CUDA modes require CuPy") from exc
    return cp


def modes(stiffness, mass, count):
    """Solve Kx = k²Mx in double precision for the lowest count modes."""
    cp = _cupy()
    import cupyx
    from cupyx.scipy.linalg import solve_triangular
    from cupyx.scipy.sparse import csr_matrix
    n = mass.shape[0]
    free, _ = cp.cuda.runtime.memGetInfo()
    # Leave room for the eigensolver workspace and cached allocations.
    if 10 * 8 * n**2 > free + cp.get_default_memory_pool().free_bytes():
        raise MemoryError(f"Too little free GPU memory for {n} unknowns. Use the CPU")
    with cupyx.errstate(linalg="raise"):
        lower = cp.linalg.cholesky(csr_matrix(mass).toarray())
        left = solve_triangular(lower, csr_matrix(stiffness).toarray(), lower=True)
        symmetric = solve_triangular(lower, left.T, lower=True)
        del left
        values, vectors = cp.linalg.eigh(symmetric)
        fields = solve_triangular(lower.T, vectors[:, :count], lower=False).get()
        values = values[:count].get()
    if not np.isfinite(values).all() or not np.isfinite(fields).all():
        raise ArithmeticError("Nonfinite CUDA modes")
    return values, fields


def damping(wall, fields):
    """Project the nonzero wall rows onto the modal basis."""
    cp = _cupy()
    from cupyx.scipy.sparse import csr_matrix
    rows = np.unique(wall.nonzero()[0])
    if not len(rows):
        return np.zeros((fields.shape[1], fields.shape[1]))
    trace = cp.asarray(fields[rows])
    loss = csr_matrix(wall[rows][:, rows])
    return (trace.T @ (loss @ trace)).get()


def propagate(state, force, observe, fs, samples):
    """Sample all source and receiver pressures using a shared transition matrix."""
    cp = _cupy()
    import cupyx
    from cupyx.scipy.linalg import expm
    m = force.shape[1]
    size = len(state)
    # Balance pressure and velocity before exponentiating the acoustic system.
    scale = np.sqrt(max(1., -np.diag(state[m:2*m, :m]).min()))
    matrix = cp.asarray(state) / fs
    matrix[:m] *= scale
    matrix[:, :m] /= scale
    with cupyx.errstate(linalg="raise"):
        step = expm(matrix)
    row_bytes = 8 * len(observe) * max(size, len(force))
    block = min(256, samples, max(1, _BUFFER_BYTES // row_bytes))
    read = cp.zeros((block, len(observe), size))
    read[0, :, :m] = cp.asarray(observe) / scale
    for i in range(1, block):
        read[i] = read[i - 1] @ step
    advance = cp.linalg.matrix_power(step, block)
    count = (samples + block - 1) // block
    # Both state histories and the rendered output must fit the batch budget.
    block_bytes = 8 * len(force) * max(size, block * len(observe))
    batch = min(count, max(1, _BUFFER_BYTES // block_bytes))
    y = cp.zeros((batch, size, len(force)))
    y[0, m:2*m] = cp.asarray(force.T)
    pressure = np.empty((len(force), samples, len(observe)))
    for offset in range(0, count, batch):
        length = min(batch, count - offset)
        for i in range(1, length):
            y[i] = advance @ y[i - 1]
        rows = y[:length].transpose(2, 0, 1).reshape(-1, size)
        out = (rows @ read.reshape(-1, size).T).reshape(len(force), -1, len(observe))
        chunk = pressure[:, offset * block:(offset + length) * block]
        chunk[:] = out[:, :chunk.shape[1]].get()
        if offset + length < count:
            y[0] = advance @ y[length - 1]
    if not np.isfinite(pressure).all():
        raise ArithmeticError("Nonfinite CUDA pressure")
    return pressure
