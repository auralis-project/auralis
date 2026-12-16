"""Check the first odd mode of a rigid room with a thin partial partition."""
import json

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import eigsh

from auralis.engine.dg import AcousticDG
from auralis.engine.dg_cut import cut_mesh
from auralis.engine.geometry import add_box, make_shoebox

C = 343.


def reference(scale):
    """Lowest odd frequency in Hz from a cell-centred half-room grid at 1/scale cm."""
    # Odd symmetry imposes zero pressure across the opening. The wall is
    # rigid everywhere else, including both sides of the 2 cm partition.
    x, y = np.indices((200 * scale, 300 * scale))
    mask = (x < 199 * scale) | (y >= 240 * scale)
    ids = np.full(mask.shape, -1)
    ids[mask] = np.arange(mask.sum())
    a = np.r_[ids[:-1].ravel(), ids[:, :-1].ravel()]
    b = np.r_[ids[1:].ravel(), ids[:, 1:].ravel()]
    ok = (a >= 0) & (b >= 0)
    n = mask.sum()
    graph = sparse.coo_matrix((np.ones(ok.sum()), (a[ok], b[ok])), shape=(n, n))
    lap = sparse.csgraph.laplacian(graph + graph.T)
    # The zero-pressure plane lies half a step from the final row.
    matrix = lap + sparse.diags(2. * (x[mask] == 200 * scale - 1))
    value = eigsh(matrix, k=1, sigma=0., v0=np.ones(n), return_eigenvectors=False)[0]
    return C * (100 * scale) * np.sqrt(value) / (2 * np.pi)


def check(step, split):
    """Report the first mode and count cells spanning the wall away from the opening."""
    scene = add_box(make_shoebox((4, 3, 2)), (.02, 2.4, 2), (1.99, 0, 0), "concrete")
    mesh = cut_mesh(scene, step**3 / 6, [1, 1, 1], 50000, split_walls=split)
    v = mesh.points[mesh.cells]
    spans = ((v[:, :, 0].min(axis=1) < 2) & (v[:, :, 0].max(axis=1) > 2)
             & (v[:, :, 1].max(axis=1) < 2.4))
    model = AcousticDG(mesh)
    values, _ = model.basis(6, continuous=True)
    return dict(step=step, split=split, cells=len(mesh.cells), crossing=int(spans.sum()),
                hz=C * np.sqrt(values[1]) / (2 * np.pi), volume=model.volume.sum())


if __name__ == "__main__":
    for scale in (1, 2):
        print(json.dumps(dict(dx=.01 / scale, hz=reference(scale))), flush=True)
    for h in (.48, .35, .27, .21):
        for split_walls in (False, True):
            print(json.dumps(check(h, split_walls)), flush=True)
