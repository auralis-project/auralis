"""Run the low-frequency wave solver."""
from __future__ import annotations

import os
import time
from dataclasses import dataclass
from types import SimpleNamespace
from typing import Optional

import numpy as np

from .voxelization import (
    VoxelGrid, _VOX_CACHE, _CONF_CACHE, _CACHE_SIZE, _cache_on, _KEEP, keep_grids,
    release_kept_grids, _kept_grid, _cache_put, _geometry_key, _air_key, _read_only,
    cached_conformal, voxelize, _voxelize_tris_python, _flood_air, _dot3, _point_tri_dist,
)
from .walls import (
    _FIT_CACHE, _fit_random_cached, gamma_from_alpha, _alpha_at, _phys_fit_mode, _WALL_FIT_CACHE,
    _nyquist_drive, fit_physical_wall, poromat_layers, wall_passivity, wall_dc_residue,
    pin_dc_residue, fit_admittance,
)
from .grid import (
    _LAMBDA, _LAMBDA4, _C4_NB, _C4_NB2, _GridTimer, _cpml_channel_damping, _cpml_volume_cells,
    FdtdGrid, _soss_prop, make_sponge,
)
from .crossover import (
    subsonic_highpass, LATE_RISE_DB, late_rise, check_late_rise, design_crossover, _resample_fft,
    auto_crossover, fuse_low_high,
)


def surface_taps(grid, scene, mat_k: int):
    """(cells, weights) of a vibrating surface of material mat_k.

    The faces between an air cell and a solid cell whose nearest triangle (from the face
    centre, within two cells) is of material mat_k, each weighted by abs(n . axis) of that
    triangle (its true area). Weights are summed per air cell, normalised to 1 (the volume
    velocity of the unit point source) and divided by the cells' volumes phi.
    The material comes from the geometry, not the voxels: an edge cell holds one material
    only, so part of the rim would be missed and a uniform wall would excite transverse modes."""
    vox = grid.vox
    ci = grid.cell_index
    dx = float(vox.dx)
    tv = np.asarray(scene.tri_verts, dtype=np.float64).reshape(-1, 3, 3)
    tm = np.asarray(scene.tri_mat)
    panel = tm == int(mat_k)
    if not panel.any():
        raise ValueError("no surface of material %d in the scene" % int(mat_k))
    lo = tv[panel].min(axis=(0, 1)) - 2.5 * dx
    hi = tv[panel].max(axis=(0, 1)) + 2.5 * dx
    tlo, thi = tv.min(axis=1), tv.max(axis=1)
    near = np.nonzero(((thi >= lo) & (tlo <= hi)).all(axis=1))[0]
    nrm = np.cross(tv[near, 1] - tv[near, 0], tv[near, 2] - tv[near, 0])
    nrm /= np.maximum(np.linalg.norm(nrm, axis=1, keepdims=True), 1e-30)
    org = np.asarray(vox.origin, dtype=np.float64)
    i0 = np.maximum(np.floor((lo - org) / dx).astype(int) - 1, 0)
    i1 = np.minimum(np.ceil((hi - org) / dx).astype(int) + 2, np.asarray(vox.shape))
    box = tuple(slice(a, b) for a, b in zip(i0, i1))
    cib = ci[box]
    solb = vox.solid[box]
    acc = np.zeros(grid.n_air)
    for ax in range(3):
        for sgn in (1, -1):
            a_sl = [slice(None)] * 3
            s_sl = [slice(None)] * 3
            m = cib.shape[ax]
            a_sl[ax], s_sl[ax] = ((slice(0, m - 1), slice(1, m)) if sgn > 0
                                  else (slice(1, m), slice(0, m - 1)))
            a_idx = cib[tuple(a_sl)]
            hit = (a_idx >= 0) & solb[tuple(s_sl)]
            if not hit.any():
                continue
            ijk = np.argwhere(hit) + i0
            if sgn < 0:
                ijk[:, ax] += 1
            fc = org + ijk * dx
            fc[:, ax] += 0.5 * sgn * dx                # the face centre
            best = np.full(len(fc), np.inf)
            arg = np.full(len(fc), -1)
            for t, k in enumerate(near):
                sel = np.nonzero(((fc >= tlo[k] - 2 * dx) & (fc <= thi[k] + 2 * dx)).all(axis=1))[0]
                if not len(sel):
                    continue
                d = _point_tri_dist(fc[sel], tv[k, 0], tv[k, 1], tv[k, 2])
                upd = d < best[sel]
                best[sel[upd]] = d[upd]
                arg[sel[upd]] = t
            ok = (arg >= 0) & (best <= 2.0 * dx)          # the staircase lies up to ~1.4 dx off
            ok[ok] &= panel[near[arg[ok]]]
            if not ok.any():
                continue
            w = np.abs(nrm[arg[ok], ax])
            np.add.at(acc, a_idx[hit][ok], w)
    cells = np.flatnonzero(acc > 0)
    if not len(cells) or acc.sum() <= 0:
        raise ValueError("the vibrating surface (material %d) touches no air cell of the wave "
                         "grid" % int(mat_k))
    w = acc[cells]
    # volume velocity per cell ~ its face area; a soft source in a cell of volume phi dx^3
    # gives phi times the volume (FdtdGrid.source_taps)
    return cells.astype(np.int32), w / w.sum() / grid.volumes(cells)


def source_pulse(dt: float, f_peak: float, n_steps: int) -> np.ndarray:
    """Differentiated Gaussian (zero at f = 0), spectral peak at f_peak."""
    sig = 1.0 / (2.0 * np.pi * f_peak)
    t0 = 5.0 * sig
    t = np.arange(n_steps) * dt
    s = -(t - t0) / sig * np.exp(-0.5 * ((t - t0) / sig) ** 2)
    m = np.abs(s).max()
    return (s / m if m > 0 else s).astype(np.float64)


def run_grid_python(grid: FdtdGrid, pulse: np.ndarray, src_taps, rec_taps,
                    n_steps: int) -> np.ndarray:
    """Reference time loop in numpy: (n_steps, n_rec).

    Order 4 in the interior, order 2 at boundaries, sponge and PML cells. The native
    kernels must match it."""
    _ENGINE_USED[0] = "python"
    n = grid.n_air
    p0 = np.zeros(n + 1)
    p1 = np.zeros(n + 1)
    nb = grid.nb
    nb2 = grid.nb2
    i4, i2 = grid.i4, grid.i2
    c_now, c_old, c_nb = grid.c_now, grid.c_old, grid.c_nb
    cn2, co2, cb2 = c_now[i2], c_old[i2], c_nb[i2]
    nb_2 = nb[i2]
    nb_4 = nb[i4]
    nb2_4 = nb2[i4]
    # 4th-order cells with their own coefficients (wall closure): c_now holds the centre term
    iw = getattr(grid, "i4w", None)
    nw = 0 if iw is None else len(iw)
    if nw:
        nb_w, nb2_w = nb[iw], nb2[iw]
        cnw, cow, cbw = c_now[iw], c_old[iw], c_nb[iw]
    nl = getattr(grid, "n_links", 0)
    if nl:
        l_cell, l_nb, l_k = grid.l_cell, grid.l_nb, grid.l_k
    nf = getattr(grid, "n_faces", 0)
    if nf:
        fc, fAs = grid.f_cell, grid.f_Asum
        fe, fg, fl = grid.f_e, grid.f_g, grid.f_l
        phi = np.zeros((nf, 2))
    nr = getattr(grid, "n_rfaces", 0)
    if nr:
        rc, rA = grid.r_cell, grid.r_A
        rc1, rc2 = grid.r_c1, grid.r_c2
        rE, rG = grid.r_E, grid.r_G
        psiR = np.zeros((nr, 2))
    if nf or nr:
        cdrv = grid.c_drv
    pml = grid.pml_axes
    if pml:
        psi = [np.zeros(len(ax["cells"])) for ax in pml]
        pphi = [np.zeros(len(ax["cells"])) for ax in pml]
    si, sw = src_taps
    recs = [rec_taps] if isinstance(rec_taps, tuple) else list(rec_taps)
    out = np.zeros((n_steps, len(recs)))
    for it in range(n_steps):
        p2 = np.empty(n + 1)
        if len(i4):
            s4 = (p1[nb_4[:, 0]] + p1[nb_4[:, 1]] + p1[nb_4[:, 2]]
                  + p1[nb_4[:, 3]] + p1[nb_4[:, 4]] + p1[nb_4[:, 5]])
            s4b = (p1[nb2_4[:, 0]] + p1[nb2_4[:, 1]] + p1[nb2_4[:, 2]]
                   + p1[nb2_4[:, 3]] + p1[nb2_4[:, 4]] + p1[nb2_4[:, 5]])
            p2[i4] = (grid.c4_c * p1[i4] + grid.c4_nb * s4
                      + grid.c4_nb2 * s4b - p0[i4])
        if nw:
            sa = (p1[nb_w[:, 0]] + p1[nb_w[:, 1]] + p1[nb_w[:, 2]]
                  + p1[nb_w[:, 3]] + p1[nb_w[:, 4]] + p1[nb_w[:, 5]])
            sb = (p1[nb2_w[:, 0]] + p1[nb2_w[:, 1]] + p1[nb2_w[:, 2]]
                  + p1[nb2_w[:, 3]] + p1[nb2_w[:, 4]] + p1[nb2_w[:, 5]])
            p2[iw] = (cnw * p1[iw] + cbw * (_C4_NB * sa + _C4_NB2 * sb)
                      + cow * p0[iw])
        s2 = (p1[nb_2[:, 0]] + p1[nb_2[:, 1]] + p1[nb_2[:, 2]]
              + p1[nb_2[:, 3]] + p1[nb_2[:, 4]] + p1[nb_2[:, 5]])
        p2[i2] = cn2 * p1[i2] + cb2 * s2 + co2 * p0[i2]
        if nl:
            np.add.at(p2, l_cell, l_k * (p1[l_nb] - p1[l_cell]))
        if nf or nr:
            D = np.zeros(n)
            if nf:
                # filtering walls: d = Asum p - sum_k l_k phi_k (time n)
                drive = fAs * p1[fc] - (fl * phi).sum(axis=1)
                np.add.at(D, fc, drive)
            if nr:
                # resonant sections: a gamma s p drive, as for the branches:
                # y = a p - a w0^2 psi1 - a b psi2
                np.add.at(D, rc, rA * p1[rc]
                          - (rc1 * psiR[:, 0] + rc2 * psiR[:, 1]))
            p2[:n] -= cdrv * D
        if pml:
            # Staggered form: psi lives at the (+) half-node of each cell,
            # with compact differences. Unlike 2h-centred ones, they keep the
            # checkerboard out of the operator's null space, which keeps it stable.
            for k, ax in enumerate(pml):
                cc = ax["cells"]
                dh = p1[ax["nbp"]] - p1[cc]          # h dp/dx at i + 1/2
                psi[k] = (ax.get("b_psi", ax["b"]) * psi[k]
                          + ax["a_psi"] * dh)
            for k, ax in enumerate(pml):
                cc = ax["cells"]
                pm = np.where(ax["locm"] >= 0, psi[k][ax["locm"]], 0.0)
                dpsi = psi[k] - pm                   # h^2 dpsi/dx at i
                d2 = p1[ax["nbp"]] - 2.0 * p1[cc] + p1[ax["nbm"]]
                pphi[k] = ax["b"] * pphi[k] + ax["a"] * (d2 + dpsi)
                p2[cc] += grid.lam2 * (dpsi + pphi[k])
        p2[n] = 0.0
        if it < len(pulse):
            p2[si] += pulse[it] * sw
        for r, (ri, rw) in enumerate(recs):
            out[it, r] = float(p2[ri] @ rw)
        if nf:
            # trapezoidal branch input (p^{n+1} + p^n) / 2
            phi = fe * phi + fg * (0.5 * (p2[fc] + p1[fc]))[:, None]
        if nr:
            pb = 0.5 * (p2[rc] + p1[rc])
            s1 = rE[:, 0] * psiR[:, 0] + rE[:, 1] * psiR[:, 1] \
                + rG[:, 0] * pb
            s2 = rE[:, 2] * psiR[:, 0] + rE[:, 3] * psiR[:, 1] \
                + rG[:, 1] * pb
            psiR[:, 0] = s1
            psiR[:, 1] = s2
        p0, p1 = p1, p2
    return out



# Native bridge: threaded CPU and CUDA share the aur_fdtd_run ABI

def _bind_fdtd(lib):
    import ctypes as ct
    fn = lib.aur_fdtd_run
    fn.restype = ct.c_int32
    fn.argtypes = [ct.POINTER(ct.c_int32), ct.POINTER(ct.c_float),
                   ct.POINTER(ct.c_float), ct.POINTER(ct.c_float),
                   ct.c_int64,
                   ct.POINTER(ct.c_float), ct.c_int32,
                   ct.POINTER(ct.c_int32), ct.POINTER(ct.c_float),
                   ct.c_int32,
                   ct.POINTER(ct.c_int32), ct.POINTER(ct.c_float),
                   ct.c_int32, ct.c_int32, ct.c_int32,
                   ct.POINTER(ct.c_float)]
    return fn


_PROGRESS_HOOK = [None]


def set_progress_hook(fn):
    """Call fn(step, n_steps) 4 times a second during native FDTD runs; None turns it off.

    The kernels write their step into a counter (ABI 2.3)."""
    _PROGRESS_HOOK[0] = fn


def _with_progress(lib, n_steps, call):
    """Run `call` (a native FDTD run) while a thread reports its real progress."""
    hook = _PROGRESS_HOOK[0]
    if hook is None or not hasattr(lib, "aur_fdtd_progress"):
        return call()
    import ctypes as ct
    import threading
    counter = ct.c_int64(0)
    lib.aur_fdtd_progress.argtypes = [ct.POINTER(ct.c_int64)]
    lib.aur_fdtd_progress.restype = None
    done = threading.Event()

    def poll():
        while not done.wait(0.25):
            hook(int(counter.value), int(n_steps))

    th = threading.Thread(target=poll, daemon=True)
    lib.aur_fdtd_progress(ct.byref(counter))
    th.start()
    try:
        return call()
    finally:
        done.set()
        th.join()
        lib.aur_fdtd_progress(None)


def _fdtd_devices():
    """GPUs of a split run from AURALIS_FDTD_GPUS="0,1,2,3" (CUDA ordinals), None for one
    device. "0,0" splits the run on one card, for tests."""
    v = os.environ.get("AURALIS_FDTD_GPUS", "").strip()
    if not v:
        return None
    try:
        devs = [int(x) for x in v.replace(" ", "").split(",") if x != ""]
    except ValueError:
        print("[Auralis] WARNING: AURALIS_FDTD_GPUS='%s' is not a list of GPU numbers: one "
              "device." % v)
        return None
    return devs or None


def slab_cuts(grid, n_dev):
    """(cuts (n_dev + 1,), halo (2 n_dev,)) of n_dev slabs of whole x planes.

    The slabs hold about as many air cells each, with two-plane copies on each side. Cuts stay
    3 planes clear of the x PML and slabs are at least 3 planes thick. None if the grid cannot
    be split that way."""
    x = np.asarray(grid.cells[:, 0], dtype=np.int64)
    nx = int(grid.vox.shape[0])
    start = np.searchsorted(x, np.arange(nx + 1))           # first air cell of each x plane
    npml = int(getattr(grid, "pml_n", 0) or 0)
    lo, hi = npml + 3, nx - npml - 3
    # A link reaching 3 or more planes away (sub-cell openings) would leave a slab's two-plane
    # copy, so no cut goes through it.
    banned = np.zeros(nx + 1, dtype=bool)
    if getattr(grid, "n_links", 0):
        xa = x[np.asarray(grid.l_cell, dtype=np.int64)]
        xb = x[np.asarray(grid.l_nb, dtype=np.int64)]
        far = np.abs(xa - xb) >= 3
        for a_, b_ in set(zip(np.minimum(xa, xb)[far].tolist(), np.maximum(xa, xb)[far].tolist())):
            banned[a_ + 1:b_ + 1] = True
    planes = [0]
    for k in range(1, n_dev):
        first = max(lo, planes[-1] + 3)
        last = hi - 3 * (n_dev - 1 - k)
        if first > last:
            return None
        cand = np.arange(first, last + 1)
        cand = cand[~banned[cand]]
        if len(cand) == 0:
            return None
        target = grid.n_air * k / n_dev
        planes.append(int(cand[np.argmin(np.abs(start[cand] - target))]))
    planes.append(nx)
    if nx - planes[-2] < 3:
        return None
    cuts = start[planes].astype(np.int64)
    if np.any(np.diff(cuts) <= 0):
        return None
    halo = np.empty(2 * n_dev, dtype=np.int64)
    for k in range(n_dev):
        halo[2 * k] = start[max(planes[k] - 2, 0)]
        halo[2 * k + 1] = start[min(planes[k + 1] + 2, nx)]
    return cuts, halo


def _run_kept(lib, handle, grid, pulse, src_taps, rec_taps, n_steps):
    """One run on a kept grid: only the pulse, the source taps and the probes go over."""
    import ctypes as ct
    P = ct.POINTER
    ghost = grid.n_air
    pu = np.ascontiguousarray(pulse, dtype=np.float32)
    si = np.ascontiguousarray(src_taps[0], dtype=np.int32)
    sw = np.ascontiguousarray(src_taps[1], dtype=np.float32)
    recs = [rec_taps] if isinstance(rec_taps, tuple) else list(rec_taps)
    ri = np.full((len(recs), 8), ghost, dtype=np.int32)
    rw = np.zeros((len(recs), 8), dtype=np.float32)
    for r, (i, w) in enumerate(recs):
        ri[r, :len(i)] = i
        rw[r, :len(w)] = w
    out = np.zeros((n_steps, len(recs)), dtype=np.float32)
    frun = lib.aur_fdtd_session4m_run
    frun.restype = ct.c_int32
    frun.argtypes = [ct.c_void_p, P(ct.c_float), ct.c_int32, P(ct.c_int32), P(ct.c_float),
                     ct.c_int32, P(ct.c_int32), P(ct.c_float), ct.c_int32, ct.c_int32,
                     P(ct.c_float)]
    rc = _with_progress(lib, n_steps, lambda: frun(
        handle, pu.ctypes.data_as(P(ct.c_float)), len(pu), si.ctypes.data_as(P(ct.c_int32)),
        sw.ctypes.data_as(P(ct.c_float)), len(si), ri.ctypes.data_as(P(ct.c_int32)),
        rw.ctypes.data_as(P(ct.c_float)), len(recs), n_steps, out.ctypes.data_as(P(ct.c_float))))
    if rc != 0:
        raise RuntimeError("aur_fdtd_session4m_run failed (code %d%s)" % (
            rc, ": instability caught by the watchdog" if rc == 41 else ""))
    return out.astype(np.float64)


def _slim_kept_grid(grid):
    """Drop the host arrays of a grid its session holds on the devices.

    Only what places sources and probes is kept, which frees the host memory of a large
    scene."""
    from types import SimpleNamespace
    ph = np.asarray(grid.phi)
    cut = np.flatnonzero(ph != 1.0)
    grid.phi_cut = (cut, ph[cut])          # the cut cells' volumes, for source_taps
    for k in ("nb", "nb2", "K", "Gamma", "s_half", "phi", "c_center", "c_old", "c_now", "c_nb",
              "c_drv", "f_cell", "f_A", "f_l", "f_e", "f_g", "f_Asum", "r_cell", "r_A", "r_c1",
              "r_c2", "r_E", "r_G", "l_cell", "l_nb", "l_k", "l_ptr", "l_rows", "is4", "is4w",
              "i4w", "i4",
              "i2", "pml_axes", "cells"):
        if hasattr(grid, k):
            setattr(grid, k, None)
    v = grid.vox
    grid.vox = SimpleNamespace(origin=v.origin, dx=v.dx, shape=v.shape)


def _kept_session(lib, grid, devs, grid_args, link_args=()):
    """The native session of a kept grid, created at its first run and then reused.

    None, with a warning, if the library refuses it. link_args: the 5 tangential-link
    arguments of run5 (conformal_aniso), passed to aur_fdtd_session5m_create (ABI 2.7)."""
    import ctypes as ct
    hit = _KEEP["sessions"].get(id(grid))
    if hit is not None and hit[2] is grid and hit[0] is lib:
        return hit[1]
    n_dev = len(devs) if devs else 1
    if n_dev > 1:
        cut = slab_cuts(grid, n_dev)
        if cut is None:
            print("[Auralis] WARNING: kept FDTD grid: %d slabs impossible (too thin along x): "
                  "one device." % n_dev)
            n_dev, devs = 1, None
    if n_dev == 1:
        cuts = np.array([0, grid.n_air], dtype=np.int64)
        halo = np.array([0, grid.n_air], dtype=np.int64)
        dv = np.array([devs[0] if devs else 0], dtype=np.int32)
    else:
        cuts, halo = cut
        dv = np.ascontiguousarray(devs, dtype=np.int32)
    P = ct.POINTER
    fc = lib.aur_fdtd_session5m_create if link_args else lib.aur_fdtd_session4m_create
    fc.restype = ct.c_void_p
    fc.argtypes = ([ct.c_int32, P(ct.c_int32), P(ct.c_int64), P(ct.c_int64)]
                   + [P(ct.c_int32), P(ct.c_int32), P(ct.c_uint8),
                      P(ct.c_float), P(ct.c_float), P(ct.c_float), P(ct.c_float),
                      ct.c_float, ct.c_float, ct.c_float, ct.c_float, ct.c_int64,
                      ct.c_int64, P(ct.c_int32), P(ct.c_float), P(ct.c_float), P(ct.c_float),
                      P(ct.c_float),
                      ct.c_int64, P(ct.c_int32), P(ct.c_float), P(ct.c_float), P(ct.c_float),
                      P(ct.c_float), P(ct.c_float),
                      P(ct.c_int64), P(ct.c_int32), P(ct.c_float), P(ct.c_float), P(ct.c_float),
                      P(ct.c_int32), P(ct.c_int32), P(ct.c_int32)]
                   + ([ct.c_int64, P(ct.c_int32), P(ct.c_int64), P(ct.c_int32), P(ct.c_float)]
                      if link_args else [ct.c_int64])
                   + [P(ct.c_int32)])
    status = ct.c_int32(0)
    handle = fc(ct.c_int32(n_dev), dv.ctypes.data_as(P(ct.c_int32)),
                cuts.ctypes.data_as(P(ct.c_int64)), halo.ctypes.data_as(P(ct.c_int64)),
                *grid_args, *(list(link_args) if link_args else [ct.c_int64(0)]),
                ct.byref(status))
    if not handle:
        print("[Auralis] WARNING: kept FDTD grid refused by the library (code %d): a fresh "
              "upload per run." % status.value)
        return None
    _KEEP["sessions"][id(grid)] = (lib, handle, grid)
    _slim_kept_grid(grid)
    print("[Auralis] FDTD grid kept on %s for the next runs (%.1f M air cells)"
          % ("GPUs " + ",".join(str(int(d)) for d in dv) if n_dev > 1
             else "device %d" % int(dv[0]), grid.n_air / 1e6))
    return handle


def _multi_device_args(lib, grid, devs, n_links):
    """(aur_fdtd_run4m, or aur_fdtd_run5m with tangential links, and its leading ctypes
    arguments), or None with a warning."""
    import ctypes as ct
    why = None
    if not hasattr(lib, "aur_fdtd_run4m"):
        why = "this library has no aur_fdtd_run4m (ABI < 2.5): rebuild native/build_cuda.sh"
    elif n_links and not hasattr(lib, "aur_fdtd_run5m"):
        why = ("tangential links (conformal_aniso) need aur_fdtd_run5m (ABI 2.7): rebuild "
               "native/build_cuda.sh")
    cut = None if why else slab_cuts(grid, len(devs))
    if why is None and cut is None:
        why = "the grid is too thin along x for %d slabs" % len(devs)
    if why:
        print("[Auralis] WARNING: split FDTD on %s refused (%s): ONE device." % (devs, why))
        return None
    cuts, halo = cut
    dv = np.ascontiguousarray(devs, dtype=np.int32)
    P = ct.POINTER
    fnm = lib.aur_fdtd_run5m if n_links else lib.aur_fdtd_run4m
    fnm.restype = ct.c_int32
    head_t = [ct.c_int32, P(ct.c_int32), P(ct.c_int64), P(ct.c_int64)]
    run4_t = [P(ct.c_int32), P(ct.c_int32), P(ct.c_uint8),
              P(ct.c_float), P(ct.c_float), P(ct.c_float), P(ct.c_float),
              ct.c_float, ct.c_float, ct.c_float, ct.c_float, ct.c_int64,
              ct.c_int64, P(ct.c_int32), P(ct.c_float), P(ct.c_float), P(ct.c_float),
              P(ct.c_float),
              ct.c_int64, P(ct.c_int32), P(ct.c_float), P(ct.c_float), P(ct.c_float),
              P(ct.c_float), P(ct.c_float),
              P(ct.c_int64), P(ct.c_int32), P(ct.c_float), P(ct.c_float), P(ct.c_float),
              P(ct.c_int32), P(ct.c_int32), P(ct.c_int32)]
    tail_t = [P(ct.c_float), ct.c_int32, P(ct.c_int32), P(ct.c_float), ct.c_int32,
              P(ct.c_int32), P(ct.c_float), ct.c_int32, ct.c_int32, ct.c_int32, P(ct.c_float)]
    link_t = ([ct.c_int64, P(ct.c_int32), P(ct.c_int64), P(ct.c_int32), P(ct.c_float)]
              if n_links else [ct.c_int64])
    fnm.argtypes = head_t + run4_t + link_t + tail_t
    sizes = np.diff(cuts)
    print("[Auralis] FDTD split over GPUs %s: %s M air cells per slab" % (
        ",".join(str(d) for d in devs), "/".join("%.1f" % (v / 1e6) for v in sizes)))
    keep = (dv, cuts, halo)                     # alive while the call runs
    head = [ct.c_int32(len(devs)), dv.ctypes.data_as(P(ct.c_int32)),
            cuts.ctypes.data_as(P(ct.c_int64)), halo.ctypes.data_as(P(ct.c_int64))]
    _multi_device_args.keep = keep
    return fnm, head


def order_mask(grid):
    """Order class of every cell as the native kernels read it (uint8): 0 = order 2,
    1 = order 4, 2 = order 4 with the cell's own coefficients (wall closure)."""
    m = np.ascontiguousarray(grid.is4, dtype=bool).view(np.uint8)
    if int(getattr(grid, "n_w4", 0)):
        m = m.copy()
        m[grid.i4w] = 2
    return m


def wall4_supported(version: str) -> bool:
    """True if a library (aur_version string) runs the mask value 2 of the wall closure."""
    try:
        name, num = version.rsplit(" ", 1)
        v = tuple(int(x) for x in num.split(".")[:2])
    except ValueError:
        return False
    return v >= ((2, 9) if "cuda" in name else (2, 8))


def run_grid_native(grid: FdtdGrid, pulse: np.ndarray, src_taps, rec_taps,
                    n_steps: int, lib, n_threads: int = 0) -> np.ndarray:
    """run_grid_python's computation in the native library, in float32.

    rec_taps: a list of trilinear (idx, w)."""
    import ctypes as ct
    # Since ABI 2.0 the index arrays are int32 (a third less GPU memory). A library before
    # 2.0 expects int64 and would corrupt the run without an error, so fall back with a warning.
    nr = int(getattr(grid, "n_rfaces", 0))
    ver_ok = False
    vs = "?"
    try:
        lib.aur_version.restype = ct.c_char_p
        vs = lib.aur_version().decode()
        num = vs.rsplit(" ", 1)[-1].split(".")
        ver_ok = (int(num[0]), int(num[1])) >= (2, 0)
    except Exception:
        ver_ok = False
    if not ver_ok:
        print("[Auralis] WARNING: native lib '%s' < 2.0 (int32 index "
              "ABI); python fallback (slow). Rebuild with "
              "native/build.sh and native/build_cuda.sh." % vs)
        return run_grid_python(grid, pulse, src_taps, rec_taps,
                               n_steps).astype(np.float32)
    if int(getattr(grid, "n_w4", 0)) and not wall4_supported(vs):
        # a library without it reads the mask value 2 as plain order 4: a wrong field, no error
        print("[Auralis] WARNING: native lib '%s' predates the 4th-order wall closure "
              "(auralis-native 2.8 / auralis-cuda 2.9); python fallback (slow). Rebuild with "
              "native/build.sh and native/build_cuda.sh." % vs)
        return run_grid_python(grid, pulse, src_taps, rec_taps,
                               n_steps).astype(np.float32)
    _ENGINE_USED[0] = _lib_tag(lib)   # set after the ABI guard: this library
                                      # is the one that computes
    hit = _KEEP["sessions"].get(id(grid)) if _KEEP["depth"] > 0 else None
    if hit is not None and hit[2] is grid and hit[0] is lib:
        return _run_kept(lib, hit[1], grid, pulse, src_taps, rec_taps, n_steps)
    if getattr(grid, "nb", 0) is None:
        raise RuntimeError("this grid was handed over to the GPU (keep_grids) and has no host "
                           "copy left: no replay on another engine inside the series")
    fn = _bind_fdtd(lib)
    ghost = grid.n_air
    from . import gridnative
    nb = np.ascontiguousarray(grid.nb, dtype=np.int32)
    cn = gridnative.to_f32(grid.c_now)
    co = gridnative.to_f32(grid.c_old)
    cb = gridnative.to_f32(grid.c_nb)
    pu = np.ascontiguousarray(pulse, dtype=np.float32)
    si = np.ascontiguousarray(src_taps[0], dtype=np.int32)
    sw = np.ascontiguousarray(src_taps[1], dtype=np.float32)
    recs = [rec_taps] if isinstance(rec_taps, tuple) else list(rec_taps)
    n_rec = len(recs)
    ri = np.full((n_rec, 8), ghost, dtype=np.int32)
    rw = np.zeros((n_rec, 8), dtype=np.float32)
    for r, (i, w) in enumerate(recs):
        ri[r, :len(i)] = i
        rw[r, :len(w)] = w
    out = np.zeros((n_steps, n_rec), dtype=np.float32)
    P = ct.POINTER
    nf = int(getattr(grid, "n_faces", 0))
    if nr:
        rce = np.ascontiguousarray(grid.r_cell, dtype=np.int32)
        rA = np.ascontiguousarray(grid.r_A, dtype=np.float32)
        rc1 = np.ascontiguousarray(grid.r_c1, dtype=np.float32)
        rc2 = np.ascontiguousarray(grid.r_c2, dtype=np.float32)
        rE = np.ascontiguousarray(grid.r_E.reshape(-1), dtype=np.float32)
        rG = np.ascontiguousarray(grid.r_G.reshape(-1), dtype=np.float32)
    else:
        rce = np.zeros(1, np.int32)
        rA = rc1 = rc2 = np.zeros(1, np.float32)
        rE = np.zeros(4, np.float32)
        rG = np.zeros(2, np.float32)
    n_links = int(getattr(grid, "n_links", 0))
    if (getattr(grid, "order", 2) == 4 or getattr(grid, "pml_axes", None)
            or n_links):
        fn4 = lib.aur_fdtd_run5 if n_links else lib.aur_fdtd_run4
        fn4.restype = ct.c_int32
        argt = [P(ct.c_int32), P(ct.c_int32), P(ct.c_uint8),
                        P(ct.c_float), P(ct.c_float), P(ct.c_float),
                        P(ct.c_float),
                        ct.c_float, ct.c_float, ct.c_float, ct.c_float,
                        ct.c_int64,
                        ct.c_int64, P(ct.c_int32), P(ct.c_float),
                        P(ct.c_float), P(ct.c_float), P(ct.c_float),
                        ct.c_int64, P(ct.c_int32), P(ct.c_float),
                        P(ct.c_float), P(ct.c_float), P(ct.c_float),
                        P(ct.c_float),
                        P(ct.c_int64), P(ct.c_int32), P(ct.c_float),
                        P(ct.c_float), P(ct.c_float), P(ct.c_int32),
                        P(ct.c_int32), P(ct.c_int32),
                        P(ct.c_float), ct.c_int32,
                        P(ct.c_int32), P(ct.c_float), ct.c_int32,
                        P(ct.c_int32), P(ct.c_float), ct.c_int32,
                        ct.c_int32, ct.c_int32, P(ct.c_float)]
        link_t = [ct.c_int64, P(ct.c_int32), P(ct.c_int64), P(ct.c_int32), P(ct.c_float)]
        i_pulse = 33                  # links go after pml_locm, before pulse
        fn4.argtypes = argt[:i_pulse] + link_t + argt[i_pulse:] if n_links else argt
        if n_links:
            lr = np.ascontiguousarray(grid.l_rows, dtype=np.int32)
            lp = np.ascontiguousarray(grid.l_ptr, dtype=np.int64)
            ln = np.ascontiguousarray(grid.l_nb, dtype=np.int32)
            lk = np.ascontiguousarray(grid.l_k, dtype=np.float32)
            link_args = [ct.c_int64(len(lr)), lr.ctypes.data_as(P(ct.c_int32)),
                         lp.ctypes.data_as(P(ct.c_int64)), ln.ctypes.data_as(P(ct.c_int32)),
                         lk.ctypes.data_as(P(ct.c_float))]
        else:
            link_args = []
        nb2 = np.ascontiguousarray(grid.nb2, dtype=np.int32)
        m4 = order_mask(grid)
        cdrv = getattr(grid, "c_drv", None)
        if cdrv is None:
            cdrv = np.zeros(grid.n_air, dtype=np.float32)
        cdrv = gridnative.to_f32(cdrv)
        if nf:
            fce = np.ascontiguousarray(grid.f_cell, dtype=np.int32)
            fe = np.ascontiguousarray(grid.f_e, dtype=np.float32)
            fg = np.ascontiguousarray(grid.f_g, dtype=np.float32)
            fl = np.ascontiguousarray(grid.f_l, dtype=np.float32)
            fA = np.ascontiguousarray(grid.f_Asum, dtype=np.float32)
        else:
            fce = np.zeros(1, np.int32)
            fe = fg = fl = np.zeros(2, np.float32)
            fA = np.zeros(1, np.float32)
        axes = list(getattr(grid, "pml_axes", []) or [])
        cnt = np.zeros(3, dtype=np.int64)
        for k, ax in enumerate(axes):
            cnt[k] = len(ax["cells"])
        def _cat(key, dt):
            if not axes:
                return np.zeros(1, dt)
            return np.ascontiguousarray(
                np.concatenate([np.asarray(ax[key]) for ax in axes]),
                dtype=dt)
        pc = _cat("cells", np.int32)
        pb = _cat("b", np.float32)
        pa = _cat("a", np.float32)
        pap = _cat("a_psi", np.float32)
        pnm = _cat("nbm", np.int32)
        pnp = _cat("nbp", np.int32)
        plm = _cat("locm", np.int32)
        args = [nb.ctypes.data_as(P(ct.c_int32)),
                 nb2.ctypes.data_as(P(ct.c_int32)),
                 m4.ctypes.data_as(P(ct.c_uint8)),
                 cn.ctypes.data_as(P(ct.c_float)),
                 co.ctypes.data_as(P(ct.c_float)),
                 cb.ctypes.data_as(P(ct.c_float)),
                 cdrv.ctypes.data_as(P(ct.c_float)),
                 ct.c_float(grid.c4_c), ct.c_float(grid.c4_nb),
                 ct.c_float(grid.c4_nb2), ct.c_float(grid.lam2),
                 ct.c_int64(grid.n_air),
                 ct.c_int64(nf),
                 fce.ctypes.data_as(P(ct.c_int32)),
                 fe.ctypes.data_as(P(ct.c_float)),
                 fg.ctypes.data_as(P(ct.c_float)),
                 fl.ctypes.data_as(P(ct.c_float)),
                 fA.ctypes.data_as(P(ct.c_float)),
                 ct.c_int64(nr),
                 rce.ctypes.data_as(P(ct.c_int32)),
                 rA.ctypes.data_as(P(ct.c_float)),
                 rc1.ctypes.data_as(P(ct.c_float)),
                 rc2.ctypes.data_as(P(ct.c_float)),
                 rE.ctypes.data_as(P(ct.c_float)),
                 rG.ctypes.data_as(P(ct.c_float)),
                 cnt.ctypes.data_as(P(ct.c_int64)),
                 pc.ctypes.data_as(P(ct.c_int32)),
                 pb.ctypes.data_as(P(ct.c_float)),
                 pa.ctypes.data_as(P(ct.c_float)),
                 pap.ctypes.data_as(P(ct.c_float)),
                 pnm.ctypes.data_as(P(ct.c_int32)),
                 pnp.ctypes.data_as(P(ct.c_int32)),
                 plm.ctypes.data_as(P(ct.c_int32))] + link_args + [
                 pu.ctypes.data_as(P(ct.c_float)), ct.c_int32(len(pu)),
                 si.ctypes.data_as(P(ct.c_int32)),
                 sw.ctypes.data_as(P(ct.c_float)), ct.c_int32(len(si)),
                 ri.ctypes.data_as(P(ct.c_int32)),
                 rw.ctypes.data_as(P(ct.c_float)), ct.c_int32(n_rec),
                 ct.c_int32(n_steps), ct.c_int32(n_threads),
                 out.ctypes.data_as(P(ct.c_float))]
        devs = _fdtd_devices()
        i_tail = i_pulse + len(link_args)            # pulse, n, si, sw, n, ri, rw, n, ...
        sess = None
        if _KEEP["depth"] > 0 and hasattr(lib, "aur_fdtd_session4m_create") and (
                not n_links or hasattr(lib, "aur_fdtd_session5m_create")):
            sess = _kept_session(lib, grid, devs, args[:i_pulse], link_args)
        multi = None
        if sess is None and devs and len(devs) > 1:
            multi = _multi_device_args(lib, grid, devs, n_links)
        if sess is not None:
            frun = lib.aur_fdtd_session4m_run
            frun.restype = ct.c_int32
            frun.argtypes = [ct.c_void_p, P(ct.c_float), ct.c_int32, P(ct.c_int32),
                             P(ct.c_float), ct.c_int32, P(ct.c_int32), P(ct.c_float),
                             ct.c_int32, ct.c_int32, P(ct.c_float)]
            tail = args[i_tail:]                     # pulse, n, si, sw, n, ri, rw, n, steps, thr, out
            rc = _with_progress(lib, n_steps, lambda: frun(sess, *(tail[:9] + tail[10:])))
        elif multi is not None:
            fnm, head = multi
            mid = link_args if n_links else [ct.c_int64(0)]
            rc = _with_progress(lib, n_steps, lambda: fnm(*(head + args[:i_pulse] + mid
                                                             + args[i_tail:])))
        else:
            rc = _with_progress(lib, n_steps, lambda: fn4(*args))
        if rc in (42, 43):
            raise RuntimeError("aur_fdtd_run4m refused the slabs (code %d): %s" % (
                rc, "a cut through the x PML, a slab too thin, or a link leaving the slab"
                if rc == 42 else "tangential links without their arrays"))
        if rc != 0:
            if rc == 41:
                raise RuntimeError(
                    "FDTD instability caught by the watchdog: "
                    "slow-growing boundary mode. The wall filters are "
                    "checked for passivity in the grid's discrete time "
                    "(the known cause in closed rooms); "
                    "open domains keep a known GKS edge mode. "
                    "Workarounds: shorten the duration, raise the "
                    "material absorption, or turn the FDTD off (rays "
                    "only, validated). Please report the scene.")
            raise RuntimeError("aur_fdtd_run%d failed (code %d)" % (5 if n_links else 4, rc))
        return out.astype(np.float64)
    if nf or nr:
        fn2 = lib.aur_fdtd_run2
        fn2.restype = ct.c_int32
        if nf:
            fce = np.ascontiguousarray(grid.f_cell, dtype=np.int32)
            fe = np.ascontiguousarray(grid.f_e, dtype=np.float32)
            fg = np.ascontiguousarray(grid.f_g, dtype=np.float32)
            fl = np.ascontiguousarray(grid.f_l, dtype=np.float32)
            fA = np.ascontiguousarray(grid.f_Asum, dtype=np.float32)
        else:
            fce = np.zeros(1, np.int32)
            fe = fg = fl = np.zeros(2, np.float32)
            fA = np.zeros(1, np.float32)
        cdrv = np.ascontiguousarray(grid.c_drv, dtype=np.float32)
        rc = _with_progress(lib, n_steps, lambda: fn2(
                 nb.ctypes.data_as(P(ct.c_int32)),
                 cn.ctypes.data_as(P(ct.c_float)),
                 co.ctypes.data_as(P(ct.c_float)),
                 cb.ctypes.data_as(P(ct.c_float)),
                 cdrv.ctypes.data_as(P(ct.c_float)),
                 ct.c_int64(grid.n_air),
                 ct.c_int64(nf),
                 fce.ctypes.data_as(P(ct.c_int32)),
                 fe.ctypes.data_as(P(ct.c_float)),
                 fg.ctypes.data_as(P(ct.c_float)),
                 fl.ctypes.data_as(P(ct.c_float)),
                 fA.ctypes.data_as(P(ct.c_float)),
                 ct.c_int64(nr),
                 rce.ctypes.data_as(P(ct.c_int32)),
                 rA.ctypes.data_as(P(ct.c_float)),
                 rc1.ctypes.data_as(P(ct.c_float)),
                 rc2.ctypes.data_as(P(ct.c_float)),
                 rE.ctypes.data_as(P(ct.c_float)),
                 rG.ctypes.data_as(P(ct.c_float)),
                 pu.ctypes.data_as(P(ct.c_float)), ct.c_int32(len(pu)),
                 si.ctypes.data_as(P(ct.c_int32)),
                 sw.ctypes.data_as(P(ct.c_float)), ct.c_int32(len(si)),
                 ri.ctypes.data_as(P(ct.c_int32)),
                 rw.ctypes.data_as(P(ct.c_float)), ct.c_int32(n_rec),
                 ct.c_int32(n_steps), ct.c_int32(n_threads),
                 out.ctypes.data_as(P(ct.c_float))))
        if rc != 0:
            raise RuntimeError("aur_fdtd_run2 failed (code %d)" % rc)
        return out.astype(np.float64)
    rc = _with_progress(lib, n_steps, lambda: fn(
            nb.ctypes.data_as(P(ct.c_int32)),
            cn.ctypes.data_as(P(ct.c_float)),
            co.ctypes.data_as(P(ct.c_float)),
            cb.ctypes.data_as(P(ct.c_float)),
            ct.c_int64(grid.n_air),
            pu.ctypes.data_as(P(ct.c_float)), ct.c_int32(len(pu)),
            si.ctypes.data_as(P(ct.c_int32)),
            sw.ctypes.data_as(P(ct.c_float)), ct.c_int32(len(si)),
            ri.ctypes.data_as(P(ct.c_int32)),
            rw.ctypes.data_as(P(ct.c_float)), ct.c_int32(n_rec),
            ct.c_int32(n_steps), ct.c_int32(n_threads),
            out.ctypes.data_as(P(ct.c_float))))
    if rc != 0:
        raise RuntimeError("aur_fdtd_run failed (code %d)" % rc)
    return out.astype(np.float64)


# Backend that computed the last run, fallbacks included. It is written where the compute
# happens, not where the choice is made, so a run that fell back to the CPU cannot report "gpu".
_ENGINE_USED = [None]


def _lib_tag(lib):
    """Backend tag of a loaded library: "gpu", "cuda-emu" or "native"."""
    name = str(getattr(lib, "_name", "") or "").lower()
    if "cuda_emu" in name or "cuda-emu" in name:
        return "cuda-emu"
    return "gpu" if "cuda" in name else "native"


def _run_gpu_or_fallback(gpu_lib, need, *a, **k):
    """GPU run with a fallback: a runtime failure marks the GPU dead for the session, warns,
    and replays the same grid on the CPU."""
    from .. import native as _nat
    try:
        return run_grid_native(*a, lib=gpu_lib, **k)
    except RuntimeError as exc:
        _nat.mark_gpu_dead(str(exc))
    run, name = _pick_backend_impl("native", need)
    print("[Auralis] FDTD: replaying on '%s'%s"
          % (name, " (slow)" if name == "python" else ""))
    return run(*a, **k)


def _slab_grid(scene, vox, make, engine, pml_cfg, order, conf_on, aniso, src_pos, rcvs,
               src_axis, dx, smooth_apertures=False):
    """Build the wave grid in slabs, one per GPU or emulated device."""
    from .. import native as _nat
    from . import slabs
    path = os.environ.get("AURALIS_FDTD_SLABS_LIB") or (
        _nat.find_gpu_library() if engine in ("auto", "gpu") and _nat.gpu_available() else None)
    lib = _nat.load_library(path) if path else None
    if not slabs.available(lib):
        raise RuntimeError("a scene beyond 2^31 air cells needs the CUDA library 2.8 "
                           "(aur_fdtd_slabs_create) on its GPUs")
    devs = _fdtd_devices() or [0]
    from .conformal import subgrid_cap
    # One subgrid factor for every slab, set by the largest: a slab at factor 3 next to one
    # at factor 2 would hold two different corrections of the same scene.
    npml = int(pml_cfg.get("n", 0)) if pml_cfg else 0
    n_max = max(sb - sa for sa, sb in slabs.slab_boxes(vox.air, len(devs), npml)) * int(
        vox.shape[1]) * int(vox.shape[2])
    factor = 3 if 27 * n_max <= subgrid_cap() else 2
    if conf_on and factor < 3:
        print("[Auralis] conformal: the largest slab's subgrid is beyond AURALIS_SUBGRID_MAX "
              "(%.0f M > %.0f M subcells): every slab at factor 2 (one correction for the "
              "whole scene) - raise AURALIS_SUBGRID_MAX if RAM allows (~4 bytes/subcell)"
              % (27 * n_max / 1e6, subgrid_cap() / 1e6))

    def build(sub, psub):
        from .conformal import conformal_corrections
        cf = {}
        if conf_on:                     # not cached: a slab's arrays are tens of GB
            sweeps = 8 if smooth_apertures or not aniso else 0
            phi, face_w, cst = conformal_corrections(scene, sub, factor=factor, per_axis=aniso,
                                                     smooth_sweeps=sweeps)
            cf = {"phi": phi, "face_area_w": face_w, "excess_axis": cst.pop("excess_axis", None)}
        return make(sub, psub, cf)
    pts = [np.asarray(src_pos, dtype=np.float64)] + [np.asarray(r, dtype=np.float64) for r in rcvs]
    if src_axis is not None:
        u = np.asarray(src_axis, float) / np.linalg.norm(src_axis)
        pts += [pts[0] + dx * u, pts[0] - dx * u]          # the dipole's ends (h = 2 dx)
    return slabs.SlabGrid(vox, build, lib, devs, pml_cfg, order, pts)


def _dense_empty_lib(engine: str):
    """The CUDA library for the dense empty-box pass (dense.py), or None.

    GPU backend only: the CPU and Python engines keep the indexed empty grid.
    AURALIS_FDTD_EMPTY_DENSE=0 turns it off."""
    if os.environ.get("AURALIS_FDTD_EMPTY_DENSE", "1") == "0":
        return None
    from .. import native as _nat
    if os.environ.get("AURALIS_FDTD_DENSE_LIB"):       # the emulation, for tests
        lib = _nat.load_library(os.environ["AURALIS_FDTD_DENSE_LIB"])
        return lib if hasattr(lib, "aur_fdtd_dense_empty") else None
    if engine not in ("auto", "gpu"):
        return None
    try:
        if not _nat.gpu_available():
            return None
        path = _nat.find_gpu_library()
        lib = _nat.load_library(path) if path else None
        if (lib is None or not hasattr(lib, "aur_fdtd_dense_empty")
                or not int(lib.aur_cuda_available())):
            return None
        return lib
    except Exception:
        return None


def _pick_fdtd_backend(engine: str, grid=None):
    if getattr(grid, "wide_index", False):           # slabs.SlabGrid: its own session
        return grid.runner, "gpu-slabs"
    need = "aur_fdtd_run"
    if grid is not None:
        if getattr(grid, "n_links", 0):
            need = "aur_fdtd_run5"     # tangential apertures (conformal_aniso)
        elif getattr(grid, "order", 2) == 4 or getattr(grid, "pml_axes",
                                                       None):
            need = "aur_fdtd_run4"     # order 4, CPML, several probes
        elif getattr(grid, "n_faces", 0):
            need = "aur_fdtd_run2"
    return _pick_backend_impl(engine, need)


def _pick_backend_impl(engine: str, need: str):
    """(run function, backend name) of the best library that has `need`."""
    from .. import native as _nat
    err = ""
    err_n = ""
    if engine in ("auto", "gpu"):
        try:
            if not _nat.gpu_available():
                # honours AURALIS_GPU=0 and mark_gpu_dead after a runtime failure
                err = "gpu_available() False (env, driver or session)"
            else:
                path = _nat.find_gpu_library()
                if path:
                    lib = _nat.load_library(path)
                    if not hasattr(lib, need):
                        err = "symbol %s missing from %s" % (need, path)
                    elif not (hasattr(lib, "aur_cuda_available")
                              and int(lib.aur_cuda_available()) == 1):
                        err = ("aur_cuda_available() != 1 "
                               "(driver/context)")
                    else:
                        return (lambda *a, **k: _run_gpu_or_fallback(
                            lib, need, *a, **k), "gpu")
                else:
                    err = "libauralis_cuda not found"
        except Exception as exc:
            err = repr(exc)
        if engine == "gpu":
            raise RuntimeError("CUDA library unavailable: "
                               + err)
    if engine in ("auto", "native"):
        try:
            path = _nat.find_library()
            if not path:
                err_n = "libauralis not found"
            else:
                lib = _nat.load_library(path)
                if hasattr(lib, need):
                    return (lambda *a, **k: run_grid_native(*a, lib=lib,
                                                            **k),
                            "native")
                err_n = "symbol %s missing from %s" % (need, path)
        except Exception as exc:
            err_n = repr(exc)
        if engine == "native":
            raise RuntimeError("native library unavailable: "
                               + err_n)
    if engine == "auto" and (err or err_n):
        print("[Auralis] FDTD: falling back to python (SLOW). gpu: %s; "
              "native: %s. Rebuild native/build.sh (and "
              "build_cuda.sh) on THIS machine if the shipped "
              "libraries fail to load (glibc)."
              % (err or "not tried", err_n or "not tried"))
    return run_grid_python, "python"


# Free-field calibration (1/d convention, d/c delay)

_CAL_CACHE: dict = {}


def free_field_calibration(dx: float, c: float, pulse: np.ndarray,
                           n_steps: int, d_ref_cells: int = 12,
                           reg: float = 1e-3, order: int = 2):
    """Return the free-field filter, FFT size, reference distance in metres and band."""
    import hashlib
    backend = os.environ.get("AURALIS_CALIBRATION_BACKEND", "cpu")
    if backend not in ("cpu", "cuda"):
        raise ValueError("AURALIS_CALIBRATION_BACKEND must be cpu or cuda")
    key = (backend, float(dx), float(c), int(n_steps), int(d_ref_cells), float(reg), int(order),
           hashlib.sha1(np.ascontiguousarray(pulse, dtype=np.float64).tobytes()).hexdigest())
    from ..cachestats import count
    count("calibration", _cache_on() and key in _CAL_CACHE)
    if _cache_on() and key in _CAL_CACHE:
        C, n_fft, d_ref, band = _CAL_CACHE[key]
        return C.copy(), n_fft, d_ref, band.copy()
    out = _free_field_calibration(dx, c, pulse, n_steps, d_ref_cells, reg, order)
    if _cache_on():
        _cache_put(_CAL_CACHE, key, (out[0].copy(), out[1], out[2], out[3].copy()))
    return out


def _free_field_calibration(dx, c, pulse, n_steps, d_ref_cells, reg, order):
    """free_field_calibration without its cache."""
    d_ref = d_ref_cells * dx
    dt = _LAMBDA * dx / c
    a = np.abs(np.asarray(pulse, float))
    nz = np.nonzero(a > 1e-6 * (a.max() or 1.0))[0]
    support = int(nz[-1]) + 1 if len(nz) else 8
    t_need = (support + 6) * dt + d_ref / c
    # the first echo of the grid border must come after the window: half >= (c t + d) / (2 dx)
    half = int(np.ceil((c * t_need + d_ref) / (2.0 * dx))) + 3
    n_side = 2 * half + 1

    class _Vox:
        pass
    vox = VoxelGrid(solid=np.zeros((n_side,) * 3, bool),
                    mat=np.full((n_side,) * 3, -1, np.int32),
                    origin=np.array([-half * dx] * 3), dx=dx)
    vox.air = ~vox.solid
    g = FdtdGrid(vox, np.zeros(1), c, order=order)
    st = g.taps((0.0, 0.0, 0.0))
    rt = g.taps((d_ref, 0.0, 0.0))
    n_win = min(n_steps, int(np.floor(
        ((2 * half * dx - d_ref) / c * 0.98) / g.dt)),
        int(np.ceil(t_need / g.dt)) + 4)
    if os.environ.get("AURALIS_CALIBRATION_BACKEND") == "cuda":
        from ..gpu.calibration import calibration_trace
        p = calibration_trace(g, pulse, st, rt, n_win)
    else:
        p = run_grid_python(g, pulse, st, [rt], n_win)[:, 0]

    n_fft = int(2 ** np.ceil(np.log2(max(n_steps, n_win) * 2)))
    S = np.fft.rfft(p, n_fft)
    f = np.fft.rfftfreq(n_fft, g.dt)
    target = np.exp(-2j * np.pi * f * (d_ref / c)) / d_ref
    den = np.abs(S) ** 2 + reg * float(np.abs(S).max()) ** 2
    C = target * np.conj(S) / den
    band = np.abs(S) ** 2 / den          # effective Wiener band
    return C, n_fft, d_ref, band


@dataclass
class FdtdInfo:
    """Summary of a wave run: grid, timing, backend and corrections."""
    f_cross: float
    f_max_grid: float
    dx: float
    dt: float
    n_cells: int
    n_air: int
    n_steps: int
    runtime_s: float
    engine: str
    air_span: tuple = (0.0, 0.0, 0.0)   # voxelized air extent (m)
    is_open: bool = False
    order: int = 4
    absorber: str = "closed"   # closed | cpml | sponge
    conformal: bool = False    # conformal (fitted) cells used
    vol_gain_pct: float = 0.0  # donated volume / discrete air volume
    area_stair_pct: float = 0.0  # excess staircase area over the exact area
    missing: tuple = ()        # receivers outside the air (missing_rcv_ok): zero IRs
    rcv_omni: tuple = ()       # receivers of rcv_patterns left omni (dipole probe not in air)


def wave_dx(f_cross: float, speed_of_sound: float, ppw: float = 9.0) -> float:
    """Grid spacing of run_low_band for a crossover f_cross (grid band 1.5 f_cross)."""
    f_max = 1.5 * float(f_cross)
    return speed_of_sound / (ppw * f_max)


def _dipole_taps(grid, pos, axis, h):
    """Injection taps of a dipole: unit sources +1 / -1 at pos +/- h/2 along axis, shared
    cells merged."""
    u = np.asarray(axis, float)
    u = u / np.linalg.norm(u)
    p = np.asarray(pos, float)
    taps = getattr(grid, "source_taps", grid.taps)
    i1, w1 = taps(p + 0.5 * h * u)
    i2, w2 = taps(p - 0.5 * h * u)
    idx, inv = np.unique(np.concatenate([i1, i2]), return_inverse=True)
    w = np.bincount(inv, weights=np.concatenate([w1, -w2]))
    keep = np.abs(w) > 1e-12
    return idx[keep].astype(np.int64 if getattr(grid, "wide_index", False) else np.int32), w[keep]


def _first_order_filters(f, a_bands, h, c):
    """(a(f), 1 - a(f), 1/D(f)) for the pattern a + (1 - a) cos(theta).

    a is interpolated from the band weights in log frequency, omni (1) at 31.25 Hz and below.
    D = 2j sin(pi f h / c) is the on-axis gain of the grid dipole, inverted with a floor at
    20 Hz, where the dipole share vanishes anyway."""
    from ..acoustics.bands import CENTERS
    lc = np.log(np.concatenate([[31.25], CENTERS]))
    a = np.interp(np.log(np.maximum(f, 1.0)), lc,
                  np.concatenate([[1.0], np.asarray(a_bands, float)]))
    d = 2j * np.sin(np.pi * f * h / c)
    eps = 2.0 * np.sin(np.pi * 20.0 * h / c)
    return a, 1.0 - a, np.conj(d) / (np.abs(d) ** 2 + eps ** 2)


def wall_frame_angle(scene):
    """Rotation (rad) minimizing area-weighted sin²(2 theta) of horizontal normals.

    The fourth circular moment identifies perpendicular wall families regardless of
    winding. A vanishing moment leaves the grid unchanged.
    """
    t = np.asarray(scene.tri_verts, dtype=np.float64)
    n = np.cross(t[:, 1] - t[:, 0], t[:, 2] - t[:, 0])
    z = n[:, 0] + 1j * n[:, 1]
    area = np.abs(z)
    keep = area > 0
    moment = np.sum(area[keep] * (z[keep] / area[keep]) ** 4)
    if abs(moment) <= 1e-6 * area.sum():
        return 0.0
    return -float(np.angle(moment)) / 4


def grid_alignment_angle(scene, step_deg: float = 0.25, min_gain: float = 0.05):
    """(angle in rad, relative gain) of the rotation about z that minimises the area of the
    horizontal bounding box of the triangles. (0, 0) when the gain is below min_gain."""
    xy = np.asarray(scene.tri_verts, dtype=np.float64).reshape(-1, 3)[:, :2]
    xy = np.unique(np.round(xy, 6), axis=0)
    ths = np.radians(np.arange(0.0, 90.0, step_deg))
    c, s_ = np.cos(ths)[:, None], np.sin(ths)[:, None]
    xs = c * xy[None, :, 0] - s_ * xy[None, :, 1]
    ys = s_ * xy[None, :, 0] + c * xy[None, :, 1]
    area = np.ptp(xs, axis=1) * np.ptp(ys, axis=1)
    k = int(np.argmin(area))
    gain = 1.0 - area[k] / max(area[0], 1e-30)
    if gain < min_gain:
        return 0.0, 0.0
    return float(ths[k]), float(gain)


def wave_on_gpu(engine: str) -> bool:
    """Whether a wave run with this engine setting will compute on the GPU."""
    if engine not in ("auto", "gpu"):
        return False
    from .. import native as _nat
    try:
        return bool(_nat.gpu_available() and _nat.find_gpu_library())
    except Exception:
        return False


def check_wave_memory(vox, is_open, pml_n, engine, order, aniso, f_cross, c, duration, n_rec,
                      conformal=True, smooth_apertures=False):
    """Raise WaveMemoryError if the wave run would exceed host or GPU memory."""
    from ..gpu import memory as _mem
    key = (tuple(vox.shape), tuple(np.round(vox.origin, 9)), float(vox.dx), int(order),
           aniso, smooth_apertures)
    kept = _KEEP["depth"] > 0
    if kept and key in _KEEP.setdefault("mem_ok", set()):
        return                       # this series already holds the grid on the device
    counts = _mem.voxel_counts(vox.air, is_open, pml_n)
    lam = _LAMBDA4 if int(order) == 4 else _LAMBDA
    n_steps = int(np.ceil(duration * c / (lam * float(vox.dx)))) + 8
    on_gpu = wave_on_gpu(engine)
    devs = _fdtd_devices()
    n_dev = len(devs) if devs else 1
    slab = counts["n_air"] + 1 > np.iinfo(np.int32).max
    if not slab and devs:
        n_dev = len(set(devs))
    need = _mem.wave_bytes(counts, order=order, aniso=aniso,
                           dense_empty=bool(is_open) and _dense_empty_lib(engine) is not None,
                           kept=kept,
                           n_dev=n_dev, n_steps=n_steps, n_rec=n_rec, on_gpu=on_gpu,
                           conformal=conformal, smooth_apertures=smooth_apertures)
    bud = _mem.budget(on_gpu, devs)
    if on_gpu and bud["gpu"] is None:
        _mem.warn_once("[Auralis] WARNING: free GPU memory unknown (nvidia-smi did not "
                       "answer): the wave grid is held to %d cells. Set "
                       "BakeConfig.fdtd_max_cells (AURALIS_FDTD_MAX_CELLS) to choose "
                       "the limit." % _mem.LEGACY_MAX_CELLS)
        if counts["n_cells"] > _mem.LEGACY_MAX_CELLS:
            raise _mem.WaveMemoryError(
                "FDTD grid too large (%d cells > %d, free GPU memory unknown): lower the "
                "crossover frequency" % (counts["n_cells"], _mem.LEGACY_MAX_CELLS), need)
    why = _mem.fits(need, bud, on_gpu)
    if why:
        fc_fit = _mem.largest_fitting_fc(f_cross, need, bud, on_gpu)
        msg = ("FDTD grid too large for this machine: %d cells (%d of air) at %.0f Hz %s. "
               % (counts["n_cells"], counts["n_air"], f_cross, why)
               + ("A crossover of about %.0f Hz fits. " % fc_fit if fc_fit >= 30.0 else "")
               + "BakeConfig.fdtd_max_cells (AURALIS_FDTD_MAX_CELLS) overrides this "
                 "check.")
        print("[Auralis] WAVE RUN REFUSED: " + msg)
        raise _mem.WaveMemoryError(msg, need, fc_fit)
    if kept:
        _KEEP["mem_ok"].add(key)


def _run_low_band(scene, src_pos, rcv_pos, fs: int, duration: float,
                 f_cross: float, speed_of_sound: float,
                 ppw: float = 9.0, engine: str = "auto",
                 max_cells: int = 0,
                 boundary_filters: bool = True,
                 open_boundary: str = "auto",
                 sponge_cells: int = 0, order: int = 4,
                 boundary_absorber: str = "cpml",
                 pml_cells: int = 14,
                 conformal: bool = True,
                 transfer_freqs=None,
                 conformal_aniso: bool = False,
                 src_axis=None, src_first_order=None,
                 subsonic_hz=None, align_grid=None,
                 missing_rcv_ok: bool = False,
                 domain_points=None,
                 subcell_openings=None,
                 src_surface=None,
                 domain_box=None,
                 rcv_patterns=None,
                 wall_order4: Optional[bool] = None,
                 wall_frame=False, refine_openings=False,
                 refine_max_cells=120_000_000,
                 smooth_apertures=False, signed_wall_fit=False,
                 resonant_wall_fit=False) -> Tuple[np.ndarray, FdtdInfo]:
    """Return the low-band response and grid details for one or more receivers."""
    t0 = time.time()
    if rcv_patterns is not None and (src_axis is not None or src_surface is not None
                                     or transfer_freqs is not None):
        raise ValueError("rcv_patterns: a point source without its own pattern, IRs only")
    wall_order4 = resolve_wall_order4(wall_order4, order,
                                      isotropic_conformal(conformal, conformal_aniso, domain_box))
    if domain_box is not None:
        lo_b, hi_b = (np.asarray(v, dtype=np.float64) for v in domain_box)
        pts_b = np.vstack([np.asarray(src_pos, np.float64)[None]]
                          + [np.atleast_2d(np.asarray(rcv_pos, np.float64))])
        if not (np.all(hi_b > lo_b) and np.all(pts_b >= lo_b) and np.all(pts_b <= hi_b)):
            raise ValueError("domain_box must hold the source and every receiver")
        domain_box = (lo_b, hi_b)
    if align_grid is None:
        align_grid = os.environ.get("AURALIS_FDTD_ALIGN", "0") == "1"
    if align_grid and domain_box is not None:
        print("[Auralis] FDTD grid alignment IGNORED: a domain box is given")
        align_grid = False
    if align_grid or wall_frame:
        if wall_frame:
            if domain_box is not None or align_grid:
                raise ValueError("wall_frame requires a free grid orientation")
            th = wall_frame_angle(scene)
        else:
            th, gain = grid_alignment_angle(scene)
        if th != 0.0:
            import copy as _copy
            Rz = np.array([[np.cos(th), -np.sin(th), 0.0], [np.sin(th), np.cos(th), 0.0],
                           [0.0, 0.0, 1.0]])
            rotated = np.ascontiguousarray(np.asarray(scene.tri_verts, np.float64) @ Rz.T,
                                           dtype=np.float32)
            scene = _copy.copy(scene)           # keeps every attribute (mat_gamma, ...)
            scene.tri_verts = rotated
            src_pos = Rz @ np.asarray(src_pos, dtype=np.float64)
            rp = np.asarray(rcv_pos, dtype=np.float64)
            rcv_pos = rp @ Rz.T if rp.ndim > 1 else Rz @ rp
            if isinstance(rcv_pos, np.ndarray) and rcv_pos.ndim > 1:
                rcv_pos = [r for r in rcv_pos]
            if src_axis is not None:
                src_axis = Rz @ np.asarray(src_axis, dtype=np.float64)
            if domain_points is not None:
                domain_points = [Rz @ np.asarray(q, dtype=np.float64) for q in domain_points]
            if rcv_patterns is not None:
                rcv_patterns = [None if pt is None else
                                (Rz @ np.asarray(pt[0], dtype=np.float64), pt[1])
                                for pt in rcv_patterns]
            if wall_frame:
                print("[Auralis] FDTD wall frame rotation %.3f deg" % np.degrees(th))
            else:
                print("[Auralis] FDTD grid turned by %.2f deg about the vertical, along the "
                      "scene: horizontal box %.0f %% smaller" % (np.degrees(th), 100.0 * gain))
    f_max = 1.5 * float(f_cross)
    dx = wave_dx(f_cross, speed_of_sound, ppw)
    rcvs = np.atleast_2d(np.asarray(rcv_pos, dtype=np.float64))
    # Points the domain box is built around (6 dx of margin): source and receivers, or the
    # caller's own, since the dipole probes of a moving source must not move the grid.
    dom_pts = ([src_pos] + [r for r in rcvs] if domain_points is None
               else [src_pos] + [np.asarray(q, dtype=np.float64) for q in domain_points])
    single = np.asarray(rcv_pos, dtype=np.float64).ndim == 1
    n_main, rcv_dip = len(rcvs), []
    if rcv_patterns is not None:
        # Receivers with a first-order pattern get two more probes each, after the main ones,
        # at +- h/2 along the axis (h = 2 dx, the grid dipole of a directional source).
        if len(rcv_patterns) != n_main:
            raise ValueError("rcv_patterns: one entry per receiver")
        h_rd = 2.0 * dx
        extra = []
        for j, pt in enumerate(rcv_patterns):
            if pt is None:
                continue
            u = np.asarray(pt[0], dtype=np.float64)
            u = u / np.linalg.norm(u)
            k = n_main + len(extra)
            rcv_dip.append((j, k, k + 1, u, np.asarray(pt[1], dtype=np.float64)))
            extra += [rcvs[j] + 0.5 * h_rd * u, rcvs[j] - 0.5 * h_rd * u]
        if extra:
            rcvs = np.vstack([rcvs, np.asarray(extra)])
    vox = voxelize(scene, dx, src_pos,
                   include_points=dom_pts, box=domain_box)
    a = vox.air                          # air on a face of the box makes an open domain
    touches = bool(a[0].any() or a[-1].any() or a[:, 0].any() or a[:, -1].any()
                   or a[:, :, 0].any() or a[:, :, -1].any())
    is_open = touches and open_boundary != "closed"
    sigma = None
    pml_cfg = None
    g_border = 0.0
    absorber = "closed"
    if sponge_cells <= 0:
        lam_p = speed_of_sound / (f_max / 3.2)
        sponge_cells = int(np.clip(round(1.4 * lam_p / dx), 28, 56))
    if is_open:
        absorber = boundary_absorber if boundary_absorber in (
            "cpml", "sponge") else "cpml"
        marge = (pml_cells + 2) if absorber == "cpml" \
            else (sponge_cells + 2)
        vox = voxelize(scene, dx, src_pos, margin_cells=marge,
                       include_points=dom_pts, box=domain_box)
        if absorber == "cpml":
            pml_cfg = {"n": int(pml_cells)}
        else:
            sigma = make_sponge(vox.shape, dx, speed_of_sound,
                                n_cells=sponge_cells)
        g_border = 1.0
    n_cells = int(np.prod(vox.shape))
    if max_cells and int(max_cells) > 0:
        if n_cells > max_cells:
            raise ValueError("FDTD grid too large (%d cells > %d): "
                             "lower the crossover frequency"
                             % (n_cells, max_cells))
    else:
        aniso_early = (bool(conformal_aniso)
                       or os.environ.get("AURALIS_FDTD_CONFORMAL_ANISO") == "1"
                       or (domain_box is not None
                           and os.environ.get("AURALIS_FDTD_CONFORMAL_ANISO") != "0"))
        check_wave_memory(vox, is_open, pml_cells if absorber == "cpml" else 0, engine, order,
                          aniso_early, f_cross, speed_of_sound, duration, len(rcvs),
                          conformal=bool(conformal)
                          and os.environ.get("AURALIS_FDTD_CONFORMAL", "1") != "0",
                          smooth_apertures=smooth_apertures)
    # Sub-cell openings (gaps narrower than the voxel rule)
    sub_links = None
    if subcell_openings is None:
        subcell_openings = os.environ.get("AURALIS_FDTD_SUBCELL", "1") != "0"
    # Closed rooms only: in an open domain the enclosed pockets are the insides of buildings
    # and objects, and their whole shells would be searched for nothing.
    refinement = None
    if refine_openings:
        refinement = int(refine_max_cells)
        if refinement <= 0:
            raise ValueError("refine_max_cells must be positive")
    if refine_openings and (not subcell_openings or is_open):
        print("[Auralis] WARNING: opening refinement requires a closed scene and sub-cell links")
    if subcell_openings and not is_open:
        from . import subcell
        t_sc = time.time()
        vox, sub_links, sst = subcell.open_pockets(
            scene, vox, refine=refine_openings, refine_max_cells=refinement)
        for o in sst["opened"]:
            print("[Auralis] sub-cell opening: pocket of %.1f m3 joined to the air through "
                  "gaps narrower than the cell, conductance %.2f faces (h = dx/%d: %.2f, "
                  "dx/%d: %.2f), %d links between %d and %d mouth cells, CG %d/%d iterations, "
                  "flux balance %.1e, %.1f s"
                  % (o["m3"], o["w"], o["F"], o["w_h"], o["F"] // 2, o["w_2h"], o["n_links"],
                     o["n_mouth"][0], o["n_mouth"][1], o["cg_iter"][0], o["cg_iter"][1],
                     o["flux_balance"], o["t_s"]))
        closed = sst["n_pockets"] - len(sst["opened"])
        if closed:
            print("[Auralis] sub-cell openings: %d enclosed pocket(s) next to the air stay "
                  "closed (no gap in the geometry), %.1f s" % (closed, time.time() - t_sc))
    # Conformal cells: true volumes (donated by the solids) and exact face areas, folded
    # into the per-cell and per-face coefficients. The kernels stay the same, so Python,
    # C++ and CUDA keep computing the same thing.
    phi = None
    face_w = None
    excess_axis = None
    conf_on = bool(conformal) and os.environ.get(
        "AURALIS_FDTD_CONFORMAL", "1") != "0"
    vol_gain_pct = 0.0
    area_stair_pct = 0.0
    aniso_env = os.environ.get("AURALIS_FDTD_CONFORMAL_ANISO")
    aniso = bool(conformal_aniso) or aniso_env == "1"
    if domain_box is not None and conf_on and not aniso and aniso_env != "0":
        # A domain box is an outdoor scene. The default correction is stable there, but it
        # slows the waves that graze the ground and moves the ground dip by several dB (5 m
        # over a class D ground: up to 10 dB off, against 0.2 dB for the anisotropic one).
        print("[Auralis] domain box: the anisotropic conformal correction is used (the default "
              "one slows the waves that graze the ground and moves the ground dip)")
        aniso = True
        conformal_aniso = True
    # A scene beyond the int32 indices of one grid is built slab by slab (slabs.py), with the
    # conformal corrections computed on each slab's sub box.
    slab_mode = (os.environ.get("AURALIS_FDTD_SLABS", "0") == "1"
                 or int(np.count_nonzero(vox.air)) + 1 > np.iinfo(np.int32).max)
    if slab_mode and (sub_links is not None or sigma is not None):
        raise ValueError("slab-built wave grid: no sub-cell openings and no sponge layer "
                         "(CPML only)")
    if conf_on and not slab_mode:
        try:
            t_cf = time.time()
            sweeps = 8 if smooth_apertures or not aniso else 0
            phi, face_w, cst, reused = cached_conformal(
                scene, vox, per_axis=aniso, smooth_sweeps=sweeps)
            excess_axis = cst.pop("excess_axis", None)
            n_wf = cst["n_faces_data"]
            a_map = cst["area_mapped_m2"]
            if n_wf > 0 and a_map > 0:
                area_stair_pct = 100.0 * (n_wf * dx * dx / a_map - 1.0)
            vol_gain_pct = cst["vol_gain_pct"]
            print("[Auralis] conformal FDTD: volume +%.2f %% "
                  "(%.2f m3 recovered, %.3f m3 orphaned), staircase "
                  "area -> exact %+.1f %% over %d faces (%.1f m2 true, "
                  "%.2f m2 dropped), subgrid x%d, %.1f s"
                  % (vol_gain_pct, cst["vol_donated_m3"],
                     cst["vol_orphan_m3"], area_stair_pct, n_wf,
                     cst["area_true_m2"], cst["area_dropped_m2"],
                     cst["factor"], time.time() - t_cf)
                  + (" (reused: same grid as the previous run)" if reused else ""))
            if cst["n_faces_capped"] or cst["n_phi_capped"]:
                print("[Auralis] conformal: %d faces and %d volumes "
                      "capped (w<=3, phi<=4) -- very oblique corners."
                      % (cst["n_faces_capped"], cst["n_phi_capped"]))
        except Exception as exc:
            phi = face_w = excess_axis = None
            print("[Auralis] conformal UNAVAILABLE (%s): plain "
                  "staircase grid (nrmq). Please report with the scene."
                  % exc)
            conf_on = False
    if resonant_wall_fit:
        if os.environ.get("AURALIS_FDTD_RESONANT", "1") == "0":
            raise ValueError("resonant_wall_fit needs resonant wall sections")
        signed_wall_fit = True
    if signed_wall_fit and not boundary_filters:
        raise ValueError("signed_wall_fit requires boundary filters")
    if boundary_filters:
        # Diffuse-field fit (inverse Paris formula): the same target gamma as
        # the specular reflection R(theta, f) of the geometric engine.
        from ..acoustics.bands import CENTERS as _BC
        from ..acoustics.reflection import fit_admittance_complex, fit_admittance_random
        nm = len(scene.absorption)
        gi = np.zeros(nm)
        fA = np.zeros((nm, 2))
        fL = np.ones((nm, 2))
        filt_res = [None] * nm
        refit = [None] * nm                    # (alpha, bands) of random-incidence fits
        res_on = os.environ.get("AURALIS_FDTD_RESONANT", "1") != "0"
        for m in range(nm):
            mg_all = getattr(scene, "mat_gamma", None)
            if mg_all is not None and m < len(mg_all) and \
                    mg_all[m] is not None:
                # precomputed branches (gi, A (2,), l (2,)), such as a
                # multi-angle fit, are used as they are
                gi[m], fA[m], fL[m] = mg_all[m]
                continue
            spec = None
            mp = getattr(scene, "mat_phys", None)
            if mp is not None and m < len(mp):
                spec = mp[m]
            if spec and _phys_fit_mode() == "anchored" and not any(
                    str(la.get("model", "")) == "panel" for la in poromat_layers(spec)):
                # the continuous anchored fit, for comparisons only
                from ..acoustics import poromat
                from ..acoustics.reflection import alpha_random
                lam_o = _LAMBDA4 if int(order) == 4 else _LAMBDA
                dt_est = lam_o * dx / speed_of_sound
                sp_n = poromat.normalize_spec(spec)
                if spec.get("inferred"):
                    afull = getattr(scene, "mat_alpha_full", None)
                    afull = afull[m] if afull and m < len(afull) else None
                    fb, ab = afull if afull is not None else (_BC, scene.absorption[m])
                else:
                    fb = np.geomspace(20.0, 1.2 * f_max, 64)
                    ab = alpha_random(poromat.gamma_full(sp_n, fb))
                gi[m], fA[m], fL[m] = fit_admittance_random(
                    ab, fb, f_hi=f_max, l_max=0.6 / dt_est,
                    gamma_target=lambda ff, sp=sp_n: poromat.gamma_full(sp, ff),
                    dt=dt_est)
                continue
            if spec:
                from ..acoustics import poromat
                spec = poromat.normalize_spec(spec)
                fg = np.geomspace(30.0, 1.2 * f_max, 48)
                lam_o = _LAMBDA4 if int(order) == 4 else _LAMBDA
                dt_est = lam_o * dx / speed_of_sound
                secs = []
                if res_on:
                    secs, g_res, f_res = poromat.resonant_sections(
                        spec, f_lo=30.0, f_hi=1.2 * f_max)
                if secs:
                    # Panel: the resonant section is pre-compensated for the
                    # grid. The branches are fitted against the full target with
                    # the section in the discrete model, the section is polished
                    # with the branches frozen, then the branches are refitted.
                    from ..acoustics.reflection import polish_resonant
                    g_full = poromat.gamma_full(spec, f_res)
                    gi[m], fA[m], fL[m] = fit_admittance_complex(
                        f_res, g_full, l_max=0.6 / dt_est, dt=dt_est,
                        lam=lam_o, res_sections=secs)
                    for si_ in range(len(secs)):
                        others = secs[:si_] + secs[si_ + 1:]
                        one = polish_resonant(
                            f_res, g_full, [secs[si_]], gi[m], fA[m],
                            fL[m], dt_est, lam_o, fixed=others)
                        secs = secs[:si_] + one + secs[si_ + 1:]
                    gi[m], fA[m], fL[m] = fit_admittance_complex(
                        f_res, g_full, l_max=0.6 / dt_est, dt=dt_est,
                        lam=lam_o, res_sections=secs)
                    s5 = secs[0]
                    b_, w2_ = float(s5[-2]), float(s5[-1])
                    a_ = float(s5[0])
                    nm_lbl = scene.mat_names[m] if m < len(
                        scene.mat_names) else str(m)
                    print("[Auralis] resonant wall '%s': f0=%.0f Hz "
                          "Q=%.2f a=%.1f (panel, %d section(s), "
                          "grid pre-compensated)"
                          % (nm_lbl, np.sqrt(w2_) / (2 * np.pi),
                             np.sqrt(w2_) / max(b_, 1e-9), a_,
                             len(secs)))
                    filt_res[m] = secs
                else:
                    # Any other physical model (porous stacks, screens, perforated
                    # sheets, measured complex tables, inferred models) gets the passive
                    # discrete wall that best follows it (fit_physical_wall). gamma_full
                    # reads measured complex tables too, unlike gamma_normal.
                    nm_lbl = scene.mat_names[m] if m < len(scene.mat_names) else str(m)
                    gi[m], fA[m], fL[m], wsecs, how, werr = fit_physical_wall(
                        lambda ff, sp=spec: poromat.gamma_full(sp, ff), f_max, dt_est,
                        lam_o, key=repr(spec))
                    if wsecs:
                        filt_res[m] = list(wsecs)
                    if how != "complex" or werr > 0.05:
                        print("[Auralis] wall of '%s': %s (discrete |R - R_model| %.3f in "
                              "the wave band)" % (nm_lbl, how, werr))
            else:
                afull = getattr(scene, "mat_alpha_full", None)
                afull = afull[m] if afull and m < len(afull) else None
                if afull is not None:
                    # With the full tabulated curve (third octaves from 20 Hz)
                    # the wave band follows the real shape below the first
                    # octave instead of a flat extension.
                    fb, ab = afull
                    refit[m] = (ab, fb)
                    gi[m], fA[m], fL[m] = _fit_random_cached(ab, fb, f_max)
                else:
                    refit[m] = (scene.absorption[m], _BC)
                    gi[m], fA[m], fL[m] = _fit_random_cached(scene.absorption[m], _BC, f_max)
        # Passivity in the grid's discrete time, where a fit passive in continuous time
        # can still create energy. Passive fits are left untouched.
        dt_g = (_LAMBDA4 if int(order) == 4 else _LAMBDA) * float(vox.dx) / speed_of_sound
        for m in range(nm):
            if filt_res[m]:
                # Resonant sections: exact in z, l <= 0.6/dt, but Re(Y) misses their DC pole.
                # In a closed room a negative residue makes the uniform pressure grow; in an
                # open domain that mode leaves through the absorbing layer.
                if is_open:
                    continue
                pinned, k_dc = pin_dc_residue(filt_res[m], dt_g)
                if pinned != list(filt_res[m]):
                    filt_res[m] = pinned
                    nm_lbl = scene.mat_names[m] if m < len(scene.mat_names) else str(m)
                    print("[Auralis] WARNING: wall filter of '%s' had a negative mass at DC "
                          "(residue %.3g: the room's uniform pressure grows without bound): "
                          "residue raised to its rounding margin." % (nm_lbl, k_dc))
                continue
            if signed_wall_fit and refit[m] is not None:
                from .wall_fit import fit
                try:
                    base = gi[m], fA[m], fL[m]
                    model, old_error, new_error = fit(*refit[m], f_max, dt_g, base=base)
                    if new_error > old_error:
                        raise ValueError("higher absorption error")
                    if _nyquist_drive(model[1], [], dt_g, speed_of_sound * dt_g / vox.dx) >= 4:
                        raise ValueError("excessive explicit drive at Nyquist")
                except ValueError as exc:
                    print(f"[Auralis] WARNING: signed wall fit rejected for material {m} "
                          f"({exc}), keeping the standard fit.")
                else:
                    gi[m], fA[m], fL[m] = model
                    if resonant_wall_fit:
                        from .wall_fit import resonant_fit
                        lam = speed_of_sound * dt_g / vox.dx
                        try:
                            peak, sections = resonant_fit(*refit[m], f_max, dt_g, lam, model)
                        except (ValueError, np.linalg.LinAlgError) as exc:
                            print(f"[Auralis] WARNING: resonance rejected for material {m} "
                                  f"({exc}), keeping the signed fit.")
                        else:
                            gi[m], fA[m], fL[m] = peak
                            filt_res[m] = sections
            low, f_low = wall_passivity(gi[m], fA[m], fL[m], dt_g)
            if low >= 0.0:
                continue
            # The explicit high-pass branch over-subtracts at low frequency, by
            # (1/(1 - e^-l dt) - 1/2) l dt instead of 1 (31 % at l dt = 2). Stiff
            # poles are capped first, then g_inf takes the remainder.
            low0, a125_0 = low, _alpha_at(gi[m], fA[m], fL[m], 125.0)
            if refit[m] is not None:
                r = _fit_random_cached(refit[m][0], refit[m][1], f_max, l_max=0.6 / dt_g)
                low_r, _f = wall_passivity(*r, dt_g)
                if low_r > low:
                    (gi[m], fA[m], fL[m]), low = r, low_r
            how = "poles capped at 0.6/dt" if low >= 0.0 else ""
            if low < 0.0:
                gi[m] += 1.05 * (-low)
                how += ("%sg_inf raised by %.1e (alpha at 125 Hz %.4f -> %.4f)"
                        % ("; " if how else "", 1.05 * (-low), a125_0,
                           _alpha_at(gi[m], fA[m], fL[m], 125.0)))
            nm_lbl = (scene.mat_names[m] if m < len(scene.mat_names)
                      else str(m))
            print("[Auralis] WARNING: wall filter of '%s' was ACTIVE on the "
                  "grid (discrete admittance %+.1e at %.0f Hz: it creates "
                  "energy, the slow boundary mode of near-rigid rooms): %s."
                  % (nm_lbl, low0, f_low, how))
        # Quasi-DC damping of the physical walls in a closed room. A rigid-backed physical
        # model is rigid at DC (gamma -> 0). The room's quasi-DC mode is then undamped, and
        # the smallest numerical error makes it drift and grow (+20 dB below 10 Hz within
        # seconds, then leaking into the octaves). Alpha-only fits keep a DC conductance, and
        # in an open domain the mode leaves through the absorbing layer. The second-order
        # section a jw / ((jw)^2 + b jw + w0^2), w0 = 2 pi 0.2 Hz, b = 2 pi 4 Hz, a = g b, is a
        # conductance g = 0.01 from ~0.5 to ~3 Hz and ~1e-5 at 125 Hz. It damps the drift
        # without touching the octaves. AURALIS_FDTD_DC_DAMP=0 turns it off.
        dc_g = float(os.environ.get("AURALIS_FDTD_DC_DAMP", "0.01"))
        if not is_open and dc_g > 0.0:
            b_dc, w2_dc = 2.0 * np.pi * 4.0, (2.0 * np.pi * 0.2) ** 2
            for m in range(nm):
                if refit[m] is not None:
                    continue                 # alpha-only fit: its own DC conductance
                filt_res[m] = list(filt_res[m] or []) + [(dc_g * b_dc, b_dc, w2_dc)]
        if not any(filt_res):
            filt_res = None
        grid_key = None
        if _KEEP["depth"] > 0:
            # everything the grid depends on (the conformal arrays follow from the grid itself)
            grid_key = ("scene", _geometry_key(scene), float(dx), tuple(np.round(vox.origin, 12)),
                        vox.shape, _air_key(vox.air), bool(conf_on), aniso, smooth_apertures,
                        int(order), repr(pml_cfg), None if sigma is None else int(sponge_cells),
                        float(g_border), float(speed_of_sound), gi.tobytes(), fA.tobytes(),
                        fL.tobytes(), repr(filt_res), wall_order4, refinement)
        if slab_mode:
            grid = _slab_grid(scene, vox, lambda sub, psub, cf: FdtdGrid(
                sub, gi, speed_of_sound, filt_mat=(gi, fA, fL), sigma=None,
                gamma_border=g_border, order=order, pml=psub, filt_res=filt_res,
                wall_order4=wall_order4, **cf),
                engine, pml_cfg, order, conf_on, aniso, src_pos, rcvs, src_axis, dx,
                smooth_apertures)
        else:
            grid = _kept_grid(grid_key, lambda: FdtdGrid(
                vox, gi, speed_of_sound, filt_mat=(gi, fA, fL), sigma=sigma,
                gamma_border=g_border, order=order, pml=pml_cfg, phi=phi, face_area_w=face_w,
                filt_res=filt_res, excess_axis=excess_axis, extra_links=sub_links,
                wall_order4=wall_order4))
    else:
        alpha_low = scene.absorption[:, :2].mean(axis=1)
        grid_key = None
        if _KEEP["depth"] > 0:
            grid_key = ("plain", _geometry_key(scene), float(dx), tuple(np.round(vox.origin, 12)),
                        vox.shape, _air_key(vox.air), bool(conf_on), int(order), repr(pml_cfg),
                        None if sigma is None else int(sponge_cells), float(g_border),
                        float(speed_of_sound), np.asarray(alpha_low).tobytes(), wall_order4,
                        bool(aniso), smooth_apertures, refinement)
        if slab_mode:
            grid = _slab_grid(scene, vox, lambda sub, psub, cf: FdtdGrid(
                sub, gamma_from_alpha(alpha_low), speed_of_sound, sigma=None,
                gamma_border=g_border, order=order, pml=psub, wall_order4=wall_order4, **cf),
                engine, pml_cfg, order, conf_on, aniso, src_pos, rcvs, src_axis, dx,
                smooth_apertures)
        else:
            grid = _kept_grid(grid_key, lambda: FdtdGrid(
                vox, gamma_from_alpha(alpha_low), speed_of_sound, sigma=sigma,
                gamma_border=g_border, order=order, pml=pml_cfg, phi=phi, face_area_w=face_w,
                excess_axis=excess_axis, extra_links=sub_links, wall_order4=wall_order4))
    if wall_order4 and not slab_mode and grid.is4 is not None:
        # a kept grid handed to its session has no order mask left, so this prints once
        print("[Auralis] 4th-order wall closure: %d cells at order 4 (%d with their own "
              "coefficients), %d at order 2 (absorbing layers, their collar, sponge)"
              % (len(grid.i4) + grid.n_w4, grid.n_w4, len(grid.i2)))
    del phi, face_w, excess_axis, sub_links   # held by the grid: free them before the run
    n_steps = int(np.ceil(duration / grid.dt)) + 8
    pulse = source_pulse(grid.dt, f_max / 3.2, n_steps)
    if src_surface is not None:
        if is_open:
            raise ValueError("a vibrating surface needs a closed room (open wave domain)")
        if slab_mode:
            raise ValueError("a vibrating surface needs a grid below 2^31 air cells")
        k = (src_surface if isinstance(src_surface, (int, np.integer))
             else list(scene.mat_names).index(str(src_surface)))
        st = surface_taps(grid, scene, int(k))
        print("[Auralis] wave band: vibrating surface '%s' (%d air cells beside it)"
              % (scene.mat_names[int(k)], len(st[0])))
        src_axis = None
    else:
        st = grid.source_taps(src_pos)
        if hasattr(grid, "volumes"):
            i_p, w_p = grid.taps(src_pos)
            vol = float(np.sum(w_p * grid.volumes(i_p)))   # volume factor at the source
        else:
            vol = 1.0
        if abs(vol - 1.0) > 1e-3:
            print("[Auralis] wave band: the source sits in the walls' cut layer (volume factor "
                  "%.3f): its injection is divided by the cells' volumes (without this it "
                  "would radiate %+.2f dB too much)" % (vol, 20.0 * np.log10(vol)))
    missing = []
    if missing_rcv_ok:
        rts = []
        for k, r in enumerate(rcvs[:n_main]):
            try:
                rts.append(grid.taps(r))
            except ValueError:
                missing.append(k)
                rts.append(st)            # recorded anywhere, zeroed at the end
    else:
        rts = [grid.taps(r) for r in rcvs[:n_main]]
    rcv_omni = []
    for j, kp, km, _u, _a in rcv_dip:
        try:
            if j in missing:
                raise ValueError("receiver outside the air")
            t_p, t_m = grid.taps(rcvs[kp]), grid.taps(rcvs[km])
        except ValueError:
            # read at the receiver itself (harmless in every pass); the column stays omni
            rcv_omni.append(j)
            rcvs[kp] = rcvs[km] = rcvs[j]
            t_p = t_m = rts[j]
        rts += [t_p, t_m]
    if rcv_omni:
        print("[Auralis] WARNING: %d of %d directional receiver(s) too close to a surface "
              "(dipole probes outside the air): OMNI below the crossover there."
              % (len(rcv_omni), len(rcv_dip)), flush=True)
    rcv_dip = [d for d in rcv_dip if d[0] not in rcv_omni]
    st_d, h_dip = None, 2.0 * dx
    if src_axis is not None and src_first_order is not None and transfer_freqs is None:
        try:
            st_d = _dipole_taps(grid, src_pos, src_axis, h_dip)
        except ValueError as exc:
            print("[Auralis] WARNING: directional source impossible in the wave band "
                  "(%s, too close to a surface): OMNI below the crossover." % exc)
    _amean = scene.absorption[:, :3].mean(axis=1)
    _rigid = [scene.mat_names[i] for i in np.unique(scene.tri_mat)
              if _amean[i] < 0.03]
    if _rigid and duration > 1.5:
        print("[Auralis] note: near-rigid materials in the wave band "
              "(low-frequency alpha < 0.03): %s. Their wall filters "
              "are checked for passivity on the grid (repairs are "
              "reported above); the watchdog still stops a run "
              "cleanly if a boundary mode grows. Realistic values "
              "(furnished room: 0.05-0.15) also sound truer."
              % ", ".join(_rigid))
    _vair = float(grid.n_air) * grid.dx ** 3
    _tvr = np.asarray(scene.tri_verts, float).reshape(-1, 3)
    _vbox = float(np.prod(_tvr.max(0) - _tvr.min(0)))
    if _vbox > 1.0 and _vair < 0.25 * _vbox:
        print("[Auralis] WARNING: the air connected to the SOURCE is "
              "only %.1f m3 (%.0f %% of the scene) -- source probably "
              "boxed in (corner, furniture, niche): voxelization "
              "inflates every surface by ~%.0f cm. Move the source at "
              "least %.0f cm away from any surface, otherwise the "
              "whole rest of the room counts as 'outside the air'."
              % (_vair, 100 * _vair / _vbox, 87 * grid.dx,
                 2 * 100 * grid.dx))
    if is_open and duration > 1.5:
        print("[Auralis] WARNING: open FDTD domain (leaky room or "
              "source/mic outside) over %.1f s -- envelope not "
              "validated on long durations; the watchdog will stop "
              "cleanly if an instability shows up."
              % duration)
    runner, eng_asked = _pick_fdtd_backend(engine, grid)
    _ENGINE_USED[0] = None
    p = runner(grid, pulse, st, rts, n_steps)          # (n_steps, n_rcv)
    if not is_open:
        # an open domain may hear a far echo after a silence: no such check there
        check_late_rise(p, grid.dt)
    p_d = None if st_d is None else runner(grid, pulse, st_d, rts, n_steps)
    if p_d is not None and not is_open:
        check_late_rise(p_d, grid.dt, "dipole run of the wave band")
    dip_of = {j: (kp, km, u, a) for j, kp, km, u, a in rcv_dip}
    if slab_mode:
        grid.close()                     # free the devices for the empty-box pass
    # Only its scalars are used from here on. Dropping the arrays before the empty-grid
    # pass of open domains avoids holding two grids at once, the RAM peak.
    grid = SimpleNamespace(dt=grid.dt, n_air=grid.n_air, order=grid.order)
    # the backend that actually computed, after any fallback
    eng_used = _ENGINE_USED[0] or eng_asked
    if eng_used != eng_asked:
        print("[Auralis] FDTD: REAL backend '%s' (asked: '%s') -- a "
              "fallback took place." % (eng_used, eng_asked))

    C, n_fft, _, band = free_field_calibration(dx, speed_of_sound,
                                               pulse, n_steps, order=order)
    # The calibrated source is flat down to ~5 Hz. Below its first mode a closed room is
    # pressurised: a flat volume acceleration gives a pressure rising as 1/f^2. Walls rigid at
    # DC keep that content for seconds, and its truncation at the end of the IR leaks into the
    # 63-125 Hz analysis bands. No real loudspeaker radiates there, so a causal 4th-order
    # Butterworth high-pass at AURALIS_FDTD_SUBSONIC_HZ (16 Hz, 0 = off) does what its roll-off
    # would do (-0.02 dB at 44 Hz, -40 dB at 5 Hz). Open domains are not pressurised and
    # transfer functions (transfer_freqs) are not filtered either.
    # subsonic_hz=0 is for callers that remove the DC term with a zero-phase filter (field
    # animation: a causal roll-off would leave a 10-20 Hz transient on the frames).
    f_ss = float(os.environ.get("AURALIS_FDTD_SUBSONIC_HZ", "16")
                 if subsonic_hz is None else subsonic_hz)
    subsonic = 1.0
    if not is_open and f_ss > 0.0:
        subsonic = subsonic_highpass(np.fft.rfftfreq(n_fft, grid.dt), f_ss)
    if is_open:
        # Scattered-field decomposition: a second pass on the same grid left
        # empty cancels the residual echo of the absorbing border exactly, and the
        # ideal direct sound is added back in closed form.
        def _empty_grid():
            vempty = VoxelGrid(solid=np.zeros(vox.shape, bool),
                               mat=np.full(vox.shape, -1, np.int32),
                               origin=vox.origin, dx=dx)
            vempty.air = ~vempty.solid
            return FdtdGrid(vempty, np.zeros(1), speed_of_sound,
                            sigma=sigma, gamma_border=g_border,
                            order=order, pml=pml_cfg)
        # Dense pass (12 bytes a cell, split over the same GPUs, about twice as fast) unless
        # the grids are kept: the animated wave band reuses its indexed empty grid instead of
        # rebuilding tables every run. Always dense for a slab-built scene.
        devs = _fdtd_devices()
        use_dense = sigma is None and (slab_mode or _KEEP["depth"] <= 0)
        dlib = _dense_empty_lib(engine) if use_dense else None
        p0 = None
        if dlib is not None:
            from . import dense
            try:
                box = dense.DenseBox(vox.shape, vox.origin, dx)
                rt0s = [box.taps(r) for r in rcvs]
                kw0 = dict(lib=dlib, shape=vox.shape, origin=vox.origin, dx=dx,
                           c=speed_of_sound, order=order, pml=pml_cfg, g_border=g_border,
                           pulse=pulse, rec_taps=rt0s, n_steps=n_steps,
                           devs=devs if devs and len(devs) > 1 else None)
                p0 = dense.run_empty(src_taps=box.taps(src_pos), **kw0)
                if p_d is not None:
                    p0_d = dense.run_empty(src_taps=dense.dipole_taps(box, src_pos, src_axis,
                                                                      h_dip), **kw0)
            except (ValueError, RuntimeError) as exc:
                print("[Auralis] dense empty-box pass UNAVAILABLE (%s): indexed empty grid"
                      % exc)
                p0 = None
        if p0 is None and slab_mode:
            raise RuntimeError("slab-built wave grid: the empty-box pass needs the dense "
                               "kernel of the CUDA library (aur_fdtd_dense_empty)")
        if p0 is None:
            gempty = _kept_grid(None if _KEEP["depth"] <= 0 else (
                "empty", float(dx), tuple(np.round(vox.origin, 12)), vox.shape, int(order),
                repr(pml_cfg), None if sigma is None else int(sponge_cells), float(g_border),
                float(speed_of_sound)), _empty_grid)
            st0 = gempty.taps(src_pos)
            rt0s = [gempty.taps(r) for r in rcvs]
            run0, _ = _pick_fdtd_backend(engine, gempty)
            p0 = run0(gempty, pulse, st0, rt0s, n_steps)
            if p_d is not None:
                p0_d = run0(gempty, pulse, _dipole_taps(gempty, src_pos, src_axis, h_dip),
                            rt0s, n_steps)
        f = np.fft.rfftfreq(n_fft, grid.dt)
        h = np.empty((n_fft, n_main))
        for r in range(n_main):
            d1 = float(np.linalg.norm(rcvs[r]
                                      - np.asarray(src_pos, float)))
            direct = (np.exp(-2j * np.pi * f
                             * (d1 / speed_of_sound))
                      / d1) * band     # same band as C
            P = np.fft.rfft(p[:, r] - p0[:, r], n_fft) * C
            if p_d is not None:
                wa, wb, dinv = _first_order_filters(f, src_first_order, h_dip, speed_of_sound)
                u = np.asarray(src_axis, float) / np.linalg.norm(src_axis)
                cos_r = float(np.dot(rcvs[r] - np.asarray(src_pos, float), u)) / max(d1, 1e-9)
                P = (wa * P + wb * dinv * np.fft.rfft(p_d[:, r] - p0_d[:, r], n_fft) * C
                     + direct * (wa + wb * cos_r))
            elif r in dip_of:
                # the reciprocal of the branch above: a directional source at this receiver
                kp, km, u, a_r = dip_of[r]
                wa, wb, dinv = _first_order_filters(f, a_r, 2.0 * dx, speed_of_sound)
                cos_r = float(np.dot(np.asarray(src_pos, float) - rcvs[r], u)) / max(d1, 1e-9)
                dip = (p[:, kp] - p[:, km]) - (p0[:, kp] - p0[:, km])
                P = (wa * P + wb * dinv * np.fft.rfft(dip, n_fft) * C
                     + direct * (wa + wb * cos_r))
            else:
                P = P + direct
            h[:, r] = np.fft.irfft(P * subsonic, n_fft)
    elif transfer_freqs is not None:
        h = None
    else:
        h = np.empty((n_fft, n_main))
        if p_d is not None:
            wa, wb, dinv = _first_order_filters(np.fft.rfftfreq(n_fft, grid.dt),
                                                src_first_order, h_dip, speed_of_sound)
        for r in range(n_main):
            P = np.fft.rfft(p[:, r], n_fft)
            if p_d is not None:
                P = wa * P + wb * dinv * np.fft.rfft(p_d[:, r], n_fft)
            elif r in dip_of:
                kp, km, _u, a_r = dip_of[r]
                wa_r, wb_r, dinv_r = _first_order_filters(np.fft.rfftfreq(n_fft, grid.dt),
                                                          a_r, 2.0 * dx, speed_of_sound)
                P = wa_r * P + wb_r * dinv_r * np.fft.rfft(p[:, kp] - p[:, km], n_fft)
            h[:, r] = np.fft.irfft(P * C * subsonic, n_fft)
    if transfer_freqs is not None:
        fb = np.fft.rfftfreq(n_fft, grid.dt)
        idx = np.clip(np.round(np.asarray(transfer_freqs, float) * n_fft * grid.dt)
                      .astype(np.int64), 0, len(fb) - 1)
        if h is None:                                  # closed domain: P = FFT(p) C
            tf = (np.fft.rfft(p, n_fft, axis=0)[idx] * C[idx, None])
        else:                                          # open domain: from h
            tf = np.fft.rfft(h, n_fft, axis=0)[idx]
        info = FdtdInfo(f_cross=float(f_cross), f_max_grid=f_max, dx=dx,
                        dt=grid.dt, n_cells=n_cells, n_air=grid.n_air,
                        n_steps=n_steps, runtime_s=time.time() - t0,
                        engine=eng_used, air_span=(0.0, 0.0, 0.0),
                        is_open=is_open, order=grid.order, absorber=absorber,
                        conformal=conf_on, vol_gain_pct=vol_gain_pct,
                        area_stair_pct=area_stair_pct)
        info.transfer_freqs = fb[idx]
        return tf, info
    n_out = int(round(duration * fs))
    # Resampling keeps the sample values. For an IR convolved at fs the
    # in-band DFT magnitude must stay 1/d, hence the factor fs_grid / fs.
    # Without it the fused low band comes out fs / fs_grid too loud (~ +24 dB).
    ir = np.stack([_resample_fft(h[:, r], 1.0 / grid.dt, fs, n_out)
                   * ((1.0 / grid.dt) / float(fs))
                   for r in range(h.shape[1])], axis=1)
    if missing:
        ir[:, missing] = 0.0
    if single:
        ir = ir[:, 0]
    # extent of the air per axis from three reductions (np.argwhere would allocate 24 bytes
    # per air cell)
    span = []
    for k in range(3):
        on = np.flatnonzero(vox.air.any(axis=tuple(j for j in range(3) if j != k)))
        span.append(float((on[-1] - on[0] + 1) * dx) if len(on) else 0.0)
    span = tuple(span)
    info = FdtdInfo(f_cross=float(f_cross), f_max_grid=f_max, dx=dx,
                    dt=grid.dt, n_cells=n_cells, n_air=grid.n_air,
                    n_steps=n_steps, runtime_s=time.time() - t0,
                    engine=eng_used, air_span=span, is_open=is_open,
                    order=grid.order, absorber=absorber,
                    conformal=conf_on, vol_gain_pct=vol_gain_pct,
                    area_stair_pct=area_stair_pct, missing=tuple(missing),
                    rcv_omni=tuple(rcv_omni))
    return ir, info


def isotropic_conformal(conformal=True, conformal_aniso=False, domain_box=None) -> bool:
    """Whether a run takes the default (isotropic) conformal correction, by the rule of
    _run_low_band: on unless AURALIS_FDTD_CONFORMAL=0, anisotropic when asked, when
    AURALIS_FDTD_CONFORMAL_ANISO=1, or with a domain box (unless that variable is 0)."""
    on = bool(conformal) and os.environ.get("AURALIS_FDTD_CONFORMAL", "1") != "0"
    env = os.environ.get("AURALIS_FDTD_CONFORMAL_ANISO")
    aniso = bool(conformal_aniso) or env == "1" or (domain_box is not None and env != "0")
    return on and not aniso


def resolve_wall_order4(value, order, iso_conformal=False) -> bool:
    """Whether the 4th-order wall closure runs (order 4 only).

    True or False is taken as given. None means on, unless AURALIS_FDTD_WALL_ORDER4=0 or the
    run takes the default isotropic conformal correction. That correction's slow wall layer
    and the closure together lengthen the decay of a plain low-absorption box (T20 1.36 times
    the staircase where the converged scheme gives 1.02, against 1.08 without the closure).
    With the anisotropic correction and the staircase the closure is exact. It makes a rigid
    face an exact image plane, the scheme reciprocal and its energy conserved. The order-2
    wall layers it replaces grow in a lossless room."""
    if value is None:
        value = (os.environ.get("AURALIS_FDTD_WALL_ORDER4", "1") != "0"
                 and not iso_conformal)
    return bool(value) and int(order) == 4


def run_low_band(*args, **kwargs):
    """Simulate the wave band for duration seconds at a sample rate of fs Hz."""
    from ..acoustics.reflection import wall_closure
    if kwargs.get("smooth_apertures"):
        if not kwargs.get("conformal", True) or os.environ.get("AURALIS_FDTD_CONFORMAL") == "0":
            raise ValueError("smooth_apertures requires conformal walls")
        kwargs["conformal_aniso"] = True
        if kwargs.get("wall_order4") is None:
            kwargs["wall_order4"] = False
    if kwargs.get("wall_frame"):
        if not kwargs.get("conformal", True):
            raise ValueError("wall_frame requires conformal walls")
        kwargs["conformal_aniso"] = True
    w4 = resolve_wall_order4(kwargs.get("wall_order4"), kwargs.get("order", 4),
                             isotropic_conformal(kwargs.get("conformal", True),
                                                 kwargs.get("conformal_aniso", False),
                                                 kwargs.get("domain_box")))
    with wall_closure("order4" if w4 else "order2"):
        return _run_low_band(*args, **kwargs)


run_low_band.__doc__ = (run_low_band.__doc__ or "") + "\n\n" + (_run_low_band.__doc__ or "")
