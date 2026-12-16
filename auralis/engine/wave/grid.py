"""Build the wave grid and boundary coefficients."""
from __future__ import annotations

import os
import time

import numpy as np

from .voxelization import VoxelGrid


_LAMBDA = 1.0 / np.sqrt(3.0)          # order-2 Courant (max 3D stability)
_LAMBDA4 = float(os.environ.get("AUR_FDTD_LAM4", "0.499"))  # order-4 CFL, <1/2
_C4_NB, _C4_NB2 = 4.0 / 3.0, -1.0 / 12.0   # 4th-order weights of the first and second neighbours


class _GridTimer:
    """AURALIS_FDTD_GRID_TIMING=1: time of each section of a grid step, printed at the end."""
    def __init__(self, label="FdtdGrid"):
        self.on = os.environ.get("AURALIS_FDTD_GRID_TIMING", "0") == "1"
        self.label = label
        self.t = time.time()
        self.parts = []

    def __call__(self, name, done=False):
        if not self.on:
            return
        now = time.time()
        self.parts.append("%s %.2f s" % (name, now - self.t))
        self.t = now
        if done:
            print("[Auralis] %s: %s" % (self.label, ", ".join(self.parts)))


def _cpml_channel_damping(pml, ii, touch_solid, shape, lam):
    """Volume damping for the cells of the absorbing layer that touch a solid.

    A solid inside the CPML (a ground that runs into it) leaves its neighbour cells out of
    the CPML tables, or a GKS edge mode grows. Without damping they form an undamped
    channel along the solid, and the mode grows anyway. They get the layer's own profile as
    a volume loss (s = sigma dt / 2, summed over the axes). Returns (cells, s) or None:
    nothing changes when no solid enters the layer."""
    if pml is None or int(pml.get("n", 0)) <= 0 or not touch_solid.any():
        return None
    npml = int(pml["n"])
    m_gr = float(pml.get("m", 3.0))
    R0 = float(pml.get("R0", 1e-6))
    smax_dt = (m_gr + 1.0) * (-np.log(R0)) * lam / (2.0 * npml)
    shp = tuple(int(v) for v in pml.get("shape", shape))
    off_p = pml.get("offset")
    sel = np.flatnonzero(touch_solid)
    ic = ii[sel] if off_p is None else ii[sel] + np.asarray(off_p, dtype=np.int32)
    eff = max(npml - 1, 1)
    sd = np.zeros(len(sel))
    for a in range(3):
        u = np.clip(np.maximum((npml - 1 - ic[:, a]) / eff, (ic[:, a] - (shp[a] - npml)) / eff),
                    0.0, 1.0)
        sd += smax_dt * u ** m_gr
    keep = sd > 0.0
    if not keep.any():
        return None
    return sel[keep], 0.5 * sd[keep]


def _cpml_volume_cells(pml, ii, nb, ph, shape, ghost):
    """Cells the CPML tables would hold whose volume is not 1 (bool, n_air)."""
    npml = int(pml["n"])
    shp = tuple(int(v) for v in pml.get("shape", shape))
    off_p = pml.get("offset")
    out = ph != 1.0
    sel = np.flatnonzero(out)
    ic = ii[sel] if off_p is None else ii[sel] + np.asarray(off_p, dtype=np.int32)
    lay = np.zeros(len(sel), dtype=bool)
    for a in range(3):
        lay |= (ic[:, a] < npml - 1) | (ic[:, a] > shp[a] - npml)
    lay &= (nb[sel] < ghost).all(axis=1)
    out[:] = False
    out[sel[lay]] = True
    return out


class FdtdGrid:
    """The wave grid ready for the update: flattened air cells, neighbours with a ghost slot
    for solid faces, per-cell coefficients and Gamma."""

    def __init__(self, vox: VoxelGrid, gamma_mat: np.ndarray,
                 speed_of_sound: float, filt_mat=None, sigma=None,
                 gamma_border: float = 0.0, order: int = 2,
                 face_weighting: bool = True, pml=None,
                 phi=None, face_area_w=None, filt_res=None,
                 excess_axis=None, extra_links=None, wall_order4: bool = False):
        """Build the grid from a flooded VoxelGrid.

        filt_mat: (gi, A, l) filtering walls, replaces gamma_mat. sigma: (nx, ny, nz) sponge.
        phi, face_area_w: conformal volumes and face areas. filt_res: resonant sections.
        excess_axis: phi - 1 by donation axis, dense (3, n_air) or sparse (cells, (3, m)),
        turned into tangential face apertures (sparse links, order 2 on those cells).
        extra_links: (flat grid cells a, b, w), symmetric conductances in face units
        (sub-cell openings).
        wall_order4: with order 4, the 4th-order stencil runs up to the walls (mirror
        closure, _wall_closure) instead of falling back to order 2 within two cells of them."""
        _tm = _GridTimer()
        self.vox = vox
        self.c = float(speed_of_sound)
        self.dx = float(vox.dx)
        self.order = 4 if int(order) == 4 else 2
        self.lam = _LAMBDA4 if self.order == 4 else _LAMBDA
        self.dt = self.lam * self.dx / self.c
        air = vox.air
        nx, ny, nz = air.shape
        self.n_air = int(np.count_nonzero(air))
        if self.n_air + 1 > np.iinfo(np.int32).max:
            raise ValueError("FDTD grid > 2^31-1 air cells (%d): "
                             "int32 indices overflow" % self.n_air)
        from . import gridnative
        nat = gridnative.has_structure()      # integer part in C++ (bit for bit)
        if nat:
            idx, ii, nb, K, nb2_n, full_n = gridnative.structure(air)
        else:
            idx = np.full(air.shape, -1, dtype=np.int32)
            idx[air] = np.arange(self.n_air)
            # int32 coordinates, same C order as argwhere (int64: 24 B per air cell)
            flat_air = np.flatnonzero(air)
            ii = np.empty((self.n_air, 3), dtype=np.int32)
            rest, ii[:, 2] = np.divmod(flat_air, nz)
            ii[:, 0], ii[:, 1] = np.divmod(rest, ny)
            del rest, flat_air
        self.cell_index = idx
        self.cells = ii

        _tm('index')
        ghost = self.n_air                       # slot kept at p = 0
        if not nat:
            nb = np.full((self.n_air, 6), ghost, dtype=np.int32)
            K = np.zeros(self.n_air, dtype=np.float64)
        gam = np.zeros(self.n_air, dtype=np.float64)
        offs = [(-1, 0, 0), (1, 0, 0), (0, -1, 0),
                (0, 1, 0), (0, 0, -1), (0, 0, 1)]
        if filt_mat is not None:
            gm = np.asarray(filt_mat[0], dtype=np.float64)
            fA = np.asarray(filt_mat[1], dtype=np.float64)
            fL = np.asarray(filt_mat[2], dtype=np.float64)
        else:
            gm = np.asarray(gamma_mat, dtype=np.float64)
            fA = fL = None
        face_cell, face_A, face_l = [], [], []
        res_cell, res_par = [], []
        # Neighbours through an index padded with -2 (outside the grid; -1 is
        # solid): one int32 gather per face, and the wall work on the wall
        # faces only. Less memory, the same values bit for bit.
        if not nat:
            pad = np.full((nx + 2, ny + 2, nz + 2), -2, dtype=np.int32)
            pad[1:-1, 1:-1, 1:-1] = idx
            pad = pad.ravel()
            sy, sx = nz + 2, (ny + 2) * (nz + 2)
            pos = ((ii[:, 0].astype(np.int64) + 1) * sx
                   + (ii[:, 1].astype(np.int64) + 1) * sy + (ii[:, 2] + 1))
        shape_i = np.asarray(air.shape, dtype=np.int32)
        touch_solid = np.zeros(self.n_air, dtype=bool)
        # without resonant sections, every wall face in one threaded pass (same floats)
        wall_nat = nat and filt_res is None and gridnative.has_elementwise()
        if wall_nat:
            gam, touch_solid, fc_n, fa_n, fl_n = gridnative.wall_coeffs(
                ii, nb, air.shape, vox.mat, vox.nrmq if face_weighting else None, face_area_w,
                gm, fA, fL, gamma_border)
            if fA is not None:
                face_cell, face_A, face_l = [fc_n], [fa_n], [fl_n]
        for f, (ox, oy, oz) in enumerate([] if wall_nat else offs):
            off_f = np.array([ox, oy, oz], dtype=np.int32)
            if nat:
                wl = gridnative.wall_list(ii, nb, air.shape, f)   # C++ scan (ABI 2.6)
                if wl is not None:
                    wi, inb = wl
                else:
                    wi = np.flatnonzero(nb[:, f] == ghost)  # wall faces
                    q = ii[wi] + off_f
                    inb = ((q >= 0) & (q < shape_i)).all(axis=1)  # solid inside the grid
                    del q
            else:
                flat = pad[pos + (ox * sx + oy * sy + oz)]
                isair = flat >= 0
                nb[isair, f] = flat[isair]
                K += isair
                wi = np.nonzero(~isair)[0]                 # wall faces
                del isair
                inb = flat[wi] == -1                   # solid inside the grid
                del flat
            if len(wi):
                touch_solid[wi[inb]] = True
                jw = ii[wi[inb]] + off_f
                m = np.full(len(wi), -1, dtype=np.int32)
                m[inb] = vox.mat[jw[:, 0], jw[:, 1], jw[:, 2]]
                g = np.zeros(len(wi))
                has = m >= 0
                g[has] = gm[np.clip(m[has], 0, len(gm) - 1)]
                # The staircase exposes |nx| + |ny| + |nz| times too much
                # area. Weighting each face by the |n_axis| of the nearest
                # triangle restores the true area (sum of |n_axis|^2 = 1).
                w = np.ones(len(wi))
                if face_weighting and vox.nrmq is not None:
                    ax3 = f // 2
                    nrm = vox.nrmq[jw[:, 0], jw[:, 1], jw[:, 2], ax3]
                    ww = np.maximum(nrm.astype(np.float64) / 255.0, 0.05)
                    w[inb] = np.where(m[inb] >= 0, ww, 1.0)
                if face_area_w is not None:
                    # conformal areas replace nrmq wherever a piece of wall
                    # was mapped onto this face
                    fa = np.asarray(face_area_w[wi, f], dtype=np.float64)
                    ov = inb & (fa >= 0.0)
                    w[ov] = fa[ov]
                # grid-border face: rigid (0) or matched (1)
                g[~inb] = gamma_border
                gam[wi] += g * w
                if fA is not None:
                    # the dynamic faces of this direction, in order: one array per face
                    # direction gives the same values and order as one entry per face
                    mm = np.clip(m, 0, len(gm) - 1)
                    dyn = (m >= 0) & (np.abs(fA[mm]).sum(axis=1) > 0)
                    kd = np.nonzero(dyn)[0]
                    face_cell.append(wi[kd])
                    face_A.append(fA[mm[kd]] * w[kd][:, None])
                    face_l.append(fL[mm[kd]])
                if filt_res is not None:
                    mm = np.clip(m, 0, len(filt_res) - 1)
                    for k in np.nonzero(m >= 0)[0]:
                        secs = filt_res[mm[k]]
                        if not secs:
                            continue
                        for sec in secs:
                            # amplitude times face area (nrmq or
                            # conformal), as for first-order branches
                            res_cell.append(wi[k])
                            res_par.append((float(w[k]), tuple(sec)))
        if not nat:
            del pad, pos
        _tm('neighbours + wall faces')
        self.nb = nb
        self.K = K
        gam_sum = gam                          # (lambda/2) weighted g_inf_f sum, below
        # Volume damping of an absorbing layer, s = sigma dt / 2, folded into
        # the same coefficients so the kernels do not change.
        if sigma is not None:
            sg = np.asarray(sigma, dtype=np.float64)[tuple(ii.T)]
            self.s_half = 0.5 * sg * self.dt
        else:
            self.s_half = np.zeros(self.n_air)
        chan = _cpml_channel_damping(pml, ii, touch_solid, vox.shape, self.lam)
        if chan is not None:
            self.s_half[chan[0]] += chan[1]
        del touch_solid
        if phi is not None:
            ph = np.asarray(phi, dtype=np.float64)
            if ph.shape != (self.n_air,):
                raise ValueError("phi: expected (n_air,) = (%d,), got %s"
                                 % (self.n_air, ph.shape))
            # phi < 1 would tighten the CFL condition. The donation never
            # yields it; the clamp is a safeguard.
            ph = gridnative.maximum(ph, 1.0)
        else:
            ph = np.ones(self.n_air, dtype=np.float64)
        if chan is not None:
            # A solid inside the absorbing layer brings the volume spread by the default
            # conformal correction into the CPML tables. Their stretching terms are added in
            # unit-volume form, while a cell's own Laplacian is divided by its volume phi. Deep
            # in the layer those terms cancel most of the Laplacian, so phi > 1 leaves
            # (1 - 1/phi) of it with the wrong sign and the field grows exponentially. The
            # table cells keep a unit volume, as the stretching assumes. Without a solid in the
            # layer, a spread volume only reaches its weakly stretched inner edge, and the grid
            # is left as it was.
            ph[_cpml_volume_cells(pml, ii, nb, ph, vox.shape, ghost)] = 1.0
        self.phi = ph
        need_drv = any(len(x) for x in face_cell) or bool(res_cell)
        co = (gridnative.coefficients(0.5 * self.lam, self.lam ** 2, self.lam * self.dt,
                                      gam_sum, K, self.s_half, ph, need_drv) if nat else None)
        if co is not None:                     # the same operations, in C++ (bit for bit)
            self.Gamma, self.c_center, self.c_old, self.c_now, self.c_nb, c_drv_n = co
            den = None
        else:
            self.Gamma = 0.5 * self.lam * gam_sum
            den = ph + self.Gamma + self.s_half
            self.c_center = 2.0 * ph - K * (self.lam ** 2)
            self.c_old = (self.Gamma + self.s_half - ph) / den
            self.c_now = self.c_center / den
            self.c_nb = (self.lam ** 2) / den

        def _den(q):
            """ph + Gamma + s_half at the cells q: the same floats as over every cell."""
            return den[q] if den is not None else (ph[q] + self.Gamma[q]) + self.s_half[q]
        # filtering walls: states per face, drive per cell
        self.f_cell = (np.concatenate(face_cell).astype(np.int32)
                       if face_cell else np.zeros(0, dtype=np.int32))
        self.f_A = (np.concatenate(face_A).astype(np.float64)
                    if face_A else np.zeros((0, 2)))
        self.f_l = (np.concatenate(face_l).astype(np.float64)
                    if face_l else np.zeros((0, 2)))
        self.n_faces = len(self.f_cell)
        if self.n_faces:
            dt = self.dt
            self.f_e = np.exp(-self.f_l * dt)          # e^{-l dt}
            self.f_g = np.where(self.f_l > 0,
                                self.f_A / np.maximum(self.f_l, 1e-30)
                                * (1.0 - self.f_e), 0.0)
            self.f_Asum = self.f_A.sum(axis=1)
        # Resonant sections (panels), with an exact propagator. Drive
        # convention as in wall_R_discrete: D carries gamma s p. A section
        # has physical poles (b, w0^2) and three free output coefficients
        # (rA, rc1, rc2), whose zeros polish_resonant tunes in z. The
        # physical form (a, b, w2) gives (rA, rc1, rc2) = (a, a w2, a b).
        # The face weight scales all three (a flux), as for the branch amplitudes.
        self.r_cell = np.asarray(res_cell, dtype=np.int32)
        self.n_rfaces = len(self.r_cell)
        if self.n_rfaces:
            from ..acoustics.reflection import _res_five
            fv = [(_res_five(sec), wf) for (wf, sec) in res_par]
            self.r_A = np.array([wf * s5[0] for s5, wf in fv])
            self.r_c1 = np.array([wf * s5[1] for s5, wf in fv])
            self.r_c2 = np.array([wf * s5[2] for s5, wf in fv])
            self.r_E = np.empty((self.n_rfaces, 4), dtype=np.float64)
            self.r_G = np.empty((self.n_rfaces, 2), dtype=np.float64)
            prop_cache = {}
            for i, (s5, _wf) in enumerate(fv):
                rb, rw2 = float(s5[3]), float(s5[4])
                key = (round(rb, 9), round(rw2, 6))
                if key not in prop_cache:
                    prop_cache[key] = _soss_prop(rb, rw2, self.dt)
                E, G = prop_cache[key]
                self.r_E[i] = E.ravel()
                self.r_G[i] = G
        else:
            self.r_A = np.zeros(0)
            self.r_c1 = np.zeros(0)
            self.r_c2 = np.zeros(0)
            self.r_E = np.zeros((0, 4))
            self.r_G = np.zeros((0, 2))
        if self.n_faces or self.n_rfaces:
            self.c_drv = c_drv_n if den is None else (self.lam * self.dt) / den

        # Second neighbours and cell classes (order 4). Column by column: a 2-D
        # fancy index would turn nb into intp (48 bytes per cell).
        _tm('coefficients + face tables')
        if nat:
            self.nb2 = nb2_n
        else:
            self.nb2 = np.empty_like(nb)
            for f in range(6):
                self.nb2[:, f] = np.append(nb[:, f], ghost)[nb[:, f]]
        # Tangential apertures of the conformal cells (sparse). A face of axis b
        # between air cells i and j gets the aperture w = 1 + mean over (i, j)
        # of the excess donated along the other axes: the donated slab conducts
        # the flow parallel to the wall. Stored as links (cell, neighbour,
        # k = lam^2 (w - 1) / den) in CSR by cell: p2[i] += sum k (p[j] - p[i]).
        # No links when excess_axis is None.
        self.l_cell = np.zeros(0, dtype=np.int32)
        self.l_nb = np.zeros(0, dtype=np.int32)
        self.l_k = np.zeros(0, dtype=np.float64)
        self.l_ptr = np.zeros(1, dtype=np.int64)
        self.l_rows = np.zeros(0, dtype=np.int32)
        has_link = np.zeros(self.n_air, dtype=bool)
        sub_link = None
        cells, nbs, ks = [], [], []
        links_nat = (den is None and isinstance(excess_axis, tuple) and gridnative.has_elementwise()
                     and not (extra_links is not None and len(extra_links[2])))
        if links_nat:
            # the same links in one threaded pass, from an ascending excess (conformal's)
            ecell = np.asarray(excess_axis[0], dtype=np.int64)
            links_nat = bool(len(ecell)) and bool(np.all(ecell[1:] > ecell[:-1]))
            if links_nat:
                (self.l_cell, self.l_nb, self.l_k, self.l_rows, self.l_ptr,
                 has_link) = gridnative.links(nb, ecell, excess_axis[1], ph, self.Gamma,
                                              self.s_half, self.lam ** 2)
        if excess_axis is not None and not links_nat:
            # Only a cell with an excess, or its neighbour, can get w > 0, so the
            # links are built on those pairs alone (same values and order as a
            # pass over every cell).
            if isinstance(excess_axis, tuple):
                ecell = np.asarray(excess_axis[0], dtype=np.int64)
                ex = np.asarray(excess_axis[1], dtype=np.float64)
                srt = np.argsort(ecell, kind="stable")
                ecell, ex = ecell[srt], ex[:, srt]
            else:
                exd = np.asarray(excess_axis, dtype=np.float64)
                ecell = np.nonzero((exd != 0.0).any(axis=0))[0]
                ex = exd[:, ecell]
            perp = np.stack([ex[1] + ex[2], ex[0] + ex[2], ex[0] + ex[1]], axis=1)
            n_e = len(ecell)

            def _rank(cand):
                """Position of cand in ecell, -1 if absent."""
                k = np.minimum(np.searchsorted(ecell, cand), max(n_e - 1, 0))
                return np.where((n_e > 0) & (ecell[k] == cand), k, -1)
            for f in range(6):
                b = f // 2
                # pairs (e, j): the excess cell reads its neighbour j
                j = nb[ecell, f].astype(np.int64)
                ok = j < ghost
                kj = _rank(j[ok])
                pj = np.where(kj >= 0, perp[np.maximum(kj, 0), b], 0.0)
                c1, n1 = ecell[ok], j[ok]
                w1 = 0.5 * (perp[ok, b] + pj)
                # pairs (i, e), i without excess: i's face f reaches e
                i = nb[ecell, f ^ 1].astype(np.int64)
                ok = i < ghost
                ok[ok] = _rank(i[ok]) < 0
                c2, n2 = i[ok], ecell[ok]
                w2 = 0.5 * (0.0 + perp[ok, b])
                c, n_, w = (np.concatenate([c1, c2]), np.concatenate([n1, n2]),
                            np.concatenate([w1, w2]))
                keep = w > 1e-9
                o = np.argsort(c[keep], kind="stable")
                sel = c[keep][o]
                w = w[keep][o]
                cells.append(sel)
                nbs.append(n_[keep][o])
                ks.append((self.lam ** 2) * w / _den(sel))
        if extra_links is not None and len(extra_links[2]):
            # Sub-cell openings (subcell.open_pockets): a symmetric conductance w between
            # two air cells, in face units, in the same CSR as the tangential apertures.
            fl = idx.ravel()
            ea = fl[np.asarray(extra_links[0], dtype=np.int64)].astype(np.int64)
            eb = fl[np.asarray(extra_links[1], dtype=np.int64)].astype(np.int64)
            if (ea < 0).any() or (eb < 0).any():
                raise ValueError("sub-cell link on a cell outside the air")
            ew = np.asarray(extra_links[2], dtype=np.float64)
            c2 = np.concatenate([ea, eb])
            sub_link = c2
            o = np.argsort(c2, kind="stable")
            cells.append(c2[o])
            nbs.append(np.concatenate([eb, ea])[o])
            ks.append(((self.lam ** 2) * np.concatenate([ew, ew]) / _den(c2))[o])
        if cells:
            c_all = np.concatenate(cells)
            order_ = np.argsort(c_all, kind="stable")
            self.l_cell = c_all[order_].astype(np.int32)
            self.l_nb = np.concatenate(nbs)[order_].astype(np.int32)
            self.l_k = np.concatenate(ks)[order_]
            rows, start = np.unique(self.l_cell, return_index=True)
            self.l_rows = rows.astype(np.int32)
            self.l_ptr = np.append(start, len(self.l_cell)).astype(np.int64)
            has_link[rows] = True
        _tm('nb2 + links')
        self.n_links = len(self.l_cell)
        # with the native passes, the order-4 class is taken in one pass after the collar
        fused4 = nat and self.order == 4 and gridnative.has_elementwise()
        if fused4:
            is4 = None
        elif self.order == 4:
            if nat:
                all1, all2 = full_n, True
            else:
                all1 = (nb < ghost).all(axis=1)
                all2 = (self.nb2 < ghost).all(axis=1)
            # Cells with phi != 1 all touch a solid, so all1 already puts
            # them at order 2. The explicit test guards against an arbitrary
            # phi from a caller. Cells with links also stay at order 2.
            is4 = all1 & all2 & (self.s_half <= 0.0) & (ph == 1.0) & ~has_link
        else:
            is4 = np.zeros(self.n_air, dtype=bool)

        # CPML (pressure formulation, kappa = 1). The sigma profile is
        # renormalized over n - 1 active cells, and a cell with any ghost
        # neighbour is left out of all the tables. The auxiliary recursion against a
        # rigid termination, axial or tangential (corners, solids inside the
        # layer), is a GKS boundary instability that von Neumann analysis misses.
        _tm('order-4 classes')
        self.pml_axes = []
        self.pml_n = int(pml.get("n", 0)) if pml is not None else 0
        self._pml_shape = (tuple(int(v) for v in pml.get("shape", vox.shape))
                           if self.pml_n else None)
        self._pml_off = pml.get("offset") if self.pml_n else None
        if pml is not None and int(pml.get("n", 0)) > 0:
            npml = int(pml["n"])
            m_gr = float(pml.get("m", 3.0))
            R0 = float(pml.get("R0", 1e-6))
            smax_dt = (m_gr + 1.0) * (-np.log(R0)) * self.lam \
                / (2.0 * npml)
            amax_dt = float(pml.get("alpha_dt", 0.06))
            # a slab's sub grid (SlabGrid) takes the CPML of the whole box, in its coordinates
            shp = tuple(int(v) for v in pml.get("shape", vox.shape))
            off_p = pml.get("offset")
            # the integer part and u in one threaded pass (no shifted copy of the cells)
            pml_nat = nat and gridnative.has_elementwise()
            ii_p = (None if pml_nat else
                    ii if off_p is None else ii + np.asarray(off_p, dtype=np.int32))
            eff = max(npml - 1, 1)
            any_ghost = None if nat else (nb >= self.n_air).any(axis=1)
            for a in range(3):
                if pml_nat:
                    sel, locm_a, locp_a, nm, np_, us = gridnative.pml_axis_full(
                        ii, nb, shp, npml, a, 0 if off_p is None else int(off_p[a]), eff)
                    if len(sel) == 0:
                        continue
                elif nat:
                    # cells and minus-neighbour positions in C++, u on those cells only
                    # (the same values as on every cell, then indexed)
                    sel, locm_a = gridnative.pml_axis(ii_p, nb, shp, npml, a)
                    if len(sel) == 0:
                        continue
                    ia = ii_p[sel, a]
                    us = np.clip(np.maximum((npml - 1 - ia) / eff,
                                            (ia - (shp[a] - npml)) / eff), 0.0, 1.0)
                    nm = nb[sel, 2 * a]
                    np_ = nb[sel, 2 * a + 1]
                    kp = np.minimum(np.searchsorted(sel, np_), len(sel) - 1)
                    locp_a = np.where(sel[kp] == np_, kp, -1).astype(np.int32)
                else:
                    ia = ii_p[:, a]
                    u = np.maximum((npml - 1 - ia) / eff,
                                   (ia - (shp[a] - npml)) / eff)
                    u = np.clip(u, 0.0, 1.0)
                    mask = (u > 0.0) & ~any_ghost
                    sel = np.nonzero(mask)[0]
                    if len(sel) == 0:
                        continue
                    us = u[sel]
                    loc = np.full(self.n_air + 1, -1, dtype=np.int32)
                    loc[sel] = np.arange(len(sel), dtype=np.int32)
                    nm = nb[:, 2 * a][sel]
                    np_ = nb[:, 2 * a + 1][sel]
                    locm_a, locp_a = loc[nm], loc[np_]
                    del u, mask, loc
                def profile(us, np_):
                    sdt = smax_dt * us ** m_gr
                    adt = amax_dt * (1.0 - us)
                    tot = sdt + adt
                    b = np.exp(-tot)
                    aa = np.where(tot > 0,
                                  sdt / np.maximum(tot, 1e-30) * (b - 1.0),
                                  0.0)
                    a_psi = np.where(np_ >= self.n_air, 0.0, aa)
                    return b, aa, a_psi
                # numpy's own elementwise functions, since exp and pow differ between
                # processors and libraries; on several threads when the library is there
                b, aa, a_psi = (gridnative.elementwise(profile, (us, np_), 3) if pml_nat
                                else profile(us, np_))
                self.pml_axes.append({
                    "cells": sel, "b": b, "a": aa, "a_psi": a_psi,
                    "nbm": nm, "nbp": np_,
                    "locm": locm_a, "locp": locp_a})
        _tm('CPML tables')
        coll = None
        if self.pml_axes:
            # Collar: the order-4 interior must not read the layer through its
            # stencil, since the 0.4 % CFL margin leaves no room for the coupling.
            pmlm = np.zeros(self.n_air + 1, dtype=bool)
            for ax in self.pml_axes:
                pmlm[ax["cells"]] = True
            if nat:
                coll = gridnative.collar(nb, self.nb2, pmlm)
            else:
                bad = np.zeros(self.n_air, dtype=bool)
                for f in range(6):
                    bad |= pmlm[nb[:, f]]
                    bad |= pmlm[self.nb2[:, f]]
                coll = pmlm[:-1][np.arange(self.n_air)] | bad
            if not fused4:
                is4 &= ~coll
        _tm('CPML collar')
        if fused4:
            is4 = gridnative.order4(full_n, self.s_half, ph, has_link, coll)
        l2 = self.lam ** 2
        self.c4_c = 2.0 - 7.5 * l2
        self.c4_nb = (4.0 / 3.0) * l2
        self.c4_nb2 = -l2 / 12.0
        self.lam2 = l2
        # 4th-order wall closure (option): is4 marks the constant-coefficient cells, is4w
        # those with their own coefficients (impedance faces, volumes, links, wall filters)
        self.wall4 = bool(wall_order4) and self.order == 4
        self.is4w = np.zeros(self.n_air, dtype=bool)
        if self.wall4:
            is4 = self._wall_closure(coll, has_link, ph, sub_link)
        self.is4 = is4
        self._i4 = self._i2 = None          # i4, i2: on first use (the native runs read is4)
        self.i4w = np.nonzero(self.is4w)[0]
        self.n_w4 = len(self.i4w)
        _tm('class lists', done=True)

    def _wall_closure(self, coll, has_link, ph, sub_link=None):
        """Fourth-order stencil up to the walls: every solid or grid-border face is a mirror.

        Along each axis the field is extended evenly across the face: ghost +1 maps to the
        cell, +2 to the cell behind it, folded again in gaps of one or two cells. A rigid face
        of the staircase is then exactly an image plane, and each axis operator is the
        restriction of the free-space stencil to even fields: symmetric, negative
        semi-definite, with the free-space spectrum (same time step). Impedance faces and wall
        filters keep their flux on the first cell, as at second order. Only the absorbing
        layers, their collar, sponge cells and the cells of sub-cell openings stay at second
        order: the 4th-order time step has no margin left for a link conductance of several
        faces. The rows of the 4th-order cells in nb / nb2 hold the mirror cells (no ghost).
        Those of the 2nd-order cells are unchanged.
        Returns the constant-coefficient mask, and sets is4w and c_now of the others."""
        n = self.n_air
        ghost = n
        nb, nb2 = self.nb, self.nb2
        on = self.s_half <= 0.0
        if coll is not None:
            on &= ~coll
        if sub_link is not None:
            on[sub_link] = False
        if self.pml_n > 0:
            # The whole absorbing layer and the cells that read it stay at order 2. The CPML
            # tables leave out its cells with a ghost (grid edges, solids), which must stay as
            # they are, as in the empty-box pass of open domains.
            zone = np.zeros(n + 1, dtype=bool)
            for a in range(3):
                ia = self.cells[:, a] + (int(self._pml_off[a]) if self._pml_off is not None
                                         else 0)
                zone[:n] |= (ia < self.pml_n - 1) | (ia > self._pml_shape[a] - self.pml_n)
            zone[ghost] = False
            near = zone[:n].copy()
            for f in range(6):
                near |= zone[nb[:, f]] | zone[nb2[:, f]]
            on &= ~near
        rows = np.flatnonzero(on & ((nb == ghost).any(axis=1) | (nb2 == ghost).any(axis=1)))
        me = rows.astype(nb.dtype)
        for f in range(6):
            a, b, o = nb[rows, f], nb2[rows, f], nb[rows, f ^ 1]
            w1 = a == ghost                      # face at +1/2: +1 -> i, +2 -> i - 1
            w2 = ~w1 & (b == ghost)              # face at +3/2: +2 -> +1
            nb[rows, f] = np.where(w1, me, a)
            nb2[rows, f] = np.where(w1, np.where(o < ghost, o, me), np.where(w2, a, b))
        own = (self.Gamma > 0.0) | (ph != 1.0) | has_link
        if self.n_faces:
            own[self.f_cell] = True
        if self.n_rfaces:
            own[self.r_cell] = True
        self.is4w = on & own
        k = np.flatnonzero(self.is4w)
        den = ph[k] + self.Gamma[k] + self.s_half[k]
        self.c_now = np.array(self.c_now, dtype=np.float64, copy=True)
        self.c_now[k] = (2.0 * ph[k] - 7.5 * self.lam2) / den
        return on & ~own

    @property
    def i4(self):
        """Air indices of the order-4 cells."""
        if self._i4 is None and self.is4 is not None:
            self._i4 = np.nonzero(self.is4)[0]
        return self._i4

    @i4.setter
    def i4(self, v):
        self._i4 = v

    @property
    def i2(self):
        """Air indices of the order-2 cells."""
        if self._i2 is None and self.is4 is not None:
            m = self.is4 | self.is4w if getattr(self, "n_w4", 0) else self.is4
            self._i2 = np.nonzero(~m)[0]
        return self._i2

    @i2.setter
    def i2(self, v):
        self._i2 = v

    def taps(self, pos):
        """Trilinear taps (8 indices, 8 weights) to read or inject at an exact position."""
        f = (np.asarray(pos, float) - self.vox.origin) / self.dx
        i0 = np.floor(f).astype(int)
        fr = f - i0
        out_i, out_w = [], []
        for dxi in (0, 1):
            for dyi in (0, 1):
                for dzi in (0, 1):
                    j = i0 + (dxi, dyi, dzi)
                    w = ((fr[0] if dxi else 1 - fr[0])
                         * (fr[1] if dyi else 1 - fr[1])
                         * (fr[2] if dzi else 1 - fr[2]))
                    ci = -1
                    if all(0 <= j[k] < self.vox.shape[k] for k in range(3)):
                        ci = int(self.cell_index[tuple(j)])
                    if ci >= 0 and w > 0:
                        out_i.append(ci)
                        out_w.append(w)
        if not out_i:
            raise ValueError("position outside the air: %s" % (pos,))
        w = np.asarray(out_w)
        return np.asarray(out_i, dtype=np.int32), w / w.sum()

    def source_taps(self, pos):
        """taps() of a source: the same volume velocity whatever the cells' volumes.

        A soft source adds pressure, and a cell of volume phi dx^3 (the conformal cut layer,
        phi up to ~2.3) turns it into phi times the volume, so the weights are divided by phi.
        Without this, a source within ~3 cells of a wall radiates up to 3.4 dB too much.
        Interior cells (phi = 1) are unchanged, bit for bit."""
        i, w = self.taps(pos)
        return i, w / self.volumes(i)

    def volumes(self, i):
        """phi of cells i. A kept grid holds only the values of its cut cells (_slim_kept_grid)."""
        if self.phi is not None:
            return self.phi[i]
        cut, val = self.phi_cut
        out = np.ones(len(i))
        if len(cut):
            k = np.clip(np.searchsorted(cut, i), 0, len(cut) - 1)
            hit = cut[k] == i
            out[hit] = val[k[hit]]
        return out


def _soss_prop(beta: float, w02: float, dt: float):
    """Exact propagator of the resonant face system x' = M x + B p, M = [[0, 1], [-w0^2,
    -beta]]: (E = expm(dt M), M^-1 (E - I) B)."""
    beta = float(max(beta, 0.0))
    w02 = float(max(w02, 1e-12))
    d = 0.5 * beta
    disc = w02 - d * d
    ed = np.exp(-d * dt)
    if disc > 1e-12:                      # underdamped
        om = np.sqrt(disc)
        c = ed * np.cos(om * dt)
        s = ed * np.sin(om * dt) / om
    elif disc < -1e-12:                   # overdamped
        om = np.sqrt(-disc)
        c = ed * np.cosh(om * dt)
        s = ed * np.sinh(om * dt) / om
    else:                                 # critical
        c = ed
        s = ed * dt
    E = np.array([[c + d * s, s],
                  [-w02 * s, c - d * s]], dtype=np.float64)
    # G = M^-1 (E - I) B; M^-1 = [[-beta/w0^2, -1/w0^2], [1, 0]]
    e12 = E[0, 1]
    e22m = E[1, 1] - 1.0
    G = np.array([(-beta * e12 - e22m) / w02, e12], dtype=np.float64)
    return E, G


def make_sponge(shape, dx: float, c: float, n_cells: int = 18,
                s_max_dt: float = 0.35) -> np.ndarray:
    """Volume damping sigma (nx, ny, nz), a cubic ramp over n_cells from the grid border.
    s_max_dt = sigma_max dt."""
    dt = _LAMBDA * dx / c
    nx, ny, nz = shape
    ax = [np.minimum(np.arange(n), np.arange(n)[::-1])
          for n in (nx, ny, nz)]
    d = np.minimum.reduce(np.meshgrid(ax[0], ax[1], ax[2], indexing="ij"))
    r = np.clip((n_cells - d) / float(n_cells), 0.0, 1.0)
    return (s_max_dt / dt) * r ** 3
