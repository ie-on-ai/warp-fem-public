"""Campaign 11B 3-D model: steady conduction in the Korean standard floor on a tensor-product hexahedral grid.

Exploration, model only. Own numpy/scipy assembly (trilinear elements, cell-wise conductivity), checked against the 1-D
series solution, against the 2-D section (kfloor_core, straight-pipe limit) and by energy balance.

Domain: x in [0, p] (pipe pitch; symmetry planes, adiabatic, a half pipe on each), y in [0, Ly] along the pipes (adiabatic
ends), z up from the bottom of the concrete. Top face Robin to room air (R_top), bottom Robin to the air of the flat below
(R_bot). The pipe is a staircase void of voxels (cells whose centre lies within the pipe radius of the pipe axis); its
wall carries a Robin condition to the local water temperature with a total conductance per metre of pipe of 1 / R_p'
(half of it in the half pipes on the symmetry planes), spread over the void faces in proportion to their area (so the
staircase does not change the conductance). Water: leg a runs up (y = 0 to Ly) on the plane x = 0, leg b back down on x = p,
N cells in all; the turn at y = Ly carries no heat (the bend is not modelled). The domain holds half pipes, so its water
flow is half of the circuit's: m_dom = f0 x (p Ly) with f0 the flow per area of the circuit.

One water cell per y cell and leg (N = 2 ny). The slab temperature is solved by conjugate gradients (Jacobi) with warm
starts, the water by a fixed-point iteration
T_k = (T_{k-1} + gamma_k Tslab_k) / (1 + gamma_k), gamma_k = G_k / (m c), Tslab_k the face-weighted mean of the slab
temperature at the wall of cell k.
"""
from __future__ import annotations

import math
import os
import sys
import time

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import kfloor_core as kc  # noqa: E402

RHO_C = kc.RHO_C


def z_grid(P, hz):
    """z nodes (bottom of the concrete = 0) and the layer index of each cell. Layers: concrete, cushion, aerated (2 halves, one
    layer), mortar. Pipe axis zc above the aerated concrete."""
    th = [P["th_conc"], P["th_lev"], P["th_pur1"] + P["th_pur2"], P["th_scr"]]
    z0 = np.concatenate([[0.0], np.cumsum(th)])
    ro = 0.5 * P["d_o"]
    zc = z0[3] + ro + P["zc_clear"]
    zs = [0.0]
    lay = []
    for i in range(4):
        a, b = z0[i], z0[i + 1]
        if i == 3 or i == 2:
            hh = hz              # fine in the aerated concrete and the mortar
        elif i == 1:
            hh = min(hz * 2, th[1])
        else:
            hh = hz * 4
        n = max(1, int(math.ceil((b - a) / hh - 1e-9)))
        # make the pipe's top and bottom fall on cell faces in the mortar: refine uniformly, simple version
        for j in range(1, n + 1):
            zs.append(a + (b - a) * j / n)
            lay.append(i)
    return np.array(zs), np.array(lay), z0, zc



def mass2(a, b):
    """consistent mass matrix of a rectangle a x b, local order (a fastest)"""
    return np.kron(np.array([[2, 1], [1, 2]]) * b / 6, np.array([[2, 1], [1, 2]]) * a / 6)


class Floor3D:
    def __init__(self, P, h=0.005, Ly=0.5, pipes=True, ny=None):
        """h: nominal horizontal cell size. ny: number of cells in y (default round(Ly/h))."""
        self.P = P
        p = P["p"]
        self.h = h
        self.nx = max(2, int(round(p / h)))
        self.hx = p / self.nx
        self.ny = ny if ny is not None else max(2, int(round(Ly / h)))
        self.hy = (Ly / self.ny) if ny is None else h
        self.Ly = self.hy * self.ny
        self.z, self.lay, self.z0, self.zc = z_grid(P, h)
        self.nz = len(self.lay)
        self.pipes = pipes
        nx, ny, nz = self.nx, self.ny, self.nz
        self.nn = (nx + 1) * (ny + 1) * (nz + 1)
        lam_layer = np.array([P["lam_conc"], P["lam_lev"], 0.5 * (P["lam_pur1"] + P["lam_pur2"]), P["lam_scr"]])
        self.lam_z = lam_layer[self.lay]
        xc = (np.arange(nx) + 0.5) * self.hx
        zcen = 0.5 * (self.z[:-1] + self.z[1:])
        ro = 0.5 * P["d_o"]
        self.void = np.zeros((nz, nx), bool)
        if pipes:
            self.mask_a = np.hypot(xc[None, :], zcen[:, None] - self.zc) <= ro
            self.mask_b = np.hypot(xc[None, :] - p, zcen[:, None] - self.zc) <= ro
            self.void = self.mask_a | self.mask_b
        self.assemble()

    def nid(self, ix, iy, iz):
        return ix + (self.nx + 1) * (iy + (self.ny + 1) * iz)

    def assemble(self):
        P = self.P
        nx, ny, nz = self.nx, self.ny, self.nz
        hx, hy = self.hx, self.hy
        S = lambda h: np.array([[1.0, -1.0], [-1.0, 1.0]]) / h
        Mm = lambda h: np.array([[2.0, 1.0], [1.0, 2.0]]) * h / 6
        gx, gy = np.meshgrid(np.arange(nx), np.arange(ny))
        gx, gy = gx.ravel(), gy.ravel()
        loc = np.array([[dx, dy, dz] for dz in (0, 1) for dy in (0, 1) for dx in (0, 1)])
        A = None
        for k in range(nz):
            hz = self.z[k + 1] - self.z[k]
            Ke = (np.kron(Mm(hz), np.kron(Mm(hy), S(hx))) + np.kron(Mm(hz), np.kron(S(hy), Mm(hx)))
                  + np.kron(S(hz), np.kron(Mm(hy), Mm(hx))))
            lamx = np.full(nx, self.lam_z[k])
            lamx = np.where(self.void[k], 0.0, lamx)
            lam = np.tile(lamx, ny)          # gx fastest
            n0 = (gx[:, None] + loc[None, :, 0]) + (nx + 1) * ((gy[:, None] + loc[None, :, 1]) + (ny + 1) * (k + loc[None, :, 2]))
            rows = np.repeat(n0, 8, axis=1).ravel()
            cols = np.tile(n0, (1, 8)).ravel()
            vals = (lam[:, None, None] * Ke[None, :, :]).reshape(-1)
            Ak = sp.coo_matrix((vals, (rows, cols)), shape=(self.nn, self.nn)).tocsr()
            A = Ak if A is None else A + Ak
        self.K = A
        Me = mass2(hx, hy)
        loc2 = np.array([[dx, dy] for dy in (0, 1) for dx in (0, 1)])

        def face_robin(kz):
            n0 = (gx[:, None] + loc2[None, :, 0]) + (nx + 1) * ((gy[:, None] + loc2[None, :, 1]) + (ny + 1) * kz)
            rows = np.repeat(n0, 4, axis=1).ravel()
            cols = np.tile(n0, (1, 4)).ravel()
            vals = np.tile(Me.ravel(), nx * ny)
            Mat = sp.coo_matrix((vals, (rows, cols)), shape=(self.nn, self.nn)).tocsr()
            vec = np.zeros(self.nn)
            np.add.at(vec, n0.ravel(), np.tile(Me.sum(axis=1), nx * ny))
            return Mat, vec
        self.a_top, self.a_bot = 1.0 / P["Rtop"], 1.0 / P["Rbot"]
        self.Mt, self.vt = face_robin(nz)
        self.Mb, self.vb = face_robin(0)
        self.top_nodes = self.nid(np.arange(nx + 1)[None, :], np.arange(ny + 1)[:, None], nz).ravel()
        self.R = None
        self.Wm = sp.csr_matrix((self.nn, self.nn))
        if self.pipes:
            self.build_wall()
        act = np.zeros(self.nn, bool)
        for k in range(nz):
            nv = np.tile(~self.void[k], ny)
            for (dx, dy, dz) in loc:
                act[self.nid(gx[nv] + dx, gy[nv] + dy, k + dz)] = True
        self.act = act
        self.idx = np.where(act)[0]
        Aall = (self.K + self.a_top * self.Mt + self.a_bot * self.Mb + self.Wm).tocsr()
        self.A = Aall[self.idx][:, self.idx].tocsr()
        self.dinv = 1.0 / self.A.diagonal()

    def build_wall(self):
        nx, ny, nz = self.nx, self.ny, self.nz
        hx, hy = self.hx, self.hy
        P = self.P
        N = 2 * ny
        self.N = N
        rows_W, cols_W, vals_W = [], [], []
        Rr, Rc, Rv = [], [], []
        self.Gcell = np.zeros(N)
        iys = np.arange(ny)
        for leg, mask in ((1, self.mask_a), (2, self.mask_b)):
            faces = []
            for k in range(nz):
                hz = self.z[k + 1] - self.z[k]
                for i in np.where(mask[k])[0]:
                    for di in (-1, 1):
                        j = i + di
                        if 0 <= j < nx and not mask[k, j]:
                            xf = i + 1 if di == 1 else i
                            nodes = [(xf, 0, k), (xf, 1, k), (xf, 0, k + 1), (xf, 1, k + 1)]
                            faces.append((nodes, kron_zy(hz, hy)))
                    for dk in (-1, 1):
                        kk = k + dk
                        if 0 <= kk < nz and not mask[kk, i]:
                            zf = k + 1 if dk == 1 else k
                            nodes = [(i, 0, zf), (i + 1, 0, zf), (i, 1, zf), (i + 1, 1, zf)]
                            faces.append((nodes, mass2(hx, hy)))
            Atot = sum(m.sum() for _, m in faces)          # sum of face areas for one y cell of this leg
            alpha = (hy / (2.0 * P["Rp"])) / Atot
            for nodes, Me in faces:
                base = np.array([[ix + (nx + 1) * (dy + (ny + 1) * iz) for (ix, dy, iz) in nodes]])      # (1,4)
                ids = base + (nx + 1) * iys[:, None]                  # (ny, 4)
                rows_W.append(np.repeat(ids, 4, axis=1).ravel())
                cols_W.append(np.tile(ids, (1, 4)).ravel())
                vals_W.append(np.tile((alpha * Me).ravel(), ny))
                kk = iys if leg == 1 else (N - 1 - iys)
                Rr.append(ids.ravel())
                Rc.append(np.repeat(kk, 4))
                Rv.append(np.tile(alpha * Me.sum(axis=1), ny))
            kk = iys if leg == 1 else (N - 1 - iys)
            self.Gcell[kk] += alpha * Atot
        self.Wm = sp.coo_matrix((np.concatenate(vals_W), (np.concatenate(rows_W), np.concatenate(cols_W))), shape=(self.nn, self.nn)).tocsr()
        self.R = sp.coo_matrix((np.concatenate(Rv), (np.concatenate(Rr), np.concatenate(Rc))), shape=(self.nn, N)).tocsr()
        self.Rsum = np.asarray(self.R.sum(axis=0)).reshape(-1)            # conductance of each water cell (W/K, domain share)

    def cg(self, b, x0=None, tol=1e-9, maxiter=20000):
        its = [0]

        def cb(_):
            its[0] += 1
        M = spla.LinearOperator(self.A.shape, matvec=lambda v: self.dinv * v)
        x, info = spla.cg(self.A, b, x0=x0, rtol=tol, atol=0.0, maxiter=maxiter, M=M, callback=cb)
        return x, info, its[0]

    def solve(self, T_sup=None, flow_dom_lh=None, Tw_uniform=None, tol=1e-9, fp_tol=1e-7, maxfp=60, verbose=False):
        """flow_dom_lh: water flow of the domain (l/h; half-pipe convention). Tw_uniform: fixed uniform water temperature."""
        P = self.P
        rhs0 = self.a_top * P["T_air"] * self.vt + self.a_bot * P["T_below"] * self.vb
        info = dict(cg_iters=0, fp=0)
        x = None
        if not self.pipes:
            Tx, flag, it = self.cg(rhs0[self.idx], tol=tol)
            T = np.zeros(self.nn); T[self.idx] = Tx
            return self.metrics(T, None, None, info)
        N = self.N
        if Tw_uniform is not None:
            Tw = np.full(N, float(Tw_uniform))
            b = rhs0 + self.R @ Tw
            Tx, flag, it = self.cg(b[self.idx], tol=tol)
            T = np.zeros(self.nn); T[self.idx] = Tx
            info["cg_iters"] = it
            return self.metrics(T, Tw, None, info)
        mdc = flow_dom_lh * RHO_C / 3.6e6
        gam = self.Rsum / mdc
        Tw = np.full(N, float(T_sup))
        x0 = None
        for fp in range(maxfp):
            b = rhs0 + self.R @ Tw
            Tx, flag, it = self.cg(b[self.idx], x0=x0, tol=tol)
            if flag != 0:
                raise RuntimeError("CG did not converge")
            x0 = Tx
            info["cg_iters"] += it
            T = np.zeros(self.nn); T[self.idx] = Tx
            Tsl = (self.R.T @ T) / self.Rsum
            Tn = np.empty(N)
            prev = float(T_sup)
            for k in range(N):
                prev = (prev + gam[k] * Tsl[k]) / (1.0 + gam[k])
                Tn[k] = prev
            d = np.abs(Tn - Tw).max()
            Tw = Tn
            info["fp"] = fp + 1
            if verbose:
                print("  fp", fp, d, it, flush=True)
            if d < fp_tol:
                break
        b = rhs0 + self.R @ Tw
        Tx, flag, it = self.cg(b[self.idx], x0=x0, tol=tol)
        T = np.zeros(self.nn); T[self.idx] = Tx
        info["cg_iters"] += it
        return self.metrics(T, Tw, mdc, info, T_sup)

    def metrics(self, T, Tw, mdc, info, T_sup=None):
        P = self.P
        At = self.vt.sum()
        Ts = T[self.top_nodes]
        Tm = float(self.vt @ T / At)
        Tb = float(self.vb @ T / self.vb.sum())
        out = dict(q_up=self.a_top * (Tm - P["T_air"]), q_down=self.a_bot * (Tb - P["T_below"]),
                   Ts_mean=Tm, Ts_max=float(Ts.max()), Ts_min=float(Ts.min()), dT_floor=float(Ts.max() - Ts.min()),
                   area=self.Ly * P["p"], info=info, n_nodes=len(self.idx), nx=self.nx, ny=self.ny, nz=self.nz)
        out["Q_up"] = out["q_up"] * out["area"]
        out["Q_down"] = out["q_down"] * out["area"]
        if Tw is not None:
            Qw_slab = float(np.sum(self.Rsum * Tw) - (self.R.T @ T).sum())      # heat leaving the water into the slab
            out["Q_wall"] = Qw_slab
            out["Tw"] = Tw
            if mdc is not None:
                out["Q_water"] = mdc * (T_sup - Tw[-1])
                out["Tret"] = float(Tw[-1])
                out["drop"] = float(T_sup - Tw[-1])
            out["balance_wall"] = abs(Qw_slab - out["Q_up"] - out["Q_down"]) / max(abs(Qw_slab), 1e-12)
        return out


def kron_zy(hz, hy):
    """consistent mass of a rectangle with local order (y fastest, then z)"""
    return np.kron(np.array([[2, 1], [1, 2]]) * hz / 6, np.array([[2, 1], [1, 2]]) * hy / 6)
