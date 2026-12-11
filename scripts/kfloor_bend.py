"""Campaign 11B amendment A1: 3-D conduction model of the Korean standard floor with a serpentine U-bend (tetrahedra, P1, own assembly).

Exploration, model only. Mesh: kfloor_bend_mesh.build (gmsh 4.15.2, GPLv2+). Same layers, inputs, R_top, R_bot, R_p' and flow rule as
protocol B (`results/11-protocol-B.md`).

Physics as kfloor_3d.py: steady conduction, cell-wise conductivity by layer, top face Robin to room air through R_top, bottom face Robin to
the air of the flat below through R_bot, the lateral planes (x = 0, x = 2p) and the ends adiabatic, the pipe a hole with a Robin wall
condition alpha = 1 / (R_p' pi d_o) to the local water temperature. Two full tubes at x = p/2 (leg a, water up) and x = 3p/2 (leg b, water
down) joined by a 180 degree bend of radius p/2: one pipe, the full circuit flow in every part, the water temperature falling along the whole
path, bend included (cells of about 10 mm). Approximation: the lateral planes are adiabatic, i.e. the neighbours of a leg are mirror images of
the leg, at the same water temperature; in a real serpentine the neighbouring legs have other temperatures.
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
import kfloor_bend_mesh as bm  # noqa: E402

RHO_C = kc.RHO_C
DL = 0.010   # target water cell length, m


class BendFloor:
    def __init__(self, P, mesh):
        self.P = P
        self.m = mesh
        self.info = mesh["info"]
        xyz, tets = mesh["xyz"], mesh["tets"]
        self.n = len(xyz)
        self.xyz = xyz
        lam_layer = np.array([P["lam_conc"], P["lam_lev"], 0.5 * (P["lam_pur1"] + P["lam_pur2"]), P["lam_scr"]])
        lam = lam_layer[mesh["layer"]]
        self.assemble_K(xyz, tets, lam)
        self.a_top, self.a_bot = 1.0 / P["Rtop"], 1.0 / P["Rbot"]
        self.Mt, self.vt = self.tri_mass(mesh["top"])
        self.Mb, self.vb = self.tri_mass(mesh["bot"])
        self.build_wall()
        self.A = (self.K + self.a_top * self.Mt + self.a_bot * self.Mb + self.W).tocsr()
        self.dinv = 1.0 / self.A.diagonal()
        top_nodes = np.unique(mesh["top"])
        self.top_nodes = top_nodes

    def assemble_K(self, xyz, tets, lam):
        n = self.n
        M = len(tets)
        self.vol = 0.0
        rows, cols, vals = [], [], []
        ch = 400000
        for s in range(0, M, ch):
            t = tets[s:s + ch]
            X = xyz[t]                                   # (m,4,3)
            E = X[:, 1:, :] - X[:, :1, :]                # rows e_j
            Ginv = np.linalg.inv(E)                      # columns are grad phi_i, i = 1..3
            g = np.concatenate([-Ginv.sum(axis=2)[:, :, None], Ginv], axis=2)    # (m,3,4): grad phi_i as columns
            V = np.abs(np.linalg.det(E)) / 6.0
            self.vol += V.sum()
            Ke = np.einsum("mki,mkj->mij", g, g) * (lam[s:s + ch] * V)[:, None, None]
            rows.append(np.repeat(t, 4, axis=1).ravel())
            cols.append(np.tile(t, (1, 4)).ravel())
            vals.append(Ke.reshape(-1))
        self.K = sp.coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(n, n)).tocsr()

    def tri_mass(self, tr):
        X = self.xyz[tr]
        A = 0.5 * np.linalg.norm(np.cross(X[:, 1] - X[:, 0], X[:, 2] - X[:, 0]), axis=1)
        loc = (np.ones((3, 3)) + np.eye(3)) / 12.0
        rows = np.repeat(tr, 3, axis=1).ravel()
        cols = np.tile(tr, (1, 3)).ravel()
        vals = (A[:, None, None] * loc[None]).reshape(-1)
        Mt = sp.coo_matrix((vals, (rows, cols)), shape=(self.n, self.n)).tocsr()
        vec = np.zeros(self.n)
        np.add.at(vec, tr.ravel(), np.repeat(A / 3.0, 3))
        return Mt, vec

    def build_wall(self):
        P, inf = self.P, self.info
        p, yb, Ly, R = inf["p"], inf["yb"], inf["Ly"], inf["R"]
        bend = inf["bend"]
        tr = self.m["pipe"]
        X = self.xyz[tr]
        cen = X.mean(axis=1)
        A = 0.5 * np.linalg.norm(np.cross(X[:, 1] - X[:, 0], X[:, 2] - X[:, 0]), axis=1)
        if bend:
            nL = max(8, int(round(yb / DL)))
            nB = max(8, int(round(math.pi * R / DL)))
        else:
            nL = max(8, int(round(Ly / DL)))
            nB = 0
        N = 2 * nL + nB
        self.N, self.nL, self.nB = N, nL, nB
        leg_a = cen[:, 0] < p
        if bend:
            inleg = cen[:, 1] < yb - 1e-9
            k = np.empty(len(tr), dtype=np.int64)
            ka = np.floor(cen[:, 1] / yb * nL).astype(np.int64)
            kb = np.floor((yb - cen[:, 1]) / yb * nL).astype(np.int64)
            th = np.arctan2(cen[:, 1] - yb, cen[:, 0] - p)
            kbend = np.floor((math.pi - th) / math.pi * nB).astype(np.int64)
            k = np.where(inleg, np.where(leg_a, np.clip(ka, 0, nL - 1), nL + nB + np.clip(kb, 0, nL - 1)), nL + np.clip(kbend, 0, nB - 1))
            self.cell_len = np.concatenate([np.full(nL, yb / nL), np.full(nB, math.pi * R / max(nB, 1)), np.full(nL, yb / nL)])
        else:
            ka = np.floor(cen[:, 1] / Ly * nL).astype(np.int64)
            kb = np.floor((Ly - cen[:, 1]) / Ly * nL).astype(np.int64)
            k = np.where(leg_a, np.clip(ka, 0, nL - 1), nL + np.clip(kb, 0, nL - 1))
            self.cell_len = np.full(N, Ly / nL)
        alpha = 1.0 / (P["Rp"] * math.pi * P["d_o"])
        self.alpha = alpha
        loc = (np.ones((3, 3)) + np.eye(3)) / 12.0
        rows = np.repeat(tr, 3, axis=1).ravel()
        cols = np.tile(tr, (1, 3)).ravel()
        vals = (alpha * A[:, None, None] * loc[None]).reshape(-1)
        self.W = sp.coo_matrix((vals, (rows, cols)), shape=(self.n, self.n)).tocsr()
        Rr = tr.ravel()
        Rc = np.repeat(k, 3)
        Rv = np.repeat(alpha * A / 3.0, 3)
        self.R = sp.coo_matrix((Rv, (Rr, Rc)), shape=(self.n, N)).tocsr()
        self.Rsum = np.asarray(self.R.sum(axis=0)).reshape(-1)
        self.wall_area = float(A.sum())
        self.cell_k = k
        self.cell_area = np.bincount(k, weights=A, minlength=N)

    def cg(self, b, x0=None, tol=1e-9, maxiter=40000):
        its = [0]

        def cb(_):
            its[0] += 1
        Mop = spla.LinearOperator(self.A.shape, matvec=lambda v: self.dinv * v)
        x, info = spla.cg(self.A, b, x0=x0, rtol=tol, atol=0.0, maxiter=maxiter, M=Mop, callback=cb)
        if info != 0:
            raise RuntimeError("CG did not converge (info %s)" % info)
        return x, its[0]

    def solve(self, T_sup=None, flow_lh=None, Tw_uniform=None, tol=1e-9, fp_tol=1e-7, maxfp=80):
        P = self.P
        rhs0 = self.a_top * P["T_air"] * self.vt + self.a_bot * P["T_below"] * self.vb
        info = dict(cg_iters=0, fp=0)
        N = self.N
        if Tw_uniform is not None:
            Tw = np.full(N, float(Tw_uniform))
            T, it = self.cg(rhs0 + self.R @ Tw, tol=tol)
            info["cg_iters"] = it
            return self.metrics(T, Tw, None, info)
        mdc = flow_lh * RHO_C / 3.6e6
        gam = self.Rsum / mdc
        Tw = np.full(N, float(T_sup))
        x0 = None
        for fp in range(maxfp):
            T, it = self.cg(rhs0 + self.R @ Tw, x0=x0, tol=tol)
            x0 = T
            info["cg_iters"] += it
            Tsl = (self.R.T @ T) / self.Rsum
            Tn = np.empty(N)
            prev = float(T_sup)
            for kk in range(N):
                prev = (prev + gam[kk] * Tsl[kk]) / (1.0 + gam[kk])
                Tn[kk] = prev
            d = np.abs(Tn - Tw).max()
            Tw = Tn
            info["fp"] = fp + 1
            if d < fp_tol:
                break
        T, it = self.cg(rhs0 + self.R @ Tw, x0=x0, tol=tol)
        info["cg_iters"] += it
        return self.metrics(T, Tw, mdc, info, T_sup)

    def metrics(self, T, Tw, mdc, info, T_sup=None, window=None):
        P, inf = self.P, self.info
        Ts = T[self.top_nodes]
        yt = self.xyz[self.top_nodes, 1]
        xt = self.xyz[self.top_nodes, 0]
        vt = self.vt[self.top_nodes]
        At = vt.sum()
        Tm = float(vt @ Ts / At)
        Tb = float(self.vb @ T / self.vb.sum())
        area = inf["W"] * inf["Ly"]
        out = dict(q_up=self.a_top * (Tm - P["T_air"]), q_down=self.a_bot * (Tb - P["T_below"]), Ts_mean=Tm, Ts_max=float(Ts.max()),
                   Ts_min=float(Ts.min()), dT_floor=float(Ts.max() - Ts.min()), area=area, n_nodes=self.n, n_tets=len(self.m["tets"]),
                   info=info, h_mean=(self.vol / len(self.m["tets"])) ** (1 / 3.0), vol=self.vol)
        out["Q_up"], out["Q_down"] = out["q_up"] * area, out["q_down"] * area
        im, iM = int(np.argmax(Ts)), int(np.argmin(Ts))
        out["hot_xy"] = [float(xt[im]), float(yt[im])]
        out["cold_xy"] = [float(xt[iM]), float(yt[iM])]
        out["Tw"] = Tw
        out["Q_wall"] = float(np.sum(self.Rsum * Tw) - (self.R.T @ T).sum())
        out["balance_wall"] = abs(out["Q_wall"] - out["Q_up"] - out["Q_down"]) / max(abs(out["Q_wall"]), 1e-12)
        if mdc is not None:
            out["Q_water"] = mdc * (T_sup - Tw[-1])
            out["drop"] = float(T_sup - Tw[-1])
            out["balance_water"] = abs(out["Q_water"] - out["Q_up"] - out["Q_down"]) / out["Q_water"]
        # zones: leg window, bend zone
        yb = inf["yb"]
        p = inf["p"]
        zones = {}
        zones["bend_zone"] = (yb, inf["Ly"]) if inf["bend"] else None
        for name, rng in (("window", (1.0 * p, 2.0 * p)), ("bend_zone", (yb, inf["Ly"]))):
            if name == "bend_zone" and not inf["bend"]:
                continue
            sel = (yt >= rng[0]) & (yt <= rng[1])
            v = vt[sel]
            ts = Ts[sel]
            zones[name] = dict(y=rng, q_up=float(self.a_top * ((v @ ts) / v.sum() - P["T_air"])), Ts_max=float(ts.max()), Ts_min=float(ts.min()),
                               dT=float(ts.max() - ts.min()), Ts_mean=float((v @ ts) / v.sum()))
        out["zones"] = zones
        # water temperatures in the window (legs)
        nL = self.nL
        dl = self.cell_len
        if inf["bend"]:
            ya = (np.arange(nL) + 0.5) * yb / nL
        else:
            ya = (np.arange(nL) + 0.5) * inf["Ly"] / nL
        wsel = (ya >= 1.0 * p) & (ya <= 2.0 * p)
        out["Twa_window"] = float(Tw[:nL][wsel].mean())
        out["Twb_window"] = float(Tw[self.N - nL:][::-1][wsel].mean())
        out["T"] = T
        return out


def section_window(P, Twa, Twb, level=4):
    """2-D section field at given leg temperatures: mean upward flux and the spread across one pitch."""
    st = kc.Steady(P, level)
    m, sec = st.model, st.sec
    Ts = st.T0[st.top] + Twa * m.ga[st.top] + Twb * m.gb[st.top]
    w = sec.b[0][st.top]
    w = w / w.sum()
    return dict(q_up=float(m.a_top * (Ts @ w - P["T_air"])), dT_pitch=float(Ts.max() - Ts.min()), Ts_max=float(Ts.max()), Ts_min=float(Ts.min()),
                Ts_mean=float(Ts @ w))
