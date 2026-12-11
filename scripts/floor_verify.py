"""Campaign 11 verification ladder (model only; no Annex 71 data).

usage: floor_verify.py <check> <out.json>      check in: 1d | steady | indep | transient

1d         steady 1-D conduction through the layer stack (pipe-free section) against the series resistances,
           four mesh levels.
steady     steady pipe-in-slab heat output: energy balance (water = up + down) and mesh convergence of Q, four levels,
           and linear (P1) against quadratic (P2) elements.
indep      independent paths for the pipe-in-slab output: (a) our own numpy P1 assembly against the warp.fem matrices,
           (b) the closed-form periodic line source in a homogeneous strip between two (near) isothermal planes.
transient  step in room-air temperature on a pipe-free homogeneous slab against the 1-D series solution, five time
           steps with observed order; energy conservation of a step in supply temperature with the pipes.
"""
from __future__ import annotations

import json
import math
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import floor_core as fc  # noqa: E402


def steady(P, level, Ta=21.0, Tc=18.0, Tsup=30.0, flow=110.0, degree=1):
    sec = fc.Section(P, level, degree=degree)
    m = fc.Model(sec, 1e12)
    nt = 3
    t = np.arange(nt) * 10.0
    r = fc.run_circuits(m, t, np.full(nt, Ta), np.full(nt, Tc), np.full(nt, Tsup), np.full((3, nt), flow),
                        i_start=0, i_stop=1, nsub=1)
    area = P["L"] * P["p"]
    Q = float(r["Q"][0, 0])
    up = float(r["qup"][0]) * area
    dn = float(r["qdown"][0]) * area
    return dict(Q=Q, up=up, down=dn, balance=abs(Q - (up + dn)) / Q, Tret=float(r["Tret"][0, 0]), n=sec.n)


def check_1d():
    out = []
    for lv in (1, 2, 3, 4):
        P = dict(fc.DEFAULTS)
        P["pipes"] = False
        sec = fc.Section(P, lv)
        m = fc.Model(sec, 1e12)
        nt = 3
        t = np.arange(nt) * 10.0
        r = fc.run_circuits(m, t, np.full(nt, 21.0), np.full(nt, 18.0), np.full(nt, 30.0), np.zeros((3, nt)),
                            i_start=0, i_stop=1, nsub=1)
        ref = 3.0 / (P["Rtop"] + P["Rbot"] + sec.stack_resistance())
        out.append(dict(level=lv, n=sec.n, qdown=float(r["qdown"][0]), qup=float(-r["qup"][0]), series=ref,
                        rel_err=max(abs(r["qdown"][0] - ref), abs(-r["qup"][0] - ref)) / ref))
        print("1d level", lv, out[-1], flush=True)
    return dict(check="1d", rows=out, max_rel_err=max(o["rel_err"] for o in out))


def check_steady():
    rows = []
    for lv in (1, 2, 3, 4):
        P = dict(fc.DEFAULTS)
        d = steady(P, lv)
        d["level"] = lv
        rows.append(d)
        print("steady L%d" % lv, d, flush=True)
    # observed order of Q (h halves per level)
    Q = [r["Q"] for r in rows]
    e = [Q[i + 1] - Q[i] for i in range(3)]
    p = [math.log2(abs(e[0] / e[1])) if e[1] != 0 else None, math.log2(abs(e[1] / e[2])) if e[2] != 0 else None]
    rich = Q[3] + e[2] / (2 ** (p[1] if p[1] else 1) - 1) if p[1] else None
    # P2 against P1
    P2 = []
    for lv in (1, 2, 3):
        P = dict(fc.DEFAULTS)
        d = steady(P, lv, degree=2)
        d["level"] = lv
        P2.append(d)
        print("steady P2 L%d" % lv, d, flush=True)
    return dict(check="steady", p1=rows, p2=P2, order_Q=p, richardson_Q=rich,
                max_balance=max(r["balance"] for r in rows + P2))


# --------------------------------------------------------------------------- independent numpy P1 assembly

def numpy_assembly(P, level):
    pos, tris, info = fc.build_mesh(P, level)
    th, lam, rc, z = fc.layer_stack(P)
    ztop = z[-1]
    n = len(pos)
    c = pos[tris].mean(axis=1)
    layer = np.searchsorted(z[1:5], c[:, 1], side="left")  # 0..4 ; z > z_i -> next layer (strict) as in the kernels
    lam_e = np.array(lam)[layer]
    rc_e = np.array(rc)[layer]
    a, b, d = (pos[tris[:, i]] for i in range(3))
    area = 0.5 * ((b[:, 0] - a[:, 0]) * (d[:, 1] - a[:, 1]) - (b[:, 1] - a[:, 1]) * (d[:, 0] - a[:, 0]))
    bx = np.stack([b[:, 1] - d[:, 1], d[:, 1] - a[:, 1], a[:, 1] - b[:, 1]], axis=1) / (2 * area[:, None])
    by = np.stack([d[:, 0] - b[:, 0], a[:, 0] - d[:, 0], b[:, 0] - a[:, 0]], axis=1) / (2 * area[:, None])
    Ke = lam_e[:, None, None] * area[:, None, None] * (bx[:, :, None] * bx[:, None, :] + by[:, :, None] * by[:, None, :])
    Me = rc_e[:, None, None] * area[:, None, None] / 12.0 * (1 + np.eye(3))[None]
    I = np.repeat(tris[:, :, None], 3, axis=2).reshape(-1)
    J = np.repeat(tris[:, None, :], 3, axis=1).reshape(-1)
    import scipy.sparse as sp
    K = sp.csr_matrix((Ke.reshape(-1), (I, J)), shape=(n, n))
    M = sp.csr_matrix((Me.reshape(-1), (I, J)), shape=(n, n))
    # boundary edges: used by one triangle only
    edges = np.concatenate([tris[:, [0, 1]], tris[:, [1, 2]], tris[:, [2, 0]]])
    key = np.sort(edges, axis=1)
    u, inv, cnt = np.unique(key, axis=0, return_inverse=True, return_counts=True)
    bnd = u[cnt == 1]
    mid = pos[bnd].mean(axis=1)
    length = np.hypot(*(pos[bnd[:, 0]] - pos[bnd[:, 1]]).T)
    p = P["p"]
    reg = np.full(len(bnd), -1)
    e = 1e-9
    reg[mid[:, 1] > ztop - e] = 0
    reg[mid[:, 1] < e] = 1
    pipe = (mid[:, 1] > e) & (mid[:, 1] < ztop - e) & (mid[:, 0] > e) & (mid[:, 0] < p - e)
    reg[pipe & (mid[:, 0] < 0.5 * p)] = 2
    reg[pipe & (mid[:, 0] > 0.5 * p)] = 3
    B, bv = [], []
    for r in range(4):
        sel = reg == r
        L = length[sel]
        ed = bnd[sel]
        I = np.concatenate([ed[:, 0], ed[:, 1], ed[:, 0], ed[:, 1]])
        J = np.concatenate([ed[:, 0], ed[:, 1], ed[:, 1], ed[:, 0]])
        V = np.concatenate([L / 3, L / 3, L / 6, L / 6])
        B.append(sp.csr_matrix((V, (I, J)), shape=(n, n)))
        v = np.zeros(n)
        np.add.at(v, ed[:, 0], L / 2)
        np.add.at(v, ed[:, 1], L / 2)
        bv.append(v)
    return K, M, B, bv


def check_matrices():
    rows = []
    for lv in (1, 2, 3):
        P = dict(fc.DEFAULTS)
        sec = fc.Section(P, lv)
        K, M, B, bv = numpy_assembly(P, lv)
        pos = sec.nodes
        pos2, _, _ = fc.build_mesh(P, lv)
        same_nodes = float(np.abs(pos - pos2).max())
        rel = lambda A, Bm: float(abs(A - Bm).max() / abs(Bm).max())
        d = dict(level=lv, node_order_diff=same_nodes, K=rel(K, sec.K), M=rel(M, sec.M),
                 B=[rel(B[r], sec.B[r]) for r in range(4)],
                 b=[float(np.abs(bv[r] - sec.b[r]).max() / np.abs(sec.b[r]).max()) for r in range(4)])
        rows.append(d)
        print("matrices", d, flush=True)
    return rows


def line_source_g(x, z, z0, H, p, nmax=300):
    """Potential per unit (q'/lambda) of a periodic row of line sources (pitch p) at height z0 in a strip 0..H with
    isothermal planes: g(x, z)."""
    zl = np.minimum(z, z0)
    zg = np.maximum(z, z0)
    g = zl * (H - zg) / H
    for n in range(1, nmax + 1):
        k = 2 * math.pi * n / p
        s = 0.5 * np.exp(k * (zl - zg)) * (1 - np.exp(-2 * k * zl)) * (1 - np.exp(-2 * k * (H - zg))) / (1 - np.exp(-2 * k * H))
        g = g + 2 * np.cos(k * x) * s / k
    return g / p


def check_analytic():
    rows = []
    for lv in (1, 2, 3, 4):
        P = dict(fc.DEFAULTS)
        P.update(lam_conc=1.4, lam_lev=1.4, lam_pur1=1.4, lam_pur2=1.4, lam_scr=1.4, Rtop=1e-7, Rbot=1e-7, N=8)
        th, lam, rc, z = fc.layer_stack(P)
        H = z[-1]
        z0 = z[4] + P["zc_rel"]
        ro = 0.5 * P["d_o"]
        th_ = np.linspace(0, 2 * math.pi, 2000, endpoint=False)
        g = line_source_g(ro * np.cos(th_), z0 + ro * np.sin(th_), z0, H, P["p"]).mean()
        qprime = 1.0 / (P["Rp"] + g / 1.4)  # per K of (Tw - 0)
        d = steady(P, lv, Ta=0.0, Tc=0.0, Tsup=1.0, flow=1.0e6)
        qnum = d["Q"] / P["L"]
        rows.append(dict(level=lv, q_numeric=qnum, q_closed_form=qprime, rel_diff=abs(qnum - qprime) / qprime))
        print("analytic L%d" % lv, rows[-1], flush=True)
    return rows


def check_indep():
    return dict(check="indep", matrices=check_matrices(), closed_form=check_analytic())


# ----------------------------------------------------------------------------------------------- transient

def slab_step_reference(P, t_s):
    """1-D slab, homogeneous (lam, rc), Robin top (to T_air step 0 -> 1 at t = 0) and bottom (to 0), initial T = 0.
    Returns top temperature and upward flux (slab to air) at times t_s."""
    th, lam, rc, z = fc.layer_stack(P)
    H = z[-1]
    lm = lam[0]
    a = lm / rc[0]
    ht = 1.0 / (P["Rtop"] * lm)
    hb = 1.0 / (P["Rbot"] * lm)
    # roots of (mu^2 - ht hb) sin(mu H) - mu (ht + hb) cos(mu H) = 0
    f = lambda mu: (mu ** 2 - ht * hb) * math.sin(mu * H) - mu * (ht + hb) * math.cos(mu * H)
    from scipy.optimize import brentq
    roots = []
    mus = np.linspace(1e-6, 4000.0, 400001)
    fv = np.array([f(m) for m in mus])
    idx = np.where(np.sign(fv[:-1]) * np.sign(fv[1:]) < 0)[0]
    for i in idx[:400]:
        roots.append(brentq(f, mus[i], mus[i + 1], xtol=1e-12))
    roots = np.array(roots)
    zz = np.linspace(0.0, H, 20001)
    q = 1.0 / (P["Rtop"] + P["Rbot"] + H / lm)
    Tss = q * (P["Rbot"] + zz / lm)
    out_T = np.zeros(len(t_s))
    for mu in roots:
        X = mu * np.cos(mu * zz) + hb * np.sin(mu * zz)
        c = np.trapezoid(-Tss * X, zz) / np.trapezoid(X * X, zz)
        Xt = mu * math.cos(mu * H) + hb * math.sin(mu * H)
        out_T += c * Xt * np.exp(-a * mu ** 2 * np.asarray(t_s))
    Ttop = q * (P["Rbot"] + H / lm) + out_T
    return Ttop, (Ttop - 1.0) / P["Rtop"]


def check_transient():
    P = dict(fc.DEFAULTS)
    P.update(lam_conc=1.4, lam_lev=1.4, lam_pur1=1.4, lam_pur2=1.4, lam_scr=1.4,
             rc_conc=2.0e6, rc_lev=2.0e6, rc_pur1=2.0e6, rc_pur2=2.0e6, rc_scr=2.0e6, pipes=False)
    nint = 144 * 2  # 48 h of 10-min intervals
    sec = fc.Section(P, 3)
    t = np.arange(nint + 2) * 10.0
    # reference: interval means of qup via 20-point Gauss-Legendre in each 10-min interval
    xg, wg = np.polynomial.legendre.leggauss(8)
    tt = ((np.arange(nint)[:, None] * 600.0) + 300.0 * (xg[None, :] + 1.0)).reshape(-1)
    _, qref = slab_step_reference(P, tt)
    qref = (qref.reshape(nint, len(xg)) * (0.5 * wg[None, :])).sum(axis=1)
    rows = []
    for dtm in (10.0, 5.0, 2.5, 1.25, 0.625):
        m = fc.Model(sec, dtm * 60.0)
        Ta = np.ones(nint + 2)
        Tc = np.zeros(nint + 2)
        r = fc.run_circuits(m, t, Ta, Tc, np.full(nint + 2, 20.0), np.zeros((3, nint + 2)), i_start=0, i_stop=nint,
                            init_T=0.0)
        q = r["qup"]
        # the model starts with Ta = 1 from the first interval on
        err = float(np.linalg.norm(q - qref) / np.linalg.norm(qref))
        rows.append(dict(dt_min=dtm, rel_l2_err=err, q_first_hour=[float(x) for x in q[:6]], ref_first_hour=[float(x) for x in qref[:6]]))
        print("transient dt", dtm, "err", err, flush=True)
    errs = [r["rel_l2_err"] for r in rows]
    orders = [math.log2(errs[i] / errs[i + 1]) for i in range(len(errs) - 1)]
    # energy conservation of a step in supply temperature with the pipes (default stack, N = 16, level 2)
    P2 = dict(fc.DEFAULTS)
    P2["N"] = 16
    sec2 = fc.Section(P2, 2)
    m2 = fc.Model(sec2, 300.0)
    nt = 400
    t2 = np.arange(nt) * 10.0
    Ts = np.where(np.arange(nt) < 100, 21.0, 31.0)
    Ts = np.where(np.arange(nt) > 250, 24.0, Ts)
    fl = np.full((3, nt), 100.0)
    fl[:, 150:200] = 0.0
    r2 = fc.run_circuits(m2, t2, np.full(nt, 21.0), np.full(nt, 18.0), Ts, fl, check_energy=True)
    return dict(check="transient", slab=rows, orders=orders, energy_residual_max=float(r2["resid"].max()),
                energy_note="max over steps of |stored + surface losses - heat from water| / heat from water, all columns")


if __name__ == "__main__":
    fc.init_warp()
    which, out = sys.argv[1], sys.argv[2]
    t0 = time.time()
    fn = {"1d": check_1d, "steady": check_steady, "indep": check_indep, "transient": check_transient}[which]
    res = fn()
    res["seconds"] = time.time() - t0
    os.makedirs(os.path.dirname(out), exist_ok=True)
    json.dump(res, open(out, "w"), indent=1)
    keys = {k: v for k, v in res.items() if not isinstance(v, (list, dict))}
    print("done", which, keys)
