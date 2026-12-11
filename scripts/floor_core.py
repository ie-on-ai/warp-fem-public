"""Campaign 11 core: hydronic ground-floor circuit in warp.fem.

Library module. No Annex 71 data inside: the inputs (supply temperature, flow, room air, cellar air) come from the
calling scripts. Units: m, W, K, s.

Model. One living-room circuit is a counterflow spiral of PE-RT pipe in a wet screed on a stack of layers
(from the cellar ceiling up): concrete 220 mm, levelling fill, PUR board, PUR panel, screed 65 mm (all values are
P[...] below, sources in results/11-protocol.md). A 2-D vertical section of width p (the pipe pitch) is meshed with
linear triangles (warp.fem, Trimesh2D); the section runs from the axis of pipe "a" (x = 0) to the axis of pipe "b"
(x = p), so both lateral walls are symmetry planes, adiabatic, and each carries one half pipe. The pipe is a hole of
outer diameter d_o with a Robin condition of coefficient alpha_p = 1 / (R_p' pi d_o) to the local water temperature
(R_p' = wall + water-side resistance per metre of pipe). The top face is Robin to the measured room air through
R_top (m2K/W), the bottom face Robin to the measured cellar air through R_bot.

Along the pipe. In a counterflow spiral the two legs at the same spiral position are interleaved, so the circuit of
N water cells (flow direction = increasing index) is N/2 sections: section j holds cell j (pipe a) and cell N+1-j
(pipe b). The heat exchange of a section is affine in its two water temperatures (precomputed response vectors), so
each time step is: one multi-right-hand-side sparse solve for all sections (backward Euler, fixed dt), then one small
dense solve for the N water temperatures (upwind cells, quasi-steady energy balance m c (T_{k-1} - T_k) = heat to
slab), then the slab update. The water has no thermal mass; it carries no transport delay unless `delay` is set.

Heat of a pair of segments of length dL = L / N: Q = 2 dL (heat per metre through the section window).
"""
from __future__ import annotations

import math
import os
import sys
import time

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.spatial import Delaunay

import warp as wp
import warp.fem as fem

RHO_C_WATER = 995.0 * 4180.0  # J/m3K, 30 C
vec5d = wp.types.vector(length=5, dtype=wp.float64)
vec4d = wp.types.vector(length=4, dtype=wp.float64)

DEFAULTS = dict(
    p=0.100,            # pipe pitch (spec 3.13)
    d_o=0.017,          # PE-RT 17 x 2.0: outer diameter (product designation)
    wall=0.002,         # pipe wall
    zc_rel=0.010,       # pipe axis above the PUR panel (screed bottom)
    Rp=0.15,            # m K / W, wall (lambda 0.40: 0.107) + water side (transitional flow, Re about 3700: about 0.04)
    Rtop=0.10,          # m2K/W, room side (ISO 6946, upward heat flow)
    Rbot=0.17,          # m2K/W, cellar-ceiling side (ISO 6946, downward heat flow)
    L=95.0,             # heated pipe length per living circuit, m ((309 - 24) / 3, spec Table 15)
    N=64,               # water cells per circuit (even); the ladder (results/11/runs/ladder.json) uses 8..64
    th_conc=0.220, lam_conc=2.1, rc_conc=2400.0 * 1000.0,
    th_lev=0.024, lam_lev=0.06, rc_lev=80.0 * 840.0,
    th_pur1=0.030, lam_pur1=0.025, rc_pur1=80.0 * 840.0,
    th_pur2=0.033, lam_pur2=0.023, rc_pur2=80.0 * 840.0,
    th_scr=0.065, lam_scr=1.4, rc_scr=2000.0 * 1000.0,
    dT_cell=0.0, dT_room=0.0,   # offsets applied to the measured cellar / room air temperatures, K
    dt_min=2.5,                 # model time step, minutes (inputs are 10-min means)
    delay=False,                # transport delay of the supply temperature (plug flow of the pipe volume)
    shift=False,                # read the 10-min stamp as the START of the interval (default: END)
    pipes=True,
)


def init_warp():
    wp.config.log_level = wp.LOG_WARNING
    wp.init()


# ----------------------------------------------------------------------------------------------- integrands

@fem.integrand
def k_form(s: fem.Sample, domain: fem.Domain, u: fem.Field, v: fem.Field, lam: vec5d, zi: vec4d):
    z = fem.position(domain, s)[1]
    l = lam[0]
    if z > zi[0]:
        l = lam[1]
    if z > zi[1]:
        l = lam[2]
    if z > zi[2]:
        l = lam[3]
    if z > zi[3]:
        l = lam[4]
    return l * wp.dot(fem.grad(u, s), fem.grad(v, s))


@fem.integrand
def m_form(s: fem.Sample, domain: fem.Domain, u: fem.Field, v: fem.Field, rc: vec5d, zi: vec4d):
    z = fem.position(domain, s)[1]
    c = rc[0]
    if z > zi[0]:
        c = rc[1]
    if z > zi[1]:
        c = rc[2]
    if z > zi[2]:
        c = rc[3]
    if z > zi[3]:
        c = rc[4]
    return c * u(s) * v(s)


@fem.integrand
def _mask(domain: fem.Domain, s: fem.Sample, region: int, ztop: wp.float64, pitch: wp.float64):
    p = fem.position(domain, s)
    e = wp.float64(1.0e-9)
    m = wp.float64(0.0)
    if region == 0:
        if p[1] > ztop - e:
            m = wp.float64(1.0)
    elif region == 1:
        if p[1] < e:
            m = wp.float64(1.0)
    else:
        if p[1] > e and p[1] < ztop - e and p[0] > e and p[0] < pitch - e:
            if region == 2 and p[0] < wp.float64(0.5) * pitch:
                m = wp.float64(1.0)
            if region == 3 and p[0] > wp.float64(0.5) * pitch:
                m = wp.float64(1.0)
    return m


@fem.integrand
def b_form(s: fem.Sample, domain: fem.Domain, u: fem.Field, v: fem.Field, region: int, ztop: wp.float64, pitch: wp.float64):
    return _mask(domain, s, region, ztop, pitch) * u(s) * v(s)


@fem.integrand
def bv_form(s: fem.Sample, domain: fem.Domain, v: fem.Field, region: int, ztop: wp.float64, pitch: wp.float64):
    return _mask(domain, s, region, ztop, pitch) * v(s)


# ------------------------------------------------------------------------------------------------- the mesh

def layer_stack(P):
    """(thickness, lam, rho c) bottom to top and the interface heights z1..z4 (z = 0 at the cellar ceiling)."""
    th = [P["th_conc"], P["th_lev"], P["th_pur1"], P["th_pur2"], P["th_scr"]]
    lam = [P["lam_conc"], P["lam_lev"], P["lam_pur1"], P["lam_pur2"], P["lam_scr"]]
    rc = [P["rc_conc"], P["rc_lev"], P["rc_pur1"], P["rc_pur2"], P["rc_scr"]]
    z = np.concatenate([[0.0], np.cumsum(th)])
    return th, lam, rc, z


LEVELS = {  # level -> (x nodes at the screed bottom, half-circle segments, far-field spacing factor, rows)
    1: dict(nxf=10, nc=6, hmax=0.010, rows=[6, 1, 1, 1]),
    2: dict(nxf=20, nc=12, hmax=0.005, rows=[10, 2, 2, 2]),
    3: dict(nxf=40, nc=24, hmax=0.0025, rows=[16, 3, 3, 3]),
    4: dict(nxf=80, nc=48, hmax=0.00125, rows=[24, 4, 4, 4]),
}


def _xlist(p, n):
    return np.linspace(0.0, p, int(n) + 1)


def build_mesh(P, level=2):
    """Points (n,2) and triangles (m,3) of the section; layers are triangulated separately on shared interface node
    lists, the screed around the pipe holes with rings of nodes."""
    lv = LEVELS[level]
    p = P["p"]
    th, lam, rc, z = layer_stack(P)
    nxf = lv["nxf"]
    nxs = [max(2, nxf // 4), max(2, nxf // 4), max(2, nxf // 2), max(2, nxf // 2), nxf, nxf]  # interfaces I0..I5
    xl = [_xlist(p, n) for n in nxs]
    pts_all = []
    tris_all = []
    index = {}

    def gid(xy):
        key = (int(round(xy[0] * 1e10)), int(round(xy[1] * 1e10)))
        if key not in index:
            index[key] = len(pts_all)
            pts_all.append((xy[0], xy[1]))
        return index[key]

    def add_layer(pts, hole_centres=None, ro=None):
        tri = Delaunay(pts)
        simp = tri.simplices
        cen = pts[simp].mean(axis=1)
        keep = np.ones(len(simp), bool)
        if hole_centres is not None:
            for c in hole_centres:
                keep &= np.hypot(cen[:, 0] - c[0], cen[:, 1] - c[1]) > ro
        simp = simp[keep]
        a, b, c = (pts[simp[:, i]] for i in range(3))
        area = 0.5 * ((b[:, 0] - a[:, 0]) * (c[:, 1] - a[:, 1]) - (b[:, 1] - a[:, 1]) * (c[:, 0] - a[:, 0]))
        simp = np.where((area < 0)[:, None], simp[:, [0, 2, 1]], simp)
        ar = np.abs(area)
        ok = ar > 1e-14
        simp = simp[ok]
        used = np.unique(simp)
        if len(used) != len(pts) and hole_centres is None:
            raise RuntimeError("unused mesh points")
        loc = {int(i): gid(pts[i]) for i in used}
        tris_all.extend([[loc[int(i)] for i in t] for t in simp])
        return float(ar[ok].sum())

    areas = []
    # non-screed layers (k = 0..3): bottom list I_k, top list I_{k+1}, interior rows
    for k in range(4):
        rows = lv["rows"][k] if k > 0 or True else 1
        zk0, zk1 = z[k], z[k + 1]
        rows_z = np.linspace(zk0, zk1, rows + 1)
        pts = [np.column_stack([xl[k], np.full(len(xl[k]), zk0)]), np.column_stack([xl[k + 1], np.full(len(xl[k + 1]), zk1)])]
        for i in range(1, rows):
            f = i / rows
            n = int(round(nxs[k] * (1 - f) + nxs[k + 1] * f))
            x = _xlist(p, max(2, n))
            pts.append(np.column_stack([x, np.full(len(x), rows_z[i])]))
        areas.append(add_layer(np.vstack(pts)))
    # screed
    zb, zt = z[4], z[5]
    ro = 0.5 * P["d_o"]
    zc = zb + P["zc_rel"]
    if P["pipes"]:
        if zc - ro <= zb + 1e-6:
            raise ValueError("pipe touches the insulation")
        centres = [(0.0, zc), (p, zc)]
    else:
        centres = []
    pts = [np.column_stack([xl[4], np.full(len(xl[4]), zb)]), np.column_stack([xl[5], np.full(len(xl[5]), zt)])]
    hmax = lv["hmax"]
    if P["pipes"]:
        nc = lv["nc"]
        h0 = math.pi * ro / nc
        for side, (cx, sgn) in enumerate(((0.0, +1.0), (p, -1.0))):
            th_c = np.linspace(-0.5 * math.pi, 0.5 * math.pi, nc + 1)
            pts.append(np.column_stack([cx + sgn * ro * np.cos(th_c), zc + ro * np.sin(th_c)]))
        # rings
        r = ro
        h = h0
        rings = []
        while h < hmax:
            r = r + h
            h = min(hmax, h * 1.5)
            rings.append((r, h))
        rmax = r
        for side, (cx, sgn) in enumerate(((0.0, +1.0), (p, -1.0))):
            for r, h in rings:
                nang = max(4, int(math.ceil(math.pi * r / h)))
                a = np.linspace(-0.5 * math.pi, 0.5 * math.pi, nang + 1)
                x = cx + sgn * r * np.cos(a)
                y = zc + r * np.sin(a)
                m = (np.abs(x - 0.5 * p) > 0.25 * h) & (y > zb + 0.5 * h) & (y < zt - 0.5 * h) & (
                    (x < 0.5 * p) if side == 0 else (x > 0.5 * p))
                x = np.where(np.abs(x) < 1e-12, 0.0, x)
                pts.append(np.column_stack([x[m], y[m]]))
        # far field: coarse grid outside the rings
        gx = np.linspace(0.0, p, max(2, int(round(p / hmax))) + 1)
        gy = np.arange(zb, zt + 1e-12, hmax)
        G = np.array([(x, y) for x in gx for y in gy])
        d = np.minimum(np.hypot(G[:, 0] - 0.0, G[:, 1] - zc), np.hypot(G[:, 0] - p, G[:, 1] - zc))
        m = (d > rmax + 0.6 * hmax) & (G[:, 1] > zb + 0.5 * hmax) & (G[:, 1] < zt - 0.5 * hmax)
        pts.append(G[m])
        # wall nodes beyond the rings (x = 0 and x = p) come from G (x = 0, p columns) and the ring end points
        P_ = np.vstack(pts)
        # drop near-duplicates
        key = np.round(P_ / 1e-9).astype(np.int64)
        _, ui = np.unique(key, axis=0, return_index=True)
        P_ = P_[np.sort(ui)]
        # a ring/far-field point must not fall inside a hole
        for c in centres:
            P_ = P_[np.hypot(P_[:, 0] - c[0], P_[:, 1] - c[1]) > ro * (1 - 1e-9)]
        scr_area = add_layer(P_, centres, ro * (1 - 1e-6))
    else:
        rows = 4 * lv["rows"][1]
        rows_z = np.linspace(zb, zt, rows + 1)
        pp = [np.column_stack([xl[4], np.full(len(xl[4]), zb)]), np.column_stack([xl[5], np.full(len(xl[5]), zt)])]
        for i in range(1, rows):
            x = _xlist(p, nxf)
            pp.append(np.column_stack([x, np.full(len(x), rows_z[i])]))
        scr_area = add_layer(np.vstack(pp))
    pos = np.array(pts_all)
    tris = np.array(tris_all, dtype=np.int32)
    total = sum(areas) + scr_area
    expect = p * z[-1] - (0.5 * math.pi * ro ** 2 * 2 if P["pipes"] else 0.0)  # two half discs
    # polygonal holes have slightly less area than discs: the mesh area is a bit above `expect`
    info = dict(n=len(pos), ntri=len(tris), area=total, area_rect_minus_discs=expect, level=level)
    return pos, tris, info


# ----------------------------------------------------------------------------------------- the model operators

def _csr(A):
    nnz = A.nnz_sync()
    off = A.offsets.numpy()[: A.nrow + 1]
    cols = A.columns.numpy()[:nnz]
    vals = A.values.numpy()[:nnz]
    return sp.csr_matrix((vals, cols, off), shape=(A.nrow, A.ncol))


class Section:
    """Matrices of one section (all sections of all circuits are identical)."""

    def __init__(self, P, level=2, degree=1):
        pos, tris, info = build_mesh(P, level)
        self.info = info
        self.P = P
        th, lam, rc, z = layer_stack(P)
        self.z = z
        self.ztop = float(z[-1])
        geo = fem.Trimesh2D(tri_vertex_indices=wp.array(tris, dtype=int), positions=wp.array(pos, dtype=wp.vec2d))
        space = fem.make_polynomial_space(geo, degree=degree)
        cells = fem.Cells(geometry=geo)
        bnd = fem.BoundarySides(geo)
        tr = fem.make_trial(space, domain=cells)
        te = fem.make_test(space, domain=cells)
        zi = vec4d(*[float(x) for x in z[1:5]])
        self.K = _csr(fem.integrate(k_form, fields={"u": tr, "v": te}, values=dict(lam=vec5d(*lam), zi=zi)))
        self.M = _csr(fem.integrate(m_form, fields={"u": tr, "v": te}, values=dict(rc=vec5d(*rc), zi=zi)))
        trb = fem.make_trial(space, domain=bnd)
        teb = fem.make_test(space, domain=bnd)
        vals = lambda r: dict(region=r, ztop=wp.float64(self.ztop), pitch=wp.float64(P["p"]))
        self.B = [_csr(fem.integrate(b_form, fields={"u": trb, "v": teb}, values=vals(r))) for r in range(4)]
        self.b = [fem.integrate(bv_form, fields={"v": teb}, values=vals(r)).numpy().reshape(-1).copy() for r in range(4)]
        wp.synchronize()
        self.n = self.K.shape[0]
        self.nodes = space.node_positions().numpy()
        self.gamma = [bi.sum() for bi in self.b]  # edge length of top, bottom, pipe a, pipe b
        self.ones_M = np.asarray(self.M.sum(axis=0)).reshape(-1)  # 1^T M

    def stack_resistance(self):
        P = self.P
        th, lam, rc, z = layer_stack(P)
        return sum(t / l for t, l in zip(th, lam))


class Model:
    """Section + time step: factorised system, water-response coefficients, and the time march."""

    def __init__(self, sec: Section, dt_s: float):
        P = sec.P
        self.sec, self.P, self.dt = sec, P, dt_s
        self.a_top = 1.0 / P["Rtop"]
        self.a_bot = 1.0 / P["Rbot"]
        self.a_p = 1.0 / (P["Rp"] * math.pi * P["d_o"])
        A = (sec.M / dt_s + sec.K + self.a_top * sec.B[0] + self.a_bot * sec.B[1]
             + (self.a_p * (sec.B[2] + sec.B[3]) if P["pipes"] else 0.0)).tocsc()
        self.lu = spla.splu(A, permc_spec="COLAMD")
        if P["pipes"]:
            ga = self.lu.solve(self.a_p * sec.b[2])
            gb = self.lu.solve(self.a_p * sec.b[3])
        else:
            ga = gb = np.zeros(sec.n)
        self.ga, self.gb = ga, gb
        ap = self.a_p
        self.S = dict(aa=ap * (sec.b[2] @ ga - sec.gamma[2]), ab=ap * (sec.b[2] @ gb),
                      ba=ap * (sec.b[3] @ ga), bb=ap * (sec.b[3] @ gb - sec.gamma[3]))
        N = P["N"]
        self.N = N
        self.dL = P["L"] / N
        h = N // 2
        # constant part of the water matrix (rows: cell k, columns: cell k and its partner)
        C = np.zeros((N, N))
        for k in range(N):
            if k < h:
                C[k, k] += 2 * self.dL * self.S["aa"]
                C[k, N - 1 - k] += 2 * self.dL * self.S["ab"]
            else:
                C[k, k] += 2 * self.dL * self.S["bb"]
                C[k, N - 1 - k] += 2 * self.dL * self.S["ba"]
        self.C = C
        self.Dm = -np.eye(N) + np.eye(N, k=-1)

    def init_state(self, T_air, T_cell, ncols):
        """1-D steady profile through the stack (no pipe), identical in every column."""
        sec = self.sec
        P = self.P
        th, lam, rc, z = layer_stack(P)
        R = [t / l for t, l in zip(th, lam)]
        Rtot = P["Rtop"] + P["Rbot"] + sum(R)
        q = (T_air - T_cell) / Rtot
        Tz = np.interp(sec.nodes[:, 1], z, np.concatenate([[0.0], np.cumsum(R)]))
        Tprof = T_cell + q * (P["Rbot"] + Tz)
        return np.tile(Tprof[:, None], (1, ncols))


def run_circuits(model: Model, t_min, T_air, T_cell, T_sup, flows, i_start=0, i_stop=None,
                 check_energy=False, nsub=None, init_T=None):
    """March the circuits through the 10-min input series.

    Inputs are arrays on the 10-min stamps t_min (the stamp is the END of the mean unless P['shift']).
    flows: (ncirc, nt) in l/h.  Returns dict of arrays on stamps i_start+1 .. i_stop (interval ends):
    Q (ncirc, n) W mean over the interval, Tret (ncirc, n) K mean over the interval, qdown (n) W/m2, qup (n) W/m2,
    and energy-balance residual if check_energy."""
    P = model.P
    sec = model.sec
    N = model.N
    h = N // 2
    ncirc = flows.shape[0]
    nt = len(t_min)
    if i_stop is None:
        i_stop = nt - 1
    if nsub is None:
        nsub = int(round(600.0 / model.dt))
    cols = ncirc * h
    # inputs per interval: interval n (n = i_start+1..i_stop) uses stamp n (END) or stamp n-1 (shift: START)
    off = -1 if P["shift"] else 0
    Ta = T_air + P["dT_room"]
    Tc = T_cell + P["dT_cell"]
    T = model.init_state(Ta[i_start], Tc[i_start], cols) if init_T is None else np.full((sec.n, cols), float(init_T))
    nout = i_stop - i_start
    Q = np.zeros((ncirc, nout))
    Tret = np.zeros((ncirc, nout))
    qdown = np.zeros(nout)
    qup = np.zeros(nout)
    resid = np.zeros(nout)
    Tw_all = np.zeros((ncirc, N))
    mdc_per = RHO_C_WATER / 3.6e6  # W/K per l/h
    A_top, A_bot = sec.gamma[0], sec.gamma[1]
    Vpipe = math.pi * (0.5 * (P["d_o"] - 2 * P["wall"])) ** 2 * P["L"]
    M = sec.M
    for n in range(nout):
        idx = i_start + 1 + n + off
        ta, tc = Ta[idx], Tc[idx]
        f = flows[:, idx]
        tsup = np.full(ncirc, T_sup[idx])
        if P["delay"]:
            for c in range(ncirc):
                if f[c] > 5.0:
                    tau = min(1800.0, Vpipe / (f[c] / 3.6e6))
                    tt = t_min[idx] - tau / 60.0
                    tsup[c] = np.interp(tt, t_min, T_sup)
        qcirc = np.zeros(ncirc)
        tr = np.zeros(ncirc)
        qd = 0.0
        qu = 0.0
        rs = 0.0
        for sub in range(nsub):
            rhs = (M @ T) / model.dt
            rhs += model.a_top * ta * sec.b[0][:, None] + model.a_bot * tc * sec.b[1][:, None]
            T0 = model.lu.solve(np.asfortranarray(rhs))
            if P["pipes"]:
                ca = model.a_p * (sec.b[2] @ T0)  # (cols,)
                cb = model.a_p * (sec.b[3] @ T0)
                Tnew = np.empty_like(T0)
                for c in range(ncirc):
                    cc = np.concatenate([ca[c * h:(c + 1) * h], cb[c * h:(c + 1) * h][::-1]])  # cell order 0..N-1
                    mdc = f[c] * mdc_per
                    Amat = model.C + mdc * model.Dm
                    rhs_w = -2 * model.dL * cc
                    rhs_w[0] -= mdc * tsup[c]
                    Tw = np.linalg.solve(Amat, rhs_w)
                    Tw_all[c] = Tw
                    Twa = Tw[:h]
                    Twb = Tw[h:][::-1]
                    Tnew[:, c * h:(c + 1) * h] = T0[:, c * h:(c + 1) * h] + np.outer(model.ga, Twa) + np.outer(model.gb, Twb)
                    qcirc[c] += mdc * (tsup[c] - Tw[-1]) / nsub
                    tr[c] += Tw[-1] / nsub
            else:
                Tnew = T0
            # surface fluxes (mean over columns)
            Tt = (sec.b[0] @ Tnew) / A_top
            Tb = (sec.b[1] @ Tnew) / A_bot
            qu += model.a_top * (Tt.mean() - ta) / nsub
            qd += model.a_bot * (Tb.mean() - tc) / nsub
            if check_energy:
                # energy balance of the circuits: heat from water = d(stored)/dt + surface losses (all W, whole circuit)
                stored = (sec.ones_M @ (Tnew - T)) / model.dt  # (cols,) W per m per window
                top = model.a_top * (sec.b[0] @ Tnew - A_top * ta)
                bot = model.a_bot * (sec.b[1] @ Tnew - A_bot * tc)
                lhs = 0.0
                rhs_e = 0.0
                for c in range(ncirc):
                    sl = slice(c * h, (c + 1) * h)
                    # per window per metre; a section is a pair of segments of length dL covering 2 windows
                    lhs += 2 * model.dL * (stored[sl] + top[sl] + bot[sl]).sum()
                    rhs_e += f[c] * mdc_per * (tsup[c] - Tw_all[c][-1])
                rs = max(rs, abs(lhs - rhs_e) / max(1.0, abs(rhs_e)))
            T = Tnew
        Q[:, n] = qcirc
        Tret[:, n] = tr
        qdown[n] = qd
        qup[n] = qu
        resid[n] = rs
    return dict(Q=Q, Tret=Tret, qdown=qdown, qup=qup, resid=resid, t=t_min[i_start + 1:i_stop + 1])
