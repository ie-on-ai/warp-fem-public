"""Geometrically nonlinear 3-D solid of the Chen et al. 2022 wafer (model P of results/05) in warp.fem.

Total Lagrangian, Green-Lagrange strain E = (F^T F - I)/2, St Venant-Kirchhoff with 05's law functions
applied to E; thermal strain as a Green-Lagrange eigenstrain; staged birth with the reference strain
E_b = E(u_birth) of the material point (S = C : (E - E_b - E_th)); viscoelastic EMC and PI by 05's recursive
Prony/WLF update applied to the in-plane components of E - E_b - E_th and to S. Newton with the consistent
tangent (material part + geometric part). Protocol: results/08-protocol.md.

Imports scripts/chen_fowlp.py (05, not edited): geometry, stack, materials, history, VE data, law functions.
Changed against 05: the strain measure (E instead of the symmetric gradient), the residual (S : dE), the
tangent (material + geometric, reassembled per iteration), the Newton loop around each step, stability
(inertia of the tangent, lowest eigenvalues), strain statistics.
"""
from __future__ import annotations

import math
import time

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
import warp as wp
import warp.fem as fem

import chen_fowlp as cf
from chen_fowlp import (GID, GROUPS, MATS, MID, NB, ScaledLU, T_ROOM, c0_apply, law, mat_params)
from cheng_warp import bsr_to_scipy

F64 = wp.float64


# ------------------------------------------------------------------ integrands

@wp.func
def gl_strain(g: wp.mat33d):
    I = wp.identity(n=3, dtype=wp.float64)
    F = I + g
    return wp.float64(0.5) * (wp.transpose(F) * F - I)


@fem.integrand
def birth_strain(s: fem.Sample, sl: int, b0: fem.Field, b1: fem.Field, b2: fem.Field, b3: fem.Field):
    g = wp.mat33d(wp.float64(0.0))
    if sl == 0:
        g = fem.grad(b0, s)
    elif sl == 1:
        g = fem.grad(b1, s)
    elif sl == 2:
        g = fem.grad(b2, s)
    elif sl == 3:
        g = fem.grad(b3, s)
    return gl_strain(g)


@fem.integrand
def green_strain(s: fem.Sample, domain: fem.Domain, u: fem.Field):
    return gl_strain(fem.grad(u, s))


@fem.integrand
def stress_form(s: fem.Sample, domain: fem.Domain, uc: fem.Field, b0: fem.Field, b1: fem.Field, b2: fem.Field,
                b3: fem.Field, qmat: wp.array2d(dtype=int), qfrac: wp.array2d(dtype=wp.float64),
                qgrp: wp.array2d(dtype=int), gact: wp.array(dtype=int), gslot: wp.array(dtype=int),
                eth: wp.array2d(dtype=wp.float64), mE: wp.array(dtype=wp.float64), mnu: wp.array(dtype=wp.float64),
                mEz: wp.array(dtype=wp.float64), mGz: wp.array(dtype=wp.float64), mve: wp.array(dtype=int),
                mr: wp.array(dtype=wp.float64), hist: wp.array(dtype=wp.vec3d), claw: wp.array(dtype=int),
                cEt: wp.array(dtype=wp.float64)):
    # total second Piola-Kirchhoff stress at this point (iso-strain sum over constituents)
    c = s.element_index
    q = s.qp_index
    I = wp.identity(n=3, dtype=wp.float64)
    E = gl_strain(fem.grad(uc, s))
    sig = wp.mat33d(wp.float64(0.0))
    for k in range(4):
        m = qmat[q, k]
        if m >= 0:
            g = qgrp[q, k]
            ezg = mat_params(m, c, claw, cEt, mE, mEz, mGz)
            inpl = wp.float64(1.0)
            if mve[m] == 1:
                inpl = mr[m]
            if gact[g] == 1:
                eb = birth_strain(s, gslot[g], b0, b1, b2, b3)
                ld = E - eb - eth[m, g] * I
                sig = sig + qfrac[q, k] * law(claw[c], mE[m], mnu[m], ezg[0], ezg[1], inpl, wp.float64(1.0), ld)
                if mve[m] == 1:
                    h = hist[q]
                    sig = sig + qfrac[q, k] * wp.mat33d(h[0], h[2], wp.float64(0.0), h[2], h[1], wp.float64(0.0),
                                                         wp.float64(0.0), wp.float64(0.0), wp.float64(0.0))
            else:
                sig = sig + wp.float64(1.0e-6) * qfrac[q, k] * law(claw[c], mE[m], mnu[m], ezg[0], ezg[1], inpl,
                                                                  wp.float64(1.0), E)
    return sig


@fem.integrand
def resid_form(s: fem.Sample, domain: fem.Domain, v: fem.Field, uc: fem.Field, Sq: wp.array(dtype=wp.mat33d)):
    # delta Pi(v) = int S : sym(F^T grad v) dV0
    F = wp.identity(n=3, dtype=wp.float64) + fem.grad(uc, s)
    return wp.ddot(Sq[s.qp_index], wp.transpose(F) * fem.grad(v, s))


@fem.integrand
def ceff_col(s: fem.Sample, domain: fem.Domain, u: fem.Field, col: int, qmat: wp.array2d(dtype=int),
             qfrac: wp.array2d(dtype=wp.float64), qgrp: wp.array2d(dtype=int), gact: wp.array(dtype=int),
             mE: wp.array(dtype=wp.float64), mnu: wp.array(dtype=wp.float64), mEz: wp.array(dtype=wp.float64),
             mGz: wp.array(dtype=wp.float64), mve: wp.array(dtype=int), mr: wp.array(dtype=wp.float64),
             claw: wp.array(dtype=int), cEt: wp.array(dtype=wp.float64)):
    # response (stress tensor) of the point's constituents to the unit strain tensor number `col`
    # (0 xx, 1 yy, 2 zz, 3 xy+yx, 4 xz+zx, 5 yz+zy); state-independent, depends on activity and r only
    c = s.element_index
    q = s.qp_index
    z = wp.float64(0.0)
    o = wp.float64(1.0)
    e = wp.mat33d(z)
    if col == 0:
        e[0, 0] = o
    elif col == 1:
        e[1, 1] = o
    elif col == 2:
        e[2, 2] = o
    elif col == 3:
        e[0, 1] = o
        e[1, 0] = o
    elif col == 4:
        e[0, 2] = o
        e[2, 0] = o
    else:
        e[1, 2] = o
        e[2, 1] = o
    sig = wp.mat33d(z)
    for k in range(4):
        m = qmat[q, k]
        if m >= 0:
            act = wp.float64(1.0e-6)
            if gact[qgrp[q, k]] == 1:
                act = wp.float64(1.0)
            ezg = mat_params(m, c, claw, cEt, mE, mEz, mGz)
            inpl = wp.float64(1.0)
            if mve[m] == 1:
                inpl = mr[m]
            sig = sig + qfrac[q, k] * act * law(claw[c], mE[m], mnu[m], ezg[0], ezg[1], inpl, wp.float64(1.0), e)
    return sig


@fem.integrand
def tangent_form(s: fem.Sample, domain: fem.Domain, u: fem.Field, v: fem.Field, uc: fem.Field,
                 Sq: wp.array(dtype=wp.mat33d), C0: wp.array(dtype=wp.mat33d), C1: wp.array(dtype=wp.mat33d),
                 C2: wp.array(dtype=wp.mat33d), C3: wp.array(dtype=wp.mat33d), C4: wp.array(dtype=wp.mat33d),
                 C5: wp.array(dtype=wp.mat33d)):
    # material part: dE(u) : C : dE(v), dE(w) = sym(F^T grad w); geometric part: S : (grad u^T grad v)
    q = s.qp_index
    F = wp.identity(n=3, dtype=wp.float64) + fem.grad(uc, s)
    Ft = wp.transpose(F)
    gu = fem.grad(u, s)
    gv = fem.grad(v, s)
    a = Ft * gu
    b = Ft * gv
    du = wp.float64(0.5) * (a + wp.transpose(a))
    dv = wp.float64(0.5) * (b + wp.transpose(b))
    sig = du[0, 0] * C0[q] + du[1, 1] * C1[q] + du[2, 2] * C2[q] + du[0, 1] * C3[q] + du[0, 2] * C4[q] + du[1, 2] * C5[q]
    return wp.ddot(sig, dv) + wp.ddot(Sq[q], wp.transpose(gu) * gv)


@fem.integrand
def ve_strain_nl(s: fem.Sample, domain: fem.Domain, u: fem.Field, b0: fem.Field, b1: fem.Field, b2: fem.Field,
                 b3: fem.Field, qmat: wp.array2d(dtype=int), qgrp: wp.array2d(dtype=int), gslot: wp.array(dtype=int),
                 eth: wp.array2d(dtype=wp.float64), mve: wp.array(dtype=int)):
    q = s.qp_index
    out = wp.vec3d(wp.float64(0.0))
    for k in range(4):
        m = qmat[q, k]
        if m >= 0:
            if mve[m] == 1:
                g = qgrp[q, k]
                e = gl_strain(fem.grad(u, s)) - birth_strain(s, gslot[g], b0, b1, b2, b3)
                out = wp.vec3d(e[0, 0] - eth[m, g], e[1, 1] - eth[m, g], e[0, 1])
    return out


@fem.integrand
def mass_form(s: fem.Sample, domain: fem.Domain, u: fem.Field, v: fem.Field, qmat: wp.array2d(dtype=int),
              qgrp: wp.array2d(dtype=int), gact: wp.array(dtype=int)):
    q = s.qp_index
    w = wp.float64(0.0)
    for k in range(4):
        if qmat[q, k] >= 0:
            if gact[qgrp[q, k]] == 1:
                w = wp.float64(1.0)
    return w * wp.dot(u(s), v(s))


# ------------------------------------------------------------------ model

class NLModel(cf.Model):
    """cf.Model (05's mesh, rows, quadrature, per-point constituents) plus the nonlinear forms."""

    def vals(self, **extra):
        d = dict(qmat=self.qmat, qfrac=self.qfrac, qgrp=self.qgrp, mE=self.mE, mnu=self.mnu, mEz=self.mEz,
                 mGz=self.mGz, mve=self.mve, claw=self.claw, cEt=self.cEt)
        d.update(extra)
        return d

    def profiles(self, x):
        """u_z on the outer face of carrier 1 along y = 0 and along x = y (sorted by radius)."""
        n0 = self.nodes[self.face0]
        uz = x[2::3][self.face0]
        ax = np.flatnonzero(np.abs(n0[:, 1]) < 1e-9)
        dg = np.flatnonzero(np.abs(n0[:, 0] - n0[:, 1]) < 1e-9)
        ax = ax[np.argsort(n0[ax, 0])]
        dg = dg[np.argsort(np.hypot(n0[dg, 0], n0[dg, 1]))]
        return dict(x_axis=n0[ax, 0], w_axis=uz[ax], r_diag=np.hypot(n0[dg, 0], n0[dg, 1]), w_diag=uz[dg])

    def shape_stats(self, x):
        n0 = self.nodes[self.face0]
        uz = x[2::3][self.face0]
        sel = np.hypot(n0[:, 0], n0[:, 1]) <= 75.0 + 1e-9
        X, Y, Z = n0[sel, 0], n0[sel, 1], uz[sel]
        A = np.stack([np.ones(len(X)), X, Y, X**2 / 2, Y**2 / 2, X * Y], 1)
        cf_ = np.linalg.lstsq(A, Z, rcond=None)[0]
        Kxx, Kyy, Kxy = cf_[3], cf_[4], cf_[5]
        ev = np.linalg.eigvalsh(np.array([[Kxx, Kxy], [Kxy, Kyy]]))
        K1, K2 = ev[np.argmax(np.abs(ev))], ev[np.argmin(np.abs(ev))]
        return dict(K1=float(K1) * 1e3, K2=float(K2) * 1e3, K_ratio=float(K2 / K1) if K1 != 0 else None)

    def W_signed(self, x):
        st = self.w_stats(x)
        return math.copysign(st["ptp_z0"], st["W"] if st["W"] != 0 else 1.0), st


def nl_wafer_model(p: cf.Params, n=12, ve=True, nel_c1=1, nel_mould=1, nz_gauss=2, a_frac=0.55):
    """05's wafer_model (same geometry, rows, package map), built as an NLModel."""
    V, Q, meta = cf.quarter_disk(n, a_frac=a_frac)
    phi = cf.populated_fraction(V, Q)
    rows = cf.build_stack(p, "P", nel_c1=nel_c1, nel_mould=nel_mould)

    def comp_cols(sub):
        return cf.comp_arrays(sub, phi=phi)
    vm = cf.ve_materials(p, cf.materials(p)) if ve else None
    meta = dict(meta, phi_mean=float(np.average(phi, weights=cf.quad_areas(V, Q))), packages=len(cf.package_list()))
    return NLModel(V, Q, rows, comp_cols, p, vm, cf.fixed_quarter, nz_gauss=nz_gauss, meta=meta), phi


# ------------------------------------------------------------------ solver

class NLSolver:
    def __init__(self, model: NLModel, tol=1e-9, maxit=14, dTmax=10.0, stab_every=5, cg_rtol=1e-11, cg_max=12,
                 lag=False, log=print):
        self.m = model
        self.tol, self.maxit, self.dTmax, self.stab_every = tol, maxit, dTmax, stab_every
        self.cg_rtol, self.cg_max, self.lag, self.log = cg_rtol, cg_max, lag, log
        self.tm = dict(assemble=0.0, factor=0.0, solve=0.0, stress=0.0, resid=0.0, interp=0.0, ve_update=0.0,
                       stab=0.0)
        self.cnt = dict(newton=0, factor=0, cg_iters=0, steps=0, assemble=0, halvings=0, stab=0)
        self.lu = None
        self.ctx = None          # arrays of the last step, for the stability check
        self.K_last = None
        self.path = []
        self.conv_log = []       # per accepted step: residual norms and increments per Newton iteration
        self.u = fem.make_discrete_field(space=model.space)

    # ---- pieces -------------------------------------------------------
    def set_u(self, x):
        self.u.dof_values.assign(wp.array(x.reshape(-1, 3), dtype=wp.vec3d))

    def stress(self, x, c):
        m = self.m
        t0 = time.perf_counter()
        self.set_u(x)
        S = wp.zeros(m.nqp, dtype=wp.mat33d)
        bf = c["bf"]
        fem.interpolate(stress_form, dest=S, at=m.quad,
                        fields=dict(uc=self.u, b0=bf[0], b1=bf[1], b2=bf[2], b3=bf[3]),
                        values=m.vals(gact=c["gact"], gslot=c["gslot"], eth=c["eth"], mr=c["mr"], hist=c["hist"]))
        self.tm["stress"] += time.perf_counter() - t0
        return S

    def residual(self, x, c, S):
        m = self.m
        t0 = time.perf_counter()
        rhs = wp.zeros(m.nn, dtype=wp.vec3d)
        fem.integrate(resid_form, quadrature=m.quad, fields=dict(v=m.test, uc=self.u), values=dict(Sq=S),
                      output=rhs)
        self.tm["resid"] += time.perf_counter() - t0
        return rhs.numpy().reshape(-1)[m.free]

    def ceff(self, c):
        key = (tuple(c["active"].tolist()), tuple(np.round(c["mr_np"], 14).tolist()))
        if getattr(self, "_ckey", None) != key:
            m = self.m
            cols = []
            for col in range(6):
                A = wp.zeros(m.nqp, dtype=wp.mat33d)
                fem.interpolate(ceff_col, dest=A, at=m.quad, fields=dict(u=self.u),
                                values=m.vals(col=col, gact=c["gact"], mr=c["mr"]))
                cols.append(A)
            self._ckey, self._cols = key, cols
        return self._cols

    def tangent(self, c, S):
        m = self.m
        t0 = time.perf_counter()
        C = self.ceff(c)
        K = fem.integrate(tangent_form, quadrature=m.quad, fields=dict(u=m.trial, v=m.test, uc=self.u),
                          values=dict(Sq=S, C0=C[0], C1=C[1], C2=C[2], C3=C[3], C4=C[4], C5=C[5]),
                          output_dtype=wp.float64)
        K = bsr_to_scipy(K)[m.free][:, m.free].tocsc()
        self.tm["assemble"] += time.perf_counter() - t0
        self.cnt["assemble"] += 1
        return K

    def factor(self, K):
        t0 = time.perf_counter()
        self.lu = ScaledLU(K)
        self.tm["factor"] += time.perf_counter() - t0
        self.cnt["factor"] += 1

    def solve(self, K, rhs):
        """K d = rhs: fresh or stale factorisation (stale: preconditioned CG)."""
        t0 = time.perf_counter()
        if self.lu is None:
            self.factor(K)
            d = self.lu.solve(rhs)
        else:
            Mop = spla.LinearOperator(K.shape, matvec=self.lu.solve)
            it = [0]

            def cb(_):
                it[0] += 1
            d, info = spla.cg(K, rhs, rtol=self.cg_rtol, atol=0.0, M=Mop, maxiter=60, callback=cb)
            self.cnt["cg_iters"] += it[0]
            if info != 0:
                self.factor(K)
                d = self.lu.solve(rhs)
            elif it[0] > self.cg_max:
                self.lu = None           # refactor at the next solve
        self.tm["solve"] += time.perf_counter() - t0
        return d

    def newton(self, x0, c, tol=None, maxit=None, want_conv=False):
        """Newton from x0 for the arrays in context c. Returns (ok, x, info)."""
        m = self.m
        tol = self.tol if tol is None else tol
        maxit = self.maxit if maxit is None else maxit
        x = x0.copy()
        rn, dn = [], []
        K = None
        act = self.mass_active(c)[1]       # convergence on the active dofs (the 1e-6 dofs of unborn parts are slaved)
        for it in range(maxit):
            S = self.stress(x, c)
            r = self.residual(x, c, S)
            rn.append(float(np.linalg.norm(r)))
            if K is None or not self.lag or it == 0:
                K = self.tangent(c, S)
            d = -self.solve(K, r)
            x[m.free] += d
            dn.append(float(np.abs(d[act]).max()))
            self.cnt["newton"] += 1
            if not np.isfinite(dn[-1]) or dn[-1] > 1e3:
                return False, x0, dict(rn=rn, dn=dn)
            if dn[-1] <= tol:
                self.K_last = (K, S)       # tangent at the state one tiny increment before the converged one
                return True, x, dict(rn=rn, dn=dn)
        return False, x0, dict(rn=rn, dn=dn)

    # ---- stability ------------------------------------------------------
    def inertia(self, K=None):
        t0 = time.perf_counter()
        K = self.K_last[0] if K is None else K
        lu = ScaledLU(K)
        neg = int(np.sum(lu.lu.U.diagonal() < 0))
        same = bool(np.array_equal(lu.lu.perm_r, lu.lu.perm_c))
        self.tm["stab"] += time.perf_counter() - t0
        self.cnt["stab"] += 1
        return neg, same

    def mass_active(self, c):
        """Lumped-free L2 mass (unit density) over the active material, and the active free dofs."""
        key = tuple(c["active"].tolist())
        if getattr(self, "_mkey", None) != key:
            m = self.m
            Mb = fem.integrate(mass_form, quadrature=m.quad, fields=dict(u=m.trial, v=m.test),
                               values=dict(qmat=m.qmat, qgrp=m.qgrp, gact=c["gact"]), output_dtype=wp.float64)
            M = bsr_to_scipy(Mb)[m.free][:, m.free].tocsc()
            self._mkey, self._M, self._act = key, M, np.flatnonzero(M.diagonal() > 0)
        return self._M, self._act

    def lowest_eigs(self, K, c, k=3):
        M, act = self.mass_active(c)
        Kaa = K[act][:, act].tocsc()
        Maa = M[act][:, act].tocsc()
        vals = spla.eigsh(Kaa, k=k, M=Maa, sigma=-1e-9, which="LM", return_eigenvectors=False)
        return np.sort(vals).tolist()

    def strain_stats(self, x, c, bfield=None, groups=None):
        """Largest |E_ij| and largest principal |E| over active material points (or over the points of
        `groups` for the birth strain of `bfield`)."""
        m = self.m
        fld = self.u
        if bfield is None:
            self.set_u(x)
        else:
            fld = bfield
        E = wp.zeros(m.nqp, dtype=wp.mat33d)
        fem.interpolate(green_strain, dest=E, at=m.quad, fields=dict(u=fld))
        E = E.numpy().reshape(-1, 3, 3)
        qm, qg = m.qmat_np, m.qgrp_np
        if groups is None:
            on = (qm >= 0) & (np.asarray(c["active"])[qg] == 1)
        else:
            on = (qm >= 0) & np.isin(qg, [GID[g] for g in groups])
        sel = on.any(1) & (m.qw_np > 0)
        Es = E[sel]
        if not len(Es):
            return dict(maxE=0.0, maxprin=0.0)
        ev = np.linalg.eigvalsh(0.5 * (Es + np.transpose(Es, (0, 2, 1))))
        return dict(maxE=float(np.abs(Es).max()), maxprin=float(np.abs(ev).max()))

    # ---- the event run ----------------------------------------------------
    def run(self, events, keep=True, eig_at_records=True):
        m = self.m
        M_ = m.M
        ng = len(GROUPS)
        active = np.zeros(ng, np.int32)
        T_birth = np.full(ng, T_ROOM)
        slot = -np.ones(ng, np.int32)
        bfields = []
        T, t = T_ROOM, 0.0
        x = np.zeros(m.dofs)
        ve = m.ve
        ve_list = list(ve.keys())
        st = {nm: dict(q=np.zeros((len(m.ve_idx[nm]), len(ve[nm].Ei), 3)), e=np.zeros((len(m.ve_idx[nm]), 3)))
              for nm in ve_list}
        hist = np.zeros((m.nqp, 3))
        ve_grp = {nm: m.qgrp_np[m.ve_idx[nm], np.argmax(m.qmat_np[m.ve_idx[nm]] == MID[nm], axis=1)] for nm in ve_list}
        records, fields, profiles = {}, {}, {}
        births = []
        state = dict(x=x, T=T, t=t)
        ZERO = m.zero_field

        def eth_table(Tn):
            tab = np.zeros((len(MATS), ng))
            for gi in range(ng):
                if active[gi]:
                    for mi, mname in enumerate(MATS):
                        tab[mi, gi] = cf.eps_th(mname, M_, Tn, T_birth[gi])
            return tab

        def context(Tn, mr):
            bf = [bfields[i] if i < len(bfields) else ZERO for i in range(NB)]
            return dict(gact=wp.array(active, dtype=int), gslot=wp.array(slot, dtype=int),
                        eth=wp.array(eth_table(Tn), dtype=wp.float64), mr=wp.array(mr, dtype=wp.float64), mr_np=mr.copy(),
                        hist=wp.array(hist, dtype=wp.vec3d), bf=bf, active=active.copy())

        def solve_step(Tn, dtn):
            nonlocal x, T, t
            coeffs = {}
            mr = np.ones(len(MATS))
            hist[:] = 0.0
            for nm in ve_list:
                vm = ve[nm]
                dxi = vm.dxi(t, t + dtn, T, Tn)
                dec, g, r = vm.step_coeffs(dxi)
                coeffs[nm] = (dec, g, r, dxi)
                mr[MID[nm]] = r
                S_ = st[nm]
                if len(S_["q"]):
                    h = np.einsum("i,nic->nc", dec, S_["q"]) - (r - vm.Einf / vm.E0) * c0_apply(vm.E0, vm.nu, S_["e"])
                    hist[m.ve_idx[nm]] = h
            c = context(Tn, mr)
            x0 = x
            if pred["inc"] is not None and pred["w"] > 0 and pred["key"] == tuple(active.tolist()):
                x0 = x + pred["inc"] * (dtn / pred["w"] if ve_list else (Tn - T) / pred["w"])
            ok, xn, info = self.newton(x0, c)
            if not ok and x0 is not x:
                ok, xn, info = self.newton(x, c)
            if not ok:
                return False
            pred.update(inc=xn - x, w=(dtn if ve_list else (Tn - T)), key=tuple(active.tolist()))
            x = xn
            self.ctx = c
            self.conv_log.append(dict(t=t + dtn, T=Tn, rn=info["rn"], dn=info["dn"]))
            if ve_list:
                ti = time.perf_counter()
                self.set_u(x)
                eps = wp.zeros(m.nqp, dtype=wp.vec3d)
                bf = c["bf"]
                fem.interpolate(ve_strain_nl, dest=eps, at=m.quad,
                                fields=dict(u=self.u, b0=bf[0], b1=bf[1], b2=bf[2], b3=bf[3]),
                                values=dict(qmat=m.qmat, qgrp=m.qgrp, gslot=c["gslot"], eth=c["eth"], mve=m.mve))
                E = eps.numpy()
                self.tm["interp"] += time.perf_counter() - ti
                tv = time.perf_counter()
                for nm in ve_list:
                    vm = ve[nm]
                    S_ = st[nm]
                    if not len(S_["q"]):
                        continue
                    dec, g, r, dxi = coeffs[nm]
                    en = E[m.ve_idx[nm]]
                    on = active[ve_grp[nm]] == 1
                    de = c0_apply(vm.E0, vm.nu, en - S_["e"])
                    qn = dec[None, :, None] * S_["q"] + (vm.Ei / vm.E0 * g)[None, :, None] * de[:, None, :]
                    S_["q"] = np.where(on[:, None, None], qn, S_["q"])
                    S_["e"] = np.where(on[:, None], en, S_["e"])
                self.tm["ve_update"] += time.perf_counter() - tv
            t += dtn
            T = Tn
            self.cnt["steps"] += 1
            self.path.append((T, float(m.W_signed(x)[0])))
            return True

        def advance(Tn, dtn, depth=0):
            if solve_step(Tn, dtn):
                return
            if depth >= 7:
                raise RuntimeError(f"Newton failed at T={T}->{Tn} after {depth} halvings")
            self.cnt["halvings"] += 1
            self.log(f"   halving at T={T:.3f}->{Tn:.3f} (depth {depth + 1})")
            Tm = 0.5 * (T + Tn)
            advance(Tm, dtn / 2, depth + 1)
            advance(Tn, dtn / 2, depth + 1)

        def check_stab(name):
            neg, same = self.inertia()
            return neg, same

        negs = []
        nsteps_since = 0
        pred = dict(inc=None, w=0.0, key=None)
        for ev in events:
            if ev.kind in ("birth", "remove"):
                pred.update(inc=None, w=0.0)
            if ev.kind == "ramp":
                pred.update(inc=None, w=0.0)
            if ev.kind == "birth":
                if ev.groups == ("c1",):
                    T = ev.T
                    active[GID["c1"]] = 1
                    T_birth[GID["c1"]] = T_ROOM if ev.T == T_ROOM else ev.T
                    self.lu = None
                    continue
                if np.abs(x).max() == 0.0:
                    sl = -1
                    sb = dict(maxE=0.0, maxprin=0.0)
                else:
                    bfield = fem.make_discrete_field(space=m.space)
                    bfield.dof_values.assign(wp.array(x.reshape(-1, 3), dtype=wp.vec3d))
                    bfields.append(bfield)
                    sl = len(bfields) - 1
                    assert sl < NB
                    sb = self.strain_stats(x, None, bfield=bfield, groups=ev.groups)
                births.append(dict(groups=list(ev.groups), T=T, **sb))
                for g in ev.groups:
                    gi = GID[g]
                    active[gi] = 1
                    T_birth[gi] = T
                    slot[gi] = sl
                for nm in ve_list:
                    S_ = st[nm]
                    born = np.isin(ve_grp[nm], [GID[g] for g in ev.groups])
                    S_["q"][born] = 0.0
                    S_["e"][born] = 0.0
                self.lu = None
            elif ev.kind == "remove":
                for g in ev.groups:
                    active[GID[g]] = 0
                self.lu = None
            elif ev.kind == "ramp":
                T0, t0 = T, t
                nsub = ev.n
                if not ve_list:
                    nsub = max(ev.n, int(math.ceil(abs(ev.T - T0) / self.dTmax - 1e-9)))
                for i in range(nsub):
                    Tn = T0 + (ev.T - T0) * (i + 1) / nsub
                    tn = t0 + ev.dt * (i + 1) / nsub
                    advance(Tn, tn - t)
                    nsteps_since += 1
                    if self.stab_every and nsteps_since % self.stab_every == 0:
                        neg, same = self.inertia()
                        negs.append(dict(T=T, t=t, neg=neg, sym_perm=same))
                        if neg:
                            self.log(f"   NEGATIVE PIVOTS {neg} at T={T:.2f} t={t:.0f}")
                self.log(f"  ramp -> T={T:.1f} t={t:.0f}  W={m.W_signed(x)[0]:+.6f}  newton={self.cnt['newton']}  "
                         f"assemble={self.tm['assemble']:.0f}s factor={self.tm['factor']:.0f}s")
            elif ev.kind == "record":
                Wsg, wst = m.W_signed(x)
                rec = dict(t=t, T=T, W=Wsg, ptp=wst["ptp_z0"], W_edge=wst["W"], wc=0.0, **m.shape_stats(x),
                           **self.strain_stats(x, self.ctx if self.ctx else context(T, np.ones(len(MATS)))))
                c = self.ctx
                if c is not None and self.K_last is not None:
                    neg, same = self.inertia()
                    rec.update(neg_pivots=neg, sym_perm=same)
                    if eig_at_records:
                        rec["eigs"] = self.lowest_eigs(self.K_last[0], c)
                records[ev.name] = rec
                if keep:
                    fields[ev.name] = x.copy()
                    profiles[ev.name] = m.profiles(x)
                self.log(f" RECORD {ev.name}: W={Wsg:+.6f} K2/K1={rec['K_ratio']} neg={rec.get('neg_pivots')} "
                         f"maxprinE={rec['maxprin']:.2e}")
        out = dict(records=records, births=births, stab=negs, timings=dict(self.tm), counts=dict(self.cnt), meta=m.meta)
        if keep:
            out["fields"] = fields
            out["profiles"] = profiles
        return out


# ------------------------------------------------------------------ helpers for checks

def make_ctx(model, active, tab, mr=None, hist=None, bf=None, slot=None):
    """Arrays of one solve context (the same dict the solver builds per step)."""
    ng = len(GROUPS)
    mr = np.ones(len(MATS)) if mr is None else mr
    hist = np.zeros((model.nqp, 3)) if hist is None else hist
    bf = [model.zero_field] * NB if bf is None else bf
    slot = -np.ones(ng, np.int32) if slot is None else slot
    active = np.asarray(active, np.int32)
    return dict(gact=wp.array(active, dtype=int), gslot=wp.array(slot, dtype=int),
                eth=wp.array(tab, dtype=wp.float64), mr=wp.array(mr, dtype=wp.float64), mr_np=np.asarray(mr).copy(),
                hist=wp.array(hist, dtype=wp.vec3d), bf=bf, active=active.copy())
