"""Campaign 16: model 03 (scripts/cheng_warp.py, imported) with the paper's viscoelastic EMC in the cooling after moulding.

Stages S0..S3 are 03's, solved by its own `Staged.run` (S1, S3 give the birth fields of the die and of the EMC). The last stage S4
(175 C -> 25 C with the EMC born at S3) is replaced by n sub-steps at uniform temperature steps and constant rate (duration t_cool):
  * EMC: generalised Maxwell, sigma = (E_inf/E0) C0 e~ + sum_i q_i with the recursive update of results/05 (Taylor-Pister-Goudreau, exact for
    strain linear in reduced time), C0 = 3-D Hooke(E0, nu = 0.30): one tensile relaxation function on the whole tensor (constant Poisson ratio,
    assumed, as 05). e~ = e(u) - e(u_S3) - eps_th(T), eps_th the integral of 03's EMC CTE curve from 175 C. Reduced time dxi = dt / lambda(T),
    log10 lambda = -kappa1 (T - Tr) / (kappa2 + T - Tr) (paper Eq. 4), 8-point Gauss per step.
  * every other part exactly as 03's total-strain form: sigma = C(E(T_k)) (e(u) - e(u_birth) - eps_th(T_ref -> T_k)); at the last sub-step
    (25 C) this is 03's S4 for them.
K(T_k) = sum_p E_p(T_k) K_p + r_k E0 K_emc is assembled from unit-modulus matrices of the six parts once; each step is solved with the factors of
an earlier K as preconditioner (CG, rel. tol 1e-12) and refactored when the stiffness has moved by more than 30 % in the Frobenius norm.
Quantity: W = w(centre) - w(corner) of the substrate bottom, um (03's definition), after the last sub-step.
Elastic limit: all Prony weights moved to E_inf (beta_i = 0, beta_inf = 1) with E0 = 03's EMC modulus at 25 C (20.7 GPa) reproduces 03's S4.
"""
from __future__ import annotations

import sys
import time

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "scripts"))
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
import warp as wp
import warp.fem as fem

import cheng_warp as cw

NQ = 27                                   # Gauss points per cell (03: RegularQuadrature order 4, 3 x 3 x 3)
P_EMC = cw.PART[("emc", "emc")]


@fem.integrand
def r_form_ve(s: fem.Sample, domain: fem.Domain, u: fem.Field, ub1: fem.Field, ub2: fem.Field, v: fem.Field,
              cEk: wp.array2d(dtype=wp.float64), cEf: wp.array2d(dtype=wp.float64), cnu: wp.array2d(dtype=wp.float64),
              ceps: wp.array2d(dtype=wp.float64), cb: wp.array2d(dtype=int), isv: wp.array2d(dtype=wp.float64),
              hist: wp.array(dtype=wp.mat33d)):
    # copy of cheng_warp.r_form; the viscoelastic history stress (mat33, per Gauss point) of the EMC part is subtracted,
    # isv[c, k] = the volume fraction of the part if it is the EMC, else 0
    c = s.element_index
    eu = fem.D(u, s)
    e1 = fem.D(ub1, s)
    e2 = fem.D(ub2, s)
    I = wp.identity(n=3, dtype=wp.float64)
    z = wp.mat33d(wp.float64(0.0))
    sig = z
    for k in range(2):
        b = cb[c, k]
        eb = wp.where(b == 1, e1, wp.where(b == 2, e2, z))
        sig = sig + cw.hooke(cEf[c, k], cnu[c, k], eb + ceps[c, k] * I) - cw.hooke(cEk[c, k], cnu[c, k], eu) - isv[c, k] * hist[s.qp_index]
    return wp.ddot(sig, fem.D(v, s))


@fem.integrand
def mech_strain(s: fem.Sample, domain: fem.Domain, u: fem.Field, ub2: fem.Field):
    return fem.D(u, s) - fem.D(ub2, s)


def interp_curve(curve, T):
    return float(np.interp(T, curve[0], curve[1]))


def cum_curve(curve, T):
    """exact integral of the clamped piecewise-linear curve from curve[0][0] to T (as cheng_warp.pl_cumint)."""
    x, y = np.asarray(curve[0], float), np.asarray(curve[1], float)
    acc = (T - x[0]) * y[0] if T < x[0] else 0.0
    for i in range(len(x) - 1):
        t = min(max(T, x[i]), x[i + 1])
        ft = y[i] + (y[i + 1] - y[i]) * (t - x[i]) / (x[i + 1] - x[i])
        acc += 0.5 * (t - x[i]) * (y[i] + ft)
    if T > x[-1]:
        acc += (T - x[-1]) * y[-1]
    return acc


class VEParams:
    """EMC viscoelasticity: E0 (MPa), Prony weights beta (relative), relaxation times tau (s), WLF constants and reference temperature."""

    def __init__(self, E0, beta, tau, kappa1, kappa2, Tr, nu=None, beta_inf=None, log_lambda=None):
        self.E0 = float(E0)
        self.beta = np.asarray(beta, float)
        self.tau = np.asarray(tau, float)
        self.beta_inf = float(1.0 - self.beta.sum()) if beta_inf is None else float(beta_inf)
        self.Einf = self.beta_inf * self.E0
        self.Ei = self.beta * self.E0
        self.k1, self.k2, self.Tr = float(kappa1), float(kappa2), float(Tr)
        self.nu = cw.NU["emc"] if nu is None else nu
        self._ll = log_lambda

    def log_lambda(self, T):
        d = np.asarray(T, float) - self.Tr
        return self._ll(T) if self._ll else -self.k1 * d / (self.k2 + d)

    def dxi(self, t0, t1, T0, T1, ng=8):
        if t1 <= t0:
            return 0.0
        x, w = np.polynomial.legendre.leggauss(ng)
        tt = 0.5 * (t1 - t0) * x + 0.5 * (t1 + t0)
        TT = T0 + (T1 - T0) * (tt - t0) / (t1 - t0)
        return float(0.5 * (t1 - t0) * np.sum(w * 10.0 ** (-self.log_lambda(TT))))

    def step_coeffs(self, dxi):
        x = dxi / self.tau
        dec = np.exp(-x)
        g = np.where(x > 1e-8, -np.expm1(-x) / np.maximum(x, 1e-300), 1.0 - 0.5 * x)
        return dec, g, (self.Einf + np.sum(self.Ei * g)) / self.E0


def c0_apply(E0, nu, e):
    """3-D isotropic Hooke on strain tensors (..., 3, 3)."""
    lam = E0 * nu / ((1 + nu) * (1 - 2 * nu))
    mu = E0 / (2 * (1 + nu))
    tr = np.trace(e, axis1=-2, axis2=-1)
    return 2 * mu * e + lam * tr[..., None, None] * np.eye(3)


class VEStaged(cw.Staged):
    """03's Staged with a viscoelastic EMC in the last stage."""

    def prepare(self):
        self.k_units = None

    def unit_matrices(self):
        """Stiffness of each of the six parts at unit modulus (1 MPa) times its volume fraction, restricted to the free dofs."""
        if getattr(self, "k_units", None) is not None:
            return
        cp = self.m.cpart
        fac = np.where(self.m.cfac == cw.FAC_PHI, 0.15, np.where(self.m.cfac == cw.FAC_1MPHI, 0.85, 1.0))   # phi = 0.15 (03's primary)
        self.fac = fac
        self.k_units, self.k_norm = [], []
        for p in range(len(cw.PARTS)):
            cEk = wp.array(np.where(cp == p, fac, 0.0), dtype=wp.float64)
            K = fem.integrate(cw.k_form, quadrature=self.quad, fields={"u": self.trial, "v": self.test}, values=dict(cEk=cEk, cnu=self.cnu), output_dtype=wp.float64)
            Kf = cw.bsr_to_scipy(K)[self.free][:, self.free].tocsc()
            self.k_units.append(Kf)
            self.k_norm.append(float(spla.norm(Kf)) if Kf.nnz else 0.0)
        self.emc_cells = np.flatnonzero((cp == P_EMC).any(1))
        self.emc_k = np.argmax(cp[self.emc_cells] == P_EMC, axis=1)
        self.emc_fac = fac[self.emc_cells, self.emc_k]
        self.q_idx = (self.emc_cells[:, None] * NQ + np.arange(NQ)[None, :]).ravel()

    def part_tables(self, T):
        """E (MPa) and thermal strain of the six parts at temperature T (03's inputs, primary values), EMC excluded (set by the caller)."""
        tb = cw.THETA0[6]
        E = np.zeros(6); eps = np.zeros(6)
        for p, (g, m) in enumerate(cw.PARTS):
            tref = {"sub": cw.T_SUB, "die": tb, "emc": cw.T_EMC}[g]
            if m == "si":
                E[p] = cw.E_CONST["si"]; eps[p] = cw.A_CONST["si"] * (T - tref)
            elif m == "cu":
                E[p] = cw.E_CONST["cu"]; eps[p] = cw.A_CONST["cu"] * (T - tref)
            else:
                E[p] = 1e3 * interp_curve(cw.E_T[m], T)
                key = m
                eps[p] = 1e-6 * (cum_curve(cw.CTE[key], T) - cum_curve(cw.CTE[key], tref))
        return E, eps

    def run_ve(self, ve: VEParams, n_steps=120, t_cool=3600.0, theta=None, fields_s=None, timing=None, schedule=None, T_start=None, on_step=None):
        theta = cw.THETA0 if theta is None else theta
        tm = timing if timing is not None else {}
        t_all = time.perf_counter()
        if fields_s is None:
            base = cw.Staged.run(self, theta, need=("S3",))
            fields_s = base["u"]
            tm["pre_s"] = time.perf_counter() - t_all
        self.unit_matrices()
        mk = lambda a: (lambda f: (f.dof_values.assign(wp.array(a, dtype=wp.vec3d)), f)[1])(fem.make_discrete_field(space=self.space))
        ub1, ub2 = mk(fields_s["S1"]), mk(fields_s["S3"])
        u = fem.make_discrete_field(space=self.space)
        zero = fem.make_discrete_field(space=self.space)
        cp = self.m.cpart
        cpc = np.maximum(cp, 0)
        valid = (cp >= 0)
        nE = len(self.emc_cells)
        q = np.zeros((nE * NQ, len(ve.tau), 3, 3))
        e_prev = np.zeros((nE * NQ, 3, 3))
        T_start = cw.T_EMC if T_start is None else T_start
        Tc, t = T_start, 0.0
        if schedule is None:
            schedule = [(cw.T_EMC + (25.0 - cw.T_EMC) * k / n_steps, t_cool * k / n_steps) for k in range(1, n_steps + 1)]
        x = np.zeros(self.dofs)
        Kf_scales, lu = None, None
        isv = np.zeros(cp.shape)
        isv[self.emc_cells, self.emc_k] = self.emc_fac
        isv_w = wp.array(isv, dtype=wp.float64)
        nu_emc = ve.nu
        for Tn, tn in schedule:
            dxi = ve.dxi(t, tn, Tc, Tn)
            dec, g, r = ve.step_coeffs(dxi)
            E, eps = self.part_tables(Tn)
            eps_emc = 1e-6 * (cum_curve(cw.CTE["emc"], Tn) - cum_curve(cw.CTE["emc"], T_start))
            E[P_EMC] = r * ve.E0
            eps[P_EMC] = ve.eps_fn(Tn) if getattr(ve, "eps_fn", None) else eps_emc
            # history stress (per Gauss point of the EMC cells)
            hist_q = np.einsum("i,nicd->ncd", dec, q) - (r - ve.beta_inf) * c0_apply(ve.E0, nu_emc, e_prev)
            hist = np.zeros((self.ncell * NQ, 3, 3))
            hist[self.q_idx] = hist_q
            # stiffness K = sum_p E_p K_p
            scales = E.copy()
            K = sum(scales[p] * self.k_units[p] for p in range(6) if self.k_norm[p] > 0)
            cEk = np.where(valid, E[cpc] * self.fac, 0.0)
            ceps = np.where(valid, eps[cpc], 0.0)
            cEk_w, ceps_w = wp.array(cEk, dtype=wp.float64), wp.array(ceps, dtype=wp.float64)
            t0 = time.perf_counter()
            rhs = wp.zeros(self.nn, dtype=wp.vec3d)
            fem.integrate(r_form_ve, quadrature=self.quad, fields={"u": zero, "ub1": ub1, "ub2": ub2, "v": self.test},
                          values=dict(cEk=cEk_w, cEf=cEk_w, cnu=self.cnu, ceps=ceps_w, cb=self.cb[4], isv=isv_w,
                                      hist=wp.array(hist, dtype=wp.mat33d)), output=rhs)
            f = rhs.numpy().reshape(-1)[self.free]
            tm["residual"] = tm.get("residual", 0.0) + time.perf_counter() - t0
            t0 = time.perf_counter()
            need = lu is None
            if not need:
                dK = sum(abs(scales[p] - Kf_scales[p]) * self.k_norm[p] for p in range(6))
                need = dK > 0.3 * sum(scales[p] * self.k_norm[p] for p in range(6))
            if need:
                lu = spla.splu(K.tocsc(), permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.0, options=dict(SymmetricMode=True))
                Kf_scales = scales.copy()
                tm["n_factor"] = tm.get("n_factor", 0) + 1
                xf = lu.solve(f)
            else:
                it = [0]
                xf, info = spla.cg(K, f, x0=x[self.free], rtol=1e-12, atol=0.0, M=spla.LinearOperator(K.shape, matvec=lu.solve), maxiter=500,
                                   callback=lambda _: it.__setitem__(0, it[0] + 1))
                tm["cg_iters"] = tm.get("cg_iters", 0) + it[0]
                if info != 0:
                    lu = spla.splu(K.tocsc(), permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.0, options=dict(SymmetricMode=True))
                    Kf_scales = scales.copy()
                    tm["n_factor"] = tm.get("n_factor", 0) + 1
                    xf = lu.solve(f)
            tm["solve"] = tm.get("solve", 0.0) + time.perf_counter() - t0
            x = np.zeros(self.dofs)
            x[self.free] = xf
            u.dof_values.assign(wp.array(x.reshape(-1, 3), dtype=wp.vec3d))
            # viscoelastic update
            ei = wp.zeros(self.ncell * NQ, dtype=wp.mat33d)
            fem.interpolate(mech_strain, dest=ei, at=self.quad, fields=dict(u=u, ub2=ub2))
            en = ei.numpy().reshape(-1, 3, 3)[self.q_idx] - eps[P_EMC] * np.eye(3)
            de = c0_apply(ve.E0, nu_emc, en - e_prev)
            q = dec[None, :, None, None] * q + (ve.Ei / ve.E0 * g)[None, :, None, None] * de[:, None, :, :]
            e_prev = en
            if on_step is not None:
                on_step(dict(t=tn, T=Tn, q=q, e=e_prev, ve=ve))
            t, Tc = tn, Tn
        uz = x[2::3]
        W = 1000.0 * (uz[self.centre] - uz[self.corner])
        res = float(np.linalg.norm(K @ xf - f) / np.linalg.norm(f))
        tm["total"] = time.perf_counter() - t_all
        return dict(W=float(W), ptp=float(np.ptp(uz[self.bottom_vtx]) * 1e3), rel_residual=res, timing=tm, dofs=self.dofs, x=x,
                    state=dict(q=q, e=e_prev))


def init():
    cw.init_warp()


def make(tv: str, n=12, mode="aligned", nz=1):
    st = VEStaged(cw.build_package(cw.TV[tv], n=n, mode=mode, nz_per_slab=nz))
    return st


def make_block():
    """2 x 2 x 1 Q2 block of EMC (1 x 1 x 0.5 mm), every lateral displacement fixed, free in z (closed-form tests)."""
    xs = np.array([0.0, 0.5, 1.0]); zs = np.array([0.0, 0.5])
    nc = 4
    cpart = -np.ones((nc, 2), np.int32); cpart[:, 0] = P_EMC
    model = cw.Model(name="block", xs=xs, ys=xs.copy(), zs=zs, cell_slab=np.zeros(nc, int), cpart=cpart, cfac=np.zeros((nc, 2), np.int32),
                     in_die_xy=None, meta={})
    st = VEStaged(model)
    nn = st.nn
    fixed = np.unique(np.concatenate([3 * np.arange(nn), 3 * np.arange(nn) + 1, [3 * st.centre + 2]]))
    st.free = np.setdiff1d(np.arange(3 * nn), fixed)
    return st
