"""Gradients of the bilayer strip's curvature with warp's tape + adjoint, checked against Timoshenko.

Extends 01 (scripts/bilayer_timoshenko.py, results/01-bilayer-timoshenko.md): same plane-stress,
Q2, interface-on-a-mesh-line model, same supports, same middle-50 % parabola fit. Synthetic values
from physicsnemo/stage1; no company data. Units: mm, MPa, K.

What is differentiated, and how
-------------------------------
kappa(theta) with u solving K(theta) u = f(theta) on the free dofs (pin + roller removed).

* kappa = g . u: the least-squares fit is linear in the bottom-surface u_y, so dkappa/du is a fixed
  weight vector g (row 0 of the fit's pseudo-inverse, times 2). Recorded as a warp kernel on the tape.
* The residual R(u, theta, X) = f(theta, X) - K(theta, X) u is one warp.fem linear-form integrate on
  the tape. Material and load (E, nu, alpha of each layer, dT) are a differentiable float64 array;
  the mesh vertex positions X are the Quadmesh2D positions array with requires_grad.
* The linear solve is NOT on warp's autodiff path: forward K_ff u_f = f_f and adjoint
  K_ff^T lam_f = g_f are both scipy SuperLU solves sharing one factorisation (trans='T' for the
  adjoint). The adjoint is inserted with tape.record_func, as in
  warp/examples/fem/example_elastic_shape_optimization.py ("Record adjoint of linear solve"):
  it writes lam into R's gradient and clears u's gradient. Backprop through R then gives
      dkappa/dtheta = lam^T dR/dtheta = lam^T (df/dtheta - dK/dtheta u)
  for every material/load entry and every vertex coordinate from that single adjoint solve.
* t_EMC (and t_Si) via a shape derivative: the tape gives dkappa/dX for every vertex; it is
  contracted with a design velocity field V = dX/dt. Two fields are used for t_EMC as a check:
  "stretch" (EMC rows scale uniformly, interface fixed, top surface moves 1) and "top"
  (only the top-surface vertices move; the top row of cells absorbs it).
"""
from __future__ import annotations

import argparse
import json
import sys
import time

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "scripts"))

import numpy as np
import scipy.sparse.linalg as spla
import sympy as sp
import warp as wp
import warp.examples.fem.utils as fem_example_utils
import warp.fem as fem
import warp.sparse as wps

import bilayer_timoshenko as bt
from bilayer_timoshenko import lame, layer_props, thermal_modulus

PS = 0  # plane stress (bt.MODELS["plane_stress"])
PARAM_NAMES = ["E_Si", "nu_Si", "alpha_Si", "E_EMC", "nu_EMC", "alpha_EMC", "dT"]  # order of the prm array
MAIN = ["alpha_EMC", "E_EMC", "dT", "t_EMC"]
BONUS = ["E_Si", "alpha_Si", "t_Si", "nu_Si", "nu_EMC"]


# ---------------------------------------------------------------- integrands, parameters in an array

@fem.integrand
def stiffness_form_p(s: fem.Sample, domain: fem.Domain, u: fem.Field, v: fem.Field,
                     y_int: wp.float64, prm: wp.array(dtype=wp.float64), model: int):
    # = bt.stiffness_form, with (E, nu, alpha) read from a differentiable array
    p = layer_props(fem.position(domain, s)[1], y_int,
                    wp.vec3d(prm[0], prm[1], prm[2]), wp.vec3d(prm[3], prm[4], prm[5]))
    lm = lame(p[0], p[1], model)
    eps = fem.D(u, s)
    sig = wp.float64(2.0) * lm[1] * eps + lm[0] * wp.trace(eps) * wp.identity(n=2, dtype=wp.float64)
    return wp.ddot(sig, fem.D(v, s))


@fem.integrand
def residual_form(s: fem.Sample, domain: fem.Domain, u: fem.Field, v: fem.Field,
                  y_int: wp.float64, prm: wp.array(dtype=wp.float64), model: int):
    # R(v) = thermal load (bt.thermal_form) - elastic force (bt.stiffness_form) at the field u
    p = layer_props(fem.position(domain, s)[1], y_int,
                    wp.vec3d(prm[0], prm[1], prm[2]), wp.vec3d(prm[3], prm[4], prm[5]))
    lm = lame(p[0], p[1], model)
    eps = fem.D(u, s)
    sig = wp.float64(2.0) * lm[1] * eps + lm[0] * wp.trace(eps) * wp.identity(n=2, dtype=wp.float64)
    dv = fem.D(v, s)
    return thermal_modulus(p[0], p[1], model) * p[2] * prm[6] * wp.trace(dv) - wp.ddot(sig, dv)


@wp.kernel
def kappa_kernel(u: wp.array(dtype=wp.vec2d), idx: wp.array(dtype=int), w: wp.array(dtype=wp.float64),
                 kappa: wp.array(dtype=wp.float64)):
    i = wp.tid()
    wp.atomic_add(kappa, 0, w[i] * u[idx[i]][1])


# ---------------------------------------------------------------- forward (+ adjoint) solve

def fit_weights(xs: np.ndarray, length: float, frac: float = 0.5):
    """kappa = 2 c2 of the least-squares parabola = g . w over the nodes inside the window."""
    lo, hi = 0.5 * (1 - frac) * length, 0.5 * (1 + frac) * length
    m = (xs >= lo - 1e-12) & (xs <= hi + 1e-12)
    A = np.stack([xs[m] ** 2, xs[m], np.ones(m.sum())], axis=1)
    return m, 2.0 * np.linalg.pinv(A)[0]


def run(bottom: bt.Layer, top: bt.Layer, dT: float, nx: int, k: int, grad: bool = True,
        length: float = bt.LENGTH, solver: str = "direct", cg_tol: float = 1e-12) -> dict:
    tm = {}
    t_all = time.perf_counter()
    t0 = t_all
    geo = bt.build_geometry(nx, k, k, bottom.t, top.t, length)
    X = geo.positions
    X.requires_grad = grad
    space = fem.make_polynomial_space(geo, degree=2, dtype=wp.vec2d)
    domain = fem.Cells(geometry=geo)
    u_trial = fem.make_trial(space=space, domain=domain)
    v_test = fem.make_test(space=space, domain=domain)
    u_field = fem.make_discrete_field(space=space)
    u = u_field.dof_values
    u.requires_grad = grad
    prm = wp.array(np.array([bottom.E, bottom.nu, bottom.alpha, top.E, top.nu, top.alpha, dT]),
                   dtype=wp.float64, requires_grad=grad)
    vals = dict(y_int=wp.float64(bottom.t), prm=prm, model=PS)
    nodes = space.node_positions().numpy()
    a = int(np.argmin(np.abs(nodes[:, 0]) + np.abs(nodes[:, 1])))
    b = int(np.argmin(np.abs(nodes[:, 0] - length) + np.abs(nodes[:, 1])))
    nn = space.node_count()
    ndof = 2 * nn
    free = np.setdiff1d(np.arange(ndof), [2 * a, 2 * a + 1, 2 * b + 1])
    bot = np.where(np.abs(nodes[:, 1]) < 1e-12)[0]
    bot = bot[np.argsort(nodes[bot, 0])]
    m, g = fit_weights(nodes[bot, 0], length)
    sel = wp.array(bot[m].astype(np.int32), dtype=int)
    gw = wp.array(g, dtype=wp.float64)
    tm["setup"] = time.perf_counter() - t0

    t0 = time.perf_counter()
    K = fem.integrate(stiffness_form_p, fields={"u": u_trial, "v": v_test}, values=vals)
    rhs = wp.zeros(nn, dtype=wp.vec2d, requires_grad=grad)
    tape = wp.Tape() if grad else None
    u.zero_()
    if grad:
        with tape:  # R = f - K u, recorded while u = 0, so its value is f
            fem.integrate(residual_form, fields={"u": u_field, "v": v_test}, values=vals, output=rhs)
    else:
        fem.integrate(residual_form, fields={"u": u_field, "v": v_test}, values=vals, output=rhs)
    wp.synchronize()
    tm["assembly"] = time.perf_counter() - t0

    f = rhs.numpy().reshape(-1)
    if solver == "direct":
        t0 = time.perf_counter()
        Kf = bt.bsr_to_scipy(K)[free][:, free].tocsc()
        tm["to_scipy"] = time.perf_counter() - t0
        t0 = time.perf_counter()
        lu = spla.splu(Kf)
        tm["factor"] = time.perf_counter() - t0
        t0 = time.perf_counter()
        uf = np.zeros(ndof)
        uf[free] = lu.solve(f[free])
        u.assign(wp.array(uf.reshape(-1, 2), dtype=wp.vec2d))
        tm["solve_fwd"] = time.perf_counter() - t0
    else:  # warp only: Dirichlet projection + Jacobi-CG for forward and adjoint
        t0 = time.perf_counter()
        P = wps.bsr_from_triplets(nn, nn, rows=wp.array([a, b], dtype=int), columns=wp.array([a, b], dtype=int),
                                  values=wp.array(np.array([np.eye(2), np.diag([0.0, 1.0])]), dtype=wp.mat22d))
        fproj = wp.clone(rhs)
        fem.project_linear_system(K, fproj, P, normalize_projector=False)
        x = wp.zeros_like(fproj)
        _, it_f = fem_example_utils.bsr_cg(K, x=x, b=fproj, max_iters=200_000, tol=cg_tol, check_every=100, quiet=True)
        u.assign(x)
        wp.synchronize()
        tm["solve_fwd"] = time.perf_counter() - t0
        tm["cg_iters_fwd"] = int(it_f)

    out = dict(nx=nx, k=k, dofs=ndof, free_dofs=int(free.size), fit_points=int(m.sum()))
    if not grad:
        out["kappa"] = float(g @ u.numpy()[bot[m], 1])
        tm["total"] = time.perf_counter() - t_all
        out["timings"] = tm
        return out

    def adjoint():  # lam = K^-T dkappa/du on the free dofs; zero on the constrained ones
        t1 = time.perf_counter()
        if solver == "direct":
            gu = u.grad.numpy().reshape(-1)
            lam = np.zeros(ndof)
            lam[free] = lu.solve(gu[free], trans="T")
            rhs.grad.assign(wp.array(lam.reshape(-1, 2), dtype=wp.vec2d))
        else:
            gproj = wp.clone(u.grad)
            gproj -= P @ gproj
            _, it_a = fem_example_utils.bsr_cg(K, x=rhs.grad, b=gproj, max_iters=200_000, tol=cg_tol,
                                               check_every=100, quiet=True)
            rhs.grad -= P @ rhs.grad
            tm["cg_iters_adj"] = int(it_a)
        u.grad.zero_()
        wp.synchronize()
        tm["solve_adj"] = time.perf_counter() - t1

    # Pattern adapted from NVIDIA Warp's example_elastic_shape_optimization.py (Copyright (c) 2025 NVIDIA CORPORATION & AFFILIATES, Apache-2.0):
    # record the adjoint of a linear solve on the tape with tape.record_func. See NOTICE.md.
    tape.record_func(adjoint, arrays=(rhs, u))
    kappa = wp.zeros(1, dtype=wp.float64, requires_grad=True)
    t0 = time.perf_counter()
    with tape:
        wp.launch(kappa_kernel, dim=int(m.sum()), inputs=[u, sel, gw], outputs=[kappa])
    t_b = time.perf_counter()
    tape.backward(loss=kappa)
    wp.synchronize()
    tm["backward_total"] = time.perf_counter() - t_b
    tm["backward_kernels"] = tm["backward_total"] - tm["solve_adj"]

    dprm = prm.grad.numpy()
    dX = X.grad.numpy()
    Xv = X.numpy()
    y = Xv[:, 1]
    tb, tt = bottom.t, top.t
    v_stretch = np.where(y > tb + 1e-12, (y - tb) / tt, 0.0)        # t_EMC, EMC rows scale
    v_top = np.where(np.abs(y - (tb + tt)) < 1e-12, 1.0, 0.0)       # t_EMC, top surface only
    v_si = np.where(y <= tb + 1e-12, y / tb, 1.0)                   # t_Si, Si rows scale, EMC shifts up
    grads = {n: float(dprm[i]) for i, n in enumerate(PARAM_NAMES)}
    grads["t_EMC"] = float(dX[:, 1] @ v_stretch)
    grads["t_EMC_top_only"] = float(dX[:, 1] @ v_top)
    grads["t_Si"] = float(dX[:, 1] @ v_si)
    tm["total"] = time.perf_counter() - t_all
    out.update(kappa=float(kappa.numpy()[0]), grads=grads, timings=tm,
               dX_x_absmax=float(np.abs(dX[:, 0]).max()), dX_y_absmax=float(np.abs(dX[:, 1]).max()))
    return out


# ---------------------------------------------------------------- exact reference (sympy)

def exact_derivatives(bottom: bt.Layer, top: bt.Layer, dT: float, digits: int = 30) -> dict:
    Eb, Et, ab, at, tb, tt, T = sp.symbols("E_b E_t a_b a_t t_b t_t T", positive=True)
    mm, n, h = tb / tt, Eb / Et, tb + tt
    kap = 6 * (ab - at) * T * (1 + mm) ** 2 / (h * (3 * (1 + mm) ** 2 + (1 + mm * n) * (mm ** 2 + 1 / (mm * n))))
    sub = {Eb: sp.Rational(str(bottom.E)), Et: sp.Rational(str(top.E)), ab: sp.Rational(str(bottom.alpha)),
           at: sp.Rational(str(top.alpha)), tb: sp.Rational(str(bottom.t)), tt: sp.Rational(str(top.t)),
           T: sp.Rational(str(dT))}
    sym = {"E_Si": Eb, "alpha_Si": ab, "t_Si": tb, "E_EMC": Et, "alpha_EMC": at, "t_EMC": tt, "dT": T}
    out = {"kappa": float(sp.N(kap.subs(sub), digits))}
    for name, s in sym.items():
        out[name] = float(sp.N(sp.diff(kap, s).subs(sub), digits))
    out["nu_Si"] = out["nu_EMC"] = 0.0  # plane-stress formula has no nu
    return out, kap, sub, tt


# ---------------------------------------------------------------- parameter perturbation for FD

def perturbed(name: str, rel: float):
    bottom, top, dT = bt.SI, bt.EMC, bt.DT
    def L(l, **kw):
        d = dict(t=l.t, E=l.E, nu=l.nu, alpha=l.alpha)
        d.update(kw)
        return bt.Layer(**d)
    base = {"E_Si": bottom.E, "nu_Si": bottom.nu, "alpha_Si": bottom.alpha, "t_Si": bottom.t,
            "E_EMC": top.E, "nu_EMC": top.nu, "alpha_EMC": top.alpha, "t_EMC": top.t, "dT": dT}[name]
    v = base * (1 + rel)
    if name == "dT":
        return bottom, top, v, base * rel
    fld = name.split("_")[0]
    key = {"E": "E", "nu": "nu", "alpha": "alpha", "t": "t"}[fld]
    if name.endswith("_Si"):
        return L(bottom, **{key: v}), top, dT, base * rel
    return bottom, L(top, **{key: v}), dT, base * rel


def baseline_value(name: str) -> float:
    return {"E_Si": bt.SI.E, "nu_Si": bt.SI.nu, "alpha_Si": bt.SI.alpha, "t_Si": bt.SI.t,
            "E_EMC": bt.EMC.E, "nu_EMC": bt.EMC.nu, "alpha_EMC": bt.EMC.alpha, "t_EMC": bt.EMC.t,
            "dT": bt.DT}[name]


# ---------------------------------------------------------------- main

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--levels", default="1,2,3,4,5", help="mesh level L: k = 2^(L-1) rows per layer, nx = 25 k")
    ap.add_argument("--fd-steps", default="1e-3,1e-5", help="relative central-difference steps")
    ap.add_argument("--fd-params", default=",".join(MAIN + BONUS))
    ap.add_argument("--cg-level1", action="store_true", help="also run the warp-only CG forward+adjoint at level 1")
    ap.add_argument("--newton-level", type=int, default=3)
    ap.add_argument("--kernel-cache", default="")
    ap.add_argument("--out", default="")
    args = ap.parse_args()

    if args.kernel_cache:
        wp.config.kernel_cache_dir = args.kernel_cache
    wp.config.log_level = wp.LOG_WARNING  # wp.config.quiet is not a 1.19 option
    wp.init()
    print(f"warp {wp.__version__}, device {wp.get_device()}, scipy SuperLU for the linear solves")
    steps = [float(s) for s in args.fd_steps.split(",")]
    fd_params = [p for p in args.fd_params.split(",") if p]

    ex, kap_sym, sub, tt_sym = exact_derivatives(bt.SI, bt.EMC, bt.DT)
    k_formula = bt.timoshenko_curvature(bt.SI, bt.EMC, bt.DT, "plane_stress")
    print(f"exact (sympy): kappa = {ex['kappa']:+.12e}; bt.timoshenko_curvature = {k_formula:+.12e}")
    for nme in MAIN + BONUS:
        print(f"  dkappa/d{nme:10s} exact = {ex[nme]:+.12e}")

    # warm-up: compiles (or loads) the forward and adjoint kernels
    t0 = time.perf_counter()
    run(bt.SI, bt.EMC, bt.DT, 4, 1, grad=True)
    run(bt.SI, bt.EMC, bt.DT, 4, 1, grad=False)
    t_warm = time.perf_counter() - t0
    print(f"warm-up (incl. JIT compile or cache load): {t_warm:.2f} s")

    rows = []
    for L in [int(s) for s in args.levels.split(",")]:
        k = 2 ** (L - 1)
        nx = 25 * k
        r = run(bt.SI, bt.EMC, bt.DT, nx, k, grad=True)
        r0 = bt.solve_strip(bt.SI, bt.EMC, bt.DT, bt.LENGTH, nx, k, run_cg=False)
        r["level"] = L
        r["kappa_01_model"] = r0["kappa_bottom"]
        r["kappa_rel_err_exact"] = (r["kappa"] - ex["kappa"]) / ex["kappa"]
        tm = r["timings"]
        print(f"\n== level {L}: {k}+{k} rows x {nx} cols, {r['dofs']} dofs; kappa {r['kappa']:+.12e} "
              f"(01 model {r0['kappa_bottom']:+.12e}, rel err vs exact {r['kappa_rel_err_exact']:+.2e})")
        print(f"   AD timings: total {tm['total']:.4f} s | setup {tm['setup']:.4f} assembly(K+R) {tm['assembly']:.4f} "
              f"to_scipy {tm['to_scipy']:.4f} factor {tm['factor']:.4f} solve_fwd {tm['solve_fwd']:.4f} "
              f"solve_adj {tm['solve_adj']:.4f} backward kernels {tm['backward_kernels']:.4f}")
        print(f"   t_EMC: stretch field {r['grads']['t_EMC']:+.10e}, top-only field {r['grads']['t_EMC_top_only']:+.10e}; "
              f"max|dkappa/dX_x| {r['dX_x_absmax']:.3e}")

        fd = {}
        fd_time = {}
        for nme in fd_params:
            for h in steps:
                t1 = time.perf_counter()
                bp, tp, dTp, dlt = perturbed(nme, +h)
                bm, tmn, dTm, _ = perturbed(nme, -h)
                kp = run(bp, tp, dTp, nx, k, grad=False)["kappa"]
                km = run(bm, tmn, dTm, nx, k, grad=False)["kappa"]
                fd[f"{nme}@{h:g}"] = (kp - km) / (2 * dlt)
                fd_time[f"{nme}@{h:g}"] = time.perf_counter() - t1
        r["fd"] = fd
        r["fd_time"] = fd_time
        r["exact"] = ex
        t1 = time.perf_counter()
        r_fwd = run(bt.SI, bt.EMC, bt.DT, nx, k, grad=False)
        r["timings_forward_only"] = r_fwd["timings"]
        print(f"   forward only (no tape): {r_fwd['timings']['total']:.4f} s")
        hdr = f"   {'param':10s} {'AD (warp tape+adjoint)':>24s} {'exact':>20s} {'rel err':>10s}"
        for h in steps:
            hdr += f" {'FD h=' + format(h, 'g'):>20s} {'rel err':>10s}"
        hdr += f" {'(th/k) dk/dth':>14s}"
        print(hdr)
        for nme in MAIN + BONUS:
            ad, e = r["grads"][nme], ex[nme]
            th = baseline_value(nme)
            line = f"   {nme:10s} {ad:+24.12e} {e:+20.12e} "
            line += f"{(ad - e) / e:+10.2e}" if e != 0 else f"{'n/a':>10s}"
            for h in steps:
                key = f"{nme}@{h:g}"
                if key in fd:
                    line += f" {fd[key]:+20.12e} " + (f"{(fd[key] - e) / e:+10.2e}" if e != 0 else f"{'n/a':>10s}")
                else:
                    line += f" {'':>20s} {'':>10s}"
            line += f" {th / r['kappa'] * ad:+14.6f}"
            print(line, flush=True)
        rows.append(r)

    # warp-only path (CG forward and adjoint) at level 1, as a cross-check of the record_func wiring
    cg = None
    if args.cg_level1:
        cg = run(bt.SI, bt.EMC, bt.DT, 25, 1, grad=True, solver="cg")
        print(f"\n== warp CG forward+adjoint, level 1: kappa {cg['kappa']:+.12e}; iters fwd {cg['timings']['cg_iters_fwd']}, "
              f"adj {cg['timings']['cg_iters_adj']}; fwd {cg['timings']['solve_fwd']:.2f} s, adj {cg['timings']['solve_adj']:.2f} s")
        for nme in MAIN + BONUS:
            e = ex[nme]
            print(f"   {nme:10s} {cg['grads'][nme]:+24.12e} " + (f"rel err {(cg['grads'][nme] - e) / e:+.2e}" if e else ""))

    # one use: Newton on t_EMC to halve kappa, each step with the AD gradient
    L = args.newton_level
    k = 2 ** (L - 1)
    nx = 25 * k
    k0 = ex["kappa"]
    target = 0.5 * k0
    t_exact = float(sp.nsolve(kap_sym.subs({s: v for s, v in sub.items() if s != tt_sym}) - sp.Rational(1, 2) * kap_sym.subs(sub),
                              tt_sym, 0.1))
    print(f"\n== Newton on t_EMC for kappa = kappa0/2 = {target:+.10e} (level {L}); "
          f"exact root of the formula (sympy nsolve from 0.1): t_EMC = {t_exact:.12f} mm")
    newton = []
    t_cur = bt.EMC.t
    for it in range(6):
        top = bt.Layer(t_cur, bt.EMC.E, bt.EMC.nu, bt.EMC.alpha)
        r = run(bt.SI, top, bt.DT, nx, k, grad=True)
        miss = (r["kappa"] - target) / target
        newton.append(dict(iter=it, t_EMC=t_cur, kappa=r["kappa"], rel_miss=miss, dkdt=r["grads"]["t_EMC"]))
        print(f"   iter {it}: t_EMC = {t_cur:.12f} mm, kappa = {r['kappa']:+.10e}, (kappa-target)/target = {miss:+.3e}, "
              f"dkappa/dt_EMC = {r['grads']['t_EMC']:+.6e}")
        if abs(miss) < 1e-11:
            break
        t_cur = t_cur - (r["kappa"] - target) / r["grads"]["t_EMC"]
    print(f"   final t_EMC - exact root = {newton[-1]['t_EMC'] - t_exact:+.3e} mm")

    if args.out:
        with open(args.out, "w") as fh:
            json.dump(dict(args=vars(args), warp=wp.__version__, warmup_s=t_warm, exact=ex, rows=rows, cg_level1=cg,
                           newton=dict(level=L, target=target, t_exact=t_exact, iters=newton)), fh, indent=1)


if __name__ == "__main__":
    main()
