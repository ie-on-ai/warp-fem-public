"""Bi-material strip bent by thermal mismatch in warp.fem, checked against Timoshenko (1925).

2-D linear thermo-elasticity of a long two-layer strip (x along the length, y through the
thickness), uniform temperature change dT, perfect bond (one shared mesh, the interface lies on
element edges), held only against rigid-body motion: the bottom-left corner node is pinned
(u_x = u_y = 0) and the bottom-right corner node is on a roller (u_y = 0).

Units: mm, MPa, K. Synthetic, illustrative values; no company data.

Material values, thicknesses and dT come from
../physicsnemo/stage1/check_timoshenko.py:13 (case "Si 0.5 / EMC 0.3,
dT=-100"); the strip length L = 20 mm is the plate edge length lx of
../physicsnemo/stage1/fem.py:38. The closed form is the expression of
fem.py:31-35, evaluated with the effective modulus and CTE of the chosen 2-D model.

Curvature: least-squares parabola w(x) = a + b x + c x^2 fitted to the vertical displacement of
the bottom-surface nodes in the middle 50 % of the length; kappa = d2w/dx2 = 2c (positive = ends
curl up, +y), the same sign convention as fem.py:28.

Each mesh level is solved twice from the same warp.fem assembly: a sparse direct solve (scipy
SuperLU, reference) and warp's own Dirichlet projection + Jacobi-preconditioned CG.
"""
from __future__ import annotations

import argparse
import json
import time
from dataclasses import asdict, dataclass

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
import warp as wp
import warp.examples.fem.utils as fem_example_utils
import warp.fem as fem
import warp.sparse as wps


@dataclass(frozen=True)
class Layer:  # same fields as physicsnemo/stage1/fem.py:17-22
    t: float      # thickness, mm
    E: float      # Young's modulus, MPa
    nu: float     # Poisson's ratio
    alpha: float  # CTE, 1/K


# physicsnemo/stage1/check_timoshenko.py:13, case "Si 0.5 / EMC 0.3, dT=-100"
SI = Layer(0.5, 130e3, 0.28, 2.6e-6)
EMC = Layer(0.3, 20e3, 0.30, 10e-6)
DT = -100.0
LENGTH = 20.0  # physicsnemo/stage1/fem.py:38, lx

MODELS = {"plane_stress": 0, "plane_strain": 1}


def effective(layer: Layer, model: str) -> tuple[float, float]:
    """Beam-theory modulus and CTE of a layer for the given model."""
    if model == "plane_stress":  # narrow strip, sigma_zz = 0: Timoshenko's own beam assumption
        return layer.E, layer.alpha
    if model == "plane_strain":  # wide strip, eps_zz = 0
        return layer.E / (1 - layer.nu**2), (1 + layer.nu) * layer.alpha
    if model == "biaxial":  # square plate in equibiaxial bending (what fem.py:32 uses)
        return layer.E / (1 - layer.nu), layer.alpha
    raise ValueError(model)


def timoshenko_curvature(bottom: Layer, top: Layer, dT: float, model: str) -> float:
    """physicsnemo/stage1/fem.py:31-35 with the effective (E, alpha) of `model`."""
    Eb, ab = effective(bottom, model)
    Et, at = effective(top, model)
    m = bottom.t / top.t
    n = Eb / Et
    h = bottom.t + top.t
    return (6 * (ab - at) * dT * (1 + m) ** 2
            / (h * (3 * (1 + m) ** 2 + (1 + m * n) * (m**2 + 1 / (m * n)))))


# ---------------------------------------------------------------- warp.fem integrands (fp64)

@wp.func
def layer_props(y: wp.float64, y_int: wp.float64, p_lo: wp.vec3d, p_hi: wp.vec3d):
    # (E, nu, alpha) of the layer that holds this quadrature point; the interface is a mesh line,
    # so Gauss points are never on it.
    return wp.where(y < y_int, p_lo, p_hi)


@wp.func
def lame(E: wp.float64, nu: wp.float64, model: int):
    # 2-D Lame pair (lambda, mu). Plane stress uses lambda* = E nu / (1 - nu^2).
    one = wp.float64(1.0)
    mu = E / (wp.float64(2.0) * (one + nu))
    lam = E * nu / ((one + nu) * (one - wp.float64(2.0) * nu))
    if model == 0:
        lam = E * nu / (one - nu * nu)
    return wp.vec2d(lam, mu)


@wp.func
def thermal_modulus(E: wp.float64, nu: wp.float64, model: int):
    # In-plane thermal stress per unit alpha*dT:  sigma_th = c * alpha * dT * I
    # plane stress: 2(lambda* + mu) = E / (1 - nu);  plane strain: 3 lambda + 2 mu = E / (1 - 2 nu)
    one = wp.float64(1.0)
    c = E / (one - wp.float64(2.0) * nu)
    if model == 0:
        c = E / (one - nu)
    return c


@fem.integrand
def stiffness_form(s: fem.Sample, domain: fem.Domain, u: fem.Field, v: fem.Field,
                   y_int: wp.float64, p_lo: wp.vec3d, p_hi: wp.vec3d, model: int):
    p = layer_props(fem.position(domain, s)[1], y_int, p_lo, p_hi)
    lm = lame(p[0], p[1], model)
    eps = fem.D(u, s)
    sig = wp.float64(2.0) * lm[1] * eps + lm[0] * wp.trace(eps) * wp.identity(n=2, dtype=wp.float64)
    return wp.ddot(sig, fem.D(v, s))


@fem.integrand
def thermal_form(s: fem.Sample, domain: fem.Domain, v: fem.Field,
                 y_int: wp.float64, p_lo: wp.vec3d, p_hi: wp.vec3d, model: int, dT: wp.float64):
    # RHS = int sigma_th : D(v) = int c alpha dT div(v)
    p = layer_props(fem.position(domain, s)[1], y_int, p_lo, p_hi)
    return thermal_modulus(p[0], p[1], model) * p[2] * dT * wp.trace(fem.D(v, s))


# ---------------------------------------------------------------- one solve

def build_geometry(nx: int, n_bot: int, n_top: int, t_bot: float, t_top: float, length: float,
                   uniform_ny: int = 0):
    x = np.linspace(0.0, length, nx + 1)
    if uniform_ny:  # equal rows over the full thickness; the interface generally cuts through cells
        y = np.linspace(0.0, t_bot + t_top, uniform_ny + 1)
    else:  # interface on a mesh line, n_bot rows in the bottom layer and n_top in the top layer
        y = np.concatenate([np.linspace(0.0, t_bot, n_bot + 1),
                            np.linspace(t_bot, t_bot + t_top, n_top + 1)[1:]])
    ny = len(y) - 1
    pos = np.stack(np.meshgrid(x, y, indexing="ij"), axis=-1).reshape(-1, 2)  # index ix*(ny+1)+iy
    quads = fem.utils.grid_to_quads(nx, ny)
    return fem.Quadmesh2D(quad_vertex_indices=wp.array(quads, dtype=int),
                          positions=wp.array(pos, dtype=wp.vec2d))


def bsr_to_scipy(A) -> sp.csr_matrix:
    nnz = A.nnz_sync()
    offsets = A.offsets.numpy()[: A.nrow + 1]
    cols = A.columns.numpy()[:nnz]
    vals = A.values.numpy()[:nnz]
    bs = A.block_shape
    return sp.bsr_matrix((vals, cols, offsets), shape=(A.nrow * bs[0], A.ncol * bs[1])).tocsr()


def fit_parabola(x, w, length, frac=0.5):
    lo, hi = 0.5 * (1 - frac) * length, 0.5 * (1 + frac) * length
    m = (x >= lo - 1e-12) & (x <= hi + 1e-12)
    c2, c1, c0 = np.polyfit(x[m], w[m], 2)
    resid = w[m] - np.polyval([c2, c1, c0], x[m])
    return 2.0 * c2, float(np.sqrt(np.mean(resid**2))), int(m.sum())


def solve_strip(bottom: Layer, top: Layer, dT: float, length: float, nx: int, n_per_layer: int,
                degree: int = 2, model: str = "plane_stress", run_cg: bool = True,
                cg_tol: float = 1e-12, cg_max_iters: int = 200_000, uniform_ny: int = 0) -> dict:
    timings = {}
    t0 = time.perf_counter()
    geo = build_geometry(nx, n_per_layer, n_per_layer, bottom.t, top.t, length, uniform_ny)
    space = fem.make_polynomial_space(geo, degree=degree, dtype=wp.vec2d)
    domain = fem.Cells(geometry=geo)
    u_trial = fem.make_trial(space=space, domain=domain)
    v_test = fem.make_test(space=space, domain=domain)
    timings["mesh_space"] = time.perf_counter() - t0

    vals = dict(y_int=wp.float64(bottom.t),
                p_lo=wp.vec3d(bottom.E, bottom.nu, bottom.alpha),
                p_hi=wp.vec3d(top.E, top.nu, top.alpha),
                model=MODELS[model])
    t0 = time.perf_counter()
    K = fem.integrate(stiffness_form, fields={"u": u_trial, "v": v_test}, values=vals)
    f = fem.integrate(thermal_form, fields={"v": v_test}, values={**vals, "dT": wp.float64(dT)},
                      output_dtype=wp.vec2d)
    wp.synchronize()
    timings["assembly"] = time.perf_counter() - t0

    # supports: pin bottom-left corner, roller (u_y) at bottom-right corner
    nodes = space.node_positions().numpy()
    a = int(np.argmin(np.abs(nodes[:, 0]) + np.abs(nodes[:, 1])))
    b = int(np.argmin(np.abs(nodes[:, 0] - length) + np.abs(nodes[:, 1])))
    ndof = 2 * space.node_count()

    # --- direct solve (reference)
    t0 = time.perf_counter()
    Ks = bsr_to_scipy(K)
    fs = f.numpy().reshape(-1)
    fixed = np.array([2 * a, 2 * a + 1, 2 * b + 1])
    free = np.setdiff1d(np.arange(ndof), fixed)
    u = np.zeros(ndof)
    u[free] = spla.spsolve(Ks[free][:, free].tocsc(), fs[free])
    timings["direct_solve"] = time.perf_counter() - t0
    rel_res = float(np.linalg.norm((Ks @ u - fs)[free]) / np.linalg.norm(fs[free]))
    asym = float(abs(Ks - Ks.T).max() / abs(Ks).max())

    def post(u_flat):
        U = u_flat.reshape(-1, 2)
        out = {}
        for name, yv in (("bottom", 0.0), ("top", bottom.t + top.t)):
            sel = np.abs(nodes[:, 1] - yv) < 1e-9
            order = np.argsort(nodes[sel, 0])
            xs, w = nodes[sel, 0][order], U[sel, 1][order]
            k, rms, npts = fit_parabola(xs, w, length)
            out[f"kappa_{name}"] = k
            out[f"fit_rms_{name}"] = rms
            out[f"fit_points_{name}"] = npts
            if name == "bottom":
                out["kappa_bottom_mid80"] = fit_parabola(xs, w, length, frac=0.8)[0]
                out["peak_deflection"] = float(np.max(np.abs(w)))  # supports are at w = 0 on both ends
                out["x_peak"] = float(xs[np.argmax(np.abs(w))])
        return out

    t0 = time.perf_counter()
    res = post(u)
    timings["post"] = time.perf_counter() - t0

    out = dict(model=model, degree=degree, nx=nx, n_per_layer=n_per_layer, uniform_ny=uniform_ny,
               length=length,
               bottom=asdict(bottom), top=asdict(top), dT=dT,
               nodes=space.node_count(), dofs=ndof, free_dofs=int(free.size),
               cells=geo.cell_count(), direct_rel_residual=rel_res, K_rel_asymmetry=asym, **res)

    # --- warp-native: Dirichlet projection + Jacobi-preconditioned CG
    if run_cg:
        t0 = time.perf_counter()
        P = wps.bsr_from_triplets(
            space.node_count(), space.node_count(),
            rows=wp.array([a, b], dtype=int), columns=wp.array([a, b], dtype=int),
            values=wp.array(np.array([np.eye(2), np.diag([0.0, 1.0])]), dtype=wp.mat22d))
        fem.project_linear_system(K, f, P, normalize_projector=False)
        wp.synchronize()
        timings["cg_project"] = time.perf_counter() - t0
        t0 = time.perf_counter()
        x = wp.zeros_like(f)
        err, iters = fem_example_utils.bsr_cg(K, x=x, b=f, max_iters=cg_max_iters, tol=cg_tol,
                                              check_every=100, quiet=True)
        wp.synchronize()
        timings["cg_solve"] = time.perf_counter() - t0
        u_cg = x.numpy().reshape(-1)
        res_cg = post(u_cg)
        out.update(cg_iterations=int(iters), cg_residual=float(err), cg_tol=cg_tol,
                   cg_kappa_bottom=res_cg["kappa_bottom"],
                   cg_max_rel_diff_vs_direct=float(np.max(np.abs(u_cg - u)) / np.max(np.abs(u))))

    ref = timoshenko_curvature(bottom, top, dT, model)
    out.update(kappa_ref=ref, rel_err_bottom=(res["kappa_bottom"] - ref) / ref,
               rel_err_top=(res["kappa_top"] - ref) / ref,
               peak_over_thickness=res["peak_deflection"] / (bottom.t + top.t),
               timings=timings)
    if run_cg:
        out["cg_rel_err"] = (out["cg_kappa_bottom"] - ref) / ref
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--levels", default="1,2,4,8", help="elements per layer k; nx = nx_per_k * k")
    ap.add_argument("--nx-per-k", type=int, default=25)
    ap.add_argument("--nx", default="", help="explicit nx list (overrides nx-per-k), same length as levels")
    ap.add_argument("--degree", type=int, default=2)
    ap.add_argument("--model", default="plane_stress", choices=list(MODELS))
    ap.add_argument("--thin", type=float, default=1.0, help="scale both thicknesses by this factor")
    ap.add_argument("--dT", type=float, default=DT)
    ap.add_argument("--no-cg", action="store_true")
    ap.add_argument("--cg-tol", type=float, default=1e-12)
    ap.add_argument("--cg-max-k", type=int, default=4, help="run warp CG only on levels with k <= this")
    ap.add_argument("--kernel-cache", default="", help="use this (e.g. empty) warp kernel cache directory")
    ap.add_argument("--uniform", action="store_true",
                    help="levels give the total row count ny of a uniform mesh (interface not on a mesh line)")
    ap.add_argument("--out", default="")
    args = ap.parse_args()

    t_proc = time.perf_counter()
    if args.kernel_cache:
        wp.config.kernel_cache_dir = args.kernel_cache
    wp.init()
    bottom = Layer(SI.t * args.thin, SI.E, SI.nu, SI.alpha)
    top = Layer(EMC.t * args.thin, EMC.E, EMC.nu, EMC.alpha)
    ks = [int(k) for k in args.levels.split(",")]
    nxs = [int(n) for n in args.nx.split(",")] if args.nx else [args.nx_per_k * k for k in ks]

    print(f"warp {wp.__version__}, device {wp.get_device()}")
    for model in ("plane_stress", "plane_strain", "biaxial"):
        print(f"Timoshenko kappa [{model}] = {timoshenko_curvature(bottom, top, args.dT, model):+.6e} 1/mm")

    # warm-up: compiles (or loads from the kernel cache) every kernel used below
    t0 = time.perf_counter()
    solve_strip(bottom, top, args.dT, LENGTH, 4, 1, args.degree, args.model, run_cg=not args.no_cg,
                cg_tol=1e-6)
    t_warm = time.perf_counter() - t0
    print(f"warm-up solve (incl. JIT compile or cache load): {t_warm:.2f} s")

    rows = []
    for k, nx in zip(ks, nxs):
        t0 = time.perf_counter()
        use_cg = not args.no_cg and k <= args.cg_max_k
        r = solve_strip(bottom, top, args.dT, LENGTH, nx, k, args.degree, args.model,
                        run_cg=use_cg, cg_tol=args.cg_tol, uniform_ny=k if args.uniform else 0)
        r["wall_total"] = time.perf_counter() - t0
        rows.append(r)
        tm = r["timings"]
        msg = (f"k={k:3d} nx={nx:4d} cells={r['cells']:6d} dofs={r['dofs']:7d} | "
               f"kappa_bot={r['kappa_bottom']:+.6e} err={r['rel_err_bottom'] * 100:+.4e}% "
               f"| top err={r['rel_err_top'] * 100:+.4e}% | mid80 kappa={r['kappa_bottom_mid80']:+.6e} "
               f"| fit rms={r['fit_rms_bottom']:.2e} | w_peak/h={r['peak_over_thickness']:.4f} "
               f"| asm {tm['assembly']:.2f}s direct {tm['direct_solve']:.2f}s total {r['wall_total']:.2f}s "
               f"| res {r['direct_rel_residual']:.1e} asym {r['K_rel_asymmetry']:.1e}")
        if use_cg:
            msg += (f"\n      CG: project {tm['cg_project']:.2f}s, {r['cg_iterations']} it, {tm['cg_solve']:.2f}s, res {r['cg_residual']:.2e}, "
                    f"kappa err {r['cg_rel_err'] * 100:+.4e}%, max|u_cg-u|/max|u| {r['cg_max_rel_diff_vs_direct']:.2e}")
        print(msg, flush=True)

    print(f"process wall time (after imports): {time.perf_counter() - t_proc:.2f} s")
    if args.out:
        with open(args.out, "w") as fh:
            json.dump(dict(args=vars(args), warp=wp.__version__, warmup_s=t_warm, rows=rows), fh, indent=1)


if __name__ == "__main__":
    main()
