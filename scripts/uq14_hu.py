"""Campaign 14: wrapper around the 04 model (scripts/hu_foplp.py, imported, not edited).

Adds the room temperature to the parameter vector (04 hard-wires 25 C in two warp kernels: the temperature of
the 25 C stages, the plating temperature of the Cu and the reference of the glass), by replacing
`hu_foplp.tables_kernel` and `hu_foplp.analytic_kernel` with copies that read theta[T_room]; patches the module
constants of the geometry (stack thicknesses, panel size, Fig. 5 region edges) and the Poisson ratios before the
mesh and the solver are built. With T_room = 25 the copies reproduce 04 (verification ladder).
"""
from __future__ import annotations

import sys
import time

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "scripts"))
import numpy as np
import warp as wp

import hu_foplp as hu

# extend the parameter vector of 04 by the room temperature (before any scenario or solver is built)
hu.PNAME.append("T_room")
hu.PI["T_room"] = len(hu.PNAME) - 1
hu.THETA0 = np.append(hu.THETA0, 25.0)
TR = wp.constant(hu.PI["T_room"])

THETA_NAMES = ["diel_cte", "diel_E", "cu_cte", "cu_E", "wal_cte", "wal_E", "rel_cte", "rel_E", "glass_cte", "glass_E", "T_diel", "T_rel", "T_wal",
               "T_room", "cov"]
NU_MAT = dict(nu_glass="glass", nu_wal="wal", nu_rel="rel", nu_diel="diel", nu_cu="cu")
NU0 = dict(nu_glass=0.22, nu_wal=0.24, nu_rel=0.23, nu_diel=0.30, nu_cu=0.36)
THICK = [("glass", "t_glass"), ("wal", "t_wal"), ("rel", "t_rel"), ("rp1", "t_rp1"), ("rm1", "t_rm1"), ("rp2", "t_rp2"), ("rm2", "t_rm2"),
         ("rp3", "t_rp3"), ("rm3", "t_rm3"), ("rp4", "t_rp4")]
GEOM_NAMES = [t for _, t in THICK] + ["panel_x", "panel_y", "d_30p9", "d_139p4", "d_170p5", "d_25p3", "d_64p7", "d_78p5", "d_341p6", "gap"]
ORIG_SLABS = list(hu.SLABS)
ORIG_XB, ORIG_YB, ORIG_REGIONS = list(hu.XB), list(hu.YB), list(hu.REGIONS)
NOMINAL = {n: float(hu.THETA0[hu.PI[n]]) for n in THETA_NAMES}
NOMINAL.update(NU0)
NOMINAL.update({t: s * 1e3 for (nm, s), (_, t) in zip(hu.SLABS, THICK)})
NOMINAL.update(panel_x=600.0, panel_y=700.0, d_30p9=30.9, d_139p4=139.4, d_170p5=170.5, d_25p3=25.3, d_64p7=64.7, d_78p5=78.5, d_341p6=341.6, gap=31.1)


@wp.kernel
def tables_kernel(theta: wp.array(dtype=wp.float64), stage_T: wp.array(dtype=int), part_E: wp.array(dtype=int),
                  part_a: wp.array(dtype=int), part_TB: wp.array(dtype=int),
                  tabE: wp.array2d(dtype=wp.float64), tabEps: wp.array2d(dtype=wp.float64)):
    # copy of hu_foplp.tables_kernel; the literal 25 C is theta[T_room]
    s, p = wp.tid()
    Ts = theta[TR]
    if stage_T[s] >= 0:
        Ts = theta[stage_T[s]]
    Tb = theta[TR]
    if part_TB[p] >= 0:
        Tb = theta[part_TB[p]]
    tabE[s, p] = theta[part_E[p]] * wp.float64(1000.0)
    tabEps[s, p] = theta[part_a[p]] * wp.float64(1.0e-6) * (Ts - Tb)


@wp.kernel
def analytic_kernel(theta: wp.array(dtype=wp.float64), a_idx: int, T_idx: int, pos: wp.array(dtype=wp.vec3d),
                    u: wp.array(dtype=wp.vec3d)):
    # glass alone, free: u = alpha (T - T_room) x
    i = wp.tid()
    u[i] = theta[a_idx] * wp.float64(1.0e-6) * (theta[T_idx] - theta[TR]) * pos[i]


hu.tables_kernel = tables_kernel
hu.analytic_kernel = analytic_kernel


def vector(x: dict | None):
    v = dict(NOMINAL)
    if x:
        unknown = set(x) - set(v)
        assert not unknown, unknown
        v.update(x)
    th = hu.THETA0.copy()
    for n in THETA_NAMES:
        th[hu.PI[n]] = v[n]
    return th, {n: v[n] for n in NU0}, {n: v[n] for n in GEOM_NAMES}


def apply_geometry(g: dict, nu: dict):
    """Patch the geometry constants of 04. Wherever the inputs are at their nominal values the original literals of
    hu_foplp are kept (not recomputed): 04's fp64 solves are sensitive to last-digit changes of the geometry (about 1e-6)."""
    hu.SLABS = [(nm, o[1] if g[t] == NOMINAL[t] else g[t] * 1e-3) for (nm, t), o in zip(THICK, ORIG_SLABS)]
    for n, m in NU_MAT.items():
        c, e, _ = hu.MATS[m]
        hu.MATS[m] = (c, e, nu[n])
    same = lambda *names: all(g[n] == NOMINAL[n] for n in names)
    lx = ORIG_XB[-1] if same("panel_x") else g["panel_x"] / 2
    ly = ORIG_YB[-1] if same("panel_y") else g["panel_y"] / 2
    e1 = ORIG_XB[4] if same("panel_x", "d_30p9") else lx - g["d_30p9"]
    e2 = ORIG_XB[3] if same("panel_x", "d_139p4") else lx - g["d_139p4"]
    e3 = ORIG_XB[2] if same("panel_x", "d_170p5") else lx - g["d_170p5"]
    y1 = ORIG_YB[1] if same("panel_y", "d_341p6") else ly - g["d_341p6"]
    y2 = ORIG_YB[2] if same("panel_y", "d_78p5") else ly - g["d_78p5"]
    y3 = ORIG_YB[3] if same("panel_y", "d_64p7") else ly - g["d_64p7"]
    y4 = ORIG_YB[4] if same("panel_y", "d_25p3") else ly - g["d_25p3"]
    gm = ORIG_XB[1] if same("gap") else g["gap"] / 2
    hu.REGIONS = [((0.0, e3), (y1, y2)), ((e2, e1), (y1, y2)), ((gm, e3), (y3, y4)), ((e2, e1), (y3, y4))]
    return [0.0, gm, e3, e2, e1, lx], [0.0, y1, y2, y3, y4, ly]


_CACHE = {}


def solver(g: dict, nu: dict, h: float):
    key = (h, tuple(g[k] for k in GEOM_NAMES), tuple(nu[k] for k in NU0))
    if key not in _CACHE:
        _CACHE.clear()
        xb, yb = apply_geometry(g, nu)
        sc = hu.scenario_process("P")
        mesh = hu.build_mesh(h, xb=xb, yb=yb)
        _CACHE[key] = (hu.Staged(mesh, sc), sc)
    return _CACHE[key]


def run(x: dict | None, h: float = 50.0, grad=False, final=None):
    """One forward run (all five steps), or forward + adjoint for the step `final` (grad=True)."""
    th, nu, g = vector(x)
    st, sc = solver(g, nu, h)
    t0 = time.perf_counter()
    r = st.run(th, grad=grad, final=final, keep_fields=False)
    out = dict(h=h, dofs=st.dofs, s=time.perf_counter() - t0,
               steps={str(k): {q: v[q] for q in ("L", "S", "D", "maxabs", "rel_residual")} for k, v in r["steps"].items()})
    if grad:
        fin = final or "step5"
        out["final"] = fin
        out["grad"] = {q: {n: float(r["grad"][q][hu.PI[n]]) for n in THETA_NAMES} for q in "LSD"}
    return out


def init():
    hu.init_warp()
