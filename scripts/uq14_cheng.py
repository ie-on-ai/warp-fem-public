"""Campaign 14: wrapper around the 03 model (scripts/cheng_warp.py, imported, not edited).

The model of 03 has seven inputs in its parameter vector; the others are literals in a warp kernel or module
constants. To propagate them without touching 03's files this wrapper (a) replaces `cheng_warp.tables_kernel`
and `cheng_warp.cell_kernel` by copies that read more entries from a longer parameter vector, (b) patches the
module constants of the geometry before `build_package`, (c) passes Poisson ratios through `Staged(nu_part=)`.
With every extra entry at its nominal value the copies reproduce 03's results (verification ladder).

Parameter vector (THETA_NAMES): the first seven are 03's PARAMS in 03's order, then
  sm_E (scale), E_si, E_cu (GPa), cte_si, cte_cu (ppm/K), T_sub, T_emc, T_room (C), rho_cu (Cu fill of the three
  substrate metal layers; the rest is prepreg-like dielectric).
"""
from __future__ import annotations

import sys
import time

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "scripts"))
import numpy as np
import warp as wp

import cheng_warp as cw
from cheng_warp import NPT, pl_cumint, pl_eval  # noqa: F401  (used inside the kernels below)

THETA_NAMES = ["emc_cte", "emc_E", "pp_cte", "pp_E", "sm_cte", "phi", "T_bond", "sm_E", "E_si", "E_cu", "cte_si", "cte_cu", "T_sub", "T_emc",
               "T_room", "rho_cu"]
TI = {n: i for i, n in enumerate(THETA_NAMES)}
THETA0 = np.array([1.0, 1.0, 1.0, 1.0, 1.0, 0.15, 217.0, 1.0, 160.0, 121.0, 2.8, 16.3, 145.0, 175.0, 25.0, 1.0])
NU_NAMES = ["nu_sm", "nu_cu", "nu_pp", "nu_si", "nu_cu", "nu_emc"]      # order of cw.PARTS
NU0 = dict(nu_si=0.28, nu_cu=0.34, nu_emc=0.30, nu_pp=0.20, nu_sm=0.35)
SUB_MATS = [m for m, _ in cw.SUB]                                        # bottom to top
SUB_T0 = [t for _, t in cw.SUB]
ORIG = dict(PKG=cw.PKG, DIE_X=cw.DIE_X, DIE_Y=cw.DIE_Y, BUMP=cw.BUMP, SUB=list(cw.SUB), TV={k: dict(v) for k, v in cw.TV.items()})

I_SME, I_ESI, I_ECU, I_CSI, I_CCU = wp.constant(7), wp.constant(8), wp.constant(9), wp.constant(10), wp.constant(11)
I_TSUB, I_TEMC, I_TROOM, I_RHO = wp.constant(12), wp.constant(13), wp.constant(14), wp.constant(15)


@wp.kernel
def tables_kernel(theta: wp.array(dtype=wp.float64), X: wp.array2d(dtype=wp.float64), Y: wp.array2d(dtype=wp.float64),
                  npts: wp.array(dtype=int), stage_tcode: wp.array(dtype=int), part_mat: wp.array(dtype=int),
                  part_grp: wp.array(dtype=int),
                  tabE: wp.array2d(dtype=wp.float64), tabEps: wp.array2d(dtype=wp.float64), tabE0: wp.array2d(dtype=wp.float64)):
    # copy of cheng_warp.tables_kernel; literals 160e3, 121e3, 2.8e-6, 16.3e-6, 145, 175, 25 and the solder-mask
    # modulus scale are read from theta[7:15]
    s, p = wp.tid()
    tb = theta[6]
    tc = stage_tcode[s]
    T = wp.where(tc == 0, theta[I_TROOM], wp.where(tc == 1, tb, theta[I_TEMC]))
    g = part_grp[p]
    tref = wp.where(g == 0, theta[I_TSUB], wp.where(g == 1, tb, theta[I_TEMC]))
    m = part_mat[p]  # 0 si 1 cu 2 emc 3 pp 4 sm
    k = wp.float64(1000.0)
    E = wp.float64(0.0)
    E0 = wp.float64(0.0)
    eps = wp.float64(0.0)
    if m == 0:
        E = theta[I_ESI] * k
        E0 = E
        eps = theta[I_CSI] * wp.float64(1.0e-6) * (T - tref)
    if m == 1:
        E = theta[I_ECU] * k
        E0 = E
        eps = theta[I_CCU] * wp.float64(1.0e-6) * (T - tref)
    if m == 2:
        E = theta[1] * k * pl_eval(X, Y, npts[0], 0, T)
        E0 = theta[1] * k * pl_eval(X, Y, npts[0], 0, wp.float64(25.0))
        eps = theta[0] * wp.float64(1.0e-6) * (pl_cumint(X, Y, npts[3], 3, T) - pl_cumint(X, Y, npts[3], 3, tref))
    if m == 3:
        E = theta[3] * k * pl_eval(X, Y, npts[1], 1, T)
        E0 = theta[3] * k * pl_eval(X, Y, npts[1], 1, wp.float64(25.0))
        eps = theta[2] * wp.float64(1.0e-6) * (pl_cumint(X, Y, npts[4], 4, T) - pl_cumint(X, Y, npts[4], 4, tref))
    if m == 4:
        E = theta[I_SME] * k * pl_eval(X, Y, npts[2], 2, T)
        E0 = theta[I_SME] * k * pl_eval(X, Y, npts[2], 2, wp.float64(25.0))
        eps = theta[4] * wp.float64(1.0e-6) * (pl_cumint(X, Y, npts[5], 5, T) - pl_cumint(X, Y, npts[5], 5, tref))
    tabE[s, p] = E
    tabEps[s, p] = eps
    tabE0[s, p] = E0


@wp.kernel
def cell_kernel(tabE: wp.array2d(dtype=wp.float64), tabEps: wp.array2d(dtype=wp.float64), tabE0: wp.array2d(dtype=wp.float64),
                theta: wp.array(dtype=wp.float64), s: int, active: wp.array(dtype=int),
                cpart: wp.array2d(dtype=int), cfac: wp.array2d(dtype=int), part_grp: wp.array(dtype=int),
                cEk: wp.array2d(dtype=wp.float64), cEf: wp.array2d(dtype=wp.float64), ceps: wp.array2d(dtype=wp.float64)):
    # copy of cheng_warp.cell_kernel with two more factor codes: 3 = rho_cu, 4 = 1 - rho_cu
    c, k = wp.tid()
    p = cpart[c, k]
    one = wp.float64(1.0)
    if p >= 0:
        phi = theta[5]
        rho = theta[I_RHO]
        fc = cfac[c, k]
        fac = wp.where(fc == 0, one, wp.where(fc == 1, phi, wp.where(fc == 2, one - phi, wp.where(fc == 3, rho, one - rho))))
        if active[part_grp[p]] == 1:
            cEk[c, k] = tabE[s, p] * fac
            cEf[c, k] = tabE[s, p] * fac
            ceps[c, k] = tabEps[s, p]
        else:
            cEk[c, k] = wp.float64(1.0e-6) * tabE0[s, p] * fac
            cEf[c, k] = wp.float64(0.0)
            ceps[c, k] = wp.float64(0.0)


cw.tables_kernel = tables_kernel          # Staged.run looks these two names up in cheng_warp's globals
cw.cell_kernel = cell_kernel

GEOM_NAMES = ["pkg", "die_x", "die_y", "bump"] + [f"sub{i}" for i in range(7)] + [f"{a}_{tv}" for tv in ("TV1", "TV2", "TV3") for a in ("emc", "die")]
NOMINAL = {n: THETA0[i] for n, i in TI.items()}
NOMINAL.update(NU0)
NOMINAL.update(pkg=15.0, die_x=8.6, die_y=8.2, bump=40.0, **{f"sub{i}": t * 1e3 for i, t in enumerate(SUB_T0)},
               emc_TV1=430.0, emc_TV2=450.0, emc_TV3=450.0, die_TV1=200.0, die_TV2=200.0, die_TV3=175.0)
SHARED_GEOM = [n for n in GEOM_NAMES if "_TV" not in n]


def vector(x: dict | None):
    """x: overrides by input name. Returns (theta, nu_part, geometry dict)."""
    v = dict(NOMINAL)
    if x:
        unknown = set(x) - set(v)
        assert not unknown, unknown
        v.update(x)
    th = np.array([v[n] for n in THETA_NAMES], float)
    nu = np.array([v[n] for n in NU_NAMES], float)
    return th, nu, {n: v[n] for n in GEOM_NAMES}


def apply_geometry(g: dict):
    """Patch 03's geometry constants; where an input is at its nominal value the original literal is kept (no unit round trip)."""
    nom = lambda n: g[n] == NOMINAL[n]
    cw.PKG = ORIG["PKG"] if nom("pkg") else g["pkg"]
    cw.DIE_X = ORIG["DIE_X"] if nom("die_x") else g["die_x"]
    cw.DIE_Y = ORIG["DIE_Y"] if nom("die_y") else g["die_y"]
    cw.BUMP = ORIG["BUMP"] if nom("bump") else g["bump"] * 1e-3
    cw.SUB = [(m, ORIG["SUB"][i][1] if nom(f"sub{i}") else g[f"sub{i}"] * 1e-3) for i, m in enumerate(SUB_MATS)]


def vehicle_dims(tv: str, g: dict):
    o = ORIG["TV"][tv]
    return dict(emc=o["emc"] if g[f"emc_{tv}"] == NOMINAL[f"emc_{tv}"] else g[f"emc_{tv}"] * 1e-3,
                die=o["die"] if g[f"die_{tv}"] == NOMINAL[f"die_{tv}"] else g[f"die_{tv}"] * 1e-3)


def build_model(tv: str, g: dict, n=12, mode="aligned", nz=1):
    apply_geometry(g)
    model = cw.build_package(vehicle_dims(tv, g), n=n, mode=mode, nz_per_slab=nz)
    pp = cw.PART[("sub", "pp")]
    for k, (m, _) in enumerate(cw.SUB):                  # copper layers: cell = rho Cu + (1 - rho) prepreg-like dielectric
        if m == "cu":
            sel = model.cell_slab == k
            model.cpart[sel, 1] = pp
            model.cfac[sel, 0] = 3
            model.cfac[sel, 1] = 4
    return model


_CACHE = {}


def solver(tv: str, g: dict, nu: np.ndarray, n=12, mode="aligned", nz=1):
    key = (tv, n, mode, nz, tuple(g[k] for k in GEOM_NAMES if k in SHARED_GEOM or k.endswith(tv)), tuple(nu))
    if key not in _CACHE:
        while len(_CACHE) >= 3:                 # the three vehicles of one input vector alternate
            _CACHE.pop(next(iter(_CACHE)))
        _CACHE[key] = cw.Staged(build_model(tv, g, n, mode, nz), nu_part=nu)
    return _CACHE[key]


def run(x: dict | None, tv: str, grad=False, n=12, mode="aligned", nz=1):
    """One forward (or forward + adjoint) run of vehicle `tv` for the inputs x (overrides of NOMINAL by name)."""
    th, nu, g = vector(x)
    st = solver(tv, g, nu, n, mode, nz)
    t0 = time.perf_counter()
    r = st.run(th, grad=grad, need=("S4",))
    out = dict(tv=tv, W=r["W"], ptp=r["stages"]["S4"]["ptp"], dofs=st.dofs, s=time.perf_counter() - t0,
               rel_residual=r["stages"]["S4"]["rel_residual"])
    if grad:
        out["grad"] = {n_: float(r["grad"][i]) for i, n_ in enumerate(THETA_NAMES)}
    return out


def init():
    cw.init_warp()
