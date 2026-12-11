"""Cheng et al. 2023 FCCSP, staged quarter model in warp.fem (3-D, Q2 hexahedra), with tape gradients.

Paper: H.-C. Cheng, C.-L. Ma, Y.-L. Liu, "Development of ANN-Based Warpage Prediction Model for FCCSP
via Subdomain Sampling and Taguchi Hyperparameter Optimization," Micromachines 14(7):1325, 2023,
doi:10.3390/mi14071325 (CC BY 4.0). Public paper only; no company data.

Inputs are those of the earlier scikit-fem rebuild (READ ONLY, not imported here):
  ../physicsnemo/validation/cheng2023_fccsp.py  (geometry, CTE curves, Si/Cu, TV1-3)
  ../physicsnemo/validation/cheng2023_staged.py (modulus curves, extended CTE curves,
                                                              Poisson ratios, T_BOND, staging)
Every number below was copied from those two files; see results/03-cheng2023-warp.md.

Staged solve (as cheng2023_staged.py): groups sub / die (+ bump copper) / emc are born strain-free
on the shape the assembly has when they are added:
  S0 25 C sub | S1 T_bond sub | S2 25 C sub+die (die born at S1) | S3 175 C sub+die |
  S4 25 C sub+die+emc (emc born at S3)
For group g at stage s: sigma = C_g(T_s) : (eps(u_s) - eps(u_birth,g) - eps_th,g(T_ref,g -> T_s) I).
Unborn groups keep 1e-6 x their 25 C stiffness and carry no load.

Gradients: the whole chain theta -> material tables (warp kernel) -> per-cell arrays (warp kernel)
-> stage residuals (fem.integrate) is on one wp.Tape. Each linear solve is scipy SuperLU outside the
tape, with its adjoint inserted by tape.record_func (pattern of results/02, section 2), which reuses
the forward LU factors. The residual of stage s is recorded at u_s = 0 (its value is then the load),
and its adjoint reads the solved u_s, so lam_s^T dR_s/dtheta is the explicit derivative. The adjoint
of stage s's residual also pushes lam_s^T dR_s/du_birth into the birth fields' gradients, which the
earlier stages' adjoint solves then consume: S4 -> S3 -> S1.

Units: mm, MPa, K (deg C for temperatures).
"""
from __future__ import annotations

import time
from dataclasses import dataclass, field

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
import warp as wp
import warp.fem as fem

# ---------------------------------------------------------------- inputs (copied, see header)

T_ROOM, T_SUB, T_EMC, T_BOND = 25.0, 145.0, 175.0, 217.0
PKG, DIE_X, DIE_Y, BUMP = 15.0, 8.6, 8.2, 0.040
TV = dict(TV1=dict(emc=0.430, die=0.200), TV2=dict(emc=0.450, die=0.200), TV3=dict(emc=0.450, die=0.175))
PAPER = dict(measured=dict(TV1=49.4, TV2=41.2, TV3=38.0), fem_elastic=dict(TV1=30.6, TV2=22.0, TV3=20.0),
             fem_visco=dict(TV1=53.6, TV2=43.6, TV3=34.9))
SUB = [("sm", 0.016), ("cu", 0.016), ("pp", 0.045), ("cu", 0.018), ("pp", 0.045), ("cu", 0.018), ("sm", 0.010)]
# modulus (GPa) against temperature, cheng2023_staged.py E_T
E_T = dict(emc=([25, 100, 130, 150, 160, 175, 260], [20.7, 19.2, 17.5, 10, 4.5, 2.3, 2.0]),
           pp=([25, 100, 150, 175, 200, 220, 260], [24, 22.3, 20.5, 17.5, 12.5, 11, 11.5]),
           sm=([25, 50, 100, 125, 150, 175, 200, 260], [4.3, 3.9, 2.9, 2.0, 0.9, 0.4, 0.25, 0.2]))
# CTE (ppm/K) against temperature: emc from cheng2023_fccsp.py CTE, pp and sm from cheng2023_staged.py
CTE = dict(emc=([25, 50, 75, 100, 115, 125, 135, 145, 150, 160, 175], [9.5, 12, 13, 14.5, 16.5, 22, 29, 34, 34, 33.5, 35]),
           pp=([25, 155, 165, 175, 260], [5.8, 12.3, 16, 19, 19.5]),
           sm=([25, 50, 75, 100, 125, 145, 175, 200, 230, 260], [36, 47, 55, 60, 70, 85, 115, 130, 128, 102]))
NU = dict(si=0.28, cu=0.34, emc=0.30, pp=0.20, sm=0.35)
E_CONST = dict(si=160e3, cu=121e3)
A_CONST = dict(si=2.8e-6, cu=16.3e-6)

MATS = ["si", "cu", "emc", "pp", "sm"]
GROUPS = ["sub", "die", "emc"]
# a "part" = (group, material): its thermal-strain reference temperature comes from the group
PARTS = [("sub", "sm"), ("sub", "cu"), ("sub", "pp"), ("die", "si"), ("die", "cu"), ("emc", "emc")]
PART = {pm: i for i, pm in enumerate(PARTS)}
FAC_ONE, FAC_PHI, FAC_1MPHI = 0, 1, 2

PARAMS = ["emc_cte", "emc_E", "pp_cte", "pp_E", "sm_cte", "phi", "T_bond"]
THETA0 = np.array([1.0, 1.0, 1.0, 1.0, 1.0, 0.15, T_BOND])

# stage: (name, temperature code 0 = 25 C / 1 = T_bond / 2 = 175 C, active groups, birth stage per group)
STAGES = [("S0", 0, ("sub",), {}),
          ("S1", 1, ("sub",), {}),
          ("S2", 0, ("sub", "die"), {"die": "S1"}),
          ("S3", 2, ("sub", "die"), {"die": "S1"}),
          ("S4", 0, ("sub", "die", "emc"), {"die": "S1", "emc": "S3"})]
UNBORN = 1e-6

# curves for the warp kernels: 0 emcE 1 ppE 2 smE 3 emcCTE 4 ppCTE 5 smCTE, padded to 11 points
_CURVES = [E_T["emc"], E_T["pp"], E_T["sm"], CTE["emc"], CTE["pp"], CTE["sm"]]
NPT = 11


def _curve_arrays():
    X = np.zeros((6, NPT)); Y = np.zeros((6, NPT)); n = np.zeros(6, np.int32)
    for i, (x, y) in enumerate(_CURVES):
        X[i, :len(x)] = x; Y[i, :len(y)] = y; n[i] = len(x)
        X[i, len(x):] = x[-1]; Y[i, len(y):] = y[-1]
    return X, Y, n


# ---------------------------------------------------------------- warp: material law on the tape

@wp.func
def pl_eval(X: wp.array2d(dtype=wp.float64), Y: wp.array2d(dtype=wp.float64), n: int, cv: int, T: wp.float64):
    # np.interp: piecewise linear, clamped outside the table
    r = Y[cv, 0]
    for i in range(NPT - 1):
        if i < n - 1:
            a = X[cv, i]
            b = X[cv, i + 1]
            if T > a:
                t = wp.min(T, b)
                r = Y[cv, i] + (Y[cv, i + 1] - Y[cv, i]) * (t - a) / (b - a)
    return r


@wp.func
def pl_cumint(X: wp.array2d(dtype=wp.float64), Y: wp.array2d(dtype=wp.float64), n: int, cv: int, T: wp.float64):
    # exact integral of the clamped piecewise-linear curve from X[cv, 0] to T
    zero = wp.float64(0.0)
    acc = wp.where(T < X[cv, 0], (T - X[cv, 0]) * Y[cv, 0], zero)
    for i in range(NPT - 1):
        if i < n - 1:
            a = X[cv, i]
            b = X[cv, i + 1]
            t = wp.clamp(T, a, b)
            ft = Y[cv, i] + (Y[cv, i + 1] - Y[cv, i]) * (t - a) / (b - a)
            acc = acc + wp.float64(0.5) * (t - a) * (Y[cv, i] + ft)
    xl = X[cv, n - 1]
    acc = acc + wp.where(T > xl, (T - xl) * Y[cv, n - 1], zero)
    return acc


@wp.kernel
def tables_kernel(theta: wp.array(dtype=wp.float64), X: wp.array2d(dtype=wp.float64), Y: wp.array2d(dtype=wp.float64),
                  npts: wp.array(dtype=int), stage_tcode: wp.array(dtype=int), part_mat: wp.array(dtype=int),
                  part_grp: wp.array(dtype=int),
                  tabE: wp.array2d(dtype=wp.float64), tabEps: wp.array2d(dtype=wp.float64), tabE0: wp.array2d(dtype=wp.float64)):
    s, p = wp.tid()
    tb = theta[6]
    tc = stage_tcode[s]
    T = wp.where(tc == 0, wp.float64(25.0), wp.where(tc == 1, tb, wp.float64(175.0)))
    g = part_grp[p]
    tref = wp.where(g == 0, wp.float64(145.0), wp.where(g == 1, tb, wp.float64(175.0)))
    m = part_mat[p]  # 0 si 1 cu 2 emc 3 pp 4 sm
    k = wp.float64(1000.0)
    E = wp.float64(0.0)
    E0 = wp.float64(0.0)
    eps = wp.float64(0.0)
    if m == 0:
        E = wp.float64(160.0e3)
        E0 = E
        eps = wp.float64(2.8e-6) * (T - tref)
    if m == 1:
        E = wp.float64(121.0e3)
        E0 = E
        eps = wp.float64(16.3e-6) * (T - tref)
    if m == 2:
        E = theta[1] * k * pl_eval(X, Y, npts[0], 0, T)
        E0 = theta[1] * k * pl_eval(X, Y, npts[0], 0, wp.float64(25.0))
        eps = theta[0] * wp.float64(1.0e-6) * (pl_cumint(X, Y, npts[3], 3, T) - pl_cumint(X, Y, npts[3], 3, tref))
    if m == 3:
        E = theta[3] * k * pl_eval(X, Y, npts[1], 1, T)
        E0 = theta[3] * k * pl_eval(X, Y, npts[1], 1, wp.float64(25.0))
        eps = theta[2] * wp.float64(1.0e-6) * (pl_cumint(X, Y, npts[4], 4, T) - pl_cumint(X, Y, npts[4], 4, tref))
    if m == 4:
        E = k * pl_eval(X, Y, npts[2], 2, T)
        E0 = k * pl_eval(X, Y, npts[2], 2, wp.float64(25.0))
        eps = theta[4] * wp.float64(1.0e-6) * (pl_cumint(X, Y, npts[5], 5, T) - pl_cumint(X, Y, npts[5], 5, tref))
    tabE[s, p] = E
    tabEps[s, p] = eps
    tabE0[s, p] = E0


@wp.kernel
def cell_kernel(tabE: wp.array2d(dtype=wp.float64), tabEps: wp.array2d(dtype=wp.float64), tabE0: wp.array2d(dtype=wp.float64),
                theta: wp.array(dtype=wp.float64), s: int, active: wp.array(dtype=int),
                cpart: wp.array2d(dtype=int), cfac: wp.array2d(dtype=int), part_grp: wp.array(dtype=int),
                cEk: wp.array2d(dtype=wp.float64), cEf: wp.array2d(dtype=wp.float64), ceps: wp.array2d(dtype=wp.float64)):
    c, k = wp.tid()
    p = cpart[c, k]
    one = wp.float64(1.0)
    if p >= 0:
        phi = theta[5]
        fc = cfac[c, k]
        fac = wp.where(fc == 0, one, wp.where(fc == 1, phi, one - phi))
        if active[part_grp[p]] == 1:
            cEk[c, k] = tabE[s, p] * fac
            cEf[c, k] = tabE[s, p] * fac
            ceps[c, k] = tabEps[s, p]
        else:
            cEk[c, k] = wp.float64(1.0e-6) * tabE0[s, p] * fac
            cEf[c, k] = wp.float64(0.0)
            ceps[c, k] = wp.float64(0.0)


# ---------------------------------------------------------------- warp: integrands

@wp.func
def hooke(E: wp.float64, nu: wp.float64, e: wp.mat33d):
    one = wp.float64(1.0)
    two = wp.float64(2.0)
    lam = E * nu / ((one + nu) * (one - two * nu))
    mu = E / (two * (one + nu))
    return two * mu * e + lam * wp.trace(e) * wp.identity(n=3, dtype=wp.float64)


@fem.integrand
def k_form(s: fem.Sample, domain: fem.Domain, u: fem.Field, v: fem.Field,
           cEk: wp.array2d(dtype=wp.float64), cnu: wp.array2d(dtype=wp.float64)):
    c = s.element_index
    eu = fem.D(u, s)
    sig = hooke(cEk[c, 0], cnu[c, 0], eu) + hooke(cEk[c, 1], cnu[c, 1], eu)
    return wp.ddot(sig, fem.D(v, s))


@fem.integrand
def r_form(s: fem.Sample, domain: fem.Domain, u: fem.Field, ub1: fem.Field, ub2: fem.Field, v: fem.Field,
           cEk: wp.array2d(dtype=wp.float64), cEf: wp.array2d(dtype=wp.float64), cnu: wp.array2d(dtype=wp.float64),
           ceps: wp.array2d(dtype=wp.float64), cb: wp.array2d(dtype=int)):
    # R(v) = sum over the cell's parts of [C_f : (eps_th I + eps(u_birth)) - C_k : eps(u)] : eps(v)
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
        sig = sig + hooke(cEf[c, k], cnu[c, k], eb + ceps[c, k] * I) - hooke(cEk[c, k], cnu[c, k], eu)
    return wp.ddot(sig, fem.D(v, s))


@wp.kernel
def w_kernel(u: wp.array(dtype=wp.vec3d), corner: int, centre: int, W: wp.array(dtype=wp.float64)):
    # W = w(centre) - w(corner) on the substrate bottom, in um (positive for the shape of this model)
    W[0] = wp.float64(1000.0) * (u[centre][2] - u[corner][2])


# ---------------------------------------------------------------- mesh

def _graded(breaks, h):
    """1-D grid through the given break points with element size close to h in every interval."""
    pts = [np.array([breaks[0]])]
    for a, b in zip(breaks[:-1], breaks[1:]):
        m = max(1, int(round((b - a) / h)))
        pts.append(np.linspace(a, b, m + 1)[1:])
    return np.concatenate(pts)


@dataclass
class Model:
    name: str
    xs: np.ndarray
    ys: np.ndarray
    zs: np.ndarray
    cell_slab: np.ndarray       # [ncell] slab index of each cell
    cpart: np.ndarray           # [ncell, 2] part index, -1 = none
    cfac: np.ndarray            # [ncell, 2] stiffness factor code
    groups_of_cells: dict = field(default_factory=dict)
    in_die_xy: np.ndarray = None
    meta: dict = field(default_factory=dict)


def build_package(tv: dict, n: int = 12, mode: str = "compat", nz_per_slab=1) -> Model:
    """mode 'compat': uniform n x n quarter grid, die = cells whose centroid is inside the die (as the
    scikit-fem model, so the die edge is rounded to the mesh). mode 'aligned': grid lines on the die edges
    (x = 4.3, y = 4.1 mm), element size close to 7.5/n. nz_per_slab: elements through each of the 12 slabs
    (int or list of 12)."""
    lx = PKG / 2
    over = tv["emc"] - BUMP - tv["die"]
    assert over > 0
    t_slabs = [t for _, t in SUB] + [BUMP, tv["die"] / 2, tv["die"] / 2, over / 2, over / 2]
    nzs = [nz_per_slab] * len(t_slabs) if np.isscalar(nz_per_slab) else list(nz_per_slab)
    zb = np.concatenate([[0.0], np.cumsum(t_slabs)])
    zs = np.concatenate([[0.0]] + [np.linspace(zb[k], zb[k + 1], nzs[k] + 1)[1:] for k in range(len(t_slabs))])
    if mode == "compat":
        xs = np.linspace(0, lx, n + 1); ys = xs.copy()
        cx = 0.5 * (xs[1:] + xs[:-1]); cy = 0.5 * (ys[1:] + ys[:-1])
        in_die = (cx[:, None] < DIE_X / 2) & (cy[None, :] < DIE_Y / 2)
    elif mode == "aligned":
        h = lx / n
        xs = _graded([0.0, DIE_X / 2, lx], h); ys = _graded([0.0, DIE_Y / 2, lx], h)
        cx = 0.5 * (xs[1:] + xs[:-1]); cy = 0.5 * (ys[1:] + ys[:-1])
        in_die = (cx[:, None] < DIE_X / 2) & (cy[None, :] < DIE_Y / 2)
    else:
        raise ValueError(mode)
    nx, ny, nz = len(xs) - 1, len(ys) - 1, len(zs) - 1
    slab_of_z = np.repeat(np.arange(len(t_slabs)), nzs)        # [nz]
    # cell order of fem.utils.grid_to_hexes: ix, iy, iz with iz fastest
    IX, IY, IZ = np.meshgrid(np.arange(nx), np.arange(ny), np.arange(nz), indexing="ij")
    IX, IY, IZ = IX.ravel(), IY.ravel(), IZ.ravel()
    slab = slab_of_z[IZ]
    die = in_die[IX, IY]
    cpart = -np.ones((IX.size, 2), np.int32); cfac = np.zeros((IX.size, 2), np.int32)
    for k, (name, _) in enumerate(SUB):
        cpart[slab == k, 0] = PART[("sub", name)]
    s7 = slab == 7                                            # bump layer
    cpart[s7 & die, 0] = PART[("die", "cu")]; cfac[s7 & die, 0] = FAC_PHI
    cpart[s7 & die, 1] = PART[("emc", "emc")]; cfac[s7 & die, 1] = FAC_1MPHI
    cpart[s7 & ~die, 0] = PART[("emc", "emc")]
    for k in (8, 9):
        cpart[(slab == k) & die, 0] = PART[("die", "si")]
        cpart[(slab == k) & ~die, 0] = PART[("emc", "emc")]
    for k in (10, 11):
        cpart[slab == k, 0] = PART[("emc", "emc")]
    assert (cpart[:, 0] >= 0).all()
    die_q = (float(xs[np.flatnonzero(in_die[:, 0]).max() + 1]), float(ys[np.flatnonzero(in_die[0]).max() + 1]))
    return Model(name=f"{mode}-n{n}", xs=xs, ys=ys, zs=zs, cell_slab=slab, cpart=cpart, cfac=cfac,
                 in_die_xy=in_die, meta=dict(mode=mode, n=n, nz_per_slab=nzs, t_slabs=t_slabs, die_quarter_mm=die_q,
                                             nx=nx, ny=ny, nz=nz))


def bsr_to_scipy(A) -> sp.csr_matrix:  # = scripts/bilayer_timoshenko.py
    nnz = A.nnz_sync()
    offsets = A.offsets.numpy()[: A.nrow + 1]
    cols = A.columns.numpy()[:nnz]
    vals = A.values.numpy()[:nnz]
    bs = A.block_shape
    return sp.bsr_matrix((vals, cols, offsets), shape=(A.nrow * bs[0], A.ncol * bs[1])).tocsr()


# ---------------------------------------------------------------- the staged solver

class Staged:
    """Mesh, space and fixed data for one model; run() does one staged forward (+ adjoint) pass."""

    def __init__(self, model: Model, stages=STAGES, parts=PARTS, nu_part=None):
        self.m = model
        self.stages = stages
        xs, ys, zs = model.xs, model.ys, model.zs
        nx, ny, nz = len(xs) - 1, len(ys) - 1, len(zs) - 1
        pos = np.stack(np.meshgrid(xs, ys, zs, indexing="ij"), axis=-1).reshape(-1, 3)
        hexes = fem.utils.grid_to_hexes(nx, ny, nz)
        self.geo = fem.Hexmesh(hex_vertex_indices=wp.array(hexes, dtype=int), positions=wp.array(pos, dtype=wp.vec3d),
                               assume_parallelepiped_cells=True)
        self.space = fem.make_polynomial_space(self.geo, degree=2, dtype=wp.vec3d)
        self.domain = fem.Cells(geometry=self.geo)
        self.quad = fem.RegularQuadrature(domain=self.domain, order=4)  # 3 Gauss points per direction: exact on boxes
        self.trial = fem.make_trial(space=self.space, domain=self.domain)
        self.test = fem.make_test(space=self.space, domain=self.domain)
        nodes = self.space.node_positions().numpy()
        self.nodes = nodes
        nn = self.space.node_count()
        self.nn = nn
        tol = 1e-9
        fixed = np.concatenate([3 * np.flatnonzero(np.abs(nodes[:, 0]) < tol),
                                3 * np.flatnonzero(np.abs(nodes[:, 1]) < tol) + 1])
        self.centre = int(np.argmin(np.abs(nodes).sum(axis=1)))
        assert np.abs(nodes[self.centre]).max() < tol
        self.corner = int(np.argmin(np.abs(nodes[:, 0] - xs[-1]) + np.abs(nodes[:, 1] - ys[-1]) + np.abs(nodes[:, 2])))
        fixed = np.unique(np.concatenate([fixed, [3 * self.centre + 2]]))
        self.free = np.setdiff1d(np.arange(3 * nn), fixed)
        # bottom-surface mesh vertices (as fastfem.bottom_map: vertices only)
        onx = np.isclose(nodes[:, 0][:, None], xs[None, :], atol=tol).any(1)
        ony = np.isclose(nodes[:, 1][:, None], ys[None, :], atol=tol).any(1)
        self.bottom_vtx = np.flatnonzero((np.abs(nodes[:, 2]) < tol) & onx & ony)
        assert self.bottom_vtx.size == (nx + 1) * (ny + 1)
        self.part_grp_np = np.array([GROUPS.index(g) for g, _ in parts], np.int32)
        self.part_mat_np = np.array([MATS.index(mm) for _, mm in parts], np.int32)
        self.part_grp = wp.array(self.part_grp_np, dtype=int)
        self.part_mat = wp.array(self.part_mat_np, dtype=int)
        self.cpart = wp.array(model.cpart, dtype=int)
        self.cfac = wp.array(model.cfac, dtype=int)
        nu_part = np.array([NU[mm] for _, mm in parts]) if nu_part is None else np.asarray(nu_part, float)
        cnu = np.where(model.cpart >= 0, nu_part[np.maximum(model.cpart, 0)], 0.3)
        self.cnu = wp.array(cnu, dtype=wp.float64)
        X, Y, n = _curve_arrays()
        self.X, self.Y, self.npts = wp.array(X, dtype=wp.float64), wp.array(Y, dtype=wp.float64), wp.array(n, dtype=int)
        self.tcode = wp.array(np.array([s[1] for s in stages], np.int32), dtype=int)
        self.ncell = model.cpart.shape[0]
        self.zero_field = fem.make_discrete_field(space=self.space)
        # per-stage birth selector [ncell, 2]: 1 = first birth field (ub1), 2 = second (ub2)
        self.cb, self.ub_names = [], []
        for name, _, active, births in stages:
            names = sorted(set(births.values()), key=lambda s_: [st[0] for st in stages].index(s_))
            assert len(names) <= 2
            sel = np.zeros_like(model.cpart)
            for k in range(2):
                p = model.cpart[:, k]
                g = np.where(p >= 0, self.part_grp_np[np.maximum(p, 0)], -1)
                for gname, bstage in births.items():
                    sel[:, k] = np.where(g == GROUPS.index(gname), names.index(bstage) + 1, sel[:, k])
            self.cb.append(wp.array(sel, dtype=int))
            self.ub_names.append(names)
        self.dofs = 3 * nn
        self.snapshot = True   # False reproduces the warp.fem struct-reuse pitfall (see snapshot_struct_args)

    def run(self, theta, grad: bool = False, need=None, tables_override=None, timing=None, ksolver="splu", debug=None):
        """theta: 7 parameters (PARAMS). need: stage names to solve (default all; dependencies added).
        tables_override: dict(tabE, tabEps, tabE0) numpy arrays replacing the material kernel (no gradient)."""
        tm = timing if timing is not None else {}
        t_all = time.perf_counter()
        names = [s[0] for s in self.stages]
        if need is None:
            need = set(names)
        need = set(need)
        changed = True
        while changed:  # add birth dependencies
            changed = False
            for name, _, _, births in self.stages:
                if name in need:
                    for b in births.values():
                        if b not in need:
                            need.add(b); changed = True
        S, P = len(self.stages), len(self.part_grp_np)
        th = wp.array(np.asarray(theta, float), dtype=wp.float64, requires_grad=grad)
        tabE = wp.zeros((S, P), dtype=wp.float64, requires_grad=grad)
        tabEps = wp.zeros((S, P), dtype=wp.float64, requires_grad=grad)
        tabE0 = wp.zeros((S, P), dtype=wp.float64, requires_grad=grad)
        tape = wp.Tape() if grad else None
        ctx = tape if grad else _Null()
        with ctx:
            wp.launch(tables_kernel, dim=(S, P), inputs=[th, self.X, self.Y, self.npts, self.tcode, self.part_mat, self.part_grp],
                      outputs=[tabE, tabEps, tabE0])
        if tables_override is not None:
            assert not grad
            tabE.assign(tables_override["tabE"]); tabEps.assign(tables_override["tabEps"]); tabE0.assign(tables_override["tabE0"])
        fields_u, results, lus = {}, {}, {}
        tm.setdefault("assemble_K", 0.0); tm.setdefault("residual", 0.0); tm.setdefault("factor", 0.0)
        tm.setdefault("solve", 0.0); tm.setdefault("to_scipy", 0.0); tm.setdefault("adjoint_solve", 0.0)
        for si, (name, _, active, births) in enumerate(self.stages):
            if name not in need:
                continue
            act = wp.array(np.array([1 if g in active else 0 for g in GROUPS], np.int32), dtype=int)
            cEk = wp.zeros((self.ncell, 2), dtype=wp.float64, requires_grad=grad)
            cEf = wp.zeros((self.ncell, 2), dtype=wp.float64, requires_grad=grad)
            ceps = wp.zeros((self.ncell, 2), dtype=wp.float64, requires_grad=grad)
            with ctx:
                wp.launch(cell_kernel, dim=(self.ncell, 2),
                          inputs=[tabE, tabEps, tabE0, th, si, act, self.cpart, self.cfac, self.part_grp],
                          outputs=[cEk, cEf, ceps])
            t0 = time.perf_counter()
            K = fem.integrate(k_form, quadrature=self.quad, fields={"u": self.trial, "v": self.test},
                              values=dict(cEk=cEk, cnu=self.cnu), output_dtype=wp.float64)
            wp.synchronize(); tm["assemble_K"] += time.perf_counter() - t0
            u = fem.make_discrete_field(space=self.space)
            u.dof_values.requires_grad = grad
            ubs = [fields_u[b] for b in self.ub_names[si]] + [self.zero_field] * 2
            rhs = wp.zeros(self.nn, dtype=wp.vec3d, requires_grad=grad)
            t0 = time.perf_counter()
            n_launch = len(tape.launches) if grad else 0
            with ctx:  # recorded at u = 0: its value is the load vector
                fem.integrate(r_form, quadrature=self.quad, fields={"u": u, "ub1": ubs[0], "ub2": ubs[1], "v": self.test},
                              values=dict(cEk=cEk, cEf=cEf, cnu=self.cnu, ceps=ceps, cb=self.cb[si]), output=rhs)
            if grad and self.snapshot:
                snapshot_struct_args(tape, n_launch)
            wp.synchronize(); tm["residual"] += time.perf_counter() - t0
            t0 = time.perf_counter()
            Kf = bsr_to_scipy(K)[self.free][:, self.free].tocsc()
            tm["to_scipy"] += time.perf_counter() - t0
            t0 = time.perf_counter()
            if ksolver == "splu":  # symmetric mode: minimum degree on A^T + A, diagonal pivots
                lu = spla.splu(Kf, permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.0, options=dict(SymmetricMode=True))
            else:                  # scipy's default SuperLU settings (COLAMD, partial pivoting)
                lu = spla.splu(Kf)
            tm["factor"] += time.perf_counter() - t0
            t0 = time.perf_counter()
            f = rhs.numpy().reshape(-1)
            x = np.zeros(self.dofs)
            x[self.free] = lu.solve(f[self.free])
            u.dof_values.assign(wp.array(x.reshape(-1, 3), dtype=wp.vec3d))
            tm["solve"] += time.perf_counter() - t0
            uz = x[2::3]
            wb = uz[self.bottom_vtx] * 1e3
            results[name] = dict(ptp=float(np.ptp(wb)), centre_minus_corner=float((uz[self.centre] - uz[self.corner]) * 1e3),
                                 rel_residual=float(np.linalg.norm(Kf @ x[self.free] - f[self.free]) / np.linalg.norm(f[self.free])))
            fields_u[name] = u
            lus[name] = lu
            if debug is not None:
                debug[f"cEf_{name}"] = cEf.numpy().copy(); debug[f"cEk_{name}"] = cEk.numpy().copy()
                debug[f"ceps_{name}"] = ceps.numpy().copy(); debug[f"K_{name}"] = Kf
            if grad:
                def adjoint(u=u, rhs=rhs, lu=lu, name=name):
                    t1 = time.perf_counter()
                    gu = u.dof_values.grad.numpy().reshape(-1)
                    lam = np.zeros(self.dofs)
                    lam[self.free] = lu.solve(gu[self.free], trans="T")
                    tm[f"adj_rhs_norm_{name}"] = float(np.linalg.norm(gu[self.free]))
                    if debug is not None:
                        debug[f"gu_{name}"] = gu.copy(); debug[f"lam_{name}"] = lam.copy()
                    rhs.grad.assign(wp.array(lam.reshape(-1, 3), dtype=wp.vec3d))
                    u.dof_values.grad.zero_()
                    tm["adjoint_solve"] += time.perf_counter() - t1
                tape.record_func(adjoint, arrays=(rhs, u.dof_values))
        last = [s[0] for s in self.stages if s[0] in need][-1]
        out = dict(stages=results, dofs=self.dofs, free=int(self.free.size), cells=self.ncell, final=last,
                   W=results[last]["centre_minus_corner"])
        out["u"] = {k: v.dof_values.numpy().copy() for k, v in fields_u.items()}
        out["tables"] = dict(tabE=tabE.numpy(), tabEps=tabEps.numpy(), tabE0=tabE0.numpy())
        if grad:
            W = wp.zeros(1, dtype=wp.float64, requires_grad=True)
            with tape:
                wp.launch(w_kernel, dim=1, inputs=[fields_u[last].dof_values, self.corner, self.centre], outputs=[W])
            t0 = time.perf_counter()
            tape.backward(loss=W)
            wp.synchronize()
            tm["backward_total"] = time.perf_counter() - t0
            out["grad"] = th.grad.numpy().copy()
            out["grad_tables"] = dict(tabE=tabE.grad.numpy().copy(), tabEps=tabEps.grad.numpy().copy(),
                                      tabE0=tabE0.grad.numpy().copy())
            assert abs(float(W.numpy()[0]) - out["W"]) < 1e-9 * max(1.0, abs(out["W"]))
            tape.zero()
        tm["total"] = time.perf_counter() - t_all
        out["timings"] = tm
        return out


def _copy_struct(s):
    """Deep copy of a warp struct instance (arrays are shared, nested structs are copied)."""
    new = s._cls()
    for name, _ in s._cls.ctype._fields_:
        if name.startswith("_"):
            continue
        v = getattr(s, name)
        if hasattr(v, "_cls"):
            v = _copy_struct(v)
        setattr(new, name, v)
    return new


def snapshot_struct_args(tape, start):
    """warp.fem.integrate keeps ONE cached struct instance per integrand kernel for the field and value
    arguments and refills it on every call; the tape records a reference to it. With several taped
    integrates of the same integrand, the backward of every one but the last would then read the last
    call's fields and values (found here: silently wrong stage-coupling gradients). Replace the struct
    arguments of the launches recorded since `start` by copies."""
    for launch in tape.launches[start:]:
        if callable(launch):
            continue
        launch[3] = [_copy_struct(x) if hasattr(x, "_cls") else x for x in launch[3]]
        launch[4] = [_copy_struct(x) if hasattr(x, "_cls") else x for x in launch[4]]


class _Null:
    def __enter__(self):
        return self

    def __exit__(self, *a):
        return False


def init_warp():
    wp.config.log_level = wp.LOG_WARNING
    wp.init()
