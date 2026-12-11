"""Hu et al. 2026 RDL-first FOPLP panel: staged quarter model in warp.fem (3-D hexahedra), tape gradients.

Paper: C.-P. Hu, M.-H. Shih, C.-C. Hung, S.-J. Hwang, "Finite element analysis of warpage and debonding
behavior in RDL-first and molding-first fan-out panel-level packaging", Sci. Rep. 16:27324 (2026),
doi:10.1038/s41598-026-47275-2, CC BY 4.0. Public paper only; no company data.

Every input is either read from the paper (table / figure named next to it) or marked "assumed".
Pattern and solver as scripts/cheng_warp.py (results/03): element birth on the deformed shape,
sigma_g = C_g : (eps(u_s) - eps(u_birth,g) - alpha_g (T_s - T_birth,g) I), unborn parts at 1e-6 of
their stiffness and no load; SuperLU outside the tape with adjoints by tape.record_func; struct
snapshots after every taped integrate (results/03, section 8).

Generalisations here: any number of groups and stages, up to NB = 10 birth fields per stage, two parts
per cell (an RM cell holds Cu and the dielectric fill, which are born at different stages), a
material table driven by one named parameter vector theta, an analytic stage (glass alone, free
thermal expansion), Q1 or Q2 elements.

Coordinates: quarter panel x in [0, 300] (the 600 mm side), y in [0, 350] (the 700 mm side), centre of
the panel at x = y = 0, z = 0 the bottom of the glass carrier. Units: mm, MPa, deg C.
"""
from __future__ import annotations

import time
from dataclasses import dataclass, field

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
import warp as wp
import warp.fem as fem

from cheng_warp import _Null, bsr_to_scipy, hooke, init_warp, snapshot_struct_args  # noqa: F401

# ------------------------------------------------------------------ inputs read from the paper

T_ROOM = 25.0                    # Fig. 8: every profile ends at 25 C; measurements taken after cooling (assumed RT)
LX, LY = 300.0, 350.0            # quarter of the 600 x 700 mm panel (Fig. 5)
# Stack, bottom to top, thickness in mm (Fig. 6, "Unit: um")
SLABS = [("glass", 1.100), ("wal", 0.91e-3), ("rel", 1.56e-3), ("rp1", 9.1e-3), ("rm1", 9.1e-3),
         ("rp2", 3.9e-3), ("rm2", 5.2e-3), ("rp3", 3.9e-3), ("rm3", 5.2e-3), ("rp4", 3.9e-3)]
T_TOTAL = sum(t for _, t in SLABS)
# Cu-bearing rectangles of Fig. 5 in quarter coordinates (centre origin). From the Fig. 5 dimensions:
# x edges 300-30.9 = 269.1, 300-139.4 = 160.6, 300-170.5 = 129.5; y edges 350-25.3 = 324.7,
# 350-64.7 = 285.3, 350-78.5 = 271.5, 350-341.6 = 8.4. The gap between the two middle top strips is not
# dimensioned: assumed 31.1 mm (= 170.5 - 139.4, the column gap; Fig. 5 scaled by pixels gives 30.9).
GAP_MID = 31.1 / 2
REGIONS = [((0.0, 129.5), (8.4, 271.5)), ((160.6, 269.1), (8.4, 271.5)),
           ((GAP_MID, 129.5), (285.3, 324.7)), ((160.6, 269.1), (285.3, 324.7))]
XB = [0.0, GAP_MID, 129.5, 160.6, 269.1, LX]
YB = [0.0, 8.4, 271.5, 285.3, 324.7, LY]
COVERAGE = dict(rm1=0.266, rm2=0.1043, rm3=0.0539)   # Table 1, Cu area ratio
# Table 3: E (GPa), CTE (ppm/K), nu
TABLE3 = dict(cu=(120.0, 17.0, 0.36), diel=(3.5, 65.0, 0.30), rel=(3.54, 3.78, 0.23), wal=(112.0, 2.9, 0.24),
              rm1=(34.23, 33.88, 0.316), rm2=(15.30, 37.60, 0.306), rm3=(9.40, 38.76, 0.303),
              glass=(77.0, 3.8, 0.22))   # glass = Glass_1, "a glass carrier with a verified CTE of 3.8 ppm/C"
# Equivalent layer of WAL + release (the paper's own simplification; its values are not printed). Our
# computation with the paper's volume-percentage rule, eqs. 21-23, over the two thicknesses.
_tw, _tr = 0.91, 1.56
EQ = tuple((TABLE3["wal"][i] * _tw + TABLE3["rel"][i] * _tr) / (_tw + _tr) for i in range(3))
# Table 4 stress-free temperatures of the layers added in simulations 3, 4, 5
TABLE4 = dict(actual=(230.0, 230.0, 230.0), eqref=(68.03, 125.36, 159.62), avgref=(149.02, 177.68, 194.81))
# Measured warpage, um, steps 1-5 (Fig. 12 data labels; step 5 also Table 5)
MEAS = dict(L=[30.9, 26.2, 39.8, 213.9, 434.2], S=[47.8, 30.9, 28.3, 98.1, 251.3],
            D=[45.41, 41.83, 30.36, 161.73, 459.75])
# The paper's own simulations, um (Fig. 12 data labels; step 5 also Table 5), 9 mm mesh
PAPER_SIM = dict(
    actual=dict(L=[61, 58, 203, 219, 244], S=[57, 67, 283, 306, 336], D=[21, 68, 439, 477, 517]),
    eqref=dict(L=[61, 58, 42, 107, 152], S=[57, 67, 59, 149, 213], D=[21, 68, 91, 234, 336]),
    avgref=dict(L=[61, 58, 124, 163, 202], S=[57, 67, 172, 228, 279], D=[21, 68, 266, 355, 428]))
PAPER_MESH = dict(h_mm=[10, 9, 8], D_mm=[0.369, 0.517, 0.570], elements=[251580, 315117, 568748])  # Fig. 10a, Table 2

# ------------------------------------------------------------------ parameter vector theta

PARAMS = [("diel_cte", TABLE3["diel"][1]), ("diel_E", TABLE3["diel"][0]),
          ("cu_cte", TABLE3["cu"][1]), ("cu_E", TABLE3["cu"][0]),
          ("wal_cte", TABLE3["wal"][1]), ("wal_E", TABLE3["wal"][0]),
          ("rel_cte", TABLE3["rel"][1]), ("rel_E", TABLE3["rel"][0]),
          ("glass_cte", TABLE3["glass"][1]), ("glass_E", TABLE3["glass"][0]),
          ("eq_cte", EQ[1]), ("eq_E", EQ[0]),
          ("rm1_cte", TABLE3["rm1"][1]), ("rm1_E", TABLE3["rm1"][0]),
          ("rm2_cte", TABLE3["rm2"][1]), ("rm2_E", TABLE3["rm2"][0]),
          ("rm3_cte", TABLE3["rm3"][1]), ("rm3_E", TABLE3["rm3"][0]),
          ("T_diel", 230.0), ("T_wal", 360.0), ("T_rel", 230.0), ("T_eq", 360.0),
          ("T_s3", 230.0), ("T_s4", 230.0), ("T_s5", 230.0),
          ("cov", 1.0)]
PNAME = [p for p, _ in PARAMS]
PI = {p: i for i, p in enumerate(PNAME)}
THETA0 = np.array([v for _, v in PARAMS])
# material -> (CTE parameter, E parameter, nu)
MATS = dict(glass=("glass_cte", "glass_E", TABLE3["glass"][2]), wal=("wal_cte", "wal_E", TABLE3["wal"][2]),
            rel=("rel_cte", "rel_E", TABLE3["rel"][2]), diel=("diel_cte", "diel_E", TABLE3["diel"][2]),
            cu=("cu_cte", "cu_E", TABLE3["cu"][2]), eq=("eq_cte", "eq_E", EQ[2]),
            rm1=("rm1_cte", "rm1_E", TABLE3["rm1"][2]), rm2=("rm2_cte", "rm2_E", TABLE3["rm2"][2]),
            rm3=("rm3_cte", "rm3_E", TABLE3["rm3"][2]))
# factor codes: 0 -> 1, 1..3 -> cov * f(rm1..rm3), 4..6 -> 1 - cov * f(rm1..rm3)
COVF = np.array([0.0, COVERAGE["rm1"], COVERAGE["rm2"], COVERAGE["rm3"]])
NB = 10
UNBORN = 1e-6
# Thin layers (everything above the glass): transverse modulus Et = THIN_ET * E_glass * t_layer / t_glass.
# A 3-D solid model of micrometre films on a 700 mm panel has a condition number near 1e16: different
# fp64 solvers scattered by 1e-2 to 0.5 on the closed-form check (results/04-hu2026-foplp.md, checks).
# The films' through-thickness stiffness E A / t causes it; it carries no load in a thin film
# (sigma_zz = 0) and only sets the shear-lag length at free edges (here < 0.1 mm).
THIN_ET = 1.0


class ScaledLU:
    """SuperLU in symmetric mode (minimum degree on A^T + A, diagonal pivots), as results/03.
    scale=True: on the Jacobi-scaled matrix D K D, D = diag(K)^-1/2. Tried and not used: on this matrix it
    doubled the fill and took 7x longer (results/04-hu2026-foplp.md, checks)."""

    def __init__(self, K, scale=False):
        self.d = 1.0 / np.sqrt(K.diagonal()) if scale else np.ones(K.shape[0])
        A = (sp.diags(self.d) @ K @ sp.diags(self.d)).tocsc() if scale else K
        self.lu = spla.splu(A, permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.0, options=dict(SymmetricMode=True))

    def solve(self, b, trans="N"):
        return self.d * self.lu.solve(self.d * b, trans=trans)

# ------------------------------------------------------------------ scenarios (staging and stress-free temperatures)


@dataclass
class Scenario:
    name: str
    parts: list            # [(group, material)]
    layout: dict           # slab -> (parts inside the Cu regions, parts outside): each a list of (part index, fac code)
    stages: list           # [dict(name, T: theta name or None (= 25 C), active: set of groups, analytic: bool)]
    birth: dict            # group -> name of the stage on whose shape it is born (glass: absent = reference shape)
    steps: dict            # process step 1..5 -> stage name
    theta: np.ndarray = None
    nu_override: float | None = None
    note: str = ""

    @property
    def groups(self):
        g = []
        for gr, _ in self.parts:
            if gr not in g:
                g.append(gr)
        return g


def _part(parts, g, m):
    if (g, m) not in parts:
        parts.append((g, m))
    return parts.index((g, m))


def scenario_process(name="P", cu_with_fill=False, whole_layer=False, nu_override=None):
    """Protocol model (results/04-protocol.md): every constituent is stress-free at its own process
    temperature as the paper states it. WAL deposited at 360 C, release layer at 230 C, dielectric cured
    at 230 C, Cu electroplated at room temperature (25 C). An RM layer is Cu (fraction f, Table 1) in
    parallel (iso-strain, Voigt) with the dielectric that fills it when the next dielectric coat is cured,
    inside the Fig. 5 regions; dielectric fill only outside them.
    cu_with_fill=True: variant, Cu is stress-free at the cure temperature (born with the fill).
    whole_layer=True: the RM mixture over the whole layer (no regions), for the closed-form check."""
    parts = []
    g = _part(parts, "glass", "glass")
    lay = {"glass": ([(g, 0)], [(g, 0)]), "wal": ([(_part(parts, "wal", "wal"), 0)],) * 2,
           "rel": ([(_part(parts, "rel", "rel"), 0)],) * 2, "rp1": ([(_part(parts, "pi1", "diel"), 0)],) * 2}
    for k in (1, 2, 3):
        cu = _part(parts, f"cu{k}", "cu")
        fill = _part(parts, f"pi{k + 1}", "diel")
        inside = [(cu, k), (fill, k + 3)]
        lay[f"rm{k}"] = (inside, inside if whole_layer else [(fill, 0)])
        lay[f"rp{k + 1}"] = ([(fill, 0)],) * 2
    A = {"glass"}
    st = [dict(name="g360", T="T_wal", active=set(A), analytic=True)]
    A |= {"wal"}; st.append(dict(name="a_rel", T="T_rel", active=set(A)))
    A |= {"rel"}; st.append(dict(name="step1", T=None, active=set(A)))
    st.append(dict(name="b_cure", T="T_diel", active=set(A)))
    A |= {"pi1"}; st.append(dict(name="step2", T=None, active=set(A)))
    birth = dict(wal="g360", rel="a_rel", pi1="b_cure")
    for k, (hot, cold) in zip((1, 2, 3), (("c_cure", "step3"), ("d_cure", "step4"), ("e_cure", "step5"))):
        if not cu_with_fill:
            birth[f"cu{k}"] = st[-1]["name"]          # plated at 25 C on the shape after the previous step
            A |= {f"cu{k}"}
        else:
            birth[f"cu{k}"] = hot
        st.append(dict(name=hot, T="T_diel", active=set(A)))
        birth[f"pi{k + 1}"] = hot
        A |= {f"pi{k + 1}", f"cu{k}"}
        st.append(dict(name=cold, T=None, active=set(A)))
    return Scenario(name=name, parts=parts, layout=lay, stages=st, birth=birth,
                    steps={i + 1: f"step{i + 1}" for i in range(5)}, theta=THETA0.copy(), nu_override=nu_override,
                    note="process temperatures: WAL 360, release 230, dielectric 230, Cu 25 C" +
                         (" (variant: Cu at 230 C)" if cu_with_fill else ""))


def scenario_paper(setting="actual", whole_layer=False):
    """The paper's own three settings (Table 4) with its Table 3 RM equivalents in the Fig. 5 regions and
    dielectric outside them; WAL + release as one equivalent layer at 360 C (its equivalent-layer
    treatment), RP1 at 230 C; the layers of simulations 3-5 at the Table 4 temperature."""
    parts = []
    g = _part(parts, "glass", "glass")
    eq = _part(parts, "eq", "eq")
    lay = {"glass": ([(g, 0)],) * 2, "wal": ([(eq, 0)],) * 2, "rel": ([(eq, 0)],) * 2,
           "rp1": ([(_part(parts, "rp1", "diel"), 0)],) * 2}
    for k, grp in zip((1, 2, 3), ("s3", "s4", "s5")):
        rm = _part(parts, grp, f"rm{k}")
        di = _part(parts, grp, "diel")
        lay[f"rm{k}"] = ([(rm, 0)], [(rm, 0)] if whole_layer else [(di, 0)])
        lay[f"rp{k + 1}"] = ([(di, 0)],) * 2
    A = {"glass"}
    st = [dict(name="g360", T="T_eq", active=set(A), analytic=True)]
    A |= {"eq"}; st.append(dict(name="step1", T=None, active=set(A)))
    st.append(dict(name="b_cure", T="T_diel", active=set(A)))
    A |= {"rp1"}; st.append(dict(name="step2", T=None, active=set(A)))
    birth = dict(eq="g360", rp1="b_cure")
    for grp, hot, cold in (("s3", "c_hot", "step3"), ("s4", "d_hot", "step4"), ("s5", "e_hot", "step5")):
        st.append(dict(name=hot, T=f"T_{grp}", active=set(A)))
        birth[grp] = hot
        A |= {grp}
        st.append(dict(name=cold, T=None, active=set(A)))
    th = THETA0.copy()
    for i, grp in enumerate(("s3", "s4", "s5")):
        th[PI[f"T_{grp}"]] = TABLE4[setting][i]
    return Scenario(name=f"paper-{setting}" + ("-whole" if whole_layer else ""), parts=parts, layout=lay, stages=st,
                    birth=birth, steps={i + 1: f"step{i + 1}" for i in range(5)}, theta=th,
                    note=f"paper setting '{setting}' (Table 4), Table 3 RM equivalents")


# ------------------------------------------------------------------ mesh


def _graded(breaks, h):
    pts = [np.array([breaks[0]])]
    for a, b in zip(breaks[:-1], breaks[1:]):
        m = max(1, int(round((b - a) / h)))
        pts.append(np.linspace(a, b, m + 1)[1:])
    return np.concatenate(pts)


@dataclass
class Mesh:
    xs: np.ndarray
    ys: np.ndarray
    zs: np.ndarray
    slab_of_cell: np.ndarray
    in_cu_cell: np.ndarray
    meta: dict = field(default_factory=dict)


def build_mesh(h, nz_glass=1, nz_thin=1, xb=XB, yb=YB):
    xs, ys = _graded(xb, h), _graded(yb, h)
    nzs = [nz_glass] + [nz_thin] * (len(SLABS) - 1)
    zb = np.concatenate([[0.0], np.cumsum([t for _, t in SLABS])])
    zs = np.concatenate([[0.0]] + [np.linspace(zb[k], zb[k + 1], nzs[k] + 1)[1:] for k in range(len(SLABS))])
    nx, ny, nz = len(xs) - 1, len(ys) - 1, len(zs) - 1
    slab_of_z = np.repeat(np.arange(len(SLABS)), nzs)
    cx, cy = 0.5 * (xs[1:] + xs[:-1]), 0.5 * (ys[1:] + ys[:-1])
    in_cu = np.zeros((nx, ny), bool)
    for (x0, x1), (y0, y1) in REGIONS:
        in_cu |= ((cx > x0) & (cx < x1))[:, None] & ((cy > y0) & (cy < y1))[None, :]
    IX, IY, IZ = (a.ravel() for a in np.meshgrid(np.arange(nx), np.arange(ny), np.arange(nz), indexing="ij"))
    return Mesh(xs=xs, ys=ys, zs=zs, slab_of_cell=slab_of_z[IZ], in_cu_cell=in_cu[IX, IY],
                meta=dict(h=h, nx=nx, ny=ny, nz=nz, nz_glass=nz_glass, nz_thin=nz_thin,
                          max_cell_xy=float(max(np.diff(xs).max(), np.diff(ys).max())),
                          min_cell_xy=float(min(np.diff(xs).min(), np.diff(ys).min())),
                          cu_area_fraction_quarter=float((np.diff(xs)[:, None] * np.diff(ys)[None, :] * in_cu).sum() / (LX * LY))))


# ------------------------------------------------------------------ warp kernels and integrands


@wp.kernel
def tables_kernel(theta: wp.array(dtype=wp.float64), stage_T: wp.array(dtype=int), part_E: wp.array(dtype=int),
                  part_a: wp.array(dtype=int), part_TB: wp.array(dtype=int),
                  tabE: wp.array2d(dtype=wp.float64), tabEps: wp.array2d(dtype=wp.float64)):
    s, p = wp.tid()
    Ts = wp.float64(25.0)
    if stage_T[s] >= 0:
        Ts = theta[stage_T[s]]
    Tb = wp.float64(25.0)
    if part_TB[p] >= 0:
        Tb = theta[part_TB[p]]
    tabE[s, p] = theta[part_E[p]] * wp.float64(1000.0)
    tabEps[s, p] = theta[part_a[p]] * wp.float64(1.0e-6) * (Ts - Tb)


@wp.kernel
def cell_kernel(tabE: wp.array2d(dtype=wp.float64), tabEps: wp.array2d(dtype=wp.float64), theta: wp.array(dtype=wp.float64),
                s: int, active: wp.array(dtype=int), cpart: wp.array2d(dtype=int), cfac: wp.array2d(dtype=int),
                part_grp: wp.array(dtype=int), cov_idx: int, covf: wp.array(dtype=wp.float64),
                cthin: wp.array(dtype=wp.float64), Eg_idx: int,
                cEk: wp.array2d(dtype=wp.float64), cEf: wp.array2d(dtype=wp.float64), ceps: wp.array2d(dtype=wp.float64),
                cEt: wp.array2d(dtype=wp.float64), cEtf: wp.array2d(dtype=wp.float64)):
    c, k = wp.tid()
    p = cpart[c, k]
    if p >= 0:
        fc = cfac[c, k]
        fac = wp.float64(1.0)
        if fc >= 1 and fc <= 3:
            fac = theta[cov_idx] * covf[fc]
        if fc >= 4:
            fac = wp.float64(1.0) - theta[cov_idx] * covf[fc - 3]
        Et = cthin[c] * theta[Eg_idx] * wp.float64(1000.0) * fac
        if active[part_grp[p]] == 1:
            cEk[c, k] = tabE[s, p] * fac
            cEf[c, k] = tabE[s, p] * fac
            ceps[c, k] = tabEps[s, p]
            cEt[c, k] = Et
            cEtf[c, k] = Et
        else:
            cEk[c, k] = wp.float64(1.0e-6) * tabE[s, p] * fac
            cEf[c, k] = wp.float64(0.0)
            ceps[c, k] = wp.float64(0.0)
            cEt[c, k] = wp.float64(1.0e-6) * Et
            cEtf[c, k] = wp.float64(0.0)


@wp.kernel
def analytic_kernel(theta: wp.array(dtype=wp.float64), a_idx: int, T_idx: int, pos: wp.array(dtype=wp.vec3d),
                    u: wp.array(dtype=wp.vec3d)):
    # glass alone, free: u = alpha (T - 25) x (satisfies the symmetry and centre conditions)
    i = wp.tid()
    u[i] = theta[a_idx] * wp.float64(1.0e-6) * (theta[T_idx] - wp.float64(25.0)) * pos[i]


@wp.func
def hooke_any(E: wp.float64, nu: wp.float64, Et: wp.float64, e: wp.mat33d):
    # Et = 0: isotropic 3-D Hooke (glass). Et > 0: thin layer, plane stress in x-y (sigma_zz = 0 condensed,
    # exact in-plane law of a thin film) plus decoupled transverse terms sigma_zz = Et eps_zz,
    # sigma_xz = Et eps_xz, sigma_yz = Et eps_yz with a reduced transverse modulus Et (see THIN_ET).
    r = hooke(E, nu, e)
    if Et > wp.float64(0.0):
        one = wp.float64(1.0)
        c = E / (one - nu * nu)
        sxx = c * (e[0, 0] + nu * e[1, 1])
        syy = c * (e[1, 1] + nu * e[0, 0])
        sxy = c * (one - nu) * e[0, 1]
        sxz = Et * e[0, 2]
        syz = Et * e[1, 2]
        r = wp.mat33d(sxx, sxy, sxz, sxy, syy, syz, sxz, syz, Et * e[2, 2])
    return r


@fem.integrand
def k_form(s: fem.Sample, domain: fem.Domain, u: fem.Field, v: fem.Field,
           cEk: wp.array2d(dtype=wp.float64), cnu: wp.array2d(dtype=wp.float64), cEt: wp.array2d(dtype=wp.float64)):
    c = s.element_index
    eu = fem.D(u, s)
    sig = hooke_any(cEk[c, 0], cnu[c, 0], cEt[c, 0], eu) + hooke_any(cEk[c, 1], cnu[c, 1], cEt[c, 1], eu)
    return wp.ddot(sig, fem.D(v, s))


@fem.integrand
def r_form(s: fem.Sample, domain: fem.Domain, u: fem.Field, b0: fem.Field, b1: fem.Field, b2: fem.Field,
           b3: fem.Field, b4: fem.Field, b5: fem.Field, b6: fem.Field, b7: fem.Field, b8: fem.Field, b9: fem.Field,
           v: fem.Field, cEk: wp.array2d(dtype=wp.float64), cEf: wp.array2d(dtype=wp.float64),
           cnu: wp.array2d(dtype=wp.float64), ceps: wp.array2d(dtype=wp.float64), cb: wp.array2d(dtype=int),
           cEt: wp.array2d(dtype=wp.float64), cEtf: wp.array2d(dtype=wp.float64)):
    # R(v) = sum over the cell's parts of [C_f : (eps_th I + eps(u_birth)) - C_k : eps(u)] : eps(v)
    c = s.element_index
    eu = fem.D(u, s)
    I = wp.identity(n=3, dtype=wp.float64)
    sig = wp.mat33d(wp.float64(0.0))
    for k in range(2):
        b = cb[c, k]
        eb = wp.mat33d(wp.float64(0.0))
        if b == 0:
            eb = fem.D(b0, s)
        elif b == 1:
            eb = fem.D(b1, s)
        elif b == 2:
            eb = fem.D(b2, s)
        elif b == 3:
            eb = fem.D(b3, s)
        elif b == 4:
            eb = fem.D(b4, s)
        elif b == 5:
            eb = fem.D(b5, s)
        elif b == 6:
            eb = fem.D(b6, s)
        elif b == 7:
            eb = fem.D(b7, s)
        elif b == 8:
            eb = fem.D(b8, s)
        elif b == 9:
            eb = fem.D(b9, s)
        sig = sig + hooke_any(cEf[c, k], cnu[c, k], cEtf[c, k], eb + ceps[c, k] * I) - hooke_any(cEk[c, k], cnu[c, k], cEt[c, k], eu)
    return wp.ddot(sig, fem.D(v, s))


@wp.kernel
def w_kernel(u: wp.array(dtype=wp.vec3d), centre: int, nL: int, nS: int, nD: int, W: wp.array(dtype=wp.float64)):
    # L, S, D: w at the long-edge midpoint, short-edge midpoint and corner minus w at the centre, bottom, um
    k = wp.float64(1000.0)
    W[0] = k * (u[nL][2] - u[centre][2])
    W[1] = k * (u[nS][2] - u[centre][2])
    W[2] = k * (u[nD][2] - u[centre][2])


# ------------------------------------------------------------------ the staged solver


class Staged:
    def __init__(self, mesh: Mesh, sc: Scenario, degree=2):
        self.mesh, self.sc, self.degree = mesh, sc, degree
        xs, ys, zs = mesh.xs, mesh.ys, mesh.zs
        nx, ny, nz = len(xs) - 1, len(ys) - 1, len(zs) - 1
        pos = np.stack(np.meshgrid(xs, ys, zs, indexing="ij"), axis=-1).reshape(-1, 3)
        hexes = fem.utils.grid_to_hexes(nx, ny, nz)
        self.geo = fem.Hexmesh(hex_vertex_indices=wp.array(hexes, dtype=int), positions=wp.array(pos, dtype=wp.vec3d),
                               assume_parallelepiped_cells=True)
        self.space = fem.make_polynomial_space(self.geo, degree=degree, dtype=wp.vec3d)
        self.domain = fem.Cells(geometry=self.geo)
        self.quad = fem.RegularQuadrature(domain=self.domain, order=2 * degree)  # exact on box cells
        self.trial = fem.make_trial(space=self.space, domain=self.domain)
        self.test = fem.make_test(space=self.space, domain=self.domain)
        nodes = self.space.node_positions().numpy()
        self.nodes = nodes
        self.node_pos = wp.array(nodes, dtype=wp.vec3d)
        self.nn = nn = self.space.node_count()
        tol = 1e-9
        fixed = np.concatenate([3 * np.flatnonzero(np.abs(nodes[:, 0]) < tol), 3 * np.flatnonzero(np.abs(nodes[:, 1]) < tol) + 1])

        def at(x, y):
            i = int(np.argmin(np.abs(nodes[:, 0] - x) + np.abs(nodes[:, 1] - y) + np.abs(nodes[:, 2])))
            assert np.abs(nodes[i] - [x, y, 0]).max() < 1e-7
            return i
        self.centre, self.nL, self.nS, self.nD = at(0, 0), at(xs[-1], 0), at(0, ys[-1]), at(xs[-1], ys[-1])
        fixed = np.unique(np.concatenate([fixed, [3 * self.centre + 2]]))
        self.free = np.setdiff1d(np.arange(3 * nn), fixed)
        self.dofs = 3 * nn
        onx = np.isclose(nodes[:, 0][:, None], xs[None, :], atol=tol).any(1)
        ony = np.isclose(nodes[:, 1][:, None], ys[None, :], atol=tol).any(1)
        self.bottom_vtx = np.flatnonzero((np.abs(nodes[:, 2]) < tol) & onx & ony)
        assert self.bottom_vtx.size == (nx + 1) * (ny + 1)
        # cells -> parts
        ncell = nx * ny * nz
        self.ncell = ncell
        cpart = -np.ones((ncell, 2), np.int32); cfac = np.zeros((ncell, 2), np.int32)
        for si, (sname, _) in enumerate(SLABS):
            inside, outside = sc.layout[sname]
            for sel, lst in ((mesh.in_cu_cell, inside), (~mesh.in_cu_cell, outside)):
                m = (mesh.slab_of_cell == si) & sel
                for k, (p, fc) in enumerate(lst):
                    cpart[m, k] = p; cfac[m, k] = fc
        assert (cpart[:, 0] >= 0).all()
        self.cpart_np, self.cfac_np = cpart, cfac
        self.cpart, self.cfac = wp.array(cpart, dtype=int), wp.array(cfac, dtype=int)
        groups = sc.groups
        self.groups = groups
        self.part_grp_np = np.array([groups.index(g) for g, _ in sc.parts], np.int32)
        self.part_grp = wp.array(self.part_grp_np, dtype=int)
        nu_part = np.array([MATS[m][2] if sc.nu_override is None else sc.nu_override for _, m in sc.parts])
        self.cnu = wp.array(np.where(cpart >= 0, nu_part[np.maximum(cpart, 0)], 0.3), dtype=wp.float64)
        snames = [s["name"] for s in sc.stages]
        self.snames = snames
        self.stage_T = wp.array(np.array([PI[s["T"]] if s["T"] else -1 for s in sc.stages], np.int32), dtype=int)
        TB = []
        for g, _ in sc.parts:
            b = sc.birth.get(g)
            TB.append(-1 if b is None or sc.stages[snames.index(b)]["T"] is None else PI[sc.stages[snames.index(b)]["T"]])
        self.part_TB = wp.array(np.array(TB, np.int32), dtype=int)
        self.part_E = wp.array(np.array([PI[MATS[m][1]] for _, m in sc.parts], np.int32), dtype=int)
        self.part_a = wp.array(np.array([PI[MATS[m][0]] for _, m in sc.parts], np.int32), dtype=int)
        self.covf = wp.array(COVF, dtype=wp.float64)
        # birth slots and per-stage birth selectors
        bst = []
        for st in sc.stages:
            for g in st["active"]:
                b = sc.birth.get(g)
                if b is not None and b not in bst:
                    bst.append(b)
        bst.sort(key=snames.index)
        assert len(bst) <= NB, bst
        self.birth_slots = bst
        self.cb = []
        for st in sc.stages:
            sel = -np.ones_like(cpart)
            for k in range(2):
                p = cpart[:, k]
                for gi, g in enumerate(groups):
                    b = sc.birth.get(g)
                    if g in st["active"] and b is not None:
                        assert snames.index(b) < snames.index(st["name"]), (g, b, st["name"])
                        sel[:, k] = np.where((p >= 0) & (self.part_grp_np[np.maximum(p, 0)] == gi), bst.index(b), sel[:, k])
            self.cb.append(wp.array(sel, dtype=int))
        # thin layers: transverse modulus Et = E_glass * t_layer / t_glass (THIN_ET); glass cells: 0 (3-D law)
        tz = np.diff(mesh.zs)
        izs = np.tile(np.arange(len(tz)), nx * ny)
        thin = np.where(mesh.slab_of_cell > 0, THIN_ET * tz[izs] * mesh.meta["nz_glass"] / SLABS[0][1], 0.0)
        self.cthin = wp.array(thin, dtype=wp.float64)
        self.zero_field = fem.make_discrete_field(space=self.space)
        self.meta = dict(mesh=mesh.meta, degree=degree, dofs=self.dofs, cells=ncell, birth_slots=bst)

    def run(self, theta=None, grad=False, timing=None, seeds=("L", "S", "D"), final=None, keep_fields=True, dump=None):
        sc = self.sc
        th_np = sc.theta.copy() if theta is None else np.asarray(theta, float)
        tm = timing if timing is not None else {}
        for k in ("assemble_K", "residual", "factor", "solve", "adjoint_solve"):
            tm.setdefault(k, 0.0)
        t_all = time.perf_counter()
        S, P = len(sc.stages), len(sc.parts)
        th = wp.array(th_np, dtype=wp.float64, requires_grad=grad)
        tabE = wp.zeros((S, P), dtype=wp.float64, requires_grad=grad)
        tabEps = wp.zeros((S, P), dtype=wp.float64, requires_grad=grad)
        tape = wp.Tape() if grad else None
        ctx = tape if grad else _Null()
        with ctx:
            wp.launch(tables_kernel, dim=(S, P), inputs=[th, self.stage_T, self.part_E, self.part_a, self.part_TB],
                      outputs=[tabE, tabEps])
        fields_u, results, kcache = {}, {}, {}
        final = final or sc.stages[-1]["name"]
        for si, st in enumerate(sc.stages):
            name = st["name"]
            u = fem.make_discrete_field(space=self.space)
            u.dof_values.requires_grad = grad
            if st.get("analytic"):
                assert st["active"] == {"glass"}
                with ctx:
                    wp.launch(analytic_kernel, dim=self.nn, inputs=[th, PI["glass_cte"], PI[st["T"]], self.node_pos],
                              outputs=[u.dof_values])
                x = u.dof_values.numpy().reshape(-1)
                rel_res = 0.0
            else:
                act = wp.array(np.array([1 if g in st["active"] else 0 for g in self.groups], np.int32), dtype=int)
                cEk = wp.zeros((self.ncell, 2), dtype=wp.float64, requires_grad=grad)
                cEf = wp.zeros((self.ncell, 2), dtype=wp.float64, requires_grad=grad)
                ceps = wp.zeros((self.ncell, 2), dtype=wp.float64, requires_grad=grad)
                cEt = wp.zeros((self.ncell, 2), dtype=wp.float64, requires_grad=grad)
                cEtf = wp.zeros((self.ncell, 2), dtype=wp.float64, requires_grad=grad)
                with ctx:
                    wp.launch(cell_kernel, dim=(self.ncell, 2),
                              inputs=[tabE, tabEps, th, si, act, self.cpart, self.cfac, self.part_grp, PI["cov"], self.covf,
                                      self.cthin, PI["glass_E"]],
                              outputs=[cEk, cEf, ceps, cEt, cEtf])
                if dump is not None:
                    dump[name] = dict(cEk=cEk.numpy().copy(), cEf=cEf.numpy().copy(), ceps=ceps.numpy().copy(),
                                      cEt=cEt.numpy().copy(), cEtf=cEtf.numpy().copy(), cb=self.cb[si].numpy().copy())
                key = frozenset(st["active"])
                if key not in kcache:
                    if not grad:
                        kcache.clear()   # forward only: keep one factorisation (stages sharing K are consecutive)
                    t0 = time.perf_counter()
                    K = fem.integrate(k_form, quadrature=self.quad, fields={"u": self.trial, "v": self.test},
                                      values=dict(cEk=cEk, cnu=self.cnu, cEt=cEt), output_dtype=wp.float64)
                    Kf = bsr_to_scipy(K)[self.free][:, self.free].tocsc()
                    wp.synchronize(); tm["assemble_K"] += time.perf_counter() - t0
                    t0 = time.perf_counter()
                    lu = ScaledLU(Kf)
                    tm["factor"] += time.perf_counter() - t0
                    kcache[key] = (Kf, lu)
                Kf, lu = kcache[key]
                bf = [fields_u[b] if b in fields_u else self.zero_field for b in self.birth_slots]
                bf += [self.zero_field] * (NB - len(bf))
                rhs = wp.zeros(self.nn, dtype=wp.vec3d, requires_grad=grad)
                t0 = time.perf_counter()
                n_launch = len(tape.launches) if grad else 0
                flds = {"u": u, "v": self.test}
                flds.update({f"b{i}": bf[i] for i in range(NB)})
                with ctx:
                    fem.integrate(r_form, quadrature=self.quad, fields=flds,
                                  values=dict(cEk=cEk, cEf=cEf, cnu=self.cnu, ceps=ceps, cb=self.cb[si], cEt=cEt, cEtf=cEtf),
                                  output=rhs)
                if grad:
                    snapshot_struct_args(tape, n_launch)
                wp.synchronize(); tm["residual"] += time.perf_counter() - t0
                t0 = time.perf_counter()
                f = rhs.numpy().reshape(-1)
                x = np.zeros(self.dofs)
                x[self.free] = lu.solve(f[self.free])
                u.dof_values.assign(wp.array(x.reshape(-1, 3), dtype=wp.vec3d))
                tm["solve"] += time.perf_counter() - t0
                rel_res = float(np.linalg.norm(Kf @ x[self.free] - f[self.free]) / max(np.linalg.norm(f[self.free]), 1e-300))
                if grad:
                    def adjoint(u=u, rhs=rhs, lu=lu, name=name):
                        t1 = time.perf_counter()
                        gu = u.dof_values.grad.numpy().reshape(-1)
                        lam = np.zeros(self.dofs)
                        lam[self.free] = lu.solve(gu[self.free], trans="T")
                        rhs.grad.assign(wp.array(lam.reshape(-1, 3), dtype=wp.vec3d))
                        u.dof_values.grad.zero_()
                        tm["adjoint_solve"] += time.perf_counter() - t1
                    tape.record_func(adjoint, arrays=(rhs, u.dof_values))
            uz = x[2::3]
            wb = (uz[self.bottom_vtx] - uz[self.centre]) * 1e3
            results[name] = dict(L=float((uz[self.nL] - uz[self.centre]) * 1e3), S=float((uz[self.nS] - uz[self.centre]) * 1e3),
                                 D=float((uz[self.nD] - uz[self.centre]) * 1e3), ptp=float(np.ptp(wb)),
                                 maxabs=float(np.abs(wb).max()), argmax_xy=self.nodes[self.bottom_vtx[np.argmax(np.abs(wb))], :2].tolist(),
                                 rel_residual=rel_res)
            fields_u[name] = u
        out = dict(scenario=sc.name, stages=results, meta=self.meta, theta=th_np.tolist(),
                   steps={k: results[v] for k, v in sc.steps.items()})
        if keep_fields:
            out["u"] = {k: v.dof_values.numpy().copy() for k, v in fields_u.items()}
        if grad:
            W = wp.zeros(3, dtype=wp.float64, requires_grad=True)
            with tape:
                wp.launch(w_kernel, dim=1, inputs=[fields_u[final].dof_values, self.centre, self.nL, self.nS, self.nD], outputs=[W])
            Wn = W.numpy()
            for j, nm in enumerate(("L", "S", "D")):
                assert abs(Wn[j] - results[final][nm]) < 1e-9 * max(1.0, abs(Wn[j]))
            out["grad"] = {}
            t0 = time.perf_counter()
            for j, nm in enumerate(("L", "S", "D")):
                if nm not in seeds:
                    continue
                seed = np.zeros(3); seed[j] = 1.0
                tape.backward(grads={W: wp.array(seed, dtype=wp.float64)})
                wp.synchronize()
                out["grad"][nm] = th.grad.numpy().copy()
                tape.zero()
            tm["backward_total"] = time.perf_counter() - t0
        tm["total"] = time.perf_counter() - t_all
        out["timings"] = tm
        return out
