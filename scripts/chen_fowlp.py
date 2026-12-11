"""Chen et al. 2022 multi-die RDL-first FOWLP wafer: staged quarter-wafer model in warp.fem, elastic and
viscoelastic (Prony + WLF, recursive update).

Paper: C. Chen, M. Su, R. Ma, Y. Zhou, J. Li, L. Cao, "Investigation of Warpage for Multi-Die Fan-Out
Wafer-Level Packaging Process", Materials 15(5):1683 (2022), doi:10.3390/ma15051683, CC BY 4.0.
Public paper only; no company data. Every input is read from the paper (table / figure named next to it)
or marked "assumed".

Model (see results/05-chen2022-fowlp.md):
  - quarter wafer R = 150 mm, mapped O-grid of Q2 hexahedra in x-y (inner square + two curved blocks);
  - element rows in z: carrier 1 (Si) | films (SiO2, RDL1, PI1, RDL2, PI2) | mould 0-250 um | mould 250-500 um;
    each element integrates its sub-layers exactly with its own Gauss points (fem.ExplicitQuadrature,
    per-cell points), so a 3-um film and a 250-um mould slab share the same element row structure;
  - the dies, the bump/underfill layers and the EMC are homogenised per sub-slab (iso-strain, Voigt) over
    the area of each element that lies inside the package map of Fig. 7; a resolved-die patch model checks
    this homogenisation (scripts/chen_patch_check.py);
  - every constituent is a "part" with a group (birth / removal) and a material; sigma_g = C_g : (eps(u) -
    eps(u_birth,g) - eps_th,g(T_birth,g -> T)), unborn / removed parts at 1e-6 of their stiffness and no load
    (pattern of scripts/hu_foplp.py, scripts/cheng_warp.py);
  - thin film row: plane-stress in-plane law with a decoupled transverse modulus E_t = E_Si t_row / t_carrier
    (results/04: the fix for the fp64 conditioning of micrometre films); mould rows: plane-stress in-plane
    law with the material's own transverse moduli; carrier: 3-D isotropic Hooke;
  - viscoelastic EMC and PI: generalised Maxwell (Prony, Tables 4 and 6) with WLF shift (Fig. 5a, Eq. 10),
    tensile relaxation applied to the whole plane-stress in-plane tensor (constant Poisson ratio, assumed),
    recursive update exact for strain linear in reduced time over a step (Taylor et al. 1970); the
    transverse terms stay elastic (they carry no load in a plate).

Coordinates: x, y in the wafer plane, centre at x = y = 0; z = 0 is the outer face of carrier 1, films and
mould above it. Units: mm, MPa, deg C, s. The paper's sign ("carrier 1 is at top and crying face is
positive") is W = w(edge) - w(centre) in these coordinates (the films side shrinks more -> bowl that opens
towards +z here, a dome when carrier 1 is on top).
"""
from __future__ import annotations

import math
import time
from dataclasses import dataclass, field

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
import warp as wp
import warp.fem as fem

from cheng_warp import bsr_to_scipy, init_warp  # noqa: F401

# ------------------------------------------------------------------ inputs read from the paper

R_WAFER = 150.0                     # 12-inch wafer, sec. 2.2
T_ROOM = 25.0                       # "cooled to 25 C", sec. 3.3
PKG = 12.0                          # package 12 x 12 mm, sec. 2.1
# Table 1: die size (mm), thickness (um), bump diameter (um), bump height (um)
DIES = [dict(sx=4.0, sy=8.0, t=0.250, bump_d=0.150, bump_h=0.075),
        dict(sx=4.0, sy=4.0, t=0.350, bump_d=0.020, bump_h=0.025),
        dict(sx=2.0, sy=2.0, t=0.200, bump_d=0.060, bump_h=0.047)]
# Fig. 1b placement inside the package (x from the left, y from the bottom), mm. The vertical labels of
# Fig. 1b do not close (2 + 4 + 0.5 + 2 + 1.5 = 10, not 12): assumed die 2 top margin 4 (keeps the 0.5 gap
# and the 1.5 bottom margin; the drawing itself shows about 3.3). Only the visuals and the resolved patch
# use positions; the homogenised wafer uses area fractions only.
DIE_POS = [(1.375, 2.0), (6.625, 4.0), (7.625, 1.5)]
# Table 2 (um): PI1 5, PI2 7, PI3 8, RDL1 2, RDL2 4, RDL3 5, SiO2 3. Carrier 1: Si 0.775 mm (sec. 3.3).
T_C1 = 0.775
T_SIO2, T_RDL1, T_PI1, T_RDL2, T_PI2 = 3e-3, 2e-3, 5e-3, 4e-3, 7e-3
MOULD_H, GRIND_H = 0.500, 0.250     # "molded with a thickness of 500 um; then ... ground to 250 um", sec. 2.2
# Table 7: CTE (ppm/C), E (GPa), nu ; Table 8 equivalent bump + underfill layers (die 1/2/3)
MAT0 = dict(
    si=dict(E=131e3, nu=0.28, a=2.8e-6),
    cu=dict(E=125e3, nu=0.34, a=17e-6),
    sio2=dict(E=73e3, nu=0.30, a=0.5e-6),
    pi=dict(E=2.5e3, nu=0.30, a=54e-6),
    emc=dict(E=19e3, nu=0.26, a=7e-6, a2=22e-6, Tg=143.0),     # Tg: sec. 3.2 (tan delta peak, 1 Hz)
    uf1=dict(E=7.683e3, nu=0.365, a=45.109e-6, Ez=10.892e3, Gz=2.953e3),
    uf2=dict(E=7.897e3, nu=0.373, a=45.220e-6, Ez=12.145e3, Gz=3.035e3),
    uf3=dict(E=7.976e3, nu=0.376, a=45.206e-6, Ez=12.591e3, Gz=3.065e3),
    glass=dict(E=71.5e3, nu=0.22, a=8.4e-6),                   # carrier 2 glass, sec. 4.3
)
MATS = list(MAT0)
MID = {m: i for i, m in enumerate(MATS)}
# Table 4: EMC Prony series (GPa, s), E_inf 1.1 GPa, master curve at 140 C (Fig. 5b)
EMC_EI = np.array([0.14485, 0.20816, 0.23859, 0.23046, 0.46783, 0.42749, 1.11779, 1.91552, 2.49683, 2.63466,
                   2.19706, 1.59056, 1.08914, 0.71367, 0.52184, 0.39181, 0.35507, 0.27711, 0.33030, 0.21223,
                   0.20900, 0.21489, 0.09099, 0.20694, 0.55236]) * 1e3
EMC_TAU = np.array([1e10, 1e9, 1e6, 1e5, 1e4, 1e3, 1e2, 1e1, 1e0, 1e-1, 1e-2, 1e-3, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8,
                    1e-9, 1e-10, 1e-11, 1e-12, 1e-13, 1e-14, 1e-15, 1e-16])   # printed as is (no 1e8, 1e7)
EMC_EINF = 1.1e3
EMC_WLF = dict(C1=-2.45104e7, C2=-1.87386e8, Tref=140.0)      # Fig. 5a
# Table 6: PI Prony series (MPa, s), E_inf 700 MPa, master curve at 195 C (Fig. 6); Eq. (10)
PI_EI = np.array([155.96, 215.04, 206.44, 205.31, 197.89, 131.96, 109.97, 96.73, 93.61, 70.66, 89.02, 60.97,
                  65.46, 87.40, 87.26, 77.26])
PI_TAU = 10.0 ** np.arange(2, -14, -1)
PI_EINF = 700.0
PI_WLF = dict(C1=-1.23765e15, C2=-1.75325e16, Tref=195.0)     # log aT = -C1 (T-Tr)/(C2+T-Tr), Eq. (10)
# Measured warpage (mm), "carrier 1 is at top and crying face is positive": Fig. 11, sec. 3.3, sec. 4.1
MEAS = dict(step1=0.160, step2=0.887, step3=0.620)
# The paper's own simulations (mm): elastic PI step 0.175, elastic molding 2.247 (sec. 3.3); viscoelastic
# 0.172 / 1.473 / 1.022 (Fig. 11, sec. 4.1); EMC_2 1.679, EMC_3 2.359 (Fig. 12a); mould thickness 400 / 450 /
# 500 / 550 / 700 um -> 1.289 / 1.385 / 1.473 / 1.553 / 1.749 (Fig. 12b).
PAPER_SIM = dict(elastic=dict(step1=0.175, step2=2.247), visco=dict(step1=0.172, step2=1.473, step3=1.022),
                 emc2=1.679, emc3=2.359, mould_t=dict(t_um=[400, 450, 500, 550, 700], W=[1.289, 1.385, 1.473, 1.553, 1.749]))
# Wafer map, read from Fig. 7: packages per row of the quarter, from y = 0 up: 11 11 11 11 10 10 9 8 7 6 4
# (98 per quarter). Reproduced by "package included if its outer corner lies within r <= 142 mm" (any
# value in [140.5, 144.5) gives the same map).
R_INC = 142.0
UNBORN = 1e-6
NB = 4            # birth-field slots
KC = 4            # constituents per quadrature point

E0_EMC = EMC_EINF + EMC_EI.sum()
E0_PI = PI_EINF + PI_EI.sum()


def log_aT(T, wlf, shift=0.0, slope=1.0):
    """WLF as printed: log10 aT = -C1 (T - Tr) / (C2 + T - Tr); 'slope' scales it, 'shift' adds decades."""
    d = np.asarray(T, float) - wlf["Tref"]
    return slope * (-wlf["C1"] * d / (wlf["C2"] + d)) + shift


# ------------------------------------------------------------------ parameters (named, for sensitivities)

@dataclass
class Params:
    a_emc1: float = 7e-6          # EMC CTE below Tg (Table 7)
    a_emc2: float = 22e-6         # above Tg
    Tg_emc: float = 143.0
    E_emc: float = 19e3           # elastic EMC (Table 7)
    die_t_scale: float = 1.0      # scales the three die thicknesses (Table 1)
    mould_h: float = MOULD_H
    grind_h: float = GRIND_H
    f_cu: float = 0.30            # RDL Cu area fraction (assumed; not given)
    films: str = "stacked"        # "stacked": PI1 5 / RDL2 4 / PI2 7 (19 um); "embedded": RDL2 inside PI2 (15 um)
    with_sio2: bool = True
    with_cu: bool = True
    emc_shift: float = 0.0        # decades added to log aT of the EMC (equivalent to scaling all tau_i)
    emc_slope: float = 1.0        # scale on the EMC WLF log aT
    emc_Escale: float = 1.0       # scale on all EMC Prony moduli (E_inf and E_i)
    pi_shift: float = 0.0
    pi_slope: float = 1.0
    carrier2: str | None = None   # "si" or "glass" for the debond scenario
    t_c2: float = 0.800
    a_glass: float = 8.4e-6
    nu_override: float | None = None   # closed-form check only: every Poisson ratio set to this value


def materials(p: Params):
    M = {k: dict(v) for k, v in MAT0.items()}
    M["emc"].update(E=p.E_emc, a=p.a_emc1, a2=p.a_emc2, Tg=p.Tg_emc)
    M["glass"].update(a=p.a_glass)
    for k, v in M.items():
        if p.nu_override is not None:
            v["nu"] = p.nu_override
            v.pop("Gz", None)
        v.setdefault("Ez", v["E"])
        v.setdefault("Gz", v["E"] / (2 * (1 + v["nu"])))
    return M


def eps_th(m, M, T, Tb):
    """Free thermal strain of material m from Tb to T (instantaneous CTE integrated; EMC switches at Tg)."""
    d = M[m]
    if m != "emc":
        return d["a"] * (T - Tb)

    def F(x):  # integral of alpha from 0 to x
        return d["a"] * min(x, d["Tg"]) + d["a2"] * max(x - d["Tg"], 0.0)
    return F(T) - F(Tb)


# ------------------------------------------------------------------ stack and compositions

def die_layers(p: Params):
    hb = [d["bump_h"] for d in DIES]
    td = [d["t"] * p.die_t_scale for d in DIES]
    return hb, td


def package_fractions():
    a = [d["sx"] * d["sy"] / PKG**2 for d in DIES]
    return a   # 32/144, 16/144, 4/144


def mould_sublayers(p: Params):
    """Sub-slabs of the mould (z measured from the top of the films): breakpoints at the bump heights, die
    tops, the grind plane and the mould top."""
    hb, td = die_layers(p)
    tops = [h + t for h, t in zip(hb, td)]
    zz = sorted(set([0.0, p.mould_h, p.grind_h] + [h for h in hb if h < p.mould_h] + [t for t in tops if t < p.mould_h]))
    zz = [z for z in zz if 0.0 <= z <= p.mould_h + 1e-12]
    out = []
    for z0, z1 in zip(zz[:-1], zz[1:]):
        if z1 - z0 < 1e-9:
            continue
        zm = 0.5 * (z0 + z1)
        what = []
        for j in range(3):
            what.append(f"uf{j + 1}" if zm < hb[j] else ("si" if zm < tops[j] else "emc"))
        out.append(dict(z0=z0, z1=z1, die_mat=what, group="mlow" if zm < p.grind_h else "mhigh"))
    return out


def comp_mould(sub, phi=None, coltype=None):
    """Constituents (material, fraction) of a mould sub-slab: homogenised with populated fraction phi, or a
    resolved column (coltype 0/1/2 = die 1/2/3, 3 = EMC)."""
    if coltype is not None:
        return [(sub["die_mat"][coltype] if coltype < 3 else "emc", 1.0)]
    fr = package_fractions()
    acc = {}
    for j in range(3):
        acc[sub["die_mat"][j]] = acc.get(sub["die_mat"][j], 0.0) + phi * fr[j]
    acc["emc"] = acc.get("emc", 0.0) + (1.0 - phi * sum(fr))
    return [(m, f) for m, f in acc.items() if f > 0.0]


def comp_arrays(sub, phi=None, coltype=None):
    """Vectorised comp_mould over all quads: (materials (nq, KC) int, fractions (nq, KC))."""
    if coltype is not None:
        nq = len(coltype)
        mats = -np.ones((nq, KC), np.int32); fr = np.zeros((nq, KC))
        names = np.array([MID[sub["die_mat"][j]] for j in range(3)] + [MID["emc"]])
        mats[:, 0] = names[coltype]; fr[:, 0] = 1.0
        return mats, fr
    nq = len(phi)
    fr0 = package_fractions()
    per = {}
    for j in range(3):
        per[sub["die_mat"][j]] = per.get(sub["die_mat"][j], 0.0) + phi * fr0[j]
    per["emc"] = per.get("emc", 0.0) + (1.0 - phi * sum(fr0))
    assert len(per) <= KC
    mats = -np.ones((nq, KC), np.int32); fr = np.zeros((nq, KC))
    for kk, nm in enumerate(sorted(per)):
        mats[:, kk] = MID[nm]; fr[:, kk] = per[nm]
    return mats, fr


@dataclass
class Row:
    name: str
    z0: float
    z1: float
    nel: int
    law: int            # 0: 3-D isotropic Hooke; 1: plane stress + thin transverse modulus; 2: plane stress + own transverse
    subs: list = field(default_factory=list)   # [(z0, z1, kind, payload)]


def build_stack(p: Params, scenario: str = "P", nel_c1=1, nel_mould=1):
    """Rows and sub-layers. kind: 'film' (payload: [(mat, frac, group)]) or 'mould' (payload: sub-slab)."""
    rows = []
    z = 0.0
    rows.append(Row("c1", z, T_C1, nel_c1, 0, [(z, T_C1, "film", [("si", 1.0, "c1")])]))
    z = T_C1
    subs = []
    fcu = p.f_cu if p.with_cu else 0.0
    if p.with_sio2:
        subs.append((z, z + T_SIO2 - T_RDL1, "film", [("sio2", 1.0, "ox")])); z += T_SIO2 - T_RDL1
        subs.append((z, z + T_RDL1, "film", [("sio2", 1 - fcu, "ox")] + ([("cu", fcu, "cu")] if fcu > 0 else []))); z += T_RDL1
    subs.append((z, z + T_PI1, "film", [("pi", 1.0, "pi")])); z += T_PI1
    subs.append((z, z + T_RDL2, "film", [("pi", 1 - fcu, "pi")] + ([("cu", fcu, "cu")] if fcu > 0 else []))); z += T_RDL2
    t_top = T_PI2 if p.films == "stacked" else T_PI2 - T_RDL2
    subs.append((z, z + t_top, "film", [("pi", 1.0, "pi")])); z += t_top
    rows.append(Row("films", T_C1, z, 1, 1, subs))
    zf = z
    mos = mould_sublayers(p)
    low = [s for s in mos if s["group"] == "mlow"]
    high = [s for s in mos if s["group"] == "mhigh"]
    rows.append(Row("mlow", zf, zf + p.grind_h, nel_mould, 2, [(zf + s["z0"], zf + s["z1"], "mould", s) for s in low]))
    if high:
        rows.append(Row("mhigh", zf + p.grind_h, zf + p.mould_h, nel_mould, 2,
                        [(zf + s["z0"], zf + s["z1"], "mould", s) for s in high]))
    if p.carrier2:
        zt = rows[-1].z1 if not high else zf + p.grind_h
        assert not high, "carrier-2 scenario uses a mesh without the ground-off mould (see results/05)"
        rows.append(Row("c2", zt, zt + p.t_c2, nel_c1, 0, [(zt, zt + p.t_c2, "film", [(p.carrier2, 1.0, "c2")])]))
    return rows


GROUPS = ["c1", "ox", "cu", "pi", "mlow", "mhigh", "c2"]
GID = {g: i for i, g in enumerate(GROUPS)}


# ------------------------------------------------------------------ in-plane meshes

def quarter_disk(n, R=R_WAFER, a_frac=0.55, m=None):
    """Quarter disk as an O-grid: inner square [0,a]^2 (n x n) and two curved blocks (m radial x n) between
    the square's sides and the arc. Returns vertices (V, 2) and CCW quads (Q, 4)."""
    a = a_frac * R
    if m is None:
        m = max(1, int(round(n * (R - a) / (0.5 * (a + R * math.pi / 4)))))
    pts, quads = [], []
    index = {}

    def vid(x, y):
        k = (round(x, 9), round(y, 9))
        if k not in index:
            index[k] = len(pts); pts.append((x, y))
        return index[k]

    def block(P):  # P[i][j] -> vertex id, quads (i, j)(i+1, j)(i+1, j+1)(i, j+1)
        ni, nj = len(P) - 1, len(P[0]) - 1
        for i in range(ni):
            for j in range(nj):
                quads.append((P[i][j], P[i + 1][j], P[i + 1][j + 1], P[i][j + 1]))
    A = [[vid(a * i / n, a * j / n) for j in range(n + 1)] for i in range(n + 1)]
    block(A)
    B, C = [], []
    for i in range(m + 1):
        t = i / m
        rowB, rowC = [], []
        for j in range(n + 1):
            s = j / n
            P = np.array([a, a * s]); Q = R * np.array([math.cos(math.pi / 4 * s), math.sin(math.pi / 4 * s)])
            x, y = (1 - t) * P + t * Q
            if i == m:  # exactly on the circle
                x, y = Q
            rowB.append(vid(x, y))
        B.append(rowB)
    block(B)
    # block C: i along the top edge (x), j radial (y)
    for i in range(n + 1):
        s = i / n
        col = []
        for j in range(m + 1):
            t = j / m
            P = np.array([a * s, a]); Q = R * np.array([math.sin(math.pi / 4 * s), math.cos(math.pi / 4 * s)])
            x, y = (1 - t) * P + t * Q
            if j == m:
                x, y = Q
            col.append(vid(x, y))
        C.append(col)
    block(C)
    V = np.array(pts); Q = np.array(quads, dtype=np.int64)
    return V, Q, dict(kind="quarter_disk", n=n, m=m, a=a, R=R)


def rect_grid(xb, yb):
    xs, ys = np.asarray(xb, float), np.asarray(yb, float)
    X, Y = np.meshgrid(xs, ys, indexing="ij")
    V = np.stack([X.ravel(), Y.ravel()], 1)
    ny = len(ys)
    Q = []
    for i in range(len(xs) - 1):
        for j in range(ny - 1):
            Q.append((i * ny + j, (i + 1) * ny + j, (i + 1) * ny + j + 1, i * ny + j + 1))
    return V, np.array(Q, dtype=np.int64), dict(kind="rect")


def graded(breaks, h):
    pts = [np.array([breaks[0]])]
    for a, b in zip(breaks[:-1], breaks[1:]):
        k = max(1, int(math.ceil((b - a) / h - 1e-9)))
        pts.append(np.linspace(a, b, k + 1)[1:])
    return np.concatenate(pts)


def populated_fraction(V, Q, nsub=8, r_inc=R_INC):
    """Fraction of each quad's area inside the package map (98 packages per quarter, Fig. 7)."""
    g = (np.arange(nsub) + 0.5) / nsub
    U, W = np.meshgrid(g, g, indexing="ij"); U = U.ravel(); W = W.ravel()
    P = V[Q]  # (nq, 4, 2)
    N = np.stack([(1 - U) * (1 - W), U * (1 - W), U * W, (1 - U) * W], 1)  # bilinear map
    xy = np.einsum("sk,qkd->qsd", N, P)
    # area weights: |det J| at the sample points
    dNu = np.stack([-(1 - W), (1 - W), W, -W], 1); dNw = np.stack([-(1 - U), -U, U, (1 - U)], 1)
    Ju = np.einsum("sk,qkd->qsd", dNu, P); Jw = np.einsum("sk,qkd->qsd", dNw, P)
    det = np.abs(Ju[..., 0] * Jw[..., 1] - Ju[..., 1] * Jw[..., 0])
    i = np.floor(xy[..., 0] / PKG); j = np.floor(xy[..., 1] / PKG)
    inside = np.hypot(PKG * (i + 1), PKG * (j + 1)) <= r_inc
    return (det * inside).sum(1) / det.sum(1)


def package_list(r_inc=R_INC):
    out = []
    for i in range(20):
        for j in range(20):
            if math.hypot(PKG * (i + 1), PKG * (j + 1)) <= r_inc:
                out.append((i, j))
    return out


def die_column_type(x, y):
    """Resolved layout: 0/1/2 = die 1/2/3 column, 3 = EMC; package origin at multiples of PKG."""
    lx, ly = np.mod(x, PKG), np.mod(y, PKG)
    t = np.full(np.shape(x), 3)
    for j, (d, (x0, y0)) in enumerate(zip(DIES, DIE_POS)):
        inside = (lx > x0) & (lx < x0 + d["sx"]) & (ly > y0) & (ly < y0 + d["sy"])
        t = np.where(inside, j, t)
    return t


def die_breaks():
    xb, yb = {0.0, PKG}, {0.0, PKG}
    for d, (x0, y0) in zip(DIES, DIE_POS):
        xb |= {x0, x0 + d["sx"]}; yb |= {y0, y0 + d["sy"]}
    return sorted(xb), sorted(yb)


# ------------------------------------------------------------------ warp: material law and integrands

@wp.func
def hooke3(E: wp.float64, nu: wp.float64, e: wp.mat33d):
    one = wp.float64(1.0)
    two = wp.float64(2.0)
    lam = E * nu / ((one + nu) * (one - two * nu))
    mu = E / (two * (one + nu))
    return two * mu * e + lam * wp.trace(e) * wp.identity(n=3, dtype=wp.float64)


@wp.func
def law(kind: int, E: wp.float64, nu: wp.float64, Ez: wp.float64, Gz: wp.float64, inpl: wp.float64,
        trans: wp.float64, e: wp.mat33d):
    # kind 0: 3-D isotropic Hooke (scaled by inpl). Else plane stress in x-y (sigma_zz condensed out, the
    # exact law of a thin layer) scaled by inpl, plus decoupled transverse terms scaled by trans.
    if kind == 0:
        return inpl * hooke3(E, nu, e)
    one = wp.float64(1.0)
    two = wp.float64(2.0)
    c = inpl * E / (one - nu * nu)
    sxx = c * (e[0, 0] + nu * e[1, 1])
    syy = c * (e[1, 1] + nu * e[0, 0])
    sxy = c * (one - nu) * e[0, 1]
    sxz = trans * two * Gz * e[0, 2]
    syz = trans * two * Gz * e[1, 2]
    szz = trans * Ez * e[2, 2]
    return wp.mat33d(sxx, sxy, sxz, sxy, syy, syz, sxz, syz, szz)


@wp.func
def mat_params(m: int, c: int, claw: wp.array(dtype=int), cEt: wp.array(dtype=wp.float64),
               mE: wp.array(dtype=wp.float64), mEz: wp.array(dtype=wp.float64), mGz: wp.array(dtype=wp.float64)):
    Ez = mEz[m]
    Gz = mGz[m]
    if claw[c] == 1:
        Ez = cEt[c]
        Gz = cEt[c] * wp.float64(0.5)
    return wp.vec2d(Ez, Gz)


@fem.integrand
def k_form(s: fem.Sample, domain: fem.Domain, u: fem.Field, v: fem.Field,
           qmat: wp.array2d(dtype=int), qfrac: wp.array2d(dtype=wp.float64), qgrp: wp.array2d(dtype=int),
           gact: wp.array(dtype=int), mE: wp.array(dtype=wp.float64), mnu: wp.array(dtype=wp.float64),
           mEz: wp.array(dtype=wp.float64), mGz: wp.array(dtype=wp.float64), mve: wp.array(dtype=int),
           part: int, claw: wp.array(dtype=int), cEt: wp.array(dtype=wp.float64)):
    # part 0: every elastic material in full + the transverse terms of the viscoelastic ones;
    # part m > 0: the in-plane terms of viscoelastic material id (m - 1) at its reference modulus E0.
    c = s.element_index
    q = s.qp_index
    eu = fem.D(u, s)
    sig = wp.mat33d(wp.float64(0.0))
    for k in range(4):
        m = qmat[q, k]
        if m >= 0:
            act = wp.float64(1.0)
            if gact[qgrp[q, k]] == 0:
                act = wp.float64(1.0e-6)
            ezg = mat_params(m, c, claw, cEt, mE, mEz, mGz)
            inpl = wp.float64(0.0)
            trans = wp.float64(0.0)
            if part == 0:
                trans = wp.float64(1.0)
                if mve[m] == 0:
                    inpl = wp.float64(1.0)
            else:
                if mve[m] == 1 and m == part - 1:
                    inpl = wp.float64(1.0)
            sig = sig + qfrac[q, k] * act * law(claw[c], mE[m], mnu[m], ezg[0], ezg[1], inpl, trans, eu)
    return wp.ddot(sig, fem.D(v, s))


@fem.integrand
def r_form(s: fem.Sample, domain: fem.Domain, v: fem.Field, b0: fem.Field, b1: fem.Field, b2: fem.Field,
           b3: fem.Field, qmat: wp.array2d(dtype=int), qfrac: wp.array2d(dtype=wp.float64),
           qgrp: wp.array2d(dtype=int), gact: wp.array(dtype=int), gslot: wp.array(dtype=int),
           eth: wp.array2d(dtype=wp.float64), mE: wp.array(dtype=wp.float64), mnu: wp.array(dtype=wp.float64),
           mEz: wp.array(dtype=wp.float64), mGz: wp.array(dtype=wp.float64), mve: wp.array(dtype=int),
           mr: wp.array(dtype=wp.float64), hist: wp.array(dtype=wp.vec3d), claw: wp.array(dtype=int),
           cEt: wp.array(dtype=wp.float64)):
    # load: sum over active parts of C_alg : (eps(u_birth) + eps_th I) - sigma_hist (viscoelastic in-plane)
    c = s.element_index
    q = s.qp_index
    I = wp.identity(n=3, dtype=wp.float64)
    sig = wp.mat33d(wp.float64(0.0))
    for k in range(4):
        m = qmat[q, k]
        if m >= 0:
            g = qgrp[q, k]
            if gact[g] == 1:
                sl = gslot[g]
                eb = wp.mat33d(wp.float64(0.0))
                if sl == 0:
                    eb = fem.D(b0, s)
                elif sl == 1:
                    eb = fem.D(b1, s)
                elif sl == 2:
                    eb = fem.D(b2, s)
                elif sl == 3:
                    eb = fem.D(b3, s)
                ezg = mat_params(m, c, claw, cEt, mE, mEz, mGz)
                inpl = wp.float64(1.0)
                if mve[m] == 1:
                    inpl = mr[m]
                ld = eb + eth[m, g] * I
                sig = sig + qfrac[q, k] * law(claw[c], mE[m], mnu[m], ezg[0], ezg[1], inpl, wp.float64(1.0), ld)
                if mve[m] == 1:
                    h = hist[q]
                    sig = sig - qfrac[q, k] * wp.mat33d(h[0], h[2], wp.float64(0.0), h[2], h[1], wp.float64(0.0),
                                                         wp.float64(0.0), wp.float64(0.0), wp.float64(0.0))
    return wp.ddot(sig, fem.D(v, s))


@fem.integrand
def ve_strain(s: fem.Sample, domain: fem.Domain, u: fem.Field, b0: fem.Field, b1: fem.Field, b2: fem.Field,
              b3: fem.Field, qmat: wp.array2d(dtype=int), qgrp: wp.array2d(dtype=int), gslot: wp.array(dtype=int),
              eth: wp.array2d(dtype=wp.float64), mve: wp.array(dtype=int)):
    # in-plane mechanical strain (xx, yy, xy) of the viscoelastic part at this point (zero if none)
    q = s.qp_index
    out = wp.vec3d(wp.float64(0.0))
    for k in range(4):
        m = qmat[q, k]
        if m >= 0:
            if mve[m] == 1:
                g = qgrp[q, k]
                sl = gslot[g]
                e = fem.D(u, s)
                if sl == 0:
                    e = e - fem.D(b0, s)
                elif sl == 1:
                    e = e - fem.D(b1, s)
                elif sl == 2:
                    e = e - fem.D(b2, s)
                elif sl == 3:
                    e = e - fem.D(b3, s)
                out = wp.vec3d(e[0, 0] - eth[m, g], e[1, 1] - eth[m, g], e[0, 1])
    return out


@fem.integrand
def strain_at(s: fem.Sample, domain: fem.Domain, u: fem.Field):
    return fem.D(u, s)


# ------------------------------------------------------------------ viscoelastic material data

@dataclass
class VEMat:
    name: str
    E0: float
    Einf: float
    Ei: np.ndarray
    tau: np.ndarray
    wlf: dict
    nu: float
    shift: float = 0.0
    slope: float = 1.0

    def dxi(self, t0, t1, T0, T1, ng=8):
        """Reduced-time increment int dt / aT(T(t)) over a step with T linear in t (Gauss-Legendre in
        log space is not needed: aT is smooth over a step; 8-point Gauss, exact enough, see verification)."""
        if t1 <= t0:
            return 0.0
        x, w = np.polynomial.legendre.leggauss(ng)
        tt = 0.5 * (t1 - t0) * x + 0.5 * (t1 + t0)
        TT = T0 + (T1 - T0) * (tt - t0) / (t1 - t0)
        la = log_aT(TT, self.wlf, self.shift, self.slope)
        return float(0.5 * (t1 - t0) * np.sum(w * 10.0 ** (-la)))

    def step_coeffs(self, dxi):
        x = dxi / self.tau
        dec = np.exp(-x)
        g = np.where(x > 1e-8, -np.expm1(-x) / np.maximum(x, 1e-300), 1.0 - 0.5 * x)
        r = (self.Einf + np.sum(self.Ei * g)) / self.E0
        return dec, g, r

    def relax(self, xi):
        return self.Einf + np.sum(self.Ei[None, :] * np.exp(-np.asarray(xi, float)[:, None] / self.tau[None, :]), 1)


def ve_materials(p: Params, M):
    emc = VEMat("emc", E0=p.emc_Escale * E0_EMC, Einf=p.emc_Escale * EMC_EINF, Ei=p.emc_Escale * EMC_EI,
                tau=EMC_TAU.copy(), wlf=EMC_WLF, nu=M["emc"]["nu"], shift=p.emc_shift, slope=p.emc_slope)
    pi = VEMat("pi", E0=E0_PI, Einf=PI_EINF, Ei=PI_EI.copy(), tau=PI_TAU.copy(), wlf=PI_WLF, nu=M["pi"]["nu"],
               shift=p.pi_shift, slope=p.pi_slope)
    return dict(emc=emc, pi=pi)


def c0_apply(E0, nu, e):
    """Plane-stress C0 applied to (xx, yy, xy) tensor strains -> (sxx, syy, sxy)."""
    c = E0 / (1 - nu * nu)
    return np.stack([c * (e[..., 0] + nu * e[..., 1]), c * (e[..., 1] + nu * e[..., 0]), c * (1 - nu) * e[..., 2]], -1)


# ------------------------------------------------------------------ the model

class ScaledLU:
    def __init__(self, K):
        self.lu = spla.splu(K, permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.0, options=dict(SymmetricMode=True))

    def solve(self, b):
        return self.lu.solve(b)


class Model:
    """Mesh, space, layered quadrature and per-point constituents for one geometry and parameter set."""

    def __init__(self, V2, Q2, rows, comp_cols, p: Params, ve: dict | None, fixed_fn, degree=2, nz_gauss=2,
                 nz_gauss_c=3, meta=None):
        t_all = time.perf_counter()
        self.p, self.rows, self.ve = p, rows, ve or {}
        self.M = M = materials(p)
        # z element boundaries
        zb, row_of_el = [rows[0].z0], []
        for ri, r in enumerate(rows):
            for k in range(r.nel):
                zb.append(r.z0 + (r.z1 - r.z0) * (k + 1) / r.nel); row_of_el.append(ri)
        zb = np.array(zb); nzel = len(row_of_el); nzv = nzel + 1
        nv2 = len(V2)
        pos = np.zeros((nv2 * nzv, 3))
        pos[:, 0] = np.repeat(V2[:, 0], nzv); pos[:, 1] = np.repeat(V2[:, 1], nzv); pos[:, 2] = np.tile(zb, nv2)
        hexes = []
        for qd in Q2:
            for k in range(nzel):
                b = [v * nzv + k for v in qd]
                hexes.append(b + [x + 1 for x in b])
        hexes = np.array(hexes, dtype=np.int32)
        self.ncell = len(hexes); self.nzel = nzel; self.nq2 = len(Q2)
        rect = meta is not None and meta.get("kind") == "rect"
        self.geo = fem.Hexmesh(hex_vertex_indices=wp.array(hexes, dtype=int), positions=wp.array(pos, dtype=wp.vec3d),
                               assume_parallelepiped_cells=rect)
        self.space = fem.make_polynomial_space(self.geo, degree=degree, dtype=wp.vec3d)
        self.domain = fem.Cells(geometry=self.geo)
        # ---- layered quadrature, per cell
        gx, gw = np.polynomial.legendre.leggauss(3); gx = 0.5 * (gx + 1); gw = 0.5 * gw
        pieces_el = []
        for k in range(nzel):
            r = rows[row_of_el[k]]
            z0, z1 = zb[k], zb[k + 1]
            pcs = []
            for si, (a, b, kind, payload) in enumerate(r.subs):
                lo, hi = max(a, z0), min(b, z1)
                if hi - lo > 1e-12:
                    pcs.append((lo, hi, si))
            pieces_el.append(pcs)
        ngz = [nz_gauss_c if rows[row_of_el[k]].law == 0 else nz_gauss for k in range(nzel)]
        zx = {n_: np.polynomial.legendre.leggauss(n_) for n_ in set(ngz)}
        nzpts = max(len(pc) * ngz[k] for k, pc in enumerate(pieces_el))
        npts = 9 * nzpts
        self.npts = npts
        refpts = np.zeros((nzel, npts, 3)); refw = np.zeros((nzel, npts)); piece_of = -np.ones((nzel, npts), np.int64)
        for k in range(nzel):
            z0, z1 = zb[k], zb[k + 1]
            col = 0
            zxk, zwk = zx[ngz[k]]
            for pi_, (lo, hi, si) in enumerate(pieces_el[k]):
                for xz, wz in zip(zxk, zwk):
                    zeta = ((0.5 * (xz + 1) * (hi - lo) + lo) - z0) / (z1 - z0)
                    wzeta = 0.5 * wz * (hi - lo) / (z1 - z0)
                    for i in range(3):
                        for j in range(3):
                            refpts[k, col] = (gx[i], gx[j], zeta); refw[k, col] = gw[i] * gw[j] * wzeta
                            piece_of[k, col] = pi_; col += 1
        kz = np.tile(np.arange(nzel), len(Q2))
        P = refpts[kz]; Wq = refw[kz]
        assert np.allclose(Wq.sum(1), 1.0)
        self.quad = fem.ExplicitQuadrature(self.domain, points=wp.array(P, dtype=wp.vec3d), weights=wp.array(Wq, dtype=wp.float64))
        nqp = self.ncell * npts
        self.nqp = nqp
        # ---- constituents per point
        qmat = -np.ones((nqp, KC), np.int32); qfrac = np.zeros((nqp, KC)); qgrp = np.zeros((nqp, KC), np.int32)
        qcell = np.repeat(np.arange(self.ncell), npts)
        qk = np.repeat(kz, npts)
        qpiece = piece_of[kz].ravel()
        qquad = qcell // nzel
        for k in range(nzel):
            r = rows[row_of_el[k]]
            for pi_, (lo, hi, si) in enumerate(pieces_el[k]):
                a, b, kind, payload = r.subs[si]
                sel = np.flatnonzero((qk == k) & (qpiece == pi_))
                if kind == "film":
                    for kk, (mname, f, g) in enumerate(payload):
                        qmat[sel, kk] = MID[mname]; qfrac[sel, kk] = f; qgrp[sel, kk] = GID[g]
                else:
                    mats, fracs = comp_cols(payload)          # (n_quads, KC) each
                    cols = qquad[sel]
                    qmat[sel] = mats[cols]; qfrac[sel] = fracs[cols]
                    qgrp[sel] = np.where(mats[cols] >= 0, GID[payload["group"]], 0)
        self.qmat_np, self.qfrac_np, self.qgrp_np = qmat, qfrac, qgrp
        self.qw_np = Wq.ravel()
        self.qmat = wp.array(qmat, dtype=int); self.qfrac = wp.array(qfrac, dtype=wp.float64); self.qgrp = wp.array(qgrp, dtype=int)
        # ---- per cell law and thin transverse modulus
        claw = np.array([rows[row_of_el[k]].law for k in kz], np.int32)
        cEt = np.array([M["si"]["E"] * (zb[k + 1] - zb[k]) / T_C1 if rows[row_of_el[k]].law == 1 else 0.0 for k in kz])
        self.claw = wp.array(claw, dtype=int); self.cEt = wp.array(cEt, dtype=wp.float64)
        # ---- material tables
        self.mE_np = np.array([M[m]["E"] for m in MATS]); self.mnu_np = np.array([M[m]["nu"] for m in MATS])
        mEz = np.array([M[m]["Ez"] for m in MATS]); mGz = np.array([M[m]["Gz"] for m in MATS])
        self.mve_np = np.zeros(len(MATS), np.int32)
        for name, vm in self.ve.items():
            self.mve_np[MID[name]] = 1
            self.mE_np[MID[name]] = vm.E0
            mEz[MID[name]] = vm.E0; mGz[MID[name]] = vm.E0 / (2 * (1 + vm.nu))
        self.mE = wp.array(self.mE_np, dtype=wp.float64); self.mnu = wp.array(self.mnu_np, dtype=wp.float64)
        self.mEz = wp.array(mEz, dtype=wp.float64); self.mGz = wp.array(mGz, dtype=wp.float64)
        self.mve = wp.array(self.mve_np, dtype=int)
        # ---- dofs, boundary conditions
        self.trial = fem.make_trial(space=self.space, domain=self.domain)
        self.test = fem.make_test(space=self.space, domain=self.domain)
        nodes = self.space.node_positions().numpy()
        self.nodes = nodes; self.nn = nn = self.space.node_count(); self.dofs = 3 * nn
        fixed = fixed_fn(nodes)
        self.free = np.setdiff1d(np.arange(3 * nn), fixed)
        zm = 0.0 if meta is None else meta.get("meas_z", 0.0)
        self.bottom = np.flatnonzero(np.abs(nodes[:, 2] - zm) < 1e-9)
        self.centre = int(self.bottom[np.argmin(np.hypot(nodes[self.bottom, 0], nodes[self.bottom, 1]))])
        rr = np.hypot(nodes[self.bottom, 0], nodes[self.bottom, 1])
        self.edge = self.bottom[rr > rr.max() - 1e-6]
        self.face0 = np.flatnonzero(np.abs(nodes[:, 2]) < 1e-9)       # outer face of carrier 1 (z = 0)
        self.centre0 = int(self.face0[np.argmin(np.hypot(nodes[self.face0, 0], nodes[self.face0, 1]))])
        self.zero_field = fem.make_discrete_field(space=self.space)
        # ---- viscoelastic points (compact indices per material)
        self.ve_idx = {}
        for name in self.ve:
            mid = MID[name]
            has = ((qmat == mid).any(1)) & (self.qw_np > 0)
            self.ve_idx[name] = np.flatnonzero(has)
        self.meta = dict(meta or {}, ncell=self.ncell, nzel=nzel, npts=npts, nqp=nqp, dofs=self.dofs, nfree=len(self.free),
                         zb=zb.tolist(), rows=[(r.name, r.z0, r.z1, r.nel, len(r.subs)) for r in rows],
                         setup_s=time.perf_counter() - t_all)

    # ------------------------------------------------------------------
    def assemble(self, part, gact):
        K = fem.integrate(k_form, quadrature=self.quad, fields={"u": self.trial, "v": self.test},
                          values=dict(qmat=self.qmat, qfrac=self.qfrac, qgrp=self.qgrp, gact=gact, mE=self.mE,
                                      mnu=self.mnu, mEz=self.mEz, mGz=self.mGz, mve=self.mve, part=part,
                                      claw=self.claw, cEt=self.cEt),
                          output_dtype=wp.float64)
        return bsr_to_scipy(K)[self.free][:, self.free].tocsc()

    def w_stats(self, x):
        uz = x[2::3]
        wb = uz[self.bottom] - uz[self.centre]
        W_edge = float(np.mean(uz[self.edge] - uz[self.centre]))
        w0 = uz[self.face0] - uz[self.centre0]
        return dict(W=W_edge, ptp=float(np.ptp(wb)), wmax=float(wb.max()), wmin=float(wb.min()),
                    ptp_z0=float(np.ptp(w0)), W_z0_max=float(w0.max()), W_z0_min=float(w0.min()),
                    W_edge_min=float((uz[self.edge] - uz[self.centre]).min()), W_edge_max=float((uz[self.edge] - uz[self.centre]).max()))


# ------------------------------------------------------------------ process (events) and the time integration

@dataclass
class Event:
    kind: str                 # 'birth', 'remove', 'ramp', 'record'
    groups: tuple = ()
    T: float = 0.0
    dt: float = 0.0
    n: int = 1
    name: str = ""


def history_P(ve=True, n_cool=60, n_heat=6, pi_T=120.0, emc_T=125.0, t_cool=3 * 3600.0, t_heat=600.0,
              full_cure=False, n_hold=10, ox_T=None, cu_T=None, cool_emc=None):
    """Protocol process (results/05-protocol.md). ox_T / cu_T: birth temperature of SiO2 / Cu (None = 25 C,
    born on the flat carrier at the reference state). full_cure: the alternative thermal history with the
    full cure schedules (PI: 120 C -> 200 C, 60 min; EMC: 125 C 10 min -> 150 C, 60 min)."""
    nh = n_heat if ve else 1
    nc = n_cool if ve else 1
    ev = [Event("birth", ("c1",), T=T_ROOM)]
    pre = []
    if ox_T is None:
        pre.append("ox")
    if cu_T is None:
        pre.append("cu")
    if pre:
        ev.append(Event("birth", tuple(pre)))
    for g, Tg_ in (("ox", ox_T), ("cu", cu_T)):
        if Tg_ is not None:
            ev += [Event("ramp", T=Tg_, dt=t_heat, n=nh), Event("birth", (g,)), Event("ramp", T=T_ROOM, dt=t_heat, n=nh)]
    ev += [Event("ramp", T=pi_T, dt=t_heat, n=nh), Event("record", name="pi_hot"), Event("birth", ("pi",))]
    if full_cure and ve:
        ev += [Event("ramp", T=200.0, dt=t_heat, n=nh), Event("ramp", T=200.0, dt=3600.0, n=n_hold),
               Event("ramp", T=T_ROOM, dt=t_cool, n=nc)]
    else:
        ev += [Event("ramp", T=T_ROOM, dt=t_cool, n=nc)]
    ev += [Event("record", name="step1"),
           Event("ramp", T=emc_T, dt=t_heat, n=nh), Event("record", name="mould_hot"), Event("birth", ("mlow", "mhigh"))]
    if full_cure and ve:
        ev += [Event("ramp", T=emc_T, dt=600.0, n=max(2, n_hold // 2)), Event("ramp", T=150.0, dt=t_heat, n=nh),
               Event("ramp", T=150.0, dt=3600.0, n=n_hold)]
    tc = t_cool if cool_emc is None else cool_emc
    ev += [Event("ramp", T=T_ROOM, dt=tc, n=nc), Event("record", name="step2"),
           Event("remove", ("mhigh",)), Event("ramp", T=T_ROOM, dt=0.0, n=1), Event("record", name="step3")]
    return ev


def history_paper(step, ve=True, n_cool=60):
    """The paper's own single-reference-temperature runs (sec. 3.3): everything stress-free at Tref, cooled to
    25 C in 3 h. step 'pi': Tref 120 C; step 'mould': Tref 125 C, then the grinding at 25 C."""
    nc = n_cool if ve else 1
    if step == "pi":
        return [Event("birth", ("c1",), T=120.0), Event("birth", ("ox", "cu", "pi")),
                Event("ramp", T=T_ROOM, dt=3 * 3600.0, n=nc), Event("record", name="step1")]
    return [Event("birth", ("c1",), T=125.0), Event("birth", ("ox", "cu", "pi", "mlow", "mhigh")),
            Event("ramp", T=T_ROOM, dt=3 * 3600.0, n=nc), Event("record", name="step2"),
            Event("remove", ("mhigh",)), Event("ramp", T=T_ROOM, dt=0.0, n=1), Event("record", name="step3")]


class Solver:
    """Runs an event list on a Model. Elastic parts: one solve per step; viscoelastic parts: recursive
    update between steps. K = K_rest + sum_m r_m K_m (per active-group configuration); each step either
    factors K or, when the r_m are within refactor_ratio of the factored ones, solves by CG preconditioned
    with the existing factors."""

    def __init__(self, model: Model, refactor_ratio=1.15, cg_rtol=1e-12, verbose=False):
        self.m = model
        self.refactor_ratio, self.cg_rtol, self.verbose = refactor_ratio, cg_rtol, verbose
        self.tm = dict(assemble=0.0, factor=0.0, solve=0.0, residual=0.0, interp=0.0, ve_update=0.0)
        self.counts = dict(factor=0, cg_iters=0, steps=0, assemble=0)

    def run(self, events, keep_fields=False, step_log=None, on_step=None):
        m = self.m
        M = m.M
        ng = len(GROUPS)
        active = np.zeros(ng, np.int32)
        T_birth = np.full(ng, T_ROOM)
        slot = -np.ones(ng, np.int32)
        bfields = []
        T, t = T_ROOM, 0.0
        u = fem.make_discrete_field(space=m.space)
        x = np.zeros(m.dofs)
        ve = m.ve
        # viscoelastic state per material: q (n, nterm, 3), eprev (n, 3), born mask
        st = {}
        for name, vm in ve.items():
            n = len(m.ve_idx[name])
            st[name] = dict(q=np.zeros((n, len(vm.Ei), 3)), e=np.zeros((n, 3)))
        hist = np.zeros((m.nqp, 3))
        mid_of = {name: MID[name] for name in ve}
        ve_grp = {name: m.qgrp_np[m.ve_idx[name], np.argmax(m.qmat_np[m.ve_idx[name]] == MID[name], axis=1)] for name in ve}
        records, fields = {}, {}
        kcache = dict(key=None)
        ve_list = list(ve.keys())

        def eth_table(Tn):
            tab = np.zeros((len(MATS), ng))
            for gi in range(ng):
                if active[gi]:
                    for mi, mname in enumerate(MATS):
                        tab[mi, gi] = eth(mname, M, Tn, T_birth[gi])
            return tab

        def eth(mname, M_, Tn, Tb):
            return eps_th(mname, M_, Tn, Tb)

        def solve_step(Tn, dtn):
            nonlocal x, T, t, u
            t0 = time.perf_counter()
            gact = wp.array(active, dtype=int)
            key = tuple(active.tolist())
            if kcache["key"] != key:
                ta = time.perf_counter()
                Ks = [m.assemble(0, gact)] + [m.assemble(1 + MID[nm], gact) for nm in ve_list]
                self.tm["assemble"] += time.perf_counter() - ta; self.counts["assemble"] += len(Ks)
                kcache.update(key=key, Ks=Ks, lu=None, r=None)
            # viscoelastic coefficients for this step
            rr, coeffs = [], {}
            hist[:] = 0.0
            mr = np.ones(len(MATS))
            for nm in ve_list:
                vm = ve[nm]
                dxi = vm.dxi(t, t + dtn, T, Tn)
                dec, g, r = vm.step_coeffs(dxi)
                coeffs[nm] = (dec, g, r, dxi)
                mr[MID[nm]] = r
                rr.append(r)
                S = st[nm]
                if len(S["q"]):
                    h = np.einsum("i,nic->nc", dec, S["q"]) - (r - vm.Einf / vm.E0) * c0_apply(vm.E0, vm.nu, S["e"])
                    hist[m.ve_idx[nm]] = h
            rr = np.array(rr)
            Ks = kcache["Ks"]
            K = Ks[0].copy()
            for j, nm in enumerate(ve_list):
                K = K + rr[j] * Ks[1 + j]
            tab = eth_table(Tn)
            ta = time.perf_counter()
            bf = [bfields[i] if i < len(bfields) else m.zero_field for i in range(NB)]
            rhs = wp.zeros(m.nn, dtype=wp.vec3d)
            fem.integrate(r_form, quadrature=m.quad, fields=dict(v=m.test, b0=bf[0], b1=bf[1], b2=bf[2], b3=bf[3]),
                          values=dict(qmat=m.qmat, qfrac=m.qfrac, qgrp=m.qgrp, gact=gact, gslot=wp.array(slot, dtype=int),
                                      eth=wp.array(tab, dtype=wp.float64), mE=m.mE, mnu=m.mnu, mEz=m.mEz, mGz=m.mGz,
                                      mve=m.mve, mr=wp.array(mr, dtype=wp.float64), hist=wp.array(hist, dtype=wp.vec3d),
                                      claw=m.claw, cEt=m.cEt),
                          output=rhs)
            f = rhs.numpy().reshape(-1)[m.free]
            self.tm["residual"] += time.perf_counter() - ta
            # solve
            need = kcache["lu"] is None or (len(rr) and np.max(np.maximum(rr / kcache["r"], kcache["r"] / rr)) > self.refactor_ratio)
            ts = time.perf_counter()
            if need:
                tf = time.perf_counter()
                kcache["lu"] = ScaledLU(K); kcache["r"] = rr.copy()
                self.tm["factor"] += time.perf_counter() - tf; self.counts["factor"] += 1
                xf = kcache["lu"].solve(f)
            else:
                lu = kcache["lu"]
                Mop = spla.LinearOperator(K.shape, matvec=lu.solve)
                it = [0]

                def cb(_):
                    it[0] += 1
                xf, info = spla.cg(K, f, x0=x[m.free], rtol=self.cg_rtol, atol=0.0, M=Mop, maxiter=500, callback=cb)
                self.counts["cg_iters"] += it[0]
                if info != 0:
                    tf = time.perf_counter()
                    kcache["lu"] = ScaledLU(K); kcache["r"] = rr.copy()
                    self.tm["factor"] += time.perf_counter() - tf; self.counts["factor"] += 1
                    xf = kcache["lu"].solve(f)
            self.tm["solve"] += time.perf_counter() - ts
            x = np.zeros(m.dofs); x[m.free] = xf
            res = float(np.linalg.norm(K @ xf - f) / max(np.linalg.norm(f), 1e-300))
            u.dof_values.assign(wp.array(x.reshape(-1, 3), dtype=wp.vec3d))
            # viscoelastic update
            if ve_list:
                ti = time.perf_counter()
                eps = wp.zeros(m.nqp, dtype=wp.vec3d)
                fem.interpolate(ve_strain, dest=eps, at=m.quad,
                                fields=dict(u=u, b0=bf[0], b1=bf[1], b2=bf[2], b3=bf[3]),
                                values=dict(qmat=m.qmat, qgrp=m.qgrp, gslot=wp.array(slot, dtype=int),
                                            eth=wp.array(tab, dtype=wp.float64), mve=m.mve))
                E = eps.numpy()
                self.tm["interp"] += time.perf_counter() - ti
                tv = time.perf_counter()
                for nm in ve_list:
                    vm = ve[nm]; S = st[nm]
                    if not len(S["q"]):
                        continue
                    dec, g, r, dxi = coeffs[nm]
                    en = E[m.ve_idx[nm]]
                    on = active[ve_grp[nm]] == 1
                    de = c0_apply(vm.E0, vm.nu, en - S["e"])
                    qn = dec[None, :, None] * S["q"] + (vm.Ei / vm.E0 * g)[None, :, None] * de[:, None, :]
                    S["q"] = np.where(on[:, None, None], qn, S["q"])
                    S["e"] = np.where(on[:, None], en, S["e"])
                self.tm["ve_update"] += time.perf_counter() - tv
            t += dtn; T = Tn
            self.counts["steps"] += 1
            if step_log is not None:
                d = dict(t=t, T=T, res=res, r=rr.tolist(), **m.w_stats(x))
                step_log.append(d)
            if on_step is not None:
                on_step(dict(t=t, T=T, x=x, st=st, active=active.copy()))
            if self.verbose:
                print(f"  t={t:9.1f}s T={T:7.2f} W={m.w_stats(x)['W']:+.6f} r={np.round(rr, 4).tolist()} res={res:.1e}", flush=True)
            return res

        last_res = 0.0
        for ev in events:
            if ev.kind == "birth":
                if ev.groups == ("c1",):
                    T = ev.T
                    active[GID["c1"]] = 1; T_birth[GID["c1"]] = T_ROOM  # Si stress-free at 25 C (reference shape)
                    if ev.T != T_ROOM:
                        # the paper's single-Tref runs: carrier stress-free at Tref too (uniform Si expansion,
                        # no stress); its shape at Tref is the reference
                        T_birth[GID["c1"]] = ev.T
                    continue
                # born on the current shape at the current temperature
                if np.abs(x).max() == 0.0:
                    sl = -1
                else:
                    bfield = fem.make_discrete_field(space=m.space)
                    bfield.dof_values.assign(wp.array(x.reshape(-1, 3), dtype=wp.vec3d))
                    bfields.append(bfield); sl = len(bfields) - 1
                    assert sl < NB
                for g in ev.groups:
                    gi = GID[g]
                    active[gi] = 1; T_birth[gi] = T; slot[gi] = sl
                for nm in ve_list:   # newly born viscoelastic points start unstressed
                    S = st[nm]
                    born = np.isin(ve_grp[nm], [GID[g] for g in ev.groups])
                    S["q"][born] = 0.0; S["e"][born] = 0.0
            elif ev.kind == "remove":
                for g in ev.groups:
                    active[GID[g]] = 0
            elif ev.kind == "ramp":
                T0, t0 = T, t
                for i in range(ev.n):
                    Tn = T0 + (ev.T - T0) * (i + 1) / ev.n
                    tn = t0 + ev.dt * (i + 1) / ev.n
                    last_res = solve_step(Tn, tn - t)
            elif ev.kind == "record":
                records[ev.name] = dict(t=t, T=T, rel_residual=last_res, **m.w_stats(x))
                if keep_fields:
                    fields[ev.name] = x.copy()
        out = dict(records=records, timings=dict(self.tm), counts=dict(self.counts), meta=m.meta)
        if keep_fields:
            out["fields"] = fields
        if ve_list:
            out["ve_state"] = {nm: dict(q=st[nm]["q"], e=st[nm]["e"]) for nm in ve_list}
        return out


# ------------------------------------------------------------------ builders

def fixed_quarter(nodes):
    tol = 1e-9
    fx = 3 * np.flatnonzero(np.abs(nodes[:, 0]) < tol)
    fy = 3 * np.flatnonzero(np.abs(nodes[:, 1]) < tol) + 1
    c = np.flatnonzero((np.abs(nodes[:, 0]) < tol) & (np.abs(nodes[:, 1]) < tol) & (np.abs(nodes[:, 2]) < tol))
    assert len(c) == 1
    return np.unique(np.concatenate([fx, fy, [3 * c[0] + 2]]))


def wafer_model(p: Params, n=12, ve=True, nel_c1=1, nel_mould=1, nz_gauss=2, uniform_phi=None, a_frac=0.55,
                scenario="P"):
    V, Q, meta = quarter_disk(n, a_frac=a_frac)
    phi = populated_fraction(V, Q) if uniform_phi is None else np.full(len(Q), float(uniform_phi))
    rows = build_stack(p, scenario, nel_c1=nel_c1, nel_mould=nel_mould)

    def comp_cols(sub):
        return comp_arrays(sub, phi=phi)
    vm = ve_materials(p, materials(p)) if ve else None
    meta = dict(meta, phi_mean=float(np.average(phi, weights=quad_areas(V, Q))), packages=len(package_list()),
                uniform_phi=uniform_phi)
    return Model(V, Q, rows, comp_cols, p, vm, fixed_quarter, nz_gauss=nz_gauss, meta=meta), phi


def quad_areas(V, Q):
    P = V[Q]
    x, y = P[..., 0], P[..., 1]
    return 0.5 * np.abs((x[:, 0] - x[:, 2]) * (y[:, 1] - y[:, 3]) - (x[:, 1] - x[:, 3]) * (y[:, 0] - y[:, 2]))


def make_solver(model, **kw):
    return Solver(model, **kw)
