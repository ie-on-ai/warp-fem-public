"""Campaign 09 (calibration twin): shared pieces. Imports 03's scripts/cheng_warp.py WITHOUT editing it.

Changes against 03's truth model (all in this file, 03's files are untouched):
  * material kernel `twin_tables_kernel` replaces cheng_warp.tables_kernel (monkey-patch of the module
    attribute, which Staged.run reads at call time). It is 03's kernel with two additions:
      - a stage temperature code >= 100 means "measurement stage at T = code - 100 degC" (code 0/1/2 keep
        their meaning 25 C / T_bond / 175 C),
      - theta[7] = s, a cure-shrinkage eigenstrain of the EMC: eps_EMC -= s at every stage where the EMC is
        born-active (linear strain, positive s = the EMC shrinks, like cooling does). 03 has no such term.
  * extra stages M025, M100, M150: EMC cured at 175 C (born at S3), then cooled to 25 / 100 / 150 C.
Unknowns of the twin: theta = (emc_cte, emc_E, pp_cte, pp_E, sm_cte, phi, T_bond, s); the calibration
unknowns are emc_cte (idx 0), emc_E (1), T_bond (6) and s (7). Units: mm, MPa, K (deg C), strain, um.
"""
from __future__ import annotations

import os
import sys

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "scripts"))
import numpy as np
import warp as wp

import cheng_warp as cw

ROOT = str(_REPO)

# ---------------------------------------------------------------- the changed material kernel


@wp.kernel
def twin_tables_kernel(theta: wp.array(dtype=wp.float64), X: wp.array2d(dtype=wp.float64), Y: wp.array2d(dtype=wp.float64),
                       npts: wp.array(dtype=int), stage_tcode: wp.array(dtype=int), part_mat: wp.array(dtype=int),
                       part_grp: wp.array(dtype=int),
                       tabE: wp.array2d(dtype=wp.float64), tabEps: wp.array2d(dtype=wp.float64),
                       tabE0: wp.array2d(dtype=wp.float64)):
    s, p = wp.tid()
    tb = theta[6]
    tc = stage_tcode[s]
    Tm = wp.float64(tc - 100)
    T = wp.where(tc >= 100, Tm, wp.where(tc == 0, wp.float64(25.0), wp.where(tc == 1, tb, wp.float64(175.0))))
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
        E = theta[1] * k * cw.pl_eval(X, Y, npts[0], 0, T)
        E0 = theta[1] * k * cw.pl_eval(X, Y, npts[0], 0, wp.float64(25.0))
        eps = theta[0] * wp.float64(1.0e-6) * (cw.pl_cumint(X, Y, npts[3], 3, T) - cw.pl_cumint(X, Y, npts[3], 3, tref)) - theta[7]
    if m == 3:
        E = theta[3] * k * cw.pl_eval(X, Y, npts[1], 1, T)
        E0 = theta[3] * k * cw.pl_eval(X, Y, npts[1], 1, wp.float64(25.0))
        eps = theta[2] * wp.float64(1.0e-6) * (cw.pl_cumint(X, Y, npts[4], 4, T) - cw.pl_cumint(X, Y, npts[4], 4, tref))
    if m == 4:
        E = k * cw.pl_eval(X, Y, npts[2], 2, T)
        E0 = k * cw.pl_eval(X, Y, npts[2], 2, wp.float64(25.0))
        eps = theta[4] * wp.float64(1.0e-6) * (cw.pl_cumint(X, Y, npts[5], 5, T) - cw.pl_cumint(X, Y, npts[5], 5, tref))
    tabE[s, p] = E
    tabEps[s, p] = eps
    tabE0[s, p] = E0


ORIG_TABLES_KERNEL = cw.tables_kernel

TEMPS = (25, 100, 150)                       # measurement temperatures, deg C (assumed)
STAGES = list(cw.STAGES) + [(f"M{t:03d}", 100 + t, ("sub", "die", "emc"), {"die": "S1", "emc": "S3"}) for t in TEMPS]
MNAME = {t: f"M{t:03d}" for t in TEMPS}

PNAMES = ["emc_cte", "emc_E", "pp_cte", "pp_E", "sm_cte", "phi", "T_bond", "shrink"]
UNK = [0, 1, 6, 7]                           # calibration unknowns (indices into theta)
UNK_NAMES = ["emc_cte", "emc_E", "T_bond", "shrink"]
THETA_BASE = np.array([1.0, 1.0, 1.0, 1.0, 1.0, 0.15, 217.0, 0.0])   # the 03 baseline, no shrinkage

# designs: (EMC overall thickness mm, die thickness mm). 03's TV1-TV3 first.
DESIGNS = [(0.430, 0.200), (0.450, 0.200), (0.450, 0.175), (0.400, 0.200), (0.480, 0.200),
           (0.450, 0.150), (0.450, 0.225), (0.400, 0.150), (0.480, 0.225)]
HELD_OUT = (0.465, 0.160)
ALL_DESIGNS = DESIGNS + [HELD_OUT]            # index 9 = held out


def init(patch=True):
    cw.init_warp()
    if patch:
        cw.tables_kernel = twin_tables_kernel


def unpatch():
    cw.tables_kernel = ORIG_TABLES_KERNEL


def make_solver(design, n=8, mode="aligned", nz=1):
    emc, die = design
    return cw.Staged(cw.build_package(dict(emc=emc, die=die), n=n, mode=mode, nz_per_slab=nz), stages=STAGES)


def theta_of(unk, base=THETA_BASE):
    """unk = (emc_cte, emc_E, T_bond, shrink) -> full 8-vector."""
    th = np.array(base, float)
    th[UNK] = unk
    return th


def evaluate(st, temp, theta, grad=False, timing=None):
    """Warpage W (um) at measurement temperature `temp` (deg C), = w(centre) - w(corner) of the substrate bottom."""
    r = st.run(theta, grad=grad, need=(MNAME[temp],), timing=timing)
    name = MNAME[temp]
    out = dict(W=r["W"], ptp=r["stages"][name]["ptp"], rel_residual=r["stages"][name]["rel_residual"], dofs=r["dofs"])
    if grad:
        out["grad"] = r["grad"].copy()
    return out


def peak_rss_gb():
    import resource
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2**30   # bytes on macOS


# ---------------------------------------------------------------- truth and prior (fixed in results/09-protocol.md)
# order of the four unknowns: (emc_cte scale, emc_E scale, T_bond [C], shrink [strain])
TRUTH = np.array([1.12, 0.86, 213.4, 2.2e-4])          # truth values set in the protocol (inside the prior box, not at a bound)
PRIOR_LO = np.array([0.7, 0.7, 200.0, 0.0])             # emulator / fit domain; emc_* from 03's +-30 % bounds, T_bond: one table segment, s: assumed
PRIOR_HI = np.array([1.3, 1.3, 220.0, 6.0e-4])
CENTRE = 0.5 * (PRIOR_LO + PRIOR_HI)
HALF = 0.5 * (PRIOR_HI - PRIOR_LO)
SIGMA = 1.0                                             # um, assumed repeatability of the warpage measurement
CANDIDATES = [(d, t) for d in range(9) for t in TEMPS]  # 27 candidate experiments: (design index, temperature)
