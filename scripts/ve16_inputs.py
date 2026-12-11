"""Campaign 16: the inputs added to model 03 for the viscoelastic EMC (Cheng et al. 2023, doi:10.3390/mi14071325) and the settings of the protocol.

Printed (Table 3, p. 7-8; Eq. 3, 4): 21 Prony weights beta_i at tau_i = 1e-8 ... 1e12 s (one per decade), WLF kappa1 = 74.7, kappa2 = 313.9.
Derived (Eq. 2-3): beta_inf = 1 - sum(beta_i) = 0.0758 (the printed weights sum to 0.9242).
Read from figures by two independent readings (campaign 14's rule R2; scripts/ve16_digitize.py -> results/16/r2-fig67.json):
  E0, the unrelaxed modulus, from Fig. 7 (storage modulus at 1e-8 s, divided by the Prony sum at that time), and
  Tr, the reference temperature of the master curve ('the glass transition temperature of the EMC', no number in the text), from Fig. 6a: the temperature at which
  the storage modulus has fallen to the midpoint between its 25 C and 250 C values (a rule written here; the paper gives no definition).
Process times: not stated (Fig. 3 gives temperatures only). Assumed: the cooling after moulding (175 -> 25 C) lasts t_cool, range 600 s to 21,600 s
(10 min to 6 h), primary 3,600 s (the geometric middle of the range). The cure hold at 175 C has no effect in this model (the EMC is born stress-free).
"""
import json
from pathlib import Path

import numpy as np

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
ROOT = _REPO
BETA = np.array([0.006318, 0.010797, 0.011782, 0.013151, 0.019278, 0.021791, 0.029155, 0.054915, 0.055408, 0.124230, 0.124722,
                 0.211667, 0.125250, 0.074790, 0.014854, 0.008881, 0.005064, 0.004296, 0.002483, 0.002877, 0.002496])
TAU = 10.0 ** np.arange(-8, 13).astype(float)
KAPPA1, KAPPA2 = 74.7, 313.9
T_COOL_RANGE = (600.0, 21600.0)
T_COOL_PRIMARY = 3600.0
E_03_25C = 20700.0            # 03's EMC modulus at 25 C (MPa), the elastic-limit value
N_STEPS = 120                 # sub-steps per cooling (as results/05); the time-step study quantifies its error
STORED_03 = dict(TV1=92.7561, TV2=78.9873, TV3=66.9904)
MEASURED = dict(TV1=dict(mean=49.4, lo=42.0, hi=58.0), TV2=dict(mean=41.2, lo=35.0, hi=49.0), TV3=dict(mean=38.0, lo=34.0, hi=42.0))
PAPER_VE = dict(TV1=53.6, TV2=43.6, TV3=34.9)
PAPER_ELASTIC = dict(TV1=30.6, TV2=22.0, TV3=20.0)
HOLDOUT_BAND = 0.10           # 03's hold-out band: |W - W_measured| <= 10 % of W_measured


def r2():
    return json.load(open(ROOT / "results/16/r2-fig67.json"))


def readings():
    """(E0 A, E0 B, Tr A, Tr B) in MPa and C, and the primary values (means of the two readings)."""
    d = r2()
    return d["E0_MPa"]["A"], d["E0_MPa"]["B"], d["Tr_C"]["A"], d["Tr_C"]["B"]


def primary():
    a, b, c, d = readings()
    return dict(E0=0.5 * (a + b), Tr=0.5 * (c + d), t_cool=T_COOL_PRIMARY)


def settings():
    """Primary and the eight range-end settings (E0 reading x Tr reading x t_cool end), plus scenarios beside (no flip rule)."""
    e_a, e_b, t_a, t_b = readings()
    out = {"primary": primary()}
    for ei, e in (("E0A", e_a), ("E0B", e_b)):
        for ti, t in (("TrA", t_a), ("TrB", t_b)):
            for ci, c in (("tc-lo", T_COOL_RANGE[0]), ("tc-hi", T_COOL_RANGE[1])):
                out[f"{ei}-{ti}-{ci}"] = dict(E0=e, Tr=t, t_cool=c)
    d = r2()
    out["scn-E0-25C"] = dict(E0=E_03_25C, Tr=primary()["Tr"], t_cool=T_COOL_PRIMARY)
    out["scn-Tr-onset"] = dict(E0=primary()["E0"], Tr=d["Tr_onset_C"], t_cool=T_COOL_PRIMARY)
    return out


SCENARIOS = {"scn-E0-25C", "scn-Tr-onset"}
