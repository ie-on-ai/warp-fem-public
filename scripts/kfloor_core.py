"""Campaign 11B core: the Korean standard floor, steady heat output of a pipe circuit at several pipe pitches.

Exploration, model only, not validated. Imports floor_core (campaign 11's 2-D section model) without editing it.

Floor, bottom to top (layer table as quoted by Cho et al. 2018, p. 70, Table 1, "MOLIT Public Notice 2015-319"; the
notice itself was not opened): concrete slab 210 mm, cushion 20 mm, aerated concrete 40 mm, finishing mortar 40 mm
with the pipe on the aerated concrete. floor_core has five layers (concrete, levelling, pur1, pur2, screed): here
levelling = cushion, pur1 + pur2 = the aerated concrete in two halves of equal properties, screed = mortar.

Steady circuit. The water of a circuit is a counterflow pair of N cells (floor_core.Model with dt = 1e20 s, so the
storage term vanishes): the two legs of a section sit at the same position of the circuit, the section is the 2-D
cross-section of one pitch with a half pipe on each wall. Circuit area A_c = p L (L = pipe length, both legs): the legs
are interleaved in one strip. Room air above T_air, air of the flat below T_below.

Units: m, W, K, s; flow in l/h.
"""
from __future__ import annotations

import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import floor_core as fc  # noqa: E402

RHO_C = fc.RHO_C_WATER  # J/m3K

# ranges are the ones each input is varied over alone (protocol, results/11-protocol-B.md); source codes in the protocol
DEFAULTS = dict(
    p=0.200,
    d_o=0.020, wall=0.002, zc_clear=0.001,     # pipe axis = d_o/2 + clearance above the aerated concrete
    Rp=0.15, Rtop=0.10, Rbot=0.17,
    th_conc=0.210, lam_conc=2.1, rc_conc=2400.0 * 1000.0,
    th_lev=0.020, lam_lev=0.040, rc_lev=30.0 * 1500.0,           # cushion
    th_pur1=0.020, th_pur2=0.020, lam_pur1=0.16, lam_pur2=0.16, rc_pur1=500.0 * 1000.0, rc_pur2=500.0 * 1000.0,
    th_scr=0.040, lam_scr=1.4, rc_scr=2000.0 * 1000.0,           # mortar
    T_sup=40.0, T_air=20.0, T_below=20.0,
    A_c=5.0,       # m2 heated area of one circuit (assumed)
    N=64,
    level=3,
)


def aerated(P, th=None, lam=None):
    """set the aerated concrete (two halves) from a thickness and a conductivity"""
    if th is not None:
        P["th_pur1"] = P["th_pur2"] = th / 2.0
    if lam is not None:
        P["lam_pur1"] = P["lam_pur2"] = lam
    return P


def make_P(**over):
    P = dict(DEFAULTS)
    th = over.pop("th_aer", None)
    lam = over.pop("lam_aer", None)
    P.update(over)
    aerated(P, th, lam)
    return P


def core_P(P, L):
    """parameter dict for floor_core (pipe length L)"""
    Q = dict(fc.DEFAULTS)
    for k in ("p", "d_o", "wall", "Rp", "Rtop", "Rbot", "N",
              "th_conc", "lam_conc", "rc_conc", "th_lev", "lam_lev", "rc_lev", "th_pur1", "lam_pur1", "rc_pur1",
              "th_pur2", "lam_pur2", "rc_pur2", "th_scr", "lam_scr", "rc_scr"):
        Q[k] = P[k]
    Q["zc_rel"] = 0.5 * P["d_o"] + P["zc_clear"]
    Q["L"] = L
    return Q


class Steady:
    """Section + factorisation for one pitch, reused for several flows (storage removed)."""

    def __init__(self, P, level=None, pipes=True):
        self.P = P
        lv = P["level"] if level is None else level
        self.L = P["A_c"] / P["p"]
        Q = core_P(P, self.L)
        Q["pipes"] = pipes
        self.Q = Q
        self.sec = fc.Section(Q, lv)
        self.model = fc.Model(self.sec, 1e20)
        sec = self.sec
        top = np.where(sec.nodes[:, 1] > sec.ztop - 1e-9)[0]
        self.top = top[np.argsort(sec.nodes[top, 0])]
        self.xtop = sec.nodes[self.top, 0]
        m = self.model
        rhs = m.a_top * P["T_air"] * sec.b[0] + m.a_bot * P["T_below"] * sec.b[1]
        self.T0 = m.lu.solve(rhs)

    def solve(self, flow_lh=None, drop=None, Tw_uniform=None):
        """flow (l/h) or a target drop (K, Tsup - Tret: flow found by bisection) or a uniform water temperature (no drop).
        Returns metrics dict (steady)."""
        if Tw_uniform is not None:
            return self._metrics(None, None, Tw_uniform=Tw_uniform)
        if drop is not None:
            lo, hi = 1.0, 1.0e5
            for _ in range(80):
                mid = math.sqrt(lo * hi)
                d = self._march(mid)["drop"]
                if d > drop:
                    lo = mid
                else:
                    hi = mid
                if hi / lo < 1 + 1e-10:
                    break
            flow_lh = math.sqrt(lo * hi)
        return self._march(flow_lh)

    def _water(self, flow_lh):
        m, P = self.model, self.P
        sec = self.sec
        N, h = m.N, m.N // 2
        ca = m.a_p * (sec.b[2] @ self.T0)
        cb = m.a_p * (sec.b[3] @ self.T0)
        cc = np.concatenate([np.full(h, ca), np.full(h, cb)])
        mdc = flow_lh * RHO_C / 3.6e6
        A = m.C + mdc * m.Dm
        rhs = -2 * m.dL * cc
        rhs[0] -= mdc * P["T_sup"]
        Tw = np.linalg.solve(A, rhs)
        return Tw, mdc

    def _march(self, flow_lh):
        Tw, mdc = self._water(flow_lh)
        out = self._metrics(Tw, mdc)
        out["flow_lh"] = flow_lh
        out["drop"] = self.P["T_sup"] - Tw[-1]
        out["Tret"] = Tw[-1]
        return out

    def _metrics(self, Tw, mdc, Tw_uniform=None):
        m, P, sec = self.model, self.P, self.sec
        N, h = m.N, m.N // 2
        if Tw_uniform is not None:
            Twa = np.array([Tw_uniform]); Twb = np.array([Tw_uniform])
            Tw = np.full(N, float(Tw_uniform))
        else:
            Twa = Tw[:h]
            Twb = Tw[h:][::-1]
        # surface temperature of every section: (h, ntop)
        T0t = self.T0[self.top]
        Ts = T0t[None, :] + np.outer(Twa, m.ga[self.top]) + np.outer(Twb, m.gb[self.top])
        # mean surface temperature per section (edge-length weights of the top face)
        w = sec.b[0][self.top]
        w = w / w.sum()
        Tm = Ts @ w
        qup = m.a_top * (Tm - P["T_air"])
        # bottom face mean per section
        Tb_sec = (np.outer(Twa, sec.b[1] @ m.ga) + np.outer(Twb, sec.b[1] @ m.gb) + sec.b[1] @ self.T0) / sec.gamma[1]
        qdn = m.a_bot * (Tb_sec - P["T_below"])
        out = dict(
            q_up=float(qup.mean()), q_down=float(qdn.mean()),
            Ts_mean=float(Tm.mean()), Ts_max=float(Ts.max()), Ts_min=float(Ts.min()),
            dT_floor=float(Ts.max() - Ts.min()),                     # max - min over every section and x (the floor)
            dT_pitch=float((Ts.max(axis=1) - Ts.min(axis=1)).max()), # largest spread across one pitch
            dT_pitch_mean=float((Ts.max(axis=1) - Ts.min(axis=1)).mean()),
            Tw_in=float(Tw[0]), Tw_mean=float(Tw.mean()),
            L=self.L, area=self.P["A_c"], N=N,
        )
        out["Q_up"] = out["q_up"] * P["A_c"]
        out["Q_down"] = out["q_down"] * P["A_c"]
        if mdc is not None and Tw_uniform is None:
            out["Q_water"] = mdc * (P["T_sup"] - Tw[-1])
            out["balance"] = abs(out["Q_water"] - out["Q_up"] - out["Q_down"]) / max(out["Q_water"], 1e-12)
        out["Tw"] = Tw
        out["Ts_sections"] = Ts
        return out


def flow_per_area_for(P_ref, drop_ref=5.0, level=None):
    """l/h per m2 so that the reference floor P_ref (200 mm) has a drop of drop_ref"""
    st = Steady(P_ref, level)
    r = st.solve(drop=drop_ref)
    return r["flow_lh"] / P_ref["A_c"], r


def summarise(r):
    return {k: (float(v) if np.isscalar(v) else None) for k, v in r.items() if k not in ("Tw", "Ts_sections")}


if __name__ == "__main__":
    # smoke test at the 200 mm reference only (the four-pitch comparison is the ranking run, after the hash)
    fc.init_warp()
    import time
    t0 = time.time()
    P = make_P(p=0.2)
    st = Steady(P)
    r = st.solve(drop=5.0)
    print({k: round(v, 4) for k, v in summarise(r).items() if k in ("q_up", "q_down", "dT_floor", "dT_pitch", "Ts_mean", "Ts_max", "flow_lh", "balance")}, round(time.time() - t0, 1))
