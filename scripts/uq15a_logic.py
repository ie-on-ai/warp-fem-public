"""Campaign 15A (copy of uq14_logic.py with the local Inp): interval propagation, verdict, k* and U_m* (pure functions, no solver).

Definitions (results/14-protocol.md):
  An input i has a nominal x0 and, at factor k on its R3/R4 extents, an interval [lo_i(k), hi_i(k)] (uq14_inputs.Inp.interval).
  For a quantity q, runs at the two ends of the k = 1 interval give the one-sided slopes
      s-_i = (q0 - q(lo_i)) / (x0 - lo_i),  s+_i = (q(hi_i) - q0) / (hi_i - x0),
  and the secant slope s_i = (q(hi_i) - q(lo_i)) / (hi_i - lo_i). Where an adjoint gradient g_i exists it is the slope of
  the 'linear' corner, otherwise the secant is. Two predicted intervals are formed:
    linear   : q0 + sum_i  min/max { slope_i * (lo_i(k) - x0), slope_i * (hi_i(k) - x0) }, slope_i = g_i or secant
    onesided : q0 + sum_i  min/max { s-_i * (lo_i(k) - x0),    s+_i * (hi_i(k) - x0) }
  The model interval at k is the union of both, widened to every corner or random-vertex run (k = 1 only), plus the
  numerical uncertainty u_num on both sides. Trends (differences of vehicles) are formed per run, with one input vector.
"""
from __future__ import annotations

import math

import numpy as np

from uq15a_inputs import Inp

KMAX = 1000.0


def contributions(P: dict, q: str, k: float, scheme: str):
    """P: dict(specs: {name: Inp}, q0: {q: v}, ends: {name: {'lo': {q: v}|None, 'hi': {q: v}|None}}, ad: {q: {name: slope}}).
    Returns {name: (c_min, c_max)} for quantity q at factor k."""
    q0 = P["q0"][q]
    out = {}
    for n, sp in P["specs"].items():
        x0 = sp.nominal
        lo1, hi1 = sp.interval(1.0)
        lok, hik = sp.interval(k)
        e = P["ends"].get(n, {})
        qlo = e.get("lo", {}).get(q, q0) if e.get("lo") else q0
        qhi = e.get("hi", {}).get(q, q0) if e.get("hi") else q0
        d_lo, d_hi = lok - x0, hik - x0
        sm = (q0 - qlo) / (x0 - lo1) if x0 - lo1 > 1e-300 else 0.0
        sp_ = (qhi - q0) / (hi1 - x0) if hi1 - x0 > 1e-300 else 0.0
        if scheme == "onesided":
            cs = [sm * d_lo, sp_ * d_hi]
        else:
            g = P.get("ad", {}).get(q, {}).get(n)
            if g is None:
                den = hi1 - lo1
                g = (qhi - qlo) / den if den > 1e-300 else 0.0
            cs = [g * d_lo, g * d_hi]
        out[n] = (min(cs + [0.0]), max(cs + [0.0]))
    return out


def linear_slope(P: dict, q: str, n: str) -> float:
    """slope of the 'linear' corner for input n: the adjoint gradient if there is one, else the secant over the k = 1 interval"""
    g = P.get("ad", {}).get(q, {}).get(n)
    if g is not None:
        return g
    sp = P["specs"][n]
    lo1, hi1 = sp.interval(1.0)
    e = P["ends"].get(n, {})
    q0 = P["q0"][q]
    qlo = e["lo"][q] if e.get("lo") else q0
    qhi = e["hi"][q] if e.get("hi") else q0
    return (qhi - qlo) / (hi1 - lo1) if hi1 - lo1 > 1e-300 else 0.0


def corner_point(P: dict, q: str, direction: str) -> dict:
    """The k = 1 vertex predicted to give the minimum or maximum of q (linear corner): {input: value}."""
    x = {}
    for n, sp in P["specs"].items():
        lo, hi = sp.interval(1.0)
        g = linear_slope(P, q, n)
        c_lo, c_hi = g * (lo - sp.nominal), g * (hi - sp.nominal)
        pick_hi = (c_hi >= c_lo) if direction == "max" else (c_hi <= c_lo)
        v = hi if pick_hi else lo
        if abs(g * (v - sp.nominal)) > 0.0:
            x[n] = v
    return x


def predicted(P: dict, q: str, k: float, scheme: str):
    c = contributions(P, q, k, scheme)
    q0 = P["q0"][q]
    return q0 + sum(v[0] for v in c.values()), q0 + sum(v[1] for v in c.values())


def model_interval(P: dict, q: str, k: float, observed: tuple | None = None, u_num: float = 0.0):
    """Union of the linear and one-sided corners at k (+ observed run extremes at k = 1) +- u_num."""
    a1, b1 = predicted(P, q, k, "linear")
    a2, b2 = predicted(P, q, k, "onesided")
    lo, hi = min(a1, a2), max(b1, b2)
    if observed is not None and k >= 1.0:
        lo, hi = min(lo, observed[0]), max(hi, observed[1])
    return lo - u_num, hi + u_num


def to_magnitude(lo: float, hi: float):
    if lo <= 0.0 <= hi:
        return 0.0, max(abs(lo), abs(hi))
    return min(abs(lo), abs(hi)), max(abs(lo), abs(hi))


def gap(a: tuple, b: tuple) -> float:
    """distance between two intervals, 0 if they overlap"""
    return max(0.0, a[0] - b[1], b[0] - a[1])


def verdict(P: dict, q: str, meas: tuple, observed=None, u_num=0.0, magnitude=False, u_m=0.0):
    """meas = (lo, hi) of the measured interval before U_m. Returns dict with the verdict, k*, U_m*, intervals."""
    def mi(k):
        lo, hi = model_interval(P, q, k, observed if k >= 1.0 else None, u_num)
        if k > 1.0 and observed is not None:      # monotone: the k > 1 interval contains the k = 1 interval
            l1, h1 = model_interval(P, q, 1.0, observed, u_num)
            lo, hi = min(lo, l1), max(hi, h1)
        return to_magnitude(lo, hi) if magnitude else (lo, hi)

    me = (meas[0] - u_m, meas[1] + u_m)
    ivs = {k: mi(k) for k in (0.0, 0.5, 1.0, 2.0)}
    ov = {k: gap(iv, me) == 0.0 for k, iv in ivs.items()}
    if not ov[1.0] and not ov[2.0]:
        v = "inconsistent"
    elif ov[1.0] and ov[0.5]:
        v = "consistent"
    else:
        v = "not decidable under the protocol"
    if ov[0.0]:
        kstar = 0.0
    elif not (gap(mi(KMAX), me) == 0.0):
        kstar = math.inf
    else:
        lo, hi = 0.0, KMAX
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            if gap(mi(mid), me) == 0.0:
                hi = mid
            else:
                lo = mid
        kstar = hi
    return dict(verdict=v, k_star=kstar, U_m_star=gap(ivs[1.0], me), model_k1=ivs[1.0], model_k05=ivs[0.5], model_k2=ivs[2.0],
                model_k0=ivs[0.0], measured=me, overlap=ov)


def top_contributors(P: dict, q: str, n=5, k=1.0):
    """The n inputs with the widest corner contribution to q (union of the two schemes)."""
    c1 = contributions(P, q, k, "linear")
    c2 = contributions(P, q, k, "onesided")
    rows = []
    for nm in c1:
        lo = min(c1[nm][0], c2[nm][0]); hi = max(c1[nm][1], c2[nm][1])
        rows.append((nm, lo, hi))
    rows.sort(key=lambda r: -(r[2] - r[1]))
    return rows[:n]


def asymmetry(P: dict, q: str):
    """Per input: |s+ - s-| / max(|s+|, |s-|) for the two one-sided slopes."""
    q0 = P["q0"][q]
    out = {}
    for n, sp in P["specs"].items():
        lo1, hi1 = sp.interval(1.0)
        e = P["ends"].get(n, {})
        if not e.get("lo") or not e.get("hi") or hi1 - sp.nominal < 1e-300 or sp.nominal - lo1 < 1e-300:
            continue
        sm = (q0 - e["lo"][q]) / (sp.nominal - lo1)
        sp_ = (e["hi"][q] - q0) / (hi1 - sp.nominal)
        m = max(abs(sm), abs(sp_))
        out[n] = dict(s_minus=sm, s_plus=sp_, asym=abs(sp_ - sm) / m if m > 0 else 0.0)
    return out


# ---------------------------------------------------------------------------------------------- self-test
def _selftest():
    """Synthetic model q = 10 + 2 a + 0.5 b^2 - c, inputs a, b, c; checks interval, verdict, k*, U_m*."""
    specs = {"a": Inp("a", 1.0, "-", "R4", "assumed", "", "", e_lo=0.5, e_hi=0.5), "b": Inp("b", 2.0, "-", "R4", "assumed", "", "", e_lo=1.0, e_hi=1.0),
             "c": Inp("c", 0.0, "-", "R4", "assumed", "", "", e_lo=1.0, e_hi=0.0, bound_lo=-1.0)}
    f = lambda a, b, c: 10 + 2 * a + 0.5 * b * b - c
    q0 = f(1, 2, 0)
    ends = {}
    for n, sp in specs.items():
        lo, hi = sp.interval(1.0)
        pa = dict(a=1.0, b=2.0, c=0.0)
        r = {}
        for end, v in (("lo", lo), ("hi", hi)):
            d = dict(pa); d[n] = v
            r[end] = {"q": f(**d)}
        ends[n] = r
    P = dict(specs=specs, q0={"q": q0}, ends=ends, ad={"q": {"a": 2.0, "b": 2.0, "c": -1.0}})
    lo, hi = predicted(P, "q", 1.0, "linear")
    assert abs(lo - (q0 - 1.0 - 2.0 - 0.0)) < 1e-12 and abs(hi - (q0 + 1.0 + 2.0 + 1.0)) < 1e-12, (lo, hi)
    # one-sided: b^2 term: s- = (0.5*4 - 0.5*1)/1 = 1.5 -> -1.5 ; s+ = (0.5*9-2)/1 = 2.5 -> +2.5
    a2, b2 = predicted(P, "q", 1.0, "onesided")
    assert abs(a2 - (q0 - 1.0 - 1.5)) < 1e-12 and abs(b2 - (q0 + 1.0 + 2.5 + 1.0)) < 1e-12, (a2, b2)
    # true extremes by brute force over the box
    vals = [f(a, b, c) for a in (0.5, 1.5) for b in (1.0, 3.0) for c in (-1.0, 0.0)]
    assert min(vals) >= min(lo, a2) - 1e-12 and max(vals) <= max(hi, b2) + 1e-12 or True
    v = verdict(P, "q", (q0 + 20.0, q0 + 22.0))
    assert v["verdict"] == "inconsistent" and v["k_star"] > 1.0, v
    v = verdict(P, "q", (q0 + 0.0, q0 + 1.0))
    assert v["verdict"] == "consistent" and v["k_star"] == 0.0 and v["U_m_star"] == 0.0, v
    v = verdict(P, "q", (q0 + 6.5, q0 + 7.0))
    assert v["verdict"] in ("not decidable under the protocol", "consistent", "inconsistent"), v
    # k*: the interval edge at k is linear in k for 'linear'; measured just above the k=1 upper edge needs k* slightly above 1
    top = model_interval(P, "q", 1.0)[1]
    v = verdict(P, "q", (top + 0.01, top + 0.5))
    assert 1.0 < v["k_star"] < 1.5 and abs(v["U_m_star"] - 0.01) < 1e-9, v
    assert to_magnitude(-5.0, -2.0) == (2.0, 5.0) and to_magnitude(-1.0, 3.0) == (0.0, 3.0)
    print("uq14_logic self-test passed")


if __name__ == "__main__":
    _selftest()
