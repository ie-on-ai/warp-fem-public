"""Campaign 11B ranking runs (2-D circuit model, steady). Exploration, model only, not validated.

usage: kfloor_rank.py <set> <out.json>      set in: primary | oat | alt | joint | selftest
  primary   the four pitches (100, 150, 200, 250 mm) at the default inputs; flow rule: equal flow per m2 of heated floor,
            set so that the 200 mm spacing has a 5 K drop (supply minus return) at the same setting
  oat       every varied input alone at each end of its range (SETTINGS below), flow rule recalibrated in every setting
  alt       the other flow rule as a reported sensitivity outside the robustness rule: a fixed 5 K drop for every spacing
  joint     (a) 128-point scrambled Sobol over all varied inputs (seed 1111), (b) all corners of the six inputs whose one-at-a-time
            setting changed the relative q_up gap between neighbouring spacings most (needs rank-oat.json), level 3
  selftest  the 200 mm spacing only, three flows: no ranking is formed (used before the hash to test the code path)
Mesh level 4 (primary, oat, alt), level 3 (joint). Ranks: q_up descending, dT_s ascending (dT_s = dT_floor of kfloor_core).
"""
from __future__ import annotations

import itertools
import json
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import kfloor_core as kc  # noqa: E402
import floor_core as fc  # noqa: E402

PITCHES = (0.20,) if os.environ.get("KFLOOR_DRY") else (0.10, 0.15, 0.20, 0.25)   # KFLOOR_DRY: code-path test only
OAT_FILE = os.environ.get("KFLOOR_OAT", "results/11B/runs/rank-oat.json")
REF = 0.20
DROP_REF = 5.0

# name: (key, low value, high value); None marks "the default is this end" (one-sided range)
# values: make_P keyword; the drop target and nothing else is not a make_P keyword
SETTINGS = [
    ("Rtop", "Rtop", 0.085, 0.12),
    ("Rbot", "Rbot", 0.13, None),
    ("T_below", "T_below", 18.0, 22.0),
    ("T_air", "T_air", 18.0, 22.0),
    ("Rp", "Rp", 0.115, 0.245),
    ("d_o", "d_o", 0.017, None),
    ("zc_clear", "zc_clear", None, 0.004),
    ("lam_conc", "lam_conc", 1.7, 2.3),
    ("lam_cushion", "lam_lev", 0.035, 0.050),
    ("th_cushion", "th_lev", None, 0.030),
    ("lam_aer", "lam_aer", 0.12, 0.21),
    ("th_aer", "th_aer", None, 0.050),
    ("th_mortar", "th_scr", None, 0.045),
    ("lam_mortar", "lam_scr", 1.2, 1.6),
    ("th_conc", "th_conc", None, 0.240),
    ("A_c", "A_c", 3.0, 8.0),
    ("drop200", "drop200", 3.0, 8.0),
]


def setting_list():
    out = [("primary", {})]
    for name, key, lo, hi in SETTINGS:
        if lo is not None:
            out.append((name + "-lo", {key: lo}))
        if hi is not None:
            out.append((name + "-hi", {key: hi}))
    return out


def run_setting(ov, level, rule="equal_flow", pitches=None):
    """Metrics of every pitch at one setting. rule equal_flow: flow per m2 calibrated on the 200 mm floor; fixed_drop: 5 K each."""
    pitches = PITCHES if pitches is None else pitches
    ov = dict(ov)
    drop_ref = ov.pop("drop200", DROP_REF)
    res = {}
    f0 = None
    if rule == "equal_flow":
        Pref = kc.make_P(p=REF, level=level, **ov)
        f0, _ = kc.flow_per_area_for(Pref, drop_ref, level)
    for p in pitches:
        P = kc.make_P(p=p, level=level, **ov)
        st = kc.Steady(P, level)
        if rule == "equal_flow":
            r = st.solve(flow_lh=f0 * P["A_c"])
        else:
            r = st.solve(drop=DROP_REF)
        d = kc.summarise(r)
        d["pipe_length_m"] = st.L
        d["q_up_per_m_pipe"] = r["Q_up"] / st.L
        res["%03d" % round(p * 1000)] = d
    return dict(f0=f0, pitches=res)


def orders(res):
    keys = sorted(res["pitches"])
    q = np.array([res["pitches"][k]["q_up"] for k in keys])
    d = np.array([res["pitches"][k]["dT_floor"] for k in keys])
    return dict(order_q_up=[keys[i] for i in np.argsort(-q)], order_dT_s=[keys[i] for i in np.argsort(d)])


def gap_measure(res):
    """smallest relative q_up gap between neighbouring pitches (used to choose the dominant inputs for the corner design)"""
    keys = sorted(res["pitches"])
    q = np.array([res["pitches"][k]["q_up"] for k in keys])
    if len(q) < 2:
        return 0.0   # dry run (one pitch)
    return float(np.min(np.abs(np.diff(q)) / q.mean()))


def save(path, obj):
    json.dump(obj, open(path + ".tmp", "w"), indent=1, default=float)
    os.replace(path + ".tmp", path)


def main():
    fc.init_warp()
    which, out = sys.argv[1], sys.argv[2]
    os.makedirs(os.path.dirname(out), exist_ok=True)
    t0 = time.time()
    if which == "selftest":
        P = kc.make_P(p=REF, level=3)
        st = kc.Steady(P, 3)
        rows = [summarise_row(st, f) for f in (30.0, 60.0, 120.0)]
        print("selftest rows", len(rows), "monotone drop:", rows[0] > rows[1] > rows[2])
        save(out, dict(set="selftest", rows=rows))
        return
    if which == "primary":
        r = run_setting({}, 4)
        r.update(orders(r))
        res = dict(set="primary", name="primary", **r)
        print("primary f0 %.3f l/h/m2; q_up order %s; dT_s order %s" % (r["f0"], r["order_q_up"], r["order_dT_s"]))
        for k, v in sorted(r["pitches"].items()):
            print(" %s mm: q_up %.2f W/m2 (%.2f W/m pipe), q_down %.2f, dT_s %.3f K, dT_pitch %.3f K, Ts mean %.2f max %.2f C, drop %.2f K, L %.1f m" % (
                k, v["q_up"], v["q_up_per_m_pipe"], v["q_down"], v["dT_floor"], v["dT_pitch"], v["Ts_mean"], v["Ts_max"], v["drop"], v["pipe_length_m"]))
        save(out, res)
    elif which in ("oat", "alt"):
        res = dict(set=which, settings={})
        todo = setting_list() if which == "oat" else [("primary", {})]
        for name, ov in todo:
            r = run_setting(ov, 4, "equal_flow" if which == "oat" else "fixed_drop")
            r.update(orders(r))
            r["gap"] = gap_measure(r)
            res["settings"][name] = dict(ov=ov, **r)
            print("%-14s q_up order %s dT_s order %s gap %.4f" % (name, "-".join(r["order_q_up"]), "-".join(r["order_dT_s"]), r["gap"]), flush=True)
            save(out, res)
        orq = {tuple(v["order_q_up"]) for v in res["settings"].values()}
        ord_ = {tuple(v["order_dT_s"]) for v in res["settings"].values()}
        res["distinct_order_q_up"] = len(orq)
        res["distinct_order_dT_s"] = len(ord_)
        res["holds"] = (len(orq) == 1 and len(ord_) == 1) if which == "oat" else None
        print("%s: distinct q_up orders %d, dT_s orders %d" % (which, len(orq), len(ord_)))
        save(out, res)
    elif which == "joint":
        from scipy.stats import qmc
        base = {name: json.load(open(OAT_FILE))["settings"] for name in ["x"]}["x"]
        prim = base["primary"]
        g0 = prim["gap"]
        eff = []
        for name, key, lo, hi in SETTINGS:
            ch = [abs(base[name + s]["gap"] - g0) for s in ("-lo", "-hi") if name + s in base]
            eff.append((max(ch), name))
        eff.sort(reverse=True)
        dom = [n for _, n in eff[:6]]
        print("dominant six (largest change of the smallest relative q_up gap):", dom)
        defaults = kc.DEFAULTS
        dflt = dict(Rtop=defaults["Rtop"], Rbot=defaults["Rbot"], T_below=defaults["T_below"], T_air=defaults["T_air"], Rp=defaults["Rp"],
                    d_o=defaults["d_o"], zc_clear=defaults["zc_clear"], lam_conc=defaults["lam_conc"], lam_lev=defaults["lam_lev"],
                    th_lev=defaults["th_lev"], lam_aer=0.16, th_aer=0.040, th_scr=defaults["th_scr"], lam_scr=defaults["lam_scr"],
                    th_conc=defaults["th_conc"], A_c=defaults["A_c"], drop200=DROP_REF)
        rng = {}
        for name, key, lo, hi in SETTINGS:
            rng[name] = (key, dflt[key] if lo is None else lo, dflt[key] if hi is None else hi)
        names = [s[0] for s in SETTINGS]
        sob = qmc.Sobol(d=len(names), scramble=True, seed=1111).random(128)
        pts = []
        for i, u in enumerate(sob):
            pts.append(("sobol%03d" % i, {rng[n][0]: rng[n][1] + ui * (rng[n][2] - rng[n][1]) for n, ui in zip(names, u)}))
        for i, bits in enumerate(itertools.product((0, 1), repeat=len(dom))):
            ov = {}
            for n, b in zip(dom, bits):
                key, lo, hi = rng[n]
                ov[key] = hi if b else lo
            pts.append(("corner%02d" % i, ov))
        res = dict(set="joint", dominant=dom, settings={})
        for name, ov in pts:
            r = run_setting(ov, 3)
            r.update(orders(r))
            res["settings"][name] = dict(ov=ov, **r)
            if len(res["settings"]) % 16 == 0:
                print("  %d of %d settings, %.0f s" % (len(res["settings"]), len(pts), time.time() - t0), flush=True)
                save(out, res)
        orq = {tuple(v["order_q_up"]) for v in res["settings"].values()}
        ord_ = {tuple(v["order_dT_s"]) for v in res["settings"].values()}
        res["distinct_order_q_up"], res["distinct_order_dT_s"] = len(orq), len(ord_)
        res["orders_q_up"] = sorted(["-".join(o) for o in orq])
        res["orders_dT_s"] = sorted(["-".join(o) for o in ord_])
        print("joint: %d settings, distinct q_up orders %s, dT_s orders %s" % (len(pts), res["orders_q_up"], res["orders_dT_s"]))
        save(out, res)
    res_t = time.time() - t0
    print("done %s %.0fs" % (which, res_t))


def summarise_row(st, flow):
    return float(st.solve(flow_lh=flow)["drop"])


if __name__ == "__main__":
    main()
