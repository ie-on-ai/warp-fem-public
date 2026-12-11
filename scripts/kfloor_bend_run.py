"""Campaign 11B amendment A1: runs of the serpentine bend model. Exploration, model only; protocol B's no-bend 3-D results are known (not blind).

usage:
  kfloor_bend_run.py case <pitch_mm> <hp_mm> <bend:1|0> <mode:drop|uniform> out.json     one solve
  kfloor_bend_run.py count <pitch_mm> <hp_mm> out.json                                   mesh counts only (no solve), for memory extrapolation
  kfloor_bend_run.py judge out.json <pitch_mm:f1,f2,f3> ...                              the agreement rule and the reported comparisons

Domain: x in [0, 2p] (adiabatic lateral planes), full tubes at x = p/2 and 3p/2, straight legs of length y_b = 3.5 p, a 180 degree bend of radius
p/2 (centre (p, y_b)), Ly = y_b + p/2 + d_o/2 + 10 mm. Pipe length L = 2 y_b + pi p/2. Water flow f0 x p x L (f0 from protocol B's primary
calibration, PRIMARY below: flow per area with the area p L the pipe serves). Window of the straight part: y in [p, 2p] (at least 1.5 p from the
bend). The 2-D reference: kfloor_core circuit model with A_c = p L (the same flow), N = 2 nL, mesh level 4: what the ranking uses.
The "no-bend" model (bend = 0) has the same domain and flow, the legs running to Ly.
"""
from __future__ import annotations

import json
import math
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import kfloor_core as kc  # noqa: E402
import kfloor_bend_mesh as bm  # noqa: E402
import kfloor_bend as kb  # noqa: E402
import floor_core as fc  # noqa: E402
import gci_mesh as gm  # noqa: E402

PRIMARY = os.environ.get("KFLOOR_PRIMARY", "results/11B/runs/rank-primary.json")
YB_FACTOR = 3.5
TW_UNI = 35.0
# agreement rule of amendment A1 (fixed before the hash, see results/11B-amendment-A1.md)
WIN_Q, WIN_D = 0.03, 0.10            # straight window: bend model against the no-bend strip, same arrangement, domain and flow (rule b)


def case(pitch_mm, hp_mm, bend, mode):
    p = pitch_mm / 1000.0
    P = kc.make_P(p=p)
    f0 = json.load(open(PRIMARY))["f0"]
    yb = YB_FACTOR * p
    t = time.time()
    mesh = bm.build(P, hp_mm / 1000.0, yb=yb, Ly=(yb + 0.5 * p + 0.5 * P["d_o"] + 0.010) if not bend else None, bend=bool(bend))
    tm = time.time() - t
    B = kb.BendFloor(P, mesh)
    Ly = mesh["info"]["Ly"]
    Lp = 2.0 * yb + math.pi * 0.5 * p          # pipe length of the bend model (the no-bend model gets the same flow)
    t = time.time()
    if mode == "uniform":
        r = B.solve(Tw_uniform=TW_UNI)
    else:
        r = B.solve(T_sup=P["T_sup"], flow_lh=f0 * p * Lp)
    ts = time.time() - t
    out = dict(pitch_mm=pitch_mm, hp_mm=hp_mm, bend=bool(bend), mode=mode, yb=yb, Ly=Ly, n_nodes=r["n_nodes"], n_tets=r["n_tets"], h_mean=r["h_mean"],
               mesh_s=tm, solve_s=ts, cg_iters=r["info"]["cg_iters"], fp=r["info"]["fp"], nL=B.nL, nB=B.nB, f0=f0)
    for k in ("q_up", "q_down", "Ts_mean", "Ts_max", "Ts_min", "dT_floor", "hot_xy", "cold_xy", "balance_wall", "Q_up", "Q_down", "Q_wall"):
        out[k] = r[k]
    for k in ("balance_water", "drop", "Q_water"):
        if k in r:
            out[k] = float(r[k])
    out["zones"] = r["zones"]
    w = r["zones"]["window"]
    Twa, Twb = r["Twa_window"], r["Twb_window"]
    sw = kb.section_window(P, Twa, Twb)
    out.update(Twa_window=Twa, Twb_window=Twb, sec_window=sw,
               rel_window_q=abs(w["q_up"] - sw["q_up"]) / sw["q_up"], rel_window_dT=abs(w["dT"] - sw["dT_pitch"]) / sw["dT_pitch"])
    if mode == "drop":
        P2 = kc.make_P(p=p, A_c=p * Lp, N=2 * B.nL)
        r2 = kc.Steady(P2, 4).solve(flow_lh=f0 * P2["A_c"])
        out.update(q_up2=r2["q_up"], dT2=r2["dT_floor"], drop2=r2["drop"], q_down2=r2["q_down"], Ts_max2=r2["Ts_max"],
                   rel_q_up=abs(r["q_up"] - r2["q_up"]) / r2["q_up"], rel_dT=abs(r["dT_floor"] - r2["dT_floor"]) / r2["dT_floor"])
    return out


def judge(paths):
    prim = json.load(open(PRIMARY))["pitches"]
    res = dict(pitches={})
    for k, files in paths.items():
        rows = sorted([json.load(open(x)) for x in files.split(",")], key=lambda r: -r["h_mean"])
        fin = rows[-1]
        d = dict(levels=rows, finest=fin)
        if len(rows) >= 3:
            for name in ("q_up", "dT_floor"):
                t = gm.triplet(rows[-1][name], rows[-2][name], rows[-3][name], rows[-1]["h_mean"], rows[-2]["h_mean"], rows[-3]["h_mean"])
                d["gci_" + name] = {x: (float(y) if isinstance(y, (int, float, np.floating)) else y) for x, y in t.items()
                                    if x in ("p", "gci", "supported", "reasons", "asym", "fext", "ea21")}
            t = gm.triplet(*[rows[i]["zones"]["bend_zone"]["Ts_max"] for i in (-1, -2, -3)], *[rows[i]["h_mean"] for i in (-1, -2, -3)])
            d["gci_hot_spot"] = {x: (float(y) if isinstance(y, (int, float, np.floating)) else y) for x, y in t.items() if x in ("p", "gci", "supported")}
        # reported: bend excess against the leg window
        z, wz = fin["zones"]["bend_zone"], fin["zones"]["window"]
        p = fin["pitch_mm"] / 1000.0
        A_b = 2.0 * p * (fin["Ly"] - fin["yb"])
        exc = (z["q_up"] - wz["q_up"]) * A_b
        d["bend_excess_W"] = exc
        d["bend_excess_equiv_length_m"] = exc / (wz["q_up"] * p)           # equivalent length (m) of straight floor of width p
        d["room_effect"] = {"L3": exc / (wz["q_up"] * p * 3.0), "L5": exc / (wz["q_up"] * p * 5.0)}   # one bend per leg of length L, relative to the leg's heat
        d["hot_spot_excess_K"] = z["Ts_max"] - wz["Ts_max"]
        sf = os.path.join(os.path.dirname(files.split(",")[0]), "straight-%s-drop-2.6667.json" % k)
        s0 = json.load(open(sf))        # the same domain and flow without the bend (tetrahedral): required for rule (b)
        wb, ws = fin["zones"]["window"], s0["zones"]["window"]
        d["no_bend_tet"] = dict(q_up=s0["q_up"], dT_floor=s0["dT_floor"], Ts_max=s0["Ts_max"], drop=s0["drop"], Q_up=s0["Q_up"], file=sf,
                                window=ws)
        d["bend_minus_nobend"] = dict(q_up_rel=(fin["q_up"] - s0["q_up"]) / s0["q_up"], dT_rel=(fin["dT_floor"] - s0["dT_floor"]) / s0["dT_floor"],
                                      Ts_max_K=fin["Ts_max"] - s0["Ts_max"], drop_K=fin["drop"] - s0["drop"])
        d["window_vs_nobend"] = dict(q_rel=abs(wb["q_up"] - ws["q_up"]) / ws["q_up"], dT_rel=abs(wb["dT"] - ws["dT"]) / ws["dT"])
        d["window_q_ok"] = d["window_vs_nobend"]["q_rel"] <= WIN_Q          # rule (b)
        d["window_dT_ok"] = d["window_vs_nobend"]["dT_rel"] <= WIN_D
        res["pitches"][k] = d
    keys = sorted(res["pitches"])
    q3 = {k: res["pitches"][k]["finest"]["q_up"] for k in keys}
    d3 = {k: res["pitches"][k]["finest"]["dT_floor"] for k in keys}
    q2 = {k: prim["%03d" % int(k)]["q_up"] for k in keys}
    d2 = {k: prim["%03d" % int(k)]["dT_floor"] for k in keys}
    od = lambda v, desc: [k for k, _ in sorted(v.items(), key=lambda kv: -kv[1] if desc else kv[1])]
    res["order_q_up_bend"], res["order_q_up_2d"] = od(q3, True), od(q2, True)
    res["order_dT_bend"], res["order_dT_2d"] = od(d3, False), od(d2, False)
    res["order_equal"] = res["order_q_up_bend"] == res["order_q_up_2d"] and res["order_dT_bend"] == res["order_dT_2d"]    # rule (a)
    res["window_ok"] = all(res["pitches"][k]["window_q_ok"] and res["pitches"][k]["window_dT_ok"] for k in keys)           # rule (b)
    res["agrees"] = bool(res["order_equal"] and res["window_ok"])
    return res


def main():
    fc.init_warp()
    cmd = sys.argv[1]
    if cmd == "case":
        r = case(float(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), sys.argv[5])
        os.makedirs(os.path.dirname(sys.argv[6]), exist_ok=True)
        json.dump(r, open(sys.argv[6], "w"), indent=1, default=float)
        print("p %.0f hp %.2f bend %d %s: nodes %d tets %d; window q_up vs section %.2e, dT %.2e; %s; fp %d cg %d solve %.0f s" % (
            r["pitch_mm"], r["hp_mm"], r["bend"], r["mode"], r["n_nodes"], r["n_tets"], r["rel_window_q"], r["rel_window_dT"],
            ("whole strip vs 2-D: q_up %.2e dT_s %.2e; water vs slab %.1e" % (r["rel_q_up"], r["rel_dT"], r["balance_water"])) if r["mode"] == "drop" else "uniform water",
            r["fp"], r["cg_iters"], r["solve_s"]))
    elif cmd == "count":
        p = float(sys.argv[2]) / 1000.0
        P = kc.make_P(p=p)
        yb = YB_FACTOR * p
        t = time.time()
        m = bm.build(P, float(sys.argv[3]) / 1000.0, yb=yb, bend=True)
        r = dict(pitch_mm=float(sys.argv[2]), hp_mm=float(sys.argv[3]), n_nodes=m["info"]["n_nodes"], n_tets=m["info"]["n_tets"], mesh_s=time.time() - t)
        json.dump(r, open(sys.argv[4], "w"), indent=1)
        print("count p %.0f hp %.2f: nodes %d tets %d" % (r["pitch_mm"], r["hp_mm"], r["n_nodes"], r["n_tets"]))
    elif cmd == "judge":
        paths = {a.split(":", 1)[0]: a.split(":", 1)[1] for a in sys.argv[3:]}
        res = judge(paths)
        json.dump(res, open(sys.argv[2], "w"), indent=1, default=float)
        print("bend check: (a) order equal %s, (b) window ok %s -> agrees %s" % (res["order_equal"], res["window_ok"], res["agrees"]))


if __name__ == "__main__":
    main()
