"""Campaign 11B 3-D check. Exploration, model only, not validated.

usage:
  kfloor_run3d.py select results/11B/runs/rank-primary.json out.json   which pitches the 3-D check runs (the protocol's rule)
  kfloor_run3d.py solve <pitch_mm> <h_mm> out.json [Ly_mm]            one 3-D strip (with the water drop) and the 2-D circuit model of the same
                                                                       strip; flow per area f0 from the primary ranking run
  kfloor_run3d.py judge out.json <pitch_mm:file1,file2,file3> ...    the agreement rule over the stored solves (finest level of each pitch)

Strip: x in [0, p] with half pipes on the symmetry planes, y in [0, Ly] along the pipes (Ly = 0.5 m), counterflow pair of legs, the
turn at y = Ly carries no heat (bends are not modelled). Domain flow = f0 x p x Ly (half-pipe convention, see kfloor_3d.py): the water
drop equals that of the full circuit. The 2-D reference is the circuit model with A_c = 2 p Ly, N = 2 ny, flow f0 x A_c, mesh level 4.
"""
from __future__ import annotations

import json
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import kfloor_core as kc  # noqa: E402
import kfloor_3d as k3  # noqa: E402
import floor_core as fc  # noqa: E402
import gci_mesh as gm  # noqa: E402

PRIMARY = os.environ.get("KFLOOR_PRIMARY", "results/11B/runs/rank-primary.json")   # KFLOOR_PRIMARY: code-path test only
BAND_Q = 0.03     # |q_up(3-D) - q_up(2-D)| / q_up(2-D)
BAND_D = 0.10     # |dT_s(3-D) - dT_s(2-D)| / dT_s(2-D)
LY = 0.5
LEVELS = (7.5, 5.0, 10.0 / 3.0)   # mm, nominal horizontal cell size, ratio 1.5


def select(prim):
    oq, od = prim["order_q_up"], prim["order_dT_s"]
    tops = [oq[0]] if oq[0] == od[0] else [oq[0], od[0]]
    low = oq[-1]
    sel = []
    for k in tops + [low]:
        if k not in sel:
            sel.append(k)
    return dict(top_pick=tops[0] if len(tops) == 1 else None, tops=tops, low=low, selected=sel,
                single_top_pick=len(tops) == 1)


def solve(pitch_mm, h_mm, Ly=LY):
    prim = json.load(open(PRIMARY))
    f0 = prim["f0"]
    p = pitch_mm / 1000.0
    P = kc.make_P(p=p)
    f = k3.Floor3D(P, h=h_mm / 1000.0, Ly=Ly, pipes=True)
    t = time.time()
    r3 = f.solve(T_sup=P["T_sup"], flow_dom_lh=f0 * p * f.Ly)
    t3 = time.time() - t
    P2 = kc.make_P(p=p, A_c=2 * p * f.Ly, N=2 * f.ny)
    r2 = kc.Steady(P2, 4).solve(flow_lh=f0 * P2["A_c"])
    out = dict(pitch_mm=pitch_mm, h_mm=h_mm, hx=f.hx, Ly=f.Ly, nodes=r3["n_nodes"], nx=f.nx, ny=f.ny, nz=f.nz, f0=f0,
               q_up3=r3["q_up"], q_down3=r3["q_down"], dT3=r3["dT_floor"], Ts_mean3=r3["Ts_mean"], Ts_max3=r3["Ts_max"], drop3=r3["drop"],
               balance3=r3["balance_wall"], water_vs_slab3=abs(r3["Q_water"] - r3["Q_up"] - r3["Q_down"]) / r3["Q_water"],
               q_up2=r2["q_up"], q_down2=r2["q_down"], dT2=r2["dT_floor"], Ts_mean2=r2["Ts_mean"], Ts_max2=r2["Ts_max"], drop2=r2["drop"],
               cg_iters=r3["info"]["cg_iters"], fp=r3["info"]["fp"], seconds3=t3)
    out["rel_q_up"] = abs(out["q_up3"] - out["q_up2"]) / out["q_up2"]
    out["rel_dT"] = abs(out["dT3"] - out["dT2"]) / out["dT2"]
    return out


def judge(paths):
    """paths: {pitch_mm: [json files, coarse to fine]}"""
    prim = json.load(open(PRIMARY))
    sel = select(prim)
    res = dict(selection=sel, pitches={})
    for k in sel["selected"]:
        rows = [json.load(open(x)) for x in paths[k].split(",")]
        rows = sorted(rows, key=lambda r: -r["hx"])
        fin = rows[-1]
        d = dict(levels=rows, finest=fin)
        if len(rows) >= 3:
            for name, a in (("q_up3", "q_up3"), ("dT3", "dT3")):
                t = gm.triplet(rows[-1][a], rows[-2][a], rows[-3][a], rows[-1]["hx"], rows[-2]["hx"], rows[-3]["hx"])
                d["gci_" + name] = {x: (float(y) if isinstance(y, (int, float, np.floating)) else y) for x, y in t.items()
                                    if x in ("p", "gci", "supported", "reasons", "asym", "fext", "ea21")}
        d["band_q_up"] = fin["rel_q_up"] <= BAND_Q
        d["band_dT"] = fin["rel_dT"] <= BAND_D
        res["pitches"][k] = d
    keys = sel["selected"]
    prim_p = prim["pitches"]

    def order(vals, desc):
        return [k for k, _ in sorted(vals.items(), key=lambda kv: -kv[1] if desc else kv[1])]
    q3 = {k: res["pitches"][k]["finest"]["q_up3"] for k in keys}
    d3 = {k: res["pitches"][k]["finest"]["dT3"] for k in keys}
    q2 = {k: prim_p[k]["q_up"] for k in keys}
    d2 = {k: prim_p[k]["dT_floor"] for k in keys}
    res["order_q_up_3d"], res["order_q_up_2d"] = order(q3, True), order(q2, True)
    res["order_dT_3d"], res["order_dT_2d"] = order(d3, False), order(d2, False)
    res["order_q_up_equal"] = res["order_q_up_3d"] == res["order_q_up_2d"]
    res["order_dT_equal"] = res["order_dT_3d"] == res["order_dT_2d"]
    res["bands_ok"] = all(res["pitches"][k]["band_q_up"] and res["pitches"][k]["band_dT"] for k in keys)
    res["agrees"] = bool(res["order_q_up_equal"] and res["order_dT_equal"] and res["bands_ok"])
    return res


def main():
    fc.init_warp()
    cmd = sys.argv[1]
    if cmd == "select":
        s = select(json.load(open(sys.argv[2])))
        json.dump(s, open(sys.argv[3], "w"), indent=1)
        print("selection", s)
    elif cmd == "solve":
        pm, hm, out = float(sys.argv[2]), float(sys.argv[3]), sys.argv[4]
        Ly = float(sys.argv[5]) / 1000.0 if len(sys.argv) > 5 else LY
        r = solve(pm, hm, Ly)
        os.makedirs(os.path.dirname(out), exist_ok=True)
        json.dump(r, open(out, "w"), indent=1, default=float)
        print("pitch %.0f h %.2f mm: nodes %d, 3-D vs 2-D q_up %.2e dT_s %.2e, water vs slab %.1e, fp %d cg %d, %.0f s" % (
            pm, hm, r["nodes"], r["rel_q_up"], r["rel_dT"], r["water_vs_slab3"], r["fp"], r["cg_iters"], r["seconds3"]))
    elif cmd == "judge":
        out = sys.argv[2]
        paths = {}
        for a in sys.argv[3:]:
            k, f = a.split(":", 1)
            paths[k] = f
        res = judge(paths)
        json.dump(res, open(out, "w"), indent=1, default=float)
        print("3-D check: order q_up equal %s, order dT_s equal %s, bands ok %s -> agrees %s" % (
            res["order_q_up_equal"], res["order_dT_equal"], res["bands_ok"], res["agrees"]))


if __name__ == "__main__":
    main()
