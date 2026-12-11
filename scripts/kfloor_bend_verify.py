"""Campaign 11B amendment A1: summary of the verification ladder of the bend model (200 mm only: not a selected spacing; serpentine layout).

usage: kfloor_bend_verify.py out.json     reads results/11B/runs/bend-verify-serp/*.json and the .time files of the bv2-* runs; no solve.
Items: energy balance; straight limit (uniform water temperature: window of the bend model and of the straight tetrahedral model
against the 2-D section, and the two against each other); mesh study of the strip with the water drop (3 levels, GCI as gci_mesh.py);
memory (peak RSS of each run, a fit against the number of tetrahedra, extrapolation to the selected spacings from mesh counts).
"""
from __future__ import annotations

import glob
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gci_mesh as gm  # noqa: E402

D = "results/11B/runs/bend-verify-serp/"
R = "results/11B/runs/"
LEV = ["6", "4", "2.6667"]


def L(name):
    return json.load(open(D + name))


def rss(id_):
    rs = fp = None
    for l in open(R + id_ + ".time"):
        if "maximum resident set size" in l:
            rs = float(l.split()[0]) / 1e9
        if "peak memory footprint" in l:
            fp = float(l.split()[0]) / 1e9
    return max(rs, fp)


def tri(vals, hs):
    t = gm.triplet(vals[2], vals[1], vals[0], hs[2], hs[1], hs[0])
    return {k: (float(v) if isinstance(v, (int, float, np.floating)) else v) for k, v in t.items() if k in
            ("p", "gci", "supported", "reasons", "asym", "ea21", "ea32", "r21", "r32", "fext")}


def main():
    out = {}
    drop = [L("bend200-drop-%s.json" % h) for h in LEV]
    ub = [L("b1200-uni-%s.json" % h) for h in LEV]
    us = [L("b0200-uni-%s.json" % h) for h in LEV]
    out["energy_balance"] = dict(max_wall=max(r["balance_wall"] for r in drop + ub + us), max_water=max(r["balance_water"] for r in drop))
    out["straight_limit"] = [dict(hp_mm=a["hp_mm"], bend_window_vs_section_q=a["rel_window_q"], bend_window_vs_section_dT=a["rel_window_dT"],
                                   straight_window_vs_section_q=b["rel_window_q"], straight_window_vs_section_dT=b["rel_window_dT"],
                                   bend_vs_straight_window_q=abs(a["zones"]["window"]["q_up"] - b["zones"]["window"]["q_up"]) / b["zones"]["window"]["q_up"],
                                   bend_vs_straight_window_dT=abs(a["zones"]["window"]["dT"] - b["zones"]["window"]["dT"]) / b["zones"]["window"]["dT"])
                             for a, b in zip(ub, us)]
    s0 = L("straight-200-drop-2.6667.json")
    wb, ws = drop[-1]["zones"]["window"], s0["zones"]["window"]
    out["window_vs_nobend_drop"] = dict(q_rel=abs(wb["q_up"] - ws["q_up"]) / ws["q_up"], dT_rel=abs(wb["dT"] - ws["dT"]) / ws["dT"],
                                        window_vs_section_dT_bend=drop[-1]["rel_window_dT"], window_vs_section_dT_nobend=s0["rel_window_dT"],
                                        Twa_Twb_window=[drop[-1]["Twa_window"], drop[-1]["Twb_window"]])
    print("window with the drop, bend against no-bend: q %.2e dT %.2e; against the 2-D section: dT %.3f (bend) %.3f (no bend); leg temperatures %s" % (
        out["window_vs_nobend_drop"]["q_rel"], out["window_vs_nobend_drop"]["dT_rel"], drop[-1]["rel_window_dT"], s0["rel_window_dT"], out["window_vs_nobend_drop"]["Twa_Twb_window"]))
    hs = [r["h_mean"] for r in drop]
    out["mesh_study_200"] = dict(h_mean=hs, n_tets=[r["n_tets"] for r in drop],
                                 q_up=dict(v=[r["q_up"] for r in drop], **tri([r["q_up"] for r in drop], hs)),
                                 dT_floor=dict(v=[r["dT_floor"] for r in drop], **tri([r["dT_floor"] for r in drop], hs)),
                                 hot_spot_Ts_max=dict(v=[r["zones"]["bend_zone"]["Ts_max"] for r in drop], **tri([r["zones"]["bend_zone"]["Ts_max"] for r in drop], hs)),
                                 bend_zone_q_up=dict(v=[r["zones"]["bend_zone"]["q_up"] for r in drop], **tri([r["zones"]["bend_zone"]["q_up"] for r in drop], hs)),
                                 window_q_up=dict(v=[r["zones"]["window"]["q_up"] for r in drop], **tri([r["zones"]["window"]["q_up"] for r in drop], hs)))
    mem = []
    for h in LEV:
        i = "bv2-drop-200-" + h
        mem.append(dict(id=i, n_tets=L("bend200-drop-%s.json" % h)["n_tets"], rss_GB=rss(i)))
    x = np.array([m["n_tets"] for m in mem], float)
    y = np.array([m["rss_GB"] for m in mem])
    A = np.vstack([np.ones_like(x), x]).T
    c = np.linalg.lstsq(A, y, rcond=None)[0]
    ext = []
    for p in (100, 250):
        for h in LEV:
            cnt = json.load(open(D + "count-%d-%s.json" % (p, h)))
            ext.append(dict(pitch_mm=p, hp_mm=float(h), n_tets=cnt["n_tets"], n_nodes=cnt["n_nodes"], est_rss_GB=float(c[0] + c[1] * cnt["n_tets"]),
                            est_with_30pc=float(1.3 * (c[0] + c[1] * cnt["n_tets"]))))
    out["memory"] = dict(runs=mem, fit_GB_base=float(c[0]), fit_GB_per_Mtets=float(c[1] * 1e6), extrapolation=ext)
    json.dump(out, open(sys.argv[1], "w"), indent=1, default=float)
    print("energy balance wall %.1e water %.1e" % (out["energy_balance"]["max_wall"], out["energy_balance"]["max_water"]))
    for s in out["straight_limit"]:
        print("straight hp %.2f: bend/section q %.2e dT %.2e; straight/section q %.2e dT %.2e; bend vs straight q %.2e dT %.2e" % (
            s["hp_mm"], s["bend_window_vs_section_q"], s["bend_window_vs_section_dT"], s["straight_window_vs_section_q"], s["straight_window_vs_section_dT"],
            s["bend_vs_straight_window_q"], s["bend_vs_straight_window_dT"]))
    for k in ("q_up", "dT_floor", "hot_spot_Ts_max", "bend_zone_q_up", "window_q_up"):
        m = out["mesh_study_200"][k]
        print("mesh %s: %s p=%s GCI=%s supported=%s %s" % (k, ["%.4f" % v for v in m["v"]], m.get("p"), m.get("gci"), m.get("supported"), m.get("reasons")))
    print("memory fit base %.2f GB + %.2f GB per Mtets" % (c[0], c[1] * 1e6))
    for e in ext:
        print(" p %d hp %.2f: %d tets, estimate %.2f GB (x1.3: %.2f)" % (e["pitch_mm"], e["hp_mm"], e["n_tets"], e["est_rss_GB"], e["est_with_30pc"]))


if __name__ == "__main__":
    main()
