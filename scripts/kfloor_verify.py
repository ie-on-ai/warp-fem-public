"""Campaign 11B verification ladder (model only, before the ranking runs).

usage: kfloor_verify.py <check> <out.json>
  1d       pipe-free stack against the series resistances: 2-D (4 levels) and 3-D (3 levels)
  closed   closed-form periodic line source in a homogeneous strip (floor_verify.line_source_g) against the 2-D section,
           4 levels, pitches 100, 200 and 250 mm
  mesh2d   2-D circuit: mesh study of q_up, dT_floor (4 levels, GCI per Celik et al. 2008 as gci_mesh.py), energy balance,
           pitches 100, 200 and 250 mm, flow per area 16.4 l/h/m2 (a fixed value, not the calibration)
  straight 3-D (thin strip, uniform water temperature 35 C) against the 2-D section, pitches 100, 200, 250 mm, 2 levels
  circuit3d 3-D strip with the water drop (half-pipe convention) against the 2-D circuit model of the same strip,
           pitch 200 mm, 3 mesh levels, energy balance; reports peak memory estimate inputs (nodes)
  mem3d    one 3-D circuit solve at a given h and pitch (for /usr/bin/time -l): kfloor_verify.py mem3d out.json <p> <h> <Ly>
Only differences are printed for the checks that run at several pitches (the pitch ranking is the protocol's, after the hash).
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
import kfloor_3d as k3  # noqa: E402
import floor_core as fc  # noqa: E402
import floor_verify as fv  # noqa: E402  (line_source_g only)
import gci_mesh as gm  # noqa: E402

F0 = 16.4  # l/h/m2 (fixed for the mesh studies)
HMAX = {1: 0.010, 2: 0.005, 3: 0.0025, 4: 0.00125}


def rel(a, b):
    return abs(a - b) / max(abs(b), 1e-300)


def check_1d():
    out = []
    for lv in (1, 2, 3, 4):
        P = kc.make_P(T_air=21.0, T_below=18.0)
        st = kc.Steady(P, lv, pipes=False)
        r = st.solve(Tw_uniform=0.0)
        ref = 3.0 / (P["Rtop"] + P["Rbot"] + sum(t / l for t, l in zip(*[[P[a] for a in ks] for ks in
              (("th_conc", "th_lev", "th_pur1", "th_pur2", "th_scr"), ("lam_conc", "lam_lev", "lam_pur1", "lam_pur2", "lam_scr"))])))
        out.append(dict(dim=2, level=lv, q_up=r["q_up"], q_down=r["q_down"], series=ref,
                        rel_err=max(abs(-r["q_up"] - ref), abs(r["q_down"] - ref)) / ref))
        print("1d 2-D level", lv, "rel_err %.2e" % out[-1]["rel_err"], flush=True)
    for h in (0.01, 0.005, 0.0033):
        P = kc.make_P(T_air=21.0, T_below=18.0)
        f = k3.Floor3D(P, h=h, pipes=False, ny=3)
        r = f.solve(Tw_uniform=0.0, tol=1e-12)
        ref = out[0]["series"]
        out.append(dict(dim=3, h=h, q_up=r["q_up"], q_down=r["q_down"], series=ref,
                        rel_err=max(abs(-r["q_up"] - ref), abs(r["q_down"] - ref)) / ref))
        print("1d 3-D h", h, "rel_err %.2e" % out[-1]["rel_err"], flush=True)
    return dict(check="1d", rows=out, max_rel_err=max(o["rel_err"] for o in out))


def check_closed():
    rows = []
    for p in (0.10, 0.20, 0.25):
        for lv in (1, 2, 3, 4):
            P = kc.make_P(p=p, lam_conc=1.4, lam_lev=1.4, lam_pur1=1.4, lam_pur2=1.4, lam_scr=1.4, Rtop=1e-7, Rbot=1e-7,
                          T_air=0.0, T_below=0.0, T_sup=1.0, N=8, A_c=5.0)
            st = kc.Steady(P, lv)
            Q = st.Q
            th, lam, rc, z = fc.layer_stack(Q)
            H = z[-1]
            z0 = z[4] + Q["zc_rel"]
            ro = 0.5 * Q["d_o"]
            a = np.linspace(0, 2 * math.pi, 2000, endpoint=False)
            g = fv.line_source_g(ro * np.cos(a), z0 + ro * np.sin(a), z0, H, p).mean()
            qprime = 1.0 / (Q["Rp"] + g / 1.4)
            r = st.solve(flow_lh=1.0e6)
            qnum = r["Q_up"] + r["Q_down"]
            qnum = qnum / st.L
            rows.append(dict(pitch=p, level=lv, q_numeric=qnum, q_closed_form=qprime, rel_diff=rel(qnum, qprime)))
        print("closed p=%.2f rel_diff levels 1-4:" % p, " ".join("%.2e" % x["rel_diff"] for x in rows[-4:]), flush=True)
    return dict(check="closed", rows=rows, max_rel_diff_level4=max(x["rel_diff"] for x in rows if x["level"] == 4))


def study(vals, hs):
    """vals, hs ordered coarse -> fine; triplets (3 finest) and (3 coarsest)."""
    out = {}
    for name, idx in (("fine", (-1, -2, -3)), ("coarse", (-2, -3, -4))):
        if abs(idx[-1]) > len(vals):
            continue
        f1, f2, f3 = (vals[i] for i in idx)
        h1, h2, h3 = (hs[i] for i in idx)
        t = gm.triplet(f1, f2, f3, h1, h2, h3, pf=None)
        out[name] = {k: (float(v) if isinstance(v, (int, float, np.floating)) else v) for k, v in t.items() if k in
                     ("p", "gci", "gci32", "ea21", "ea32", "eext", "asym", "supported", "mono", "r21", "r32", "fext")}
        out[name]["reasons"] = t["reasons"]
    return out


def check_mesh2d():
    res = []
    for p in (0.10, 0.20, 0.25):
        vq, vd, vb = [], [], []
        for lv in (1, 2, 3, 4):
            P = kc.make_P(p=p, level=lv)
            st = kc.Steady(P, lv)
            r = st.solve(flow_lh=F0 * P["A_c"])
            vq.append(r["q_up"]); vd.append(r["dT_floor"]); vb.append(r["balance"])
        hs = [HMAX[l] for l in (1, 2, 3, 4)]
        sq, sd = study(vq, hs), study(vd, hs)
        res.append(dict(pitch=p, q_up=vq, dT_floor=vd, balance=vb, hs=hs, study_q_up=sq, study_dT_floor=sd))
        print("mesh2d p=%.2f: max balance %.1e; level 4 vs 3 relative change q_up %.2e dT_floor %.2e; GCI(fine) q_up %s dT_floor %s" % (
            p, max(vb), rel(vq[3], vq[2]), rel(vd[3], vd[2]),
            ("%.2e" % sq["fine"]["gci"]) if sq["fine"].get("supported") else "not supported",
            ("%.2e" % sd["fine"]["gci"]) if sd["fine"].get("supported") else "not supported"), flush=True)
    return dict(check="mesh2d", rows=res)


def check_straight():
    rows = []
    for p in (0.10, 0.20, 0.25):
        P = kc.make_P(p=p)
        r2 = kc.Steady(P, 4).solve(Tw_uniform=35.0)
        for h in (0.01, 0.005, 0.0033):
            f = k3.Floor3D(P, h=h, pipes=True, ny=4)
            r3 = f.solve(Tw_uniform=35.0, tol=1e-11)
            rows.append(dict(pitch=p, h=h, q_up3=r3["q_up"], q_up2=r2["q_up"], dT3=r3["dT_floor"], dT2=r2["dT_floor"],
                             rel_q_up=rel(r3["q_up"], r2["q_up"]), rel_dT=rel(r3["dT_floor"], r2["dT_floor"]),
                             rel_q_down=rel(r3["q_down"], r2["q_down"]), nodes=r3["n_nodes"]))
        print("straight p=%.2f 3-D vs 2-D (h 10, 5, 3.3 mm): q_up %s dT_floor %s" % (
            p, " ".join("%.2e" % x["rel_q_up"] for x in rows[-3:]), " ".join("%.2e" % x["rel_dT"] for x in rows[-3:])), flush=True)
    return dict(check="straight", rows=rows)


def circuit3d_pair(p, h, Ly=0.5, f0=F0, T_sup=40.0, level2=4):
    P = kc.make_P(p=p, T_sup=T_sup)
    f = k3.Floor3D(P, h=h, Ly=Ly, pipes=True)
    t = time.time()
    r3 = f.solve(T_sup=T_sup, flow_dom_lh=f0 * P["p"] * f.Ly)
    t3 = time.time() - t
    P2 = kc.make_P(p=p, T_sup=T_sup, A_c=2 * p * f.Ly, N=2 * f.ny)
    r2 = kc.Steady(P2, level2).solve(flow_lh=f0 * P2["A_c"])
    return r3, r2, f, t3


def check_circuit3d():
    rows = []
    p = 0.20
    for h in (0.0075, 0.005, 0.0033333):
        r3, r2, f, t3 = circuit3d_pair(p, h)
        rows.append(dict(pitch=p, h=h, hx=f.hx, nodes=r3["n_nodes"], nz=f.nz, q_up3=r3["q_up"], q_up2=r2["q_up"], dT3=r3["dT_floor"],
                         dT2=r2["dT_floor"], drop3=r3["drop"], drop2=r2["drop"], balance3=r3["balance_wall"],
                         Qwater_vs_slab3=rel(r3["Q_water"], r3["Q_up"] + r3["Q_down"]), rel_q_up=rel(r3["q_up"], r2["q_up"]),
                         rel_dT=rel(r3["dT_floor"], r2["dT_floor"]), cg_iters=r3["info"]["cg_iters"], fp=r3["info"]["fp"], seconds=t3))
        print("circuit3d p=0.2 h=%.4f nodes %d: 3-D vs 2-D q_up %.2e dT_floor %.2e; water vs slab %.1e; fp %d cg %d %.0fs" % (
            h, rows[-1]["nodes"], rows[-1]["rel_q_up"], rows[-1]["rel_dT"], rows[-1]["Qwater_vs_slab3"], rows[-1]["fp"], rows[-1]["cg_iters"], t3), flush=True)
    hs = [r["hx"] for r in rows][::-1]
    out = dict(check="circuit3d", rows=rows,
               study_q_up=gm.triplet(*[rows[i]["q_up3"] for i in (2, 1, 0)], *[rows[i]["hx"] for i in (2, 1, 0)]),
               study_dT=gm.triplet(*[rows[i]["dT3"] for i in (2, 1, 0)], *[rows[i]["hx"] for i in (2, 1, 0)]))
    for k in ("study_q_up", "study_dT"):
        out[k] = {a: (float(b) if isinstance(b, (int, float, np.floating)) else b) for a, b in out[k].items()}
    print("circuit3d GCI q_up %s dT_floor %s" % (out["study_q_up"].get("gci"), out["study_dT"].get("gci")), flush=True)
    return out


def check_mem3d(p, h, Ly):
    r3, r2, f, t3 = circuit3d_pair(p, h, Ly)
    print("mem3d p=%.2f h=%.4f nodes %d" % (p, h, r3["n_nodes"]), flush=True)
    return dict(check="mem3d", pitch=p, h=h, Ly=Ly, nodes=r3["n_nodes"], seconds=t3, cg_iters=r3["info"]["cg_iters"])


if __name__ == "__main__":
    fc.init_warp()
    chk, out = sys.argv[1], sys.argv[2]
    t0 = time.time()
    if chk == "mem3d":
        res = check_mem3d(float(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5]))
    else:
        res = {"1d": check_1d, "closed": check_closed, "mesh2d": check_mesh2d, "straight": check_straight, "circuit3d": check_circuit3d}[chk]()
    res["seconds"] = time.time() - t0
    os.makedirs(os.path.dirname(out), exist_ok=True)
    json.dump(res, open(out, "w"), indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else str(o))
    print("done", chk, "%.0fs" % res["seconds"])
