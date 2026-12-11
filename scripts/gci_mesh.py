#!/usr/bin/env python3
"""Discretisation-error estimate of the stored mesh studies (Celik et al. 2008, J. Fluids Eng. 130(7):078001).

Reads only stored result files under results/ (JSON) and two stored script lines (floor_core.py, floor_ladder.py)
for the mesh sizes of campaign 11. Runs no solve and no model. Needs only the standard library and numpy.

    .venv/bin/python scripts/gci_mesh.py [--md FILE]

It prints every number it uses and writes; with --md FILE it also writes the markdown tables of the report.

Procedure per study (levels sorted coarse to fine; 1 = finest of a triplet):
  h_i            representative size, stated per study
  r21 = h2/h1, r32 = h3/h2
  e21 = f2 - f1, e32 = f3 - f2, s = sign(e32/e21)           (Celik eq. 3)
  p = |ln|e32/e21| + q(p)| / ln r21,  q = ln((r21^p - s)/(r32^p - s))   (eqs. 3-5, fixed-point iteration)
  f_ext21 = (r21^p f1 - f2)/(r21^p - 1)                      (eq. 6)
  e_a21 = |(f1 - f2)/f1|, e_ext21 = |(f_ext21 - f1)/f_ext21|  (eqs. 7-8)
  GCI_fine21 = 1.25 e_a21/(r21^p - 1)                        (eq. 9, three levels so Fs = 1.25)
  asymptotic check GCI32/(r21^p GCI21) near 1                (eq. 11 of the paper)

A triplet SUPPORTS a GCI when all of these hold (the thresholds are this report's own reading of Celik sec. 2):
  monotone (e32/e21 > 0), r21 and r32 >= 1.3, and 0.5 <= p_obs/p_formal <= 2 (when a formal order is stored).
Otherwise the GCI is not given; the spread over the levels is given instead.
"""
import argparse
import json
import math
import re
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
RES = ROOT / "results"
_cache = {}


PN = ROOT.parent / "physicsnemo" / "stage2" / "runs"  # read-only: physicsnemo stage2 stored runs


def J(rel):
    if rel not in _cache:
        base = PN if rel.startswith("@stage2/") else RES
        _cache[rel] = json.load(open(base / rel.replace("@stage2/", "")))
    return _cache[rel]


def G(rel, *keys):
    """value and source string 'file::key/key' from a stored JSON file"""
    x = J(rel)
    for k in keys:
        x = x[k]
    return float(x), f"{rel.replace('@stage2/', 'physicsnemo/stage2/runs/')}::{'/'.join(str(k) for k in keys)}"


# ----------------------------------------------------------------------------------------------------------- Celik
def observed_order(r21, r32, e21, e32):
    s = 1.0 if e32 / e21 > 0 else -1.0
    ratio = abs(e32 / e21)
    p = 1.0
    for _ in range(2000):
        if not (0 < p < 60):
            return float("nan"), s
        a, b = r21 ** p - s, r32 ** p - s
        if a <= 0 or b <= 0:
            return float("nan"), s
        q = math.log(a / b)
        pn = abs(math.log(ratio) + q) / math.log(r21)
        if abs(pn - p) < 1e-12:
            return pn, s
        p = 0.5 * (p + pn) if _ > 200 else pn
    return p, s


def triplet(f1, f2, f3, h1, h2, h3, pf=None, tol=1e-12):
    """Celik procedure for one triplet (1 finest). Returns a dict with every intermediate number and a verdict."""
    r21, r32 = h2 / h1, h3 / h2
    e21, e32 = f2 - f1, f3 - f2
    out = dict(f1=f1, f2=f2, f3=f3, h1=h1, h2=h2, h3=h3, r21=r21, r32=r32, e21=e21, e32=e32, pf=pf)
    scale = max(abs(f1), abs(f2), abs(f3), 1e-300)
    out["reasons"] = []
    if abs(e21) <= tol * scale or abs(e32) <= tol * scale:
        out.update(p=float("nan"), ratio=float("nan"), fext=float("nan"), ea21=0.0 if abs(e21) <= tol * scale else abs(e21 / f1),
                   eext=float("nan"), gci=float("nan"), gci32=float("nan"), asym=float("nan"), supported=False, mono=False,
                   degenerate=True)
        out["reasons"].append("no change between levels at the stored resolution")
        return out
    ratio = e32 / e21
    p, s = observed_order(r21, r32, e21, e32)
    out.update(ratio=ratio, p=p, degenerate=False, mono=ratio > 0)
    if not math.isfinite(p):
        out.update(fext=float("nan"), ea21=abs(e21 / f1), eext=float("nan"), gci=float("nan"), gci32=float("nan"),
                   asym=float("nan"), supported=False)
        out["reasons"].append("order iteration has no solution (no real p fits the two differences)")
        if min(r21, r32) < 1.3:
            out["reasons"].append(f"refinement ratio below 1.3 (r21 = {r21:.3g}, r32 = {r32:.3g})")
        return out
    fext21 = (r21 ** p * f1 - f2) / (r21 ** p - 1)
    fext32 = (r32 ** p * f2 - f3) / (r32 ** p - 1)
    ea21, ea32 = abs((f1 - f2) / f1), abs((f2 - f3) / f2)
    gci21 = 1.25 * ea21 / (r21 ** p - 1)
    gci32 = 1.25 * ea32 / (r32 ** p - 1)
    out.update(fext=fext21, fext32=fext32, ea21=ea21, ea32=ea32, eext=abs((fext21 - f1) / fext21),
               gci=gci21, gci32=gci32, asym=gci32 / (r21 ** p * gci21))
    if ratio < 0:
        out["reasons"].append(f"oscillatory (e32/e21 = {ratio:.3g} < 0)")
    if min(r21, r32) < 1.3:
        out["reasons"].append(f"refinement ratio below 1.3 (r21 = {r21:.3g}, r32 = {r32:.3g})")
    if pf:
        if not (0.5 <= p / pf <= 2.0):
            out["reasons"].append(f"p_obs = {p:.3g} is {p / pf:.2g} times the formal order {pf:g}")
    out["supported"] = not out["reasons"]
    return out


# ----------------------------------------------------------------------------------------------------------- studies
STUDIES = []


def study(campaign, quantity, unit, pf, pf_why, levels, reported, hdef, note=""):
    """levels: list of (label, h, value, source). reported: label of the reporting level."""
    levels = sorted(levels, key=lambda x: -x[1])  # coarse to fine
    STUDIES.append(dict(campaign=campaign, quantity=quantity, unit=unit, pf=pf, pf_why=pf_why, levels=levels,
                        reported=reported, hdef=hdef, note=note))


def hexmesh03(spec):
    """03 aligned mesh h_max (mm) from the stored mesh-study files"""
    for fn in ("03/mesh-study-a.json", "03/first-run/mesh-study-a.json", "03/first-run/mesh-study-b.json"):
        for i, r in enumerate(J(fn)["runs"]):
            if r["spec"] == spec:
                return float(r["h_max_xy"]), f"{fn}::runs[{i}]/h_max_xy"
    raise KeyError(spec)


def build():
    # ---- 03 --------------------------------------------------------------------------------------------------
    lv = []
    for n, spec in ((8, "aligned:8:1"), (12, "aligned:12:1"), (16, "aligned:16:1"), (24, "aligned:24:1"), (32, "aligned:32:1:w")):
        fn = "03/first-run/mesh-study-b.json" if n == 32 else ("03/first-run/mesh-study-a.json" if n == 24 else "03/mesh-study-a.json")
        i = [r["spec"] for r in J(fn)["runs"]].index(spec)
        w, src = G(fn, "runs", i, "W")
        h, hs = hexmesh03(spec)
        lv.append((f"N={n}", h, w, src + " ; h: " + hs))
    study("03 (TV1)", "W (final warpage, bottom face)", "um", 3,
          "Q2 hexahedra: nodal displacement O(h^3) for a smooth solution (L2/max rate); die-edge and free-edge "
          "singularities lower it (03-cheng2023-warp.md line 211-212)",
          lv, "N=12", "maximum in-plane cell size h_max_xy of the graded aligned mesh, as in 03 (mm)",
          "Reported N = 12 for gradients and calibration (03-cheng2023-warp.md line 477); headline 92.76 um (line 21).")
    # ---- 04 --------------------------------------------------------------------------------------------------
    lv = []
    for tag in ("h50", "h35.355", "h25", "h17.678", "h12.5"):
        fn = f"04/runs/P-{tag}.json"
        d = J(fn)
        w, src = G(fn, "steps", "5", "D")
        h, hs = G(fn, "meta", "mesh", "max_cell_xy")
        lv.append((tag, h, w, src + " ; h: " + hs))
    study("04 (Hu, linear P)", "step-5 D (diagonal deflection)", "um", 3,
          "Q2 hexahedra, displacement; the free panel bends nearly uniformly (04-hu2026-foplp.md line 232-233)",
          lv, "h12.5", "largest in-plane cell meta.mesh.max_cell_xy (mm)",
          "Reporting mesh h = 12.5 mm (04-hu2026-foplp.md line 164).")
    # ---- 05 elastic / VE W ------------------------------------------------------------------------------------
    for mode, levels, label in (("el", (8, 12, 16, 24, 32), "elastic"), ("ve", (8, 12, 16, 24), "viscoelastic")):
        for step in ("step2", "step3"):
            lv = []
            for n in levels:
                fn = f"05/runs/P-{mode}-n{n}.json"
                w, src = G(fn, "records", step, "ptp")
                a, sa = G(fn, "meta", "a")
                lv.append((f"n={n}", a / n, w, src + f" ; h = meta.a/n, a from {sa}"))
            study("05 (Chen, linear solids)", f"W step {step[-1]} {label}", "mm", 3,
                  "Q2 hexahedra, displacement; free-edge layer and the stepped package boundary slow it "
                  "(05-chen2022-fowlp.md line 258-262)",
                  lv, "n=16", "h = a/n, a = 82.5 mm the inner square side, n elements along it (mm)",
                  "Reporting n = 16 (05-chen2022-fowlp.md line 251, bold).")
    # 05 VE time step
    for step in ("step2", "step3"):
        lv = []
        for c, name in ((60, "P-ve-n12-c60"), (120, "P-ve-n12"), (240, "P-ve-n12-c240")):
            fn = f"05/runs/{name}.json"
            w, src = G(fn, "records", step, "ptp")
            nc, sn = G(fn, "ncool")
            lv.append((f"{int(nc)} steps/cooling", 1.0 / nc, w, src + f" ; h = 1/ncool, ncool from {sn}"))
        study("05 (Chen, linear solids)", f"W step {step[-1]} viscoelastic, time step (n=12)", "mm", None,
              "formal order of the viscoelastic recursive update not stated in the stored reports, so no comparison",
              lv, "120 steps/cooling", "h = 1/(steps per cooling), unit-free",
              "Reporting 120 steps per cooling (05-chen2022-fowlp.md line 270, 'against 120').")
    # 05 patch ratio (homogenised / resolved) elastic h = 3, 1.5, 1.0
    for step in ("step2", "step3"):
        lv = []
        for tag in ("h3", "h1.5", "h1.0"):
            fn = f"05/patch-{tag}.json"
            v, src = G(fn, "ratio_homog_over_resolved", f"{step}/centre_pkg")
            h, sh = G(fn, "h")
            lv.append((f"h={h:g}", h, v, src + " ; h: " + sh))
        study("05 (Chen, patch)", f"curvature ratio homogenised/resolved, {step}", "ratio", 2,
              "curvature fitted from Q2 displacements: one order below the displacement, 2",
              lv, "h=1", "nominal in-plane cell size meta h (mm); graded meshes are not nested (05-chen2022-fowlp.md, line 237-238)",
              "Elastic h = 3 / 1.5 / 1 mm, bold at h = 1 mm (05-chen2022-fowlp.md line 231).")
    # ---- 06 ---------------------------------------------------------------------------------------------------
    h06 = [(40, "h40"), (20, "h20"), (10, "h10"), (5, "h5")]
    qs = [("free step-5 D", lambda fn: G(fn, "stages", "step5", "D"))]
    for case in ("flat-up", "flat-down", "pins-up", "pins-down"):
        qs.append((f"{case} step-5 D", (lambda c: (lambda fn: G(fn, "supports", "5", c, "D")))(case)))
    for name, getter in qs:
        lv = []
        for h, tag in h06:
            fn = f"06/nl-q-{tag}.json"
            v, src = getter(fn)
            lv.append((f"h={h}", float(h), v, src + " ; h = file name tag"))
        study("06 (Hu, nonlinear)", name, "um", 4,
              "Bogner-Fox-Schmit C1 bicubic plate elements: displacement O(h^4) (06-hu-nonlinear.md line 261); "
              "h = 40 mm ran before the snap-through handling (line 255)",
              lv, "h=10", "nominal cell size h (mm)",
              "Reporting h = 10 mm (06-hu-nonlinear.md line 258). h = 5 mm computed the supports at step 5 only.")
    # ---- 07 ---------------------------------------------------------------------------------------------------
    for mode, hs_, label in (("el", ("15", "10", "7.5", "5"), "elastic"), ("ve", ("15", "10", "7.5"), "viscoelastic")):
        for step in ("step2", "step3"):
            lv = []
            for hh in hs_:
                fn = f"07/runs/nl-{mode}-h{hh}.json"
                w, src = G(fn, "records", step, "W")
                h, sh = G(fn, "meta", "h")
                lv.append((f"h={hh}", h, w, src + " ; h: " + sh))
            study("07 (Chen, nonlinear plate)", f"W {step.replace('step', 'step ')} {label}", "mm", 4,
                  "Bogner-Fox-Schmit C1 plate; the cut circle meets each grid differently (07-chen-nonlinear.md line 177), "
                  "so the effective order is lower than 4",
                  lv, "h=7.5", "nominal cell size meta.h (mm)",
                  "Reporting h = 7.5 mm (07-chen-nonlinear.md line 173, bold row).")
    # ---- 08 ---------------------------------------------------------------------------------------------------
    for mode, ns, label in (("el", (8, 12, 16, 24), "elastic"), ("ve", (12, 16, 24), "viscoelastic")):
        for step in ("step1", "step2", "step3"):
            lv = []
            for n in ns:
                fn = f"08/runs/S-{mode}-n{n}.json"
                w, src = G(fn, "records", step, "W")
                a, sa = G(fn, "meta", "a")
                lv.append((f"n={n}", a / n, w, src + f" ; h = meta.a/n, a from {sa}"))
            if len(lv) < 3:
                continue
            study("08 (Chen, nonlinear solid)", f"W {step.replace('step', 'step ')} {label}", "mm", 3,
                  "Q2 hexahedra, displacement (08-chen-nl-solid.md line 3)",
                  lv, "n=16", "h = a/n, a = 82.5 mm, n elements along the inner square (mm)",
                  "Reporting n = 16 (08-chen-nl-solid.md line 155, 'The decision stays on n = 16').")
    # ---- 09 ---------------------------------------------------------------------------------------------------
    for T in (25, 100, 150):
        lv = []
        for n, spec in ((8, "aligned:8:1"), (12, "aligned:12:1"), (16, "aligned:16:1")):
            fn = f"09/runs/lad-mesh-n{n}.json"
            i = [r["T"] for r in J(fn)["rows"]].index(T)
            w, src = G(fn, "rows", i, "W")
            h, hs = hexmesh03(spec)
            lv.append((f"N={n}", h, w, src + " ; h: " + hs))
        study("09 (twin, TV1 at truth)", f"W at {T} C", "um", 3,
              "Q2 hexahedra as 03; same die-edge limit (09-twin-calibration.md line 122)",
              lv, "N=8", "03's h_max_xy of the aligned meshes, as 09 itself used (09-twin-calibration.md line 122) (mm)",
              "Calibration and counts run at N = 8 (09-twin-calibration.md line 3 and line 123-124); N = 24 not run (line 122).")
    # ---- physicsnemo stage2 -----------------------------------------------------------------------------------
    for case in ("centre", "d1", "d2", "d3", "opt"):
        lv = []
        for nq in (8, 12, 16, 24):
            v, src = G(f"@stage2/lad-mesh-{nq}.json", "cases", case, "pv_um")
            lv.append((f"nq={nq}", 1.0 / nq, v, src + " ; h = 1/nq"))
        study("physicsnemo stage2", f"PV, design {case}", "um", 3,
              "Q2 hexahedra of the stage1-style FEM (physicsnemo/stage1/fem.py line 49: ElementHex2), displacement-based PV",
              lv, "nq=12", "h = 1/nq, nq = quarter elements per side (relative; only the ratios matter)",
              "Truth mesh nq = 12 (physicsnemo/stage2/report.md line 95, 'The truth mesh (12)').")
    # ---- 11 ---------------------------------------------------------------------------------------------------
    hmax = {1: 0.010, 2: 0.005, 3: 0.0025, 4: 0.00125}  # floor_core.py:145-148, stored script lines
    lad = "11/runs/ladder.json"
    for qn, qk, unit, pfm in (("living heat", "heat", "(unit not stored in ladder.json)", 2), ("return temperature", "Tret", "K", 2),
                              ("downward flux", "qdown", "W/m2", 2)):
        lv = []
        for i, row in enumerate(J(lad)["mesh"]["rows"]):
            lv.append((f"level {row['setting']['level']}", hmax[row["setting"]["level"]], float(row[qk]),
                       f"{lad}::mesh/rows[{i}]/{qk} ; h = hmax of scripts/floor_core.py lines 145-148"))
        study("11 (floor, section mesh)", f"{qn} on the check period", unit, pfm,
              "P1 temperature: functionals of the solution converge at twice the energy rate, 2, for a smooth problem; "
              "the pipe line source is not smooth (11-protocol.md line 225-226: observed 1.36)",
              lv, "level 3", "hmax of the section mesh (m), floor_core.py:145-148; each level halves it",
              "Ladder baseline level 3, N = 32, dt = 5 min (floor_ladder.py line 4); protocol primary is level 3, N = 64, dt = 2.5 min.")
        lv = []
        for i, row in enumerate(J(lad)["cells"]["rows"]):
            lv.append((f"N={row['setting']['N']}", 1.0 / row["setting"]["N"], float(row[qk]),
                       f"{lad}::cells/rows[{i}]/{qk} ; h = 1/N"))
        study("11 (floor, water cells)", f"{qn} on the check period", unit, 1,
              "upwind water cells, first order (scripts/floor_core.py line 19)",
              lv, "N=64", "h = 1/N (water cells per circuit)", "Primary N = 64 (floor_core.py line 52).")
        lv = []
        for i, row in enumerate(J(lad)["dt"]["rows"]):
            lv.append((f"dt={row['setting']['dt_min']:g} min", row["setting"]["dt_min"], float(row[qk]),
                       f"{lad}::dt/rows[{i}]/{qk} ; h = dt_min"))
        study("11 (floor, time step)", f"{qn} on the check period", unit, 1,
              "backward Euler, first order (scripts/floor_core.py line 18; 11-annex71-floor.md line 63)",
              lv, "dt=2.5 min", "h = dt (min)", "Primary dt = 2.5 min (11-annex71-floor.md line 63).")


# ----------------------------------------------------------------------------------------------------------- analysis
def fmt(x, nd=4):
    if x is None or (isinstance(x, float) and not math.isfinite(x)):
        return "n/a"
    if x == 0:
        return "0"
    a = abs(x)
    if a >= 1e5 or a < 1e-3:
        return f"{x:.{nd - 1}e}"
    return f"{x:.{nd}g}"


def pct(x):
    return "n/a" if x is None or not math.isfinite(x) else (f"{100 * x:.3g} %" if abs(x) >= 1e-4 else f"{100 * x:.2g} %")


def analyse(st):
    L = st["levels"]
    labels = [l[0] for l in L]
    ir = labels.index(st["reported"])
    wins = []
    for i in range(len(L) - 2):
        a, b, c = L[i + 2], L[i + 1], L[i]  # fine, medium, coarse
        t = triplet(a[2], b[2], c[2], a[1], b[1], c[1], st["pf"])
        t["labels"] = (a[0], b[0], c[0])
        wins.append(t)
    ps = [w["p"] for w in wins if w.get("mono") and math.isfinite(w["p"]) and w["p"] > 0]
    if len(wins) >= 2 and len(ps) >= 2 and max(ps) / min(ps) > 2.0 and wins[-1]["supported"]:
        wins[-1]["reasons"].append(f"not asymptotic: p_obs of the successive triplets runs {min(ps):.3g} to {max(ps):.3g}")
        wins[-1]["supported"] = False
    st["wins"] = wins
    st["ir"] = ir
    vals = np.array([l[2] for l in L])
    fr = L[ir][2]
    st["abs_spread"] = float(vals.max() - vals.min())
    st["maxdiff_rep"] = float(np.max(np.abs(vals - fr)))
    st["rel_spread"] = st["maxdiff_rep"] / abs(fr) if fr else float("nan")
    return st


def row_text(st):
    """one table row (list of cells) for the finest triplet"""
    L = st["levels"]
    t = st["wins"][-1] if st["wins"] else None
    lev = ", ".join(f"{l[0]} ({fmt(l[1], 3)})" for l in L)
    if t is None:
        return [st["campaign"], st["quantity"], lev, "-", "-", "-", "-", "-", "not supported: fewer than three levels; "
                f"spread {pct(st['rel_spread'])} ({fmt(st['abs_spread'])} {st['unit']})"]
    pf = "n/s" if st["pf"] is None else f"{st['pf']:g}"
    if t["degenerate"]:
        verdict = (f"not supported: {t['reasons'][0]}; spread over levels {pct(st['rel_spread'])} ({fmt(st['abs_spread'])} {st['unit']})")
        return [st["campaign"], st["quantity"], lev, f"{fmt(t['r21'], 3)}, {fmt(t['r32'], 3)}", f"n/a / {pf}", "n/a", "n/a", "n/a", verdict, st["reported"]]
    top = t["labels"][0]
    frep = st["levels"][st["ir"]][2]
    floor = " [below 1e-5 relative: at the solver / round-off floor, read as zero]" if (t["supported"] and t["gci"] < 1e-5) else ""
    if t["supported"]:
        if st["levels"][st["ir"]][0] == top:
            rep = f"GCI_fine21 = {pct(t['gci'])} at {top}{floor}"
        else:
            e = 1.25 * abs(frep - t["fext"]) / abs(t["fext"])
            rep = (f"GCI_fine21 = {pct(t['gci'])} at {top}; at {st['reported']}: "
                   f"1.25 abs(f_rep - f_ext)/abs(f_ext) = {pct(e)}{floor}")
        verdict = f"{pct(t['gci'])} (supported){floor}"
    else:
        verdict = "not supported: " + "; ".join(t["reasons"]) + f"; max difference from the other levels {pct(st['rel_spread'])} ({fmt(st['abs_spread'])} {st['unit']} over all levels)"
        rep = f"max difference from the other levels {pct(st['rel_spread'])}"
        if t["mono"] and math.isfinite(t["p"]) and not t["degenerate"]:
            ind = abs(frep - t["fext"]) / abs(t["fext"])
            rep += (f"; indicative only (p_obs, not a GCI): GCI_fine21 = {pct(t['gci'])} at {top}, "
                    f"abs(f_rep - f_ext)/abs(f_ext) = {pct(ind)} at {st['reported']} (x 1.25 = {pct(1.25 * ind)})")
    return [st["campaign"], st["quantity"], lev, f"{fmt(t['r21'], 3)}, {fmt(t['r32'], 3)}",
            f"{fmt(t['p'], 3)} / {pf}", fmt(t["fext"]), pct(t["ea21"]), verdict, rep]


def combined_11(studies):
    """sum of the three 11 bands at the primary settings (level 3, N = 64, dt = 2.5 min); superposition is assumed"""
    out = []
    for q in ("living heat", "return temperature", "downward flux"):
        parts = []
        for part, rep in (("section mesh", "level 3"), ("water cells", "N=64"), ("time step", "dt=2.5 min")):
            st = [x for x in studies if x["campaign"] == f"11 (floor, {part})" and x["quantity"].startswith(q)][0]
            t = st["wins"][-1]
            frep = [l for l in st["levels"] if l[0] == rep][0][2]
            parts.append((part, 1.25 * abs(frep - t["fext"]) / abs(t["fext"]), t["supported"]))
        tot = sum(x[1] for x in parts)
        out.append(f"| {q} | " + " | ".join(pct(x[1]) for x in parts) + f" | {pct(tot)} | {'all three supported' if all(x[2] for x in parts) else 'not all supported'} |")
    return out


def exact_tables():
    """01 and 02: errors against the exact solution, read from the stored files"""
    out = []
    out.append("| Campaign | Case | Level (unknowns) | Relative error against the exact value | Source |")
    out.append("|---|---|---|---|---|")
    d = J("01-main-ps-q2.json")
    for i, r in enumerate(d["rows"]):
        out.append(f"| 01 | Q2 plane stress, interface on a mesh line, curvature (bottom) | {i + 1} ({r['dofs']}) | "
                   f"{r['rel_err_bottom']:+.3g} | 01-main-ps-q2.json::rows[{i}]/rel_err_bottom |")
    for fn, name in (("01-q1-locking.json", "Q1 plane stress, curvature (bottom)"),
                     ("01-q2-nonaligned.json", "Q2, uniform rows, interface cuts cells, curvature (bottom)")):
        d = J(fn)
        prev = None
        for i, r in enumerate(d["rows"]):
            e = r["rel_err_bottom"]
            extra = ""
            if prev is not None and e != 0 and prev[1] != 0:
                extra = f"; error ratio to previous row {abs(prev[1] / e):.3g}"
            out.append(f"| 01 | {name} | row {i + 1} ({r['dofs']}) | {e:+.3g}{extra} | {fn}::rows[{i}]/rel_err_bottom |")
            prev = (r["dofs"], e)
    d = J("02-main.json")
    for i, r in enumerate(d["rows"]):
        out.append(f"| 02 | Q2 plane stress, curvature | {r['level']} ({r['dofs']}) | {r['kappa_rel_err_exact']:+.3g} | "
                   f"02-main.json::rows[{i}]/kappa_rel_err_exact |")
    ex = d["exact"]
    for i, r in enumerate(d["rows"]):
        worst, wn = 0.0, ""
        for k, ev in ex.items():
            if k in ("kappa",) or ev == 0:
                continue
            e = abs(r["grads"][k] / ev - 1.0)
            if e > worst:
                worst, wn = e, k
        out.append(f"| 02 | AD gradient, worst of the seven non-zero derivatives (abs(AD/exact - 1)) | {r['level']} ({r['dofs']}) | "
                   f"{worst:.3g} ({wn}) | 02-main.json::rows[{i}]/grads vs exact |")
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--md", help="write markdown tables here")
    a = ap.parse_args()
    build()
    studies = [analyse(s) for s in STUDIES]

    print("=== 01 / 02 against exact solutions ===")
    ex = exact_tables()
    print("\n".join(ex))

    print("\n=== every study: levels ===")
    for s in studies:
        print(f"\n## {s['campaign']} | {s['quantity']} [{s['unit']}] | formal p = {s['pf']} | reported {s['reported']}")
        print(f"   h: {s['hdef']}")
        for l in s["levels"]:
            print(f"   {l[0]:>18}  h = {l[1]:<12.6g} f = {l[2]:<18.10g} {l[3]}")
        for t in s["wins"]:
            print(f"   triplet fine/med/coarse {t['labels']}: r21 = {t['r21']:.4g} r32 = {t['r32']:.4g} e21 = {t['e21']:.4g} e32 = {t['e32']:.4g} "
                  f"e32/e21 = {t.get('ratio', float('nan')):.4g} p = {t['p']:.4g} f_ext21 = {t['fext']:.10g} e_a21 = {t['ea21']:.4g} "
                  f"e_ext21 = {t['eext']:.4g} GCI_fine21 = {t['gci']:.4g} GCI32 = {t['gci32']:.4g} asym = {t['asym']:.4g} "
                  f"supported = {t['supported']} {t['reasons']}")
        print(f"   spread over all levels: {s['abs_spread']:.6g} abs, max |f_rep - f_k|/|f_rep| = {s['rel_spread']:.4g}")

    # ---- markdown
    md = []
    md.append("### Campaigns 01 and 02: errors against the exact solution (no GCI needed)\n")
    md += ex
    md.append("")
    md.append("### Mesh-study table (finest triplet of each study)\n")
    md.append("| Campaign | Quantity | Levels (h) | r21, r32 | p observed / formal | f_ext21 | e_a21 | GCI_fine21, or why not supported | At the reporting level |")
    md.append("|---|---|---|---|---|---|---|---|---|")
    for s in studies:
        c = row_text(s)
        md.append("| " + " | ".join(c) + " |")
    md.append("")
    md.append("### Eleven: bands at the primary settings added (level 3, N = 64, dt = 2.5 min)\n")
    md.append("| Quantity | section mesh (level 3) | water cells (N = 64) | time step (dt = 2.5 min) | sum | status |")
    md.append("|---|---|---|---|---|---|")
    md += combined_11(studies)
    md.append("")
    md.append("### Appendix A: every triplet (fine, medium, coarse), all numbers\n")
    md.append("| Campaign | Quantity | Triplet | r21 | r32 | e21 | e32 | e32/e21 | p | f_ext21 | e_a21 | e_ext21 | GCI_fine21 | GCI32/(r21^p GCI21) | Supported |")
    md.append("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for s in studies:
        for t in s["wins"]:
            md.append(f"| {s['campaign']} | {s['quantity']} | {', '.join(t['labels'])} | {fmt(t['r21'], 3)} | {fmt(t['r32'], 3)} | "
                      f"{fmt(t['e21'], 3)} | {fmt(t['e32'], 3)} | {fmt(t.get('ratio'), 3)} | {fmt(t['p'], 3)} | {fmt(t['fext'])} | "
                      f"{pct(t['ea21'])} | {pct(t['eext'])} | {pct(t['gci'])} | {fmt(t['asym'], 3)} | "
                      f"{'yes' if t['supported'] else 'no: ' + '; '.join(t['reasons'])} |")
    md.append("")
    md.append("### Appendix B: level values and where each number is stored\n")
    md.append("| Campaign | Quantity | Level | h | Value | Source (file::key) |")
    md.append("|---|---|---|---|---|---|")
    for s in studies:
        for l in s["levels"]:
            md.append(f"| {s['campaign']} | {s['quantity']} | {l[0]} | {fmt(l[1], 4)} | {l[2]:.8g} | {l[3]} |")
    md.append("")
    md.append("### Appendix C: representative size and formal order per study\n")
    md.append("| Campaign | Quantity | h definition | Formal order p and why | Reporting level |")
    md.append("|---|---|---|---|---|")
    seen = set()
    for s in studies:
        key = (s["campaign"], s["hdef"], s["pf"], s["pf_why"])
        if key in seen:
            continue
        seen.add(key)
        md.append(f"| {s['campaign']} | {s['quantity']} (and siblings) | {s['hdef']} | {s['pf'] if s['pf'] else 'not stated'}: {s['pf_why']} | {s['reported']}; {s['note']} |")
    if a.md:
        Path(a.md).write_text("\n".join(md) + "\n")
        print(f"\nwrote {a.md}")


if __name__ == "__main__":
    main()
