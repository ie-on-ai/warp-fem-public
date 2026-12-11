"""Comparison, mesh study, calibration and diagnostics for results/04 (rules: results/04-protocol.md).
Reads results/04/runs/*.json and writes results/04/summary.json and results/04/summary.txt.
Usage: python scripts/hu_compare.py
"""
import json
import sys
from pathlib import Path

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "scripts"))
import numpy as np

import hu_foplp as hu

R = _REPO / "results/04"
RUNS = R / "runs"
TOL = 0.25
out, txt = {}, []
P = lambda *a: txt.append(" ".join(str(x) for x in a))


def load(name):
    f = RUNS / f"{name}.json"
    return json.load(open(f)) if f.exists() else None


def vals(run, step):
    return {k: run["steps"][str(step)][k] for k in "LSD"}


def compare(run, ref, label):
    """ref: dict L/S/D -> list of 5 (positive). Returns rows and tallies."""
    rows, n_ok, rel = [], 0, []
    for s in range(1, 6):
        v = vals(run, s)
        for k in "LSD":
            m = ref[k][s - 1]
            ratio = abs(v[k]) / m
            ok = abs(abs(v[k]) - m) <= TOL * m
            n_ok += ok
            rel.append(abs(abs(v[k]) - m) / m)
            rows.append(dict(step=s, dir=k, model=v[k], ref=m, ratio=ratio, agree=bool(ok),
                             w_over_h=run["w_over_h"][str(s)]))
    rel = np.array(rel)
    d5 = next(r for r in rows if r["step"] == 5 and r["dir"] == "D")
    return dict(label=label, rows=rows, n_agree=int(n_ok), step5D_agree=d5["agree"], mare=float(rel.mean()),
                mare_steps13=float(rel[:9].mean()), mare_steps45=float(rel[9:].mean()),
                ratio_range=[float(min(r["ratio"] for r in rows)), float(max(r["ratio"] for r in rows))])


def table(c, title):
    P(f"\n## {title}")
    P("| Step | Dir | model (um, signed) | reference (um) | ratio |model|/ref | agrees (±25 %) | w/h |")
    P("|---|---|---|---|---|---|---|")
    for r in c["rows"]:
        P(f"| {r['step']} | {r['dir']} | {r['model']:+.1f} | {r['ref']:.1f} | {r['ratio']:.2f} | {'yes' if r['agree'] else 'no'} | {r['w_over_h']:.2f} |")
    P(f"agree {c['n_agree']}/15, step-5 D agrees: {c['step5D_agree']}, MARE {100 * c['mare']:.0f} % "
      f"(steps 1-3 {100 * c['mare_steps13']:.0f} %, steps 4-5 {100 * c['mare_steps45']:.0f} %), ratio range "
      f"{c['ratio_range'][0]:.2f} to {c['ratio_range'][1]:.2f}")


# ---------------------------------------------------------------- mesh study (P)
hs = [50, 35.355, 25, 17.678, 12.5]
ms = {h: load(f"P-h{h:g}") for h in hs}
ms = {h: r for h, r in ms.items() if r is not None}
P("# Mesh study, model P (Q2, one element through the glass)")
P("| h (mm) | dofs | max cell | " + " | ".join(f"step{s} {k}" for s in range(1, 6) for k in "D") + " | wall (s) |")
P("|---|---|---|" + "---|" * 5 + "---|")
for h, r in ms.items():
    P(f"| {h:g} | {r['meta']['dofs']} | {r['meta']['mesh']['max_cell_xy']:.1f} | " +
      " | ".join(f"{r['steps'][str(s)]['D']:+.2f}" for s in range(1, 6)) + f" | {r['timings']['total']:.0f} |")
if 12.5 in ms:
    ref = ms[12.5]
    worst = {}
    for h, r in ms.items():
        worst[h] = max(abs(r["steps"][str(s)][k] / ref["steps"][str(s)][k] - 1) for s in range(1, 6) for k in "LSD")
    P("max |relative change| of any step value against h = 12.5: " + ", ".join(f"h={h:g}: {w:.1e}" for h, w in worst.items()))
    out["mesh_worst_rel_vs_h12.5"] = {str(h): w for h, w in worst.items()}
    # observed order / Richardson on step-5 D from the three finest
    f3 = [ms[h]["steps"]["5"]["D"] for h in (25, 17.678, 12.5) if h in ms]
    if len(f3) == 3:
        d1, d2 = f3[0] - f3[1], f3[1] - f3[2]
        P(f"step-5 D, h = 25 / 17.7 / 12.5: {f3[0]:.3f} / {f3[1]:.3f} / {f3[2]:.3f} um; differences {d1:+.3f}, {d2:+.3f} um "
          f"(relative {d1 / f3[2]:+.1e}, {d2 / f3[2]:+.1e})")
        if d1 * d2 > 0 and abs(d2) < abs(d1):
            p = np.log(abs(d1 / d2)) / np.log(25 / 17.678)
            P(f"observed order {p:.2f}, Richardson {f3[2] + d2 / ((17.678 / 12.5) ** p - 1):.3f} um")
        else:
            P("differences not monotone or not shrinking: no observed order (round-off level); Richardson not applicable")
        out["mesh_step5D"] = f3

# ---------------------------------------------------------------- P against the measurements
Pm = load("P-h12.5")
if Pm:
    c = compare(Pm, hu.MEAS, "P vs measured")
    table(c, "Protocol model P (h = 12.5 mm) against the measured values")
    verdict = c["n_agree"] >= 12 and c["step5D_agree"]
    P(f"VERDICT (protocol): P {'reproduces' if verdict else 'does not reproduce'} the measurements.")
    out["P_vs_meas"] = c; out["P_verdict"] = verdict
    out["P_w_over_h"] = Pm["w_over_h"]

# ---------------------------------------------------------------- paper settings
for st in ("actual", "eqref", "avgref"):
    r = load(f"paper-{st}-h12.5")
    if not r:
        continue
    c1 = compare(r, hu.PAPER_SIM[st], f"paper-{st} vs paper sim")
    table(c1, f"Paper setting '{st}' (ours, h = 12.5 mm) against the paper's own simulation of that setting")
    P(f"VERDICT (protocol): our '{st}' run {'reproduces' if c1['n_agree'] >= 12 else 'does not reproduce'} the paper's simulation.")
    c2 = compare(r, hu.MEAS, f"paper-{st} vs measured")
    table(c2, f"Paper setting '{st}' (ours, h = 12.5 mm) against the measured values")
    c3 = compare(dict(steps={str(s): {k: hu.PAPER_SIM[st][k][s - 1] for k in "LSD"} for s in range(1, 6)},
                      w_over_h={str(s): max(hu.PAPER_SIM[st][k][s - 1] for k in "LSD") / 1e3 / hu.T_TOTAL for s in range(1, 6)}),
                 hu.MEAS, f"paper's own {st} vs measured")
    P(f"(for reference, the paper's own '{st}' simulation against the measured values by the same rule: agree "
      f"{c3['n_agree']}/15, MARE {100 * c3['mare']:.0f} %)")
    out[f"paper_{st}"] = dict(vs_paper=c1, vs_meas=c2, paper_own_vs_meas=c3)

# ---------------------------------------------------------------- calibration (affine in diel_cte)
P0 = load("P-h12.5-dielcte0")
if Pm and P0:
    a65 = 65.0
    A, b, keys = [], [], []
    for s in (2, 3):
        for k in "LSD":
            w65, w0 = Pm["steps"][str(s)][k], P0["steps"][str(s)][k]
            slope = (w65 - w0) / a65
            sgn = np.sign(w65)
            A.append(slope); b.append(sgn * hu.MEAS[k][s - 1] - w0); keys.append((s, k))
    A, b = np.array(A), np.array(b)
    alpha = float(A @ b / (A @ A))
    rows = []
    for s in range(1, 6):
        for k in "LSD":
            w65, w0 = Pm["steps"][str(s)][k], P0["steps"][str(s)][k]
            pred = w0 + alpha * (w65 - w0) / a65
            m = hu.MEAS[k][s - 1]
            rows.append(dict(step=s, dir=k, pred=pred, meas=m, ratio=abs(pred) / m, agree=bool(abs(abs(pred) - m) <= TOL * m),
                             role="fit" if s in (2, 3) else ("hold-out" if s in (4, 5) else "not used")))
    ho = [r for r in rows if r["role"] == "hold-out"]
    n_ho = sum(r["agree"] for r in ho)
    fit_res = [r["pred"] - np.sign(r["pred"]) * r["meas"] for r in rows if r["role"] == "fit"]
    P("\n## Calibration with hold-out: dielectric CTE, fit steps 2-3, predict steps 4-5 (h = 12.5 mm)")
    P(f"fitted dielectric CTE = {alpha:.4f} ppm/K (read 65; physical range 45.5-84.5): "
      f"{'within' if 45.5 <= alpha <= 84.5 else 'OUTSIDE'} the physical range; glass CTE 3.8")
    P("| Step | Dir | role | predicted (um) | measured | ratio | agrees |")
    P("|---|---|---|---|---|---|---|")
    for r in rows:
        P(f"| {r['step']} | {r['dir']} | {r['role']} | {r['pred']:+.1f} | {r['meas']:.1f} | {r['ratio']:.2f} | {'yes' if r['agree'] else 'no'} |")
    P(f"fit residuals (um): " + ", ".join(f"{x:+.1f}" for x in fit_res))
    P(f"VERDICT (protocol): hold-out {n_ho}/6 agree -> {'passes' if n_ho >= 5 else 'fails'}; "
      f"{'not physical' if not 45.5 <= alpha <= 84.5 else 'within the physical range'}")
    out["calibration"] = dict(alpha=alpha, rows=rows, holdout_agree=n_ho, passes=n_ho >= 5, physical=45.5 <= alpha <= 84.5,
                              fit_residuals=fit_res)

# ---------------------------------------------------------------- variants (h = 25)
base = load("P-h25")
P("\n## Variants of P (h = 25 mm), step-5 values (um) and change of D against P")
P("| run | L | S | D | D / D(P) | w/h step 5 |")
P("|---|---|---|---|---|---|")
var = {}
for nm in ("P-h25", "P-cu230-h25", "P-whole-h25", "paper-actual-whole-h25", "P-h25-thinet0.1", "P-h25-thinet10",
           "P-h25-nzg2", "paper-actual-h25"):
    r = load(nm)
    if not r:
        continue
    v = vals(r, 5)
    var[nm] = dict(v, ratio=v["D"] / base["steps"]["5"]["D"])
    P(f"| {nm} | {v['L']:+.1f} | {v['S']:+.1f} | {v['D']:+.1f} | {v['D'] / base['steps']['5']['D']:.5f} | {r['w_over_h']['5']:.2f} |")
out["variants"] = var

# ---------------------------------------------------------------- Q1 diagnostic
P("\n## Element-type diagnostic: paper 'actual' with Q1 hexahedra (2x2x2 Gauss, 4 elements through the glass)")
P("| h (mm) | dofs | step-5 D Q1 (mm) | paper (mm) | Q1 / paper | Q2 converged (mm) | Q1 / Q2 |")
P("|---|---|---|---|---|---|---|")
q2 = load("paper-actual-h12.5")
q1 = {}
for h, pv in zip((10, 9, 8), hu.PAPER_MESH["D_mm"]):
    r = load(f"paper-actual-Q1-h{h}")
    if not r:
        continue
    D = abs(r["steps"]["5"]["D"]) / 1e3
    q1[h] = D
    q2D = abs(q2["steps"]["5"]["D"]) / 1e3 if q2 else float("nan")
    P(f"| {h} | {r['meta']['dofs']} | {D:.3f} | {pv:.3f} | {D / pv:.2f} | {q2D:.3f} | {D / q2D:.3f} |")
if 10 in q1 and 8 in q1:
    P(f"growth 10 -> 8 mm: Q1 x{q1[8] / q1[10]:.3f}, paper x{0.570 / 0.369:.3f}, (10/8)^2 = {(10 / 8) ** 2:.3f}")
out["q1"] = q1


# ---------------------------------------------------------------- film stress, closed form (interior, whole-layer RM)
def film_stress(setting):
    sc = hu.scenario_paper(setting, whole_layer=True)
    th = sc.theta
    zb = np.concatenate([[0.0], np.cumsum([t for _, t in hu.SLABS])])
    names = [s["name"] for s in sc.stages]
    T = lambda key: hu.T_ROOM if key is None else th[hu.PI[key]]
    sol = {}

    def lam(layers):
        A = np.zeros((2, 2)); rr = np.zeros(2)
        for z0, z1, B, e0, e1 in layers:
            I0, I1, I2 = z1 - z0, (z1**2 - z0**2) / 2, (z1**3 - z0**3) / 3
            A += B * np.array([[I0, I1], [I1, I2]]); rr += B * np.array([e0 * I0 + e1 * I1, e0 * I1 + e1 * I2])
        return np.linalg.solve(A, rr)
    for st in sc.stages:
        Ts = T(st["T"])
        if st.get("analytic"):
            sol[st["name"]] = (th[hu.PI["glass_cte"]] * 1e-6 * (Ts - 25), 0.0, []); continue
        layers = []
        for si, (sname, _) in enumerate(hu.SLABS):
            p, fc = sc.layout[sname][0][0]
            g, m = sc.parts[p]
            cte, Ep, nu = hu.MATS[m]
            B = th[hu.PI[Ep]] * 1e3 / (1 - nu)
            if g not in st["active"]:
                layers.append((zb[si], zb[si + 1], hu.UNBORN * B, 0.0, 0.0, sname)); continue
            b_ = sc.birth.get(g); a = th[hu.PI[cte]] * 1e-6
            if b_ is None:
                layers.append((zb[si], zb[si + 1], B, a * (Ts - 25), 0.0, sname))
            else:
                e0b, kb, _ = sol[b_]
                layers.append((zb[si], zb[si + 1], B, a * (Ts - T(sc.stages[names.index(b_)]["T"])) + e0b, kb, sname))
        e0, k = lam([l[:5] for l in layers])
        sol[st["name"]] = (e0, k, layers)
    e0, k, layers = sol["step5"]
    res = {}
    for z0, z1, B, ee0, ee1, sname in layers:
        zm = 0.5 * (z0 + z1)
        res[sname] = float(B * ((e0 + k * zm) - (ee0 + ee1 * zm)))
    return res


P("\n## Film stress after step 5, closed form, interior (whole-layer RM), equibiaxial: von Mises = |sigma| (MPa)")
P("| setting | RM1 | RM2 | RM3 | RP1 | WAL/rel (eq) | paper max von Mises |")
P("|---|---|---|---|---|---|---|")
pv = dict(actual=239.3, avgref=198.2, eqref=157.1)
fs = {}
for st in ("actual", "avgref", "eqref"):
    s = film_stress(st); fs[st] = s
    P(f"| {st} | {s['rm1']:+.1f} | {s['rm2']:+.1f} | {s['rm3']:+.1f} | {s['rp1']:+.1f} | {s['wal']:+.1f} | {pv[st]} (RM1) |")
out["film_stress"] = fs

json.dump(out, open(R / "summary.json", "w"), indent=1, default=float)
open(R / "summary.txt", "w").write("\n".join(txt) + "\n")
print("\n".join(txt))
