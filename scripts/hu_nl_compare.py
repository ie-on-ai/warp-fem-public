"""Tables and verdicts for results/06 (protocol results/06-protocol.md).
Usage: python scripts/hu_nl_compare.py REPORT_RUN (e.g. nl-q-h10) [FULL_RUNS...]
Writes results/06/summary.{txt,json}."""
import json
import math
import sys
from pathlib import Path

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
R = _REPO / "results/06"
MEAS = dict(L=[30.9, 26.2, 39.8, 213.9, 434.2], S=[47.8, 30.9, 28.3, 98.1, 251.3], D=[45.41, 41.83, 30.36, 161.73, 459.75])
D_LIN, D_MEAS = 12661.9, 459.75
LIN_P = json.load(open(str(_REPO / "results/04/runs/P-h12.5.json")))["steps"]
CASES = ("free", "flat-up", "flat-down", "pins-up", "pins-down")
out_lines, out_json = [], {}


def P(s=""):
    print(s)
    out_lines.append(s)


def load(name):
    f = R / f"{name}.json"
    return json.load(open(f)) if f.exists() else None


FLAT_RUN = None   # set in main(): the k = 10 run whose flat-case values are reported if the penalty rule fails


def values(run, case):
    v = {}
    if case.startswith("flat") and FLAT_RUN is not None:
        run = FLAT_RUN
    for s in "12345":
        src = run["steps"][s] if case == "free" else run["supports"][s][case]
        v[s] = {k: src[k] for k in ("L", "S", "D")}
        v[s]["w_over_h"] = src.get("w_over_h")
        v[s]["ptp"] = src.get("ptp")
    return v


def judge(v):
    n, rows, are = 0, [], []
    for i, s in enumerate("12345"):
        for k in "LSD":
            m = MEAS[k][i]
            ratio = abs(v[s][k]) / m
            ok = abs(ratio - 1) <= 0.25
            n += ok
            are.append(abs(ratio - 1))
            rows.append((s, k, v[s][k], m, ratio, ok))
    d5 = abs(v["5"]["D"])
    d5ok = abs(d5 / MEAS["D"][4] - 1) <= 0.25
    f = math.log(D_LIN / d5) / math.log(D_LIN / D_MEAS) if d5 > 0 else float("nan")
    return dict(n_agree=n, d5_agrees=d5ok, reproduces=(n >= 12 and d5ok), mare=sum(are) / len(are), f_gap=f, rows=rows,
                shape=(abs(v["5"]["L"]) / d5, abs(v["5"]["S"]) / d5))


def table(name, v, j):
    P(f"\n## {name}")
    P("| Step | Dir | model (um, signed) | measured (um) | ratio | agrees (+-25 %) | linear P (um) |")
    P("|---|---|---|---|---|---|---|")
    for (s, k, x, m, ratio, ok) in j["rows"]:
        P(f"| {s} | {k} | {x:+.1f} | {m} | {ratio:.2f} | {'yes' if ok else 'no'} | {LIN_P[s][k]:+.1f} |")
    P(f"agree {j['n_agree']}/15, step-5 D agrees: {j['d5_agrees']}, MARE {100 * j['mare']:.0f} %, "
      f"gap closed at step-5 D: f = {j['f_gap']:.3f}; step-5 shape |L|/|D| = {j['shape'][0]:.2f}, |S|/|D| = {j['shape'][1]:.2f} "
      f"(measured 0.94, 0.55)")
    P("VERDICT (protocol): " + ("reproduces the measurements" if j["reproduces"] else
                                ("matches the final value only" if j["d5_agrees"] else "does not reproduce the measurements")))


def main():
    rep = sys.argv[1]
    full_runs = sys.argv[2:]
    run = load(rep)
    P(f"# 06 summary (reporting run {rep}; protocol results/06-protocol.md)")
    # mesh study
    P("\n## Mesh study (quarter), step-5 values (um); free and supports")
    P("| run | h | dofs | free L | free S | free D | flat-up D | flat-down D | pins-up D | pins-down D | wall (s) | peak RSS |")
    P("|---|---|---|---|---|---|---|---|---|---|---|---|")
    mesh = {}
    for nm in ("nl-q-h40", "nl-q-h20", "nl-q-h10", "nl-q-h5", "nl-q-h10-kc10", "nl-q-h10-kc10-all"):
        r = load(nm)
        if r is None:
            continue
        t = (R / f"{nm}.time").read_text() if (R / f"{nm}.time").exists() else ""
        rss = [l for l in t.splitlines() if "maximum resident" in l]
        rss = f"{int(rss[0].split()[0]) / 1e9:.2f} GB" if rss else ""
        s5 = r["steps"]["5"]
        sp = r["supports"].get("5", {})
        mesh[nm] = dict(h=r["meta"]["h"], dofs=r["meta"]["ndof"], free=s5, sup={k: sp[k].get("D") for k in sp})
        P(f"| {nm} | {r['meta']['h']} | {r['meta']['ndof']} | {s5['L']:+.1f} | {s5['S']:+.1f} | {s5['D']:+.1f} | " +
          " | ".join(f"{sp[c]['D']:+.1f}" if c in sp and "D" in sp[c] else "-" for c in CASES[1:]) +
          f" | {r['total_s']:.0f} | {rss} |")
    if "nl-q-h10" in mesh and "nl-q-h5" in mesh:
        a, b = load("nl-q-h10"), load("nl-q-h5")
        worst = 0.0
        for c in CASES:
            va = a["steps"]["5"] if c == "free" else a["supports"]["5"][c]
            vb = b["steps"]["5"] if c == "free" else b["supports"]["5"][c]
            for k in "LSD":
                if abs(vb[k]) > 5.0:
                    worst = max(worst, abs(va[k] / vb[k] - 1))
        P(f"largest change of a step-5 value (|value| > 5 um) from h = 10 to h = 5 mm: {100 * worst:.2f} % "
          f"({'converged (< 1 %)' if worst < 0.01 else 'NOT converged: h = 5 values reported'})")
        out_json["mesh_change_10_5"] = worst
    if "nl-q-h10" in mesh and "nl-q-h10-kc10" in mesh:
        a, b = load("nl-q-h10"), load("nl-q-h10-kc10")
        worst = max(abs(a["supports"]["5"][c][k] / b["supports"]["5"][c][k] - 1) for c in ("flat-up", "flat-down")
                    for k in "LSD" if abs(b["supports"]["5"][c][k]) > 5.0)
        P(f"penalty k = 1 -> 10 N/mm3, flat cases, largest step-5 change: {100 * worst:.2f} % "
          f"({'k = 1 kept' if worst < 0.01 else 'k = 10 values to be reported'})")
        out_json["penalty_change"] = worst
        if worst >= 0.01 and load("nl-q-h10-kc10-all") is not None:
            global FLAT_RUN
            FLAT_RUN = load("nl-q-h10-kc10-all")
            P("flat-up and flat-down below: values of nl-q-h10-kc10-all (k = 10 N/mm3, all steps), per the protocol")
            out_json["flat_values_from"] = "nl-q-h10-kc10-all"
    # quarter vs full
    P("\n## Quarter vs full panel (free case), every step (um)")
    q20 = load("nl-q-h20")
    for fr in full_runs:
        f = load(fr)
        if f is None or q20 is None:
            continue
        worst = 0.0
        P(f"\n{fr} (h = {f['meta']['h']}) against nl-q-h20:")
        P("| step | quarter L / S / D | full L / S / D (mean) | full D spread (4 corners) | max rel diff | switches |")
        P("|---|---|---|---|---|---|")
        for s in "12345":
            a, b = q20["steps"][s], f["steps"][s]
            d = max(abs(b[k] / a[k] - 1) for k in "LSD" if abs(a[k]) > 5)
            worst = max(worst, d)
            sw = sum(1 for x in f.get("switches", []) if x["seg"] == f"step{s}")
            P(f"| {s} | {a['L']:+.1f} / {a['S']:+.1f} / {a['D']:+.1f} | {b['L']:+.1f} / {b['S']:+.1f} / {b['D']:+.1f} | "
              f"{min(b['D_all']):+.1f} .. {max(b['D_all']):+.1f} | {100 * d:.2f} % | {sw} |")
        negs = [st.get("neg") for st in f["stages"].values() if "neg" in st]
        P(f"largest difference {100 * worst:.2f} %; negative pivots at stage ends: {negs}; switches logged: {len(f.get('switches', []))}")
        out_json[f"quarter_vs_{fr}"] = dict(worst=worst, negs=negs, switches=f.get("switches", []))
    # comparison
    P(f"\n# Comparison with the 15 measured values (reporting run {rep}, h = {run['meta']['h']} mm)")
    res = {}
    for c in CASES:
        v = values(run, c)
        j = judge(v)
        res[c] = dict(values=v, **{k: j[k] for k in ("n_agree", "d5_agrees", "reproduces", "mare", "f_gap", "shape")})
        table(f"Case {c}" + (" (assumed support)" if c != "free" else " (no gravity)"), v, j)
    f_nl = res["free"]["f_gap"]
    P("\n## Gap split at step-5 D (log scale; 1 = closes the 27.5x gap)")
    P(f"linear P {D_LIN:.1f} um -> free nonlinear {abs(res['free']['values']['5']['D']):.1f} um: f_NL = {f_nl:.3f}")
    for c in CASES[1:]:
        d = abs(res[c]["values"]["5"]["D"])
        fs = math.log(abs(res["free"]["values"]["5"]["D"]) / d) / math.log(D_LIN / D_MEAS)
        res[c]["f_support"] = fs
        P(f"{c:10s}: D {d:9.1f} um, ratio to measured {d / D_MEAS:6.2f}, f_support {fs:+.3f}, total f {res[c]['f_gap']:+.3f}, "
          f"agree {res[c]['n_agree']}/15")
    any_rep = [c for c in CASES if res[c]["reproduces"]]
    d5 = [c for c in CASES if res[c]["d5_agrees"]]
    if res["free"]["reproduces"]:
        verdict = "nonlinearity explains the gap"
    elif any(res[c]["reproduces"] for c in CASES[1:]):
        verdict = "gravity/support explains the gap (assumed support: " + ", ".join(c for c in CASES[1:] if res[c]["reproduces"]) + ")"
    else:
        verdict = "neither explains the gap"
        if d5:
            verdict += "; matches the final value only: " + ", ".join(d5)
    best = min(CASES, key=lambda c: abs(math.log(abs(res[c]["values"]["5"]["D"]) / D_MEAS)))
    P(f"\nVERDICT (protocol): {verdict}. Closest step-5 D: {best} ({abs(res[best]['values']['5']['D']):.1f} um).")
    out_json.update(report_run=rep, cases=res, verdict=verdict, best=best, f_nl=f_nl)
    (R / "summary.txt").write_text("\n".join(out_lines) + "\n")
    json.dump(out_json, open(R / "summary.json", "w"), indent=1)


if __name__ == "__main__":
    main()
