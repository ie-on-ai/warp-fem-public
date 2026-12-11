"""Collect results/05/runs/*.json into results/05/summary.json and a text summary (results/05/summary.txt),
following the protocol (results/05-protocol.md): verdicts, mesh study, calibration, secondary runs,
sensitivities, memory and time.
Usage: python scripts/chen_summary.py
"""
import json
import math
import re
import sys
from pathlib import Path

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "scripts"))
import chen_fowlp as cf

R = _REPO / "results/05"
RUNS = R / "runs"
STEPS = ["step1", "step2", "step3"]
THICK = dict(step1=0.794, step2=1.294, step3=1.044)


def load(tag):
    f = RUNS / f"{tag}.json"
    if not f.exists():
        return None
    d = json.load(open(f))
    t = RUNS / f"{tag}.time"
    if t.exists():
        txt = t.read_text()
        m = re.search(r"(\d+)\s+maximum resident set size", txt)
        r = re.search(r"([\d.]+) real", txt)
        d["peak_rss_GB"] = int(m.group(1)) / 1e9 if m else None
        d["wall_s"] = float(r.group(1)) if r else None
    return d


def Ws(rec):
    """Signed peak-to-valley: + when w(edge) > w(centre) (crying face with carrier 1 on top)."""
    return math.copysign(rec["ptp"], rec["W"])


def agree(m, x, tol=0.25):
    return abs(m - x) <= tol * abs(x)


def richardson(vals, hs):
    """Observed order p from three levels (any refinement ratios) and the extrapolated value."""
    (f1, f2, f3), (h1, h2, h3) = vals, hs   # coarse -> fine
    if (f3 - f2) == 0 or (f2 - f1) == 0 or (f3 - f2) / (f2 - f1) <= 0:
        return dict(order=None, extrapolated=None, note="non-monotone")
    p = _order_nonuniform(f1, f2, f3, h1, h2, h3)
    if p is None:
        return dict(order=None, extrapolated=None, note="no order in [0.05, 8]")
    ext = f3 + (f3 - f2) * h3 ** p / (h2 ** p - h3 ** p)
    return dict(order=p, extrapolated=ext, rel_err_finest=(f3 - ext) / ext)


def _order_nonuniform(f1, f2, f3, h1, h2, h3):
    # solve (f2 - f1)/(f3 - f2) = (h1^p - h2^p)/(h2^p - h3^p) for p by bisection
    target = (f2 - f1) / (f3 - f2)
    g = lambda p: (h1 ** p - h2 ** p) / (h2 ** p - h3 ** p) - target
    lo, hi = 0.05, 8.0
    if g(lo) * g(hi) > 0:
        return None
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if g(lo) * g(mid) <= 0:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)


def h_of(n):
    return 0.55 * cf.R_WAFER / n


def main():
    S = {}
    lines = []
    P = lambda *a: lines.append(" ".join(str(x) for x in a))
    # ---------------- main comparison
    S["main"] = {}
    for mode in ("el", "ve"):
        d = load(f"P-{mode}-n16")
        if d is None:
            continue
        row = {}
        for s in STEPS:
            w = Ws(d["records"][s]); meas = cf.MEAS[s]
            row[s] = dict(W=w, W_edge=d["records"][s]["W"], meas=meas, ratio=w / meas, err=w - meas,
                          agree=agree(w, meas), w_over_t=abs(w) / THICK[s], rel_res=d["records"][s]["rel_residual"])
        a = [row[s]["agree"] for s in STEPS]
        row["verdict"] = "reproduces" if all(a) else ("partly" if a[0] and (a[1] or a[2]) else "does not reproduce")
        row["peak_rss_GB"], row["wall_s"], row["dofs"] = d.get("peak_rss_GB"), d.get("wall_s"), d["meta"]["dofs"]
        S["main"][mode] = row
        P(f"== P-{mode}-n16 (dofs {row['dofs']}, {row['wall_s']} s, {row['peak_rss_GB']} GB): {row['verdict']}")
        for s in STEPS:
            r = row[s]
            P(f"  {s}: W={r['W']:+.4f} mm (edge {r['W_edge']:+.4f}) meas {r['meas']:.3f} ratio {r['ratio']:.3f} "
              f"agree={r['agree']} w/t={r['w_over_t']:.2f}")
    # ---------------- homogenisation correction
    pf = sorted(R.glob("patch-h*.json"), key=lambda f: float(f.stem.split("-h")[1]))
    if pf:
        pj = json.load(open(pf[0]))
        rat = pj["ratio_homog_over_resolved"]
        S["patch"] = {f.stem: json.load(open(f))["ratio_homog_over_resolved"] for f in pf}
        S["hc"] = {}
        pv = R / "patch-ve-h3.json"
        rat_ve = json.load(open(pv))["ratio_homog_over_resolved"] if pv.exists() else None
        if rat_ve is not None:
            S["patch"]["patch-ve-h3"] = rat_ve
        for mode in S["main"]:
            rr = rat_ve if (mode == "ve" and rat_ve is not None) else rat
            S["hc"][mode] = {s: S["main"][mode][s]["W"] / rr[f"{s}/centre_pkg"] for s in STEPS}
            S["hc"][mode]["ratio_source"] = "patch-ve-h3" if rr is rat_ve else pf[0].stem
        P(f"== patch ratios (homog/resolved, central package), finest {pf[0].stem}:",
          {k: round(v, 4) for k, v in rat.items() if "centre" in k and "hot" not in k})
        if rat_ve is not None:
            P("  VE patch (h = 3):", {k: round(v, 4) for k, v in rat_ve.items() if "centre" in k and "hot" not in k})
        for mode, v in S["hc"].items():
            P(f"  W_hc {mode} ({v['ratio_source']}):", {s: round(v[s], 4) for s in STEPS})
    # ---------------- paper replicas
    S["replica"] = {}
    for tag, key, ref in (("R-pi-r16-el", "step1", 0.175), ("R-pi-r16ox-el", "step1", 0.175), ("R-pi-r12ox-el", "step1", 0.175),
                          ("R-mould-r16-el", "step2", 2.247), ("R-pi-r16-ve", "step1", 0.172), ("R-pi-r16ox-ve", "step1", 0.172),
                          ("R-pi-r12ox-ve", "step1", 0.172), ("R-mould-r16-ve", "step2", 1.473), ("R-mould-r16-ve", "step3", 1.022)):
        d = load(tag)
        if d is None:
            continue
        w = Ws(d["records"][key])
        S["replica"][f"{tag}/{key}"] = dict(W=w, paper=ref, ratio=w / ref, reproduces=agree(w, ref, 0.10), roughly=agree(w, ref, 0.25))
        P(f"  replica {tag} {key}: W={w:+.4f} paper {ref} ratio {w / ref:.3f}")
    # ---------------- mesh study
    S["mesh"] = {}
    for mode, ns in (("el", [8, 12, 16, 24, 32]), ("ve", [8, 12, 16, 24])):
        got = [(n, load(f"P-{mode}-n{n}")) for n in ns]
        got = [(n, d) for n, d in got if d is not None]
        tab = {n: {s: Ws(d["records"][s]) for s in STEPS} | dict(dofs=d["meta"]["dofs"], rss=d.get("peak_rss_GB"), wall=d.get("wall_s")) for n, d in got}
        rich = {}
        if len(got) >= 3:
            n3 = [n for n, _ in got][-3:]
            for s in STEPS:
                rich[s] = richardson([tab[n][s] for n in n3], [h_of(n) for n in n3])
        S["mesh"][mode] = dict(levels=tab, richardson=rich)
        P(f"== mesh {mode}:")
        for n, v in tab.items():
            P(f"  n={n} dofs={v['dofs']} " + " ".join(f"{s}={v[s]:+.5f}" for s in STEPS) + f" rss={v['rss']} wall={v['wall']}")
        for s, r in rich.items():
            P(f"  richardson {s}: {r}")
    # ---------------- discretisation and time-step checks
    S["disc"] = {}
    for tag in ("P-el-n12-z2", "P-el-n12-g3", "P-ve-n12-z2", "P-ve-n12-g3", "P-ve-n12-c30", "P-ve-n12-c60", "P-ve-n12-c240"):
        d = load(tag)
        base = load("P-ve-n12" if "-ve-" in tag else "P-el-n12")
        if d is None or base is None:
            continue
        S["disc"][tag] = {s: dict(W=Ws(d["records"][s]), rel_to_base=Ws(d["records"][s]) / Ws(base["records"][s]) - 1) for s in STEPS}
        P(f"  {tag}: " + " ".join(f"{s} {v['W']:+.5f} ({v['rel_to_base']:+.2e})" for s, v in S["disc"][tag].items()))
    # ---------------- calibration with hold-out
    S["calib"] = {}
    for mode in ("el", "ve"):
        d7, d0 = load(f"P-{mode}-n16"), load(f"P-{mode}-n16-a0")
        if d7 is None or d0 is None:
            continue
        a = {s: Ws(d0["records"][s]) for s in ("step2", "step3")}
        b = {s: (Ws(d7["records"][s]) - a[s]) / 7.0 for s in ("step2", "step3")}
        alpha = (cf.MEAS["step2"] - a["step2"]) / b["step2"]
        pred3 = a["step3"] + b["step3"] * alpha
        S["calib"][mode] = dict(alpha1_fit=alpha, physical=4.9 <= alpha <= 9.1, step3_pred=pred3, step3_meas=cf.MEAS["step3"],
                                ratio=pred3 / cf.MEAS["step3"], holdout_pass=agree(pred3, cf.MEAS["step3"]))
        P(f"== calibration {mode}: alpha1 = {alpha:.3f} ppm/C (physical {4.9 <= alpha <= 9.1}); step 3 predicted "
          f"{pred3:.4f} vs 0.620 (ratio {pred3 / 0.62:.3f}) -> hold-out {'passes' if agree(pred3, 0.62) else 'fails'}")
    # ---------------- secondary runs
    S["secondary"] = {}
    for f in sorted(RUNS.glob("*.json")):
        tag = f.stem
        if not re.match(r"^(B-|V-|D-|P-ve-n16-full)", tag):
            continue
        d = load(tag)
        S["secondary"][tag] = {k: Ws(v) for k, v in d["records"].items() if k.startswith("step") or k in ("bonded", "debond")}
        P(f"  {tag}: " + " ".join(f"{k}={v:+.4f}" for k, v in S["secondary"][tag].items()))
    # ---------------- sensitivities (central differences, base P-ve-n12)
    base = load("P-ve-n12")
    S["sens"] = {}
    if base is not None:
        spec = [("emc_shift", "S-shift+", "S-shift-", 0.25, "decade"), ("emc_shift_half", "S-shift+h", "S-shift-h", 0.125, "decade"),
                ("emc_slope", "S-slope+", "S-slope-", 0.05, "scale"), ("emc_Escale", "S-Escale+", "S-Escale-", 0.05, "scale"),
                ("a_emc1", "S-a1+", "S-a1-", 0.05, "scale"), ("die_t", "S-diet+", "S-diet-", 0.01, "scale"),
                ("die_t_half", "S-diet+h", "S-diet-h", 0.005, "scale"), ("pi_shift", "S-pishift+", "S-pishift-", 0.25, "decade")]
        for name, tp, tm, h, kind in spec:
            dp, dm = load(tp), load(tm)
            if dp is None or dm is None:
                continue
            out = {}
            for s in ("step2", "step3"):
                W0 = Ws(base["records"][s]); Wp = Ws(dp["records"][s]); Wm = Ws(dm["records"][s])
                dW = (Wp - Wm) / (2 * h)
                out[s] = dict(dW=dW, S=dW / W0 if kind == "scale" else None, dW_per_decade=dW if kind == "decade" else None,
                              curvature=(Wp - 2 * W0 + Wm) / h ** 2)
            S["sens"][name] = out
            P(f"  sens {name}: " + " ".join(f"{s}: " + (f"S={v['S']:+.4f}" if v['S'] is not None else f"dW/dec={v['dW_per_decade']:+.4f} mm") for s, v in out.items()))
    # ---------------- memory and time of every run
    S["cost"] = {}
    for f in sorted(RUNS.glob("*.json")):
        d = load(f.stem)
        S["cost"][f.stem] = dict(mode=d["mode"], n=d["n"], dofs=d["meta"]["dofs"], peak_rss_GB=d.get("peak_rss_GB"),
                                 wall_s=d.get("wall_s"), run_s=d["run_s"], factorisations=d["counts"].get("factor"),
                                 cg_iters=d["counts"].get("cg_iters"), steps=d["counts"].get("steps"))
    big = max(S["cost"].values(), key=lambda v: v["peak_rss_GB"] or 0)
    P(f"== cost: {len(S['cost'])} runs; largest peak RSS {big['peak_rss_GB']:.2f} GB ({big['mode']} n={big['n']}, dofs {big['dofs']})")
    json.dump(S, open(R / "summary.json", "w"), indent=1)
    (R / "summary.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
