"""Comparison of the nonlinear solid (results/08/runs) with 07's plate, 05's linear solid, the measurements and
the paper's FE, by the rules of results/08-protocol.md. Writes results/08/summary.json and summary.txt."""
import json
import math
import sys
from pathlib import Path

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "scripts"))
import numpy as np

ROOT = _REPO / "results"
R8 = ROOT / "08" / "runs"
STEPS = ("step1", "step2", "step3")
# protocol values (copied from 07 summary.json, free wafer, plate h = 7.5)
PLATE = dict(el=[0.158654, 1.337052, 0.948244], ve=[0.127951, 1.192260, 0.850708])
LIN05 = dict(el=[0.159977, 1.759595, 1.158724], ve=[0.128437, 1.492728, 1.005786])
MEAS = [0.160, 0.887, 0.620]
PAPER = dict(el=[0.175, 2.247, None], ve=[0.172, 1.473, 1.022])
THK = [0.794, 1.294, 1.044]


def load(tag):
    f = R8 / f"{tag}.json"
    return json.load(open(f)) if f.exists() else None


def Ws(tag):
    r = load(tag)
    return None if r is None else [r["records"][s]["W"] for s in STEPS]


def richardson(ns, W):
    """three finest levels (n, W): observed order p from the ratio of differences (h ~ 1/n); None if not monotone."""
    (n1, n2, n3), (w1, w2, w3) = ns, W
    d12, d23 = w1 - w2, w2 - w3
    if d12 * d23 <= 0:
        return None
    target = d12 / d23
    lo, hi = 0.05, 12.0
    f = lambda p: (n1**-p - n2**-p) / (n2**-p - n3**-p) - target
    if f(lo) * f(hi) > 0:
        return None
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        if f(lo) * f(mid) <= 0:
            hi = mid
        else:
            lo = mid
    p = 0.5 * (lo + hi)
    winf = w3 - (w2 - w3) * n3**-p / (n2**-p - n3**-p)
    return dict(p=p, Winf=winf)


def plate_profiles(mode):
    import chen_nl_plate as npl
    z = np.load(ROOT / "07" / "runs" / f"nl-{mode}-h7.5.npz")
    w = npl.Wafer(h=float(z["h"]), ngauss=int(z["ngauss"]))
    q = z["q_step2"]

    def wat(xy):
        e, N = w.point_basis(np.asarray(xy, float))
        return w.w_at(q, e, N)
    wc = wat([[0.0, 0.0]])[0]
    return lambda xy: wat(xy) - wc


def main():
    out = dict(cases={}, mesh={}, checks={})
    txt = []
    for mode in ("el", "ve"):
        lev = {n: Ws(f"S-{mode}-n{n}") for n in (8, 12, 16, 24)}
        lev = {n: v for n, v in lev.items() if v is not None}
        out["mesh"][mode] = lev
        W16 = lev.get(16)
        if W16 is None:
            txt.append(f"{mode}: no n = 16 run")
            continue
        merr = []
        for i in range(3):
            if mode == "el" and all(k in lev for k in (12, 16, 24)):
                rr = richardson((12, 16, 24), [lev[12][i], lev[16][i], lev[24][i]])
                if rr:
                    merr.append(dict(kind="richardson", p=rr["p"], Winf=rr["Winf"], err=abs(W16[i] - rr["Winf"])))
                else:
                    ds = [abs(lev[a][i] - lev[b][i]) for a, b in ((12, 16), (16, 24), (12, 24))]
                    merr.append(dict(kind="max-difference", err=max(ds)))
            elif 24 in lev:
                merr.append(dict(kind="|W16-W24|", err=abs(W16[i] - lev[24][i])))
            elif 12 in lev:
                merr.append(dict(kind="|W16-W12|", err=abs(W16[i] - lev[12][i])))
            else:
                merr.append(dict(kind="none", err=float("nan")))
        rows = []
        for i, s in enumerate(STEPS):
            ratio = PLATE[mode][i] / W16[i] - 1
            agree = abs(ratio) <= 0.01
            e = merr[i]["err"]
            flips = [abs(PLATE[mode][i] / (W16[i] + sg * e) - 1) <= 0.01 for sg in (-1, 1)] if np.isfinite(e) else []
            robust = all(f == agree for f in flips) if flips else None
            meas_ratio = W16[i] / MEAS[i]
            rows.append(dict(step=s, W_solid=W16[i], W_plate=PLATE[mode][i], plate_over_solid_minus1=ratio, agree=agree,
                             mesh_err=merr[i], robust=robust, W_lin05=LIN05[mode][i], solid_over_lin05=W16[i] / LIN05[mode][i],
                             solid_over_meas=meas_ratio, meas_agree_25=abs(W16[i] - MEAS[i]) <= 0.25 * MEAS[i],
                             paper=PAPER[mode][i], wt=abs(W16[i]) / THK[i]))
        out["cases"][mode] = rows
        r16 = load(f"S-{mode}-n16")
        out["cases"][mode + "_records"] = {k: {kk: v.get(kk) for kk in ("K_ratio", "neg_pivots", "eigs", "maxE", "maxprin")}
                                           for k, v in r16["records"].items()}
        out["cases"][mode + "_births"] = r16["births"]
        out["cases"][mode + "_stab_negative"] = [s for s in r16["stab"] if s["neg"]]
    for mode in ("ve", "el"):
        if mode in out["cases"] and all(r["agree"] for r in out["cases"][mode]):
            out["checks"][f"{mode}_agree_all_steps"] = True
        elif mode in out["cases"]:
            out["checks"][f"{mode}_agree_all_steps"] = False
    ve_ok, el_ok = out["checks"].get("ve_agree_all_steps"), out["checks"].get("el_agree_all_steps")
    out["verdict"] = ("confirmed in full" if ve_ok and el_ok else "confirmed" if ve_ok else
                      "not confirmed" if ve_ok is not None else "undetermined (no VE n=16 result)")
    # profiles at step 2
    prof = {}
    for mode in ("el", "ve"):
        f = R8 / f"S-{mode}-n16.npz"
        if not f.exists():
            continue
        z = np.load(f)
        pw = plate_profiles(mode)
        xa, wa = z["p_step2_x_axis"], z["p_step2_w_axis"]
        rd, wd = z["p_step2_r_diag"], z["p_step2_w_diag"]
        Wsol = out["cases"][mode][1]["W_solid"]
        da = pw(np.stack([xa, 0 * xa], 1)) - wa
        dd = pw(np.stack([rd / math.sqrt(2), rd / math.sqrt(2)], 1)) - wd
        prof[mode] = dict(max_abs_diff_axis_mm=float(np.abs(da).max()), max_abs_diff_diag_mm=float(np.abs(dd).max()),
                          share_of_W_axis=float(np.abs(da).max() / abs(Wsol)), share_of_W_diag=float(np.abs(dd).max() / abs(Wsol)),
                          x_axis=xa.tolist(), w_solid_axis=wa.tolist(), w_plate_axis=pw(np.stack([xa, 0 * xa], 1)).tolist(),
                          r_diag=rd.tolist(), w_solid_diag=wd.tolist(), w_plate_diag=pw(np.stack([rd / math.sqrt(2)] * 2, 1)).tolist())
    out["profiles_step2"] = prof
    # checks run in the verification ladder
    for name in ("verify-tangent", "verify-rigid", "verify-conv"):
        f = ROOT / "08" / f"{name}.json"
        if f.exists():
            out["checks"][name] = json.load(open(f))
    for n in (8, 12, 16):
        f = ROOT / "08" / f"verify-disc-n{n}.json"
        if f.exists():
            d = json.load(open(f))
            out["checks"][f"disc-n{n}"] = {k: d[k] for k in ("ebar_cr", "dev_plate07", "dev_ritz", "dev_msf", "dofs")}
    # small-load limit: W / 1e-3 of the nonlinear solid against 05's linear solid (same mesh and CTEs)
    for mode in ("el", "ve"):
        nl, lin = Ws(f"L-{mode}-n8-a1e-3"), None
        rl = load(f"L-{mode}-n8-lin")
        if nl is not None and rl is not None:
            lin = [rl["records"][k]["ptp"] for k in STEPS]
            rel = [nl[i] / lin[i] - 1 for i in range(3)]
            out["checks"][f"small_load_{mode}"] = dict(nonlinear=nl, linear=lin, rel_diff=rel, passes=bool(max(abs(r) for r in rel) <= 1e-3))
            txt.append(f"small load {mode} (CTE x 1e-3, n = 8): nonlinear/linear - 1 = " + " ".join(f"{r:+.2e}" for r in rel))
    # numerical checks against their base runs
    pairs = {"substep_dT5_vs_dT10_n8_el": ("C-el-n8-dT5", "S-el-n8"), "through_thickness_z2_vs_z1_n12_el": ("C-el-n12-z2", "S-el-n12"),
             "timestep_c240_vs_c120_n12_ve": ("C-ve-n12-c240", "S-ve-n12"), "through_thickness_z2_vs_z1_n12_ve": ("C-ve-n12-z2", "S-ve-n12")}
    for k, (a, b) in pairs.items():
        wa, wb = Ws(a), Ws(b)
        if wa and wb:
            out["checks"][k] = [wa[i] / wb[i] - 1 for i in range(3)]
            txt.append(f"check {k}: " + " ".join(f"{v:+.2e}" for v in out["checks"][k]))
    json.dump(out, open(ROOT / "08" / "summary.json", "w"), indent=1)
    for mode in ("ve", "el"):
        if mode not in out["cases"]:
            continue
        txt.append(f"== {mode.upper()}  solid n = 16 against 07's plate (agreement rule 1 %)")
        for r in out["cases"][mode]:
            txt.append(f"  {r['step']}: W_solid {r['W_solid']:.6f}  W_plate {r['W_plate']:.6f}  plate/solid-1 {r['plate_over_solid_minus1']:+.4%}  "
                       f"{'AGREE' if r['agree'] else 'DISAGREE'}  mesh err {r['mesh_err']['kind']} {r['mesh_err']['err']:.2e}  "
                       f"robust={r['robust']}  | 05 linear {r['W_lin05']:.4f} (solid/lin {r['solid_over_lin05']:.3f})  "
                       f"meas x{r['solid_over_meas']:.3f} {'in' if r['meas_agree_25'] else 'out of'} +-25 %  w/t {r['wt']:.3f}")
    txt.append(f"verdict: plate {out['verdict']}")
    for mode, p in prof.items():
        txt.append(f"profiles step 2 {mode}: max |plate - solid| axis {p['max_abs_diff_axis_mm']:.4f} mm ({p['share_of_W_axis']:.2%} of W), "
                   f"diagonal {p['max_abs_diff_diag_mm']:.4f} mm ({p['share_of_W_diag']:.2%})")
    for mode, lev in out["mesh"].items():
        for n, v in sorted(lev.items()):
            txt.append(f"mesh {mode} n={n}: " + " ".join(f"{w:.6f}" for w in v))
    open(ROOT / "08" / "summary.txt", "w").write("\n".join(txt) + "\n")
    print("\n".join(txt))


if __name__ == "__main__":
    main()
