"""Campaign 11: run the floor model on the Annex 71 O5 inputs and compare with the released outcome channels.

Modes (python scripts/floor_compare.py <mode> ...):
  predict <id> [--period comp|check] [--level 3] [--set key=val ...] [--fscale f] [--dtsup d]
        run the model, write results/11/private/runs/pred-<id>.npz (series; derived from the inputs, so private) and
        results/11/runs/pred-<id>.json (aggregate model quantities only). Reads input channels only.
  evaluate <id> [--period comp|check]
        compare pred-<id> with the outcome channels. Refuses unless results/11/protocol.sha256 matches
        results/11-protocol.md (floor_data.load_outcomes). Writes results/11/runs/eval-<id>.json.
  selftest
        run the primary model on the check period, build SYNTHETIC outcomes from it (never the real ones), and test
        every comparison code path and the verdict logic. Prints PASS/FAIL per test.

Definitions (fixed in results/11-protocol.md):
  stamps are 10-min interval ENDS in the data clock (UTC+1); day d = stamps in (d*1440, (d+1)*1440] minutes after
  2018-12-07 00:00.  Heat of a circuit = sum of mean power x 600 s.  "Living heat" = circuits C1 + C2 + C3.
"""
from __future__ import annotations

import json
import math
import os
import sys
import time

import numpy as np
from scipy.stats import spearmanr

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import floor_core as fc  # noqa: E402
import floor_data as fd  # noqa: E402

ROOT = fd.ROOT
RUNS = os.environ.get("FLOOR_RUNS_DIR") or os.path.join(ROOT, "results", "11", "runs")      # FLOOR_RUNS_DIR: rehearsal only
PRUNS = (os.path.join(os.environ["FLOOR_RUNS_DIR"], "private") if os.environ.get("FLOOR_RUNS_DIR")
         else os.path.join(fd.PRIV, "runs"))

# ------------------------------------------------------------------ periods (minutes after 2018-12-07 00:00)
D = 1440
PERIODS = {
    "check": dict(days=(20, 27)),   # 2018-12-27 00:00 .. 2019-01-03 00:00 (user-1, regular 21/17 C schedule)
    "comp": dict(days=(28, 42)),    # 2019-01-04 00:00 .. 2019-01-18 00:00
}
if os.environ.get("FLOOR_TEST_COMP_AS_CHECK"):  # rehearsal only: the comparison period is replaced by the check period
    PERIODS["comp"] = PERIODS["check"]
RUN_START = 7 * D                   # model starts 2018-12-14 00:00 from the 1-D steady profile
RUN_END = {"check": 27 * D + 180, "comp": 42 * D + 180}  # 3 h past the period end for the step windows
if os.environ.get("FLOOR_TEST_COMP_AS_CHECK"):
    RUN_END["comp"] = RUN_END["check"]

# ------------------------------------------------------------------ agreement rules (fixed)
RULES = dict(
    heat_total=(0.85, 1.15), heat_day_tol=0.25, heat_day_frac=0.85,
    ret_bias=0.5, ret_p90=1.0, ret_min_n=100,
    flux_mean_tol=0.40, flux_day_tol=0.60, flux_day_frac=0.85, flux_spearman=0.70, day_min_valid=0.90,  # W/m2
    spearman=0.80, step_ratio=(0.70, 1.40),
    flow_min_frac=0.80, flow_span_frac=0.15,
)

ITEMS_PRED = ["P1_heat", "P2_return"]
ITEMS_SEC = ["P3_flux"]  # reported secondary (downward flux), never a verdict item
ITEMS_SCR = ["S1_order", "S2a_up_sign", "S2b_up_ratio", "S2c_down_sign", "S2d_down_ratio"]

# ------------------------------------------------------------------ assumed inputs: (name, overrides) low/high
VARIANTS = {
    "Rtop-lo": dict(Rtop=0.085), "Rtop-hi": dict(Rtop=0.12),       # EN 1264-2 q = 8.92 dT^1.1 over dT 0.5..15 K
    "Rbot-lo": dict(Rbot=0.13),                                      # ISO 6946: 0.17 downward, 0.13 horizontal
    "zc-hi": dict(zc_rel=0.013),                                     # pipe lifted 3 mm on clips: cover 43.5 mm ~ EN 1264-4 limit 45 mm
    "Rp-lo": dict(Rp=0.115), "Rp-hi": dict(Rp=0.245),                # wall lambda 0.45 + turbulent; wall 0.35 + laminar
    "L-hi": dict(L=103.0),
    "lev-lo": dict(th_lev=0.004), "lev-hi": dict(th_lev=0.029),
    "lamscr-lo": dict(lam_scr=1.2), "lamscr-hi": dict(lam_scr=1.6),
    "cell-lo": dict(dT_cell=-0.5), "cell-hi": dict(dT_cell=0.5),
    "room-lo": dict(dT_room=-0.22), "room-hi": dict(dT_room=0.21),   # check-period flow-on means: (110 cm air - 10 cm air) and (110 cm air - globe), sec. 5
    "delay": dict(delay=True),
    "fscale-lo": dict(_fscale=0.95), "fscale-hi": dict(_fscale=1.05),
    "dTsup-lo": dict(_dtsup=-0.1), "dTsup-hi": dict(_dtsup=0.1),
}
# diagnostics outside the robustness rule (readings known or judged wrong)
DIAG = {
    "diag-do21": dict(d_o=0.021, zc_rel=0.012),   # the specification's wording read literally: inner diameter 17 mm
    "diag-shift": dict(shift=True),               # stamp read as interval START (the setpoint channel says END, sec. 5)
}


def idx_of(t, minute):
    i = np.where(t == minute)[0]
    if len(i) != 1:
        raise ValueError("stamp %s not found" % minute)
    return int(i[0])


# ------------------------------------------------------------------------------------------------- model run

def run_model(inp, P, level, period, fscale=1.0, dtsup=0.0, check_energy=False):
    t = inp["t_min"]
    i0 = idx_of(t, RUN_START)
    i1 = idx_of(t, RUN_END[period])
    flows = np.stack([inp["o5_UFH_livingC%d_VFR" % c] for c in (1, 2, 3)]) * fscale
    Tair = inp["o5_aroom_living_110_AT"]
    Tcell = 0.5 * (inp["o5_cellar_285_AT"] + inp["o5_cellar_285_AT2"])
    Tsup = inp["o5_UFH_GF_Tsup"] + dtsup
    sec = fc.Section(P, level)
    m = fc.Model(sec, P["dt_min"] * 60.0)
    r = fc.run_circuits(m, t, Tair, Tcell, Tsup, flows, i_start=i0, i_stop=i1, check_energy=check_energy)
    r["nodes"] = sec.n
    return r


def steady_mask(inp, circuit, stamps):
    """Intervals of continuous, steady flow of a circuit, decided from the flow channel alone: the flow in the interval
    and in the two before it is at least flow_min_frac of the circuit's typical on-flow (median over the comparison
    period of the intervals above 5 l/h) and the three values span at most flow_span_frac of it."""
    t = inp["t_min"]
    f = inp["o5_UFH_livingC%d_VFR" % circuit]
    a, b = PERIODS["comp"]["days"]
    ref = f[(t > a * D) & (t <= b * D)]
    F = float(np.median(ref[ref > 5.0]))
    ii = np.array([idx_of(t, s) for s in stamps])
    w = np.stack([f[ii], f[ii - 1], f[ii - 2]])
    ok = (w.min(axis=0) >= RULES["flow_min_frac"] * F) & ((w.max(axis=0) - w.min(axis=0)) <= RULES["flow_span_frac"] * F)
    return ok, F


def day_index(stamps, days):
    d = (stamps - 1) // D
    return d, [x for x in range(days[0], days[1])]


def quantities(inp, series, period):
    """Aggregate quantities from model or measured series.
    series: dict(t, Q (3,n) W, Tret (3,n) K, qdown (n) W/m2 or nan, ...) on the same stamps."""
    days = PERIODS[period]["days"]
    t = series["t"]
    d, dl = day_index(t, days)
    inper = (t > days[0] * D) & (t <= days[1] * D)
    Qliv = series["Q"].sum(axis=0)
    out = dict(days=dl)
    out["heat_day_kWh"] = [float(Qliv[d == x].sum() * 600.0 / 3.6e6) for x in dl]
    out["heat_circ_day_kWh"] = [[float(series["Q"][c][d == x].sum() * 600.0 / 3.6e6) for x in dl] for c in range(3)]
    fl = series["qdown"]
    fd_, valid = [], []
    for x in dl:
        v = fl[d == x]
        frac = np.mean(np.isfinite(v))
        valid.append(bool(frac >= RULES["day_min_valid"]))
        fd_.append(float(np.nanmean(v)) if frac > 0 else float("nan"))
    out["flux_day"] = fd_
    out["flux_day_valid"] = valid
    # return temperature on steady-flow intervals
    ret = {}
    for c in range(3):
        ok, F = steady_mask(inp, c + 1, t[inper])
        ret["C%d" % (c + 1)] = dict(stamps=t[inper][ok].tolist(), T=series["Tret"][c][inper][ok].tolist(), F_typ=F)
    out["ret"] = ret
    # step responses (10-min means of living power)
    Qs = {int(s): float(q) for s, q in zip(t, Qliv)}
    up, dn = [], []
    for x in dl:
        s0 = x * D
        def win(a, b):
            v = [Qs.get(s) for s in range(int(a) + 10, int(b) + 1, 10)]
            return float(np.mean(v)) if all(u is not None for u in v) else float("nan")
        up.append(win(s0 + 360, s0 + 540) - win(s0 + 180, s0 + 360))      # (06-09h] - (03-06h]
        dn.append(win(s0 + 1380, s0 + 1620) - win(s0 + 1200, s0 + 1380))  # (23-02h] - (20-23h]
    out["up_step_W"] = up
    out["down_step_W"] = dn
    return out


def evaluate_items(qm, qs):
    """qm: model quantities, qs: measured quantities (same layout). Returns {item: dict(value..., ok)}."""
    R = RULES
    res = {}
    hm, hs = np.array(qm["heat_day_kWh"]), np.array(qs["heat_day_kWh"])
    tot = float(hm.sum() / hs.sum())
    safe = np.where(hs > 0, hs, 1.0)
    dayr = np.where(hs > 0, hm / safe, np.where(hm == 0, 1.0, np.inf))
    frac = float(np.mean(np.abs(dayr - 1) <= R["heat_day_tol"]))
    res["P1_heat"] = dict(total_ratio=tot, day_fraction_within=frac, ok=bool(R["heat_total"][0] <= tot <= R["heat_total"][1] and frac >= R["heat_day_frac"]))
    # return temperature
    diffs = []
    per = {}
    for c in ("C1", "C2", "C3"):
        a, b = qm["ret"][c], qs["ret"][c]
        sm = dict(zip(a["stamps"], a["T"]))
        ss = dict(zip(b["stamps"], b["T"]))
        com = sorted(set(sm) & set(ss))
        dd = [sm[s] - ss[s] for s in com if np.isfinite(ss[s]) and np.isfinite(sm[s])]
        per[c] = dict(n=len(dd), median=float(np.median(dd)) if dd else None, p90_abs=float(np.percentile(np.abs(dd), 90)) if dd else None)
        diffs.extend(dd)
    if len(diffs) >= R["ret_min_n"]:
        med, p90 = float(np.median(diffs)), float(np.percentile(np.abs(diffs), 90))
        res["P2_return"] = dict(n=len(diffs), median=med, p90_abs=p90, per_circuit=per, ok=bool(abs(med) <= R["ret_bias"] and p90 <= R["ret_p90"]))
    else:
        res["P2_return"] = dict(n=len(diffs), per_circuit=per, ok=None, note="fewer than %d qualifying intervals" % R["ret_min_n"])
    # downward flux (absolute tolerances in W/m2: the sensor resolution is 0.38 W/m2 and the modelled mean is below 1 W/m2)
    fm, fs = np.array(qm["flux_day"]), np.array(qs["flux_day"])
    v = np.array(qs["flux_day_valid"]) & np.isfinite(fm)
    if v.sum() >= 5:
        dmean = float(fm[v].mean() - fs[v].mean())
        frac = float(np.mean(np.abs(fm[v] - fs[v]) <= R["flux_day_tol"]))
        rho_f = float(spearmanr(fm[v], fs[v]).statistic)
        res["P3_flux"] = dict(n_days=int(v.sum()), mean_diff=dmean, model_mean=float(fm[v].mean()), measured_mean=float(fs[v].mean()),
                              day_fraction_within=frac, spearman=rho_f,
                              ok=bool(abs(dmean) <= R["flux_mean_tol"] and frac >= R["flux_day_frac"] and rho_f >= R["flux_spearman"]))
    else:
        res["P3_flux"] = dict(n_days=int(v.sum()), ok=None, note="fewer than 5 valid days")
    # screening
    rho = float(spearmanr(hm, hs).statistic)
    res["S1_order"] = dict(spearman=rho, ok=bool(rho >= R["spearman"]))
    for nm, key in (("up", "up_step_W"), ("down", "down_step_W")):
        a, b = np.array(qm[key]), np.array(qs[key])
        ok_ = np.isfinite(a) & np.isfinite(b)
        ma, mb = float(a[ok_].mean()), float(b[ok_].mean())
        sgn = bool(np.sign(ma) == np.sign(mb) and mb != 0)
        ratio = ma / mb if mb != 0 else float("nan")
        k = "S2a_up_sign" if nm == "up" else "S2c_down_sign"
        k2 = "S2b_up_ratio" if nm == "up" else "S2d_down_ratio"
        res[k] = dict(model_mean_W=ma, measured_mean_W=mb, ok=sgn)
        res[k2] = dict(ratio=ratio, ok=bool(sgn and R["step_ratio"][0] <= ratio <= R["step_ratio"][1]))
    return res


def verdicts(item_sets):
    """item_sets: {setting: {item: ok}} with 'primary' among the settings. Robustness rule: an item 'agrees' if it
    holds in every setting, 'disagrees' if it fails in every setting, otherwise 'not decidable'."""
    out = {}
    for it in ITEMS_PRED + ITEMS_SCR + ITEMS_SEC:
        vals = [s[it] for s in item_sets.values()]
        if any(v is None for v in vals):
            out[it] = "not testable"
        elif all(vals):
            out[it] = "agrees"
        elif not any(vals):
            out[it] = "disagrees"
        else:
            out[it] = "not decidable"
    def roll(items):
        v = [out[i] for i in items]
        if all(x == "agrees" for x in v):
            return "fit"
        if any(x == "disagrees" for x in v):
            return "not fit"
        return "not decidable under the protocol"
    return out, roll(ITEMS_PRED), roll(ITEMS_SCR)


# ------------------------------------------------------------------------------------------------- I/O

def parse_set(args):
    P = dict(fc.DEFAULTS)
    extra = dict(fscale=1.0, dtsup=0.0)
    for a in args:
        k, v = a.split("=")
        if k in P:
            P[k] = type(P[k])(float(v)) if not isinstance(P[k], bool) else (v in ("1", "True", "true"))
    return P, extra


def apply_variant(P, name):
    ov = VARIANTS[name] if name in VARIANTS else DIAG[name]
    extra = dict(fscale=1.0, dtsup=0.0)
    for k, v in ov.items():
        if k == "_fscale":
            extra["fscale"] = v
        elif k == "_dtsup":
            extra["dtsup"] = v
        else:
            P[k] = v
    return P, extra


def cmd_predict(argv):
    rid = argv[0]
    period = "comp"
    level = 3
    P = dict(fc.DEFAULTS)
    extra = dict(fscale=1.0, dtsup=0.0)
    sets = []
    i = 1
    while i < len(argv):
        a = argv[i]
        if a == "--period":
            period = argv[i + 1]; i += 2
        elif a == "--level":
            level = int(argv[i + 1]); i += 2
        elif a == "--variant":
            P, extra = apply_variant(P, argv[i + 1]); i += 2
        elif a == "--set":
            k, v = argv[i + 1].split("=")
            P[k] = type(P[k])(float(v)) if not isinstance(P[k], bool) else (v in ("1", "True"))
            i += 2
        elif a == "--fscale":
            extra["fscale"] = float(argv[i + 1]); i += 2
        elif a == "--dtsup":
            extra["dtsup"] = float(argv[i + 1]); i += 2
        else:
            raise SystemExit("bad arg " + a)
    fc.init_warp()
    inp = fd.load_inputs()
    t0 = time.time()
    r = run_model(inp, P, level, period, check_energy=False, **extra)
    wall = time.time() - t0
    os.makedirs(PRUNS, exist_ok=True)
    os.makedirs(RUNS, exist_ok=True)
    np.savez(os.path.join(PRUNS, "pred-%s.npz" % rid), t=r["t"], Q=r["Q"], Tret=r["Tret"], qdown=r["qdown"], qup=r["qup"])
    q = quantities(inp, dict(t=r["t"], Q=r["Q"], Tret=r["Tret"], qdown=r["qdown"]), period)
    summ = dict(id=rid, period=period, level=level, nodes=r["nodes"], P={k: v for k, v in P.items()}, extra=extra,
                wall_s=wall, heat_total_kWh=float(sum(q["heat_day_kWh"])), heat_day_kWh=q["heat_day_kWh"],
                flux_day_Wm2=q["flux_day"], n_ret={c: len(v["T"]) for c, v in q["ret"].items()})
    json.dump(summ, open(os.path.join(RUNS, "pred-%s.json" % rid), "w"), indent=1)
    print("done", rid, "period", period, "level", level, "n", r["nodes"], "wall %.0fs" % wall,
          "heat_total_kWh %.3f" % summ["heat_total_kWh"])


def load_pred(rid, period, inp):
    z = np.load(os.path.join(PRUNS, "pred-%s.npz" % rid))
    return quantities(inp, dict(t=z["t"], Q=z["Q"], Tret=z["Tret"], qdown=z["qdown"]), period)


def measured_series(period):
    o = fd.load_outcomes()
    t = o["t_min"]
    Q = np.stack([o["o5_UFH_livingC%d_calc_thP" % c] for c in (1, 2, 3)])
    Tr = np.stack([o["o5_UFH_livingC%d_Tret" % c] for c in (1, 2, 3)])
    return dict(t=t, Q=Q, Tret=Tr, qdown=o["o5_UFH_living_HF"])


def restrict(series, t_model):
    i = np.array([idx_of(series["t"], int(s)) for s in t_model])
    return dict(t=series["t"][i], Q=series["Q"][:, i], Tret=series["Tret"][:, i], qdown=series["qdown"][i])


def cmd_evaluate(argv):
    rid = argv[0]
    period = argv[argv.index("--period") + 1] if "--period" in argv else "comp"
    inp = fd.load_inputs()
    z = np.load(os.path.join(PRUNS, "pred-%s.npz" % rid))
    qm = load_pred(rid, period, inp)
    ms = restrict(measured_series(period), z["t"])
    qs = quantities(inp, ms, period)
    res = evaluate_items(qm, qs)
    out = dict(id=rid, period=period, items=res, measured=dict(heat_day_kWh=qs["heat_day_kWh"], flux_day=qs["flux_day"],
                                                              flux_day_valid=qs["flux_day_valid"], n_ret={c: len(v["T"]) for c, v in qs["ret"].items()},
                                                              up_step_W=qs["up_step_W"], down_step_W=qs["down_step_W"]),
               model=dict(heat_day_kWh=qm["heat_day_kWh"], flux_day=qm["flux_day"], up_step_W=qm["up_step_W"], down_step_W=qm["down_step_W"]))
    json.dump(out, open(os.path.join(RUNS, "eval-%s.json" % rid), "w"), indent=1, default=float)
    print("done evaluate", rid, {k: v["ok"] for k, v in res.items()})


def cmd_baseline():
    """Naive comparator (never a verdict): return temperature = supply - dT_c, heat = flow x rho c x dT_c, one dT_c fitted on
    the CHECK period so that the baseline living heat equals the measured living heat; downward flux = the measured check-period
    mean (a constant: it has no day-to-day dynamics, so its flux Spearman is undefined and P3 'ok' is False by construction).
    Scored with the same items on the comparison period. Reads outcome channels (hash-protected)."""
    inp = fd.load_inputs()
    t = inp["t_min"]
    mdc = fc.RHO_C_WATER / 3.6e6
    flows = np.stack([inp["o5_UFH_livingC%d_VFR" % c] for c in (1, 2, 3)])
    o = measured_series("check")
    d0, d1 = PERIODS["check"]["days"]
    m = (t > d0 * D) & (t <= d1 * D)
    meas_kWh = float(np.nansum(o["Q"][:, m]) * 600.0 / 3.6e6)
    per_K = float((flows[:, m] * mdc).sum() * 600.0 / 3.6e6)
    dT = meas_kWh / per_K
    flux0 = float(np.nanmean(o["qdown"][m]))
    a, b = PERIODS["comp"]["days"]
    i0 = idx_of(t, a * D + 10)
    i1 = idx_of(t, RUN_END["comp"])
    sl = slice(i0, i1 + 1)
    tt = t[sl]
    Q = flows[:, sl] * mdc * dT
    Tr = np.where(flows[:, sl] > 0, inp["o5_UFH_GF_Tsup"][sl][None, :] - dT, np.nan)
    series = dict(t=tt, Q=Q, Tret=Tr, qdown=np.full(len(tt), flux0))
    qm = quantities(inp, series, "comp")
    ms = restrict(measured_series("comp"), tt)
    qs = quantities(inp, ms, "comp")
    res = evaluate_items(qm, qs)
    out = dict(id="baseline", dT_c=dT, flux_const=flux0, fit_check_measured_kWh=meas_kWh, items=res)
    json.dump(out, open(os.path.join(RUNS, "eval-baseline.json"), "w"), indent=1, default=float)
    print("done baseline dT_c=%.3f K" % dT, {k: v["ok"] for k, v in res.items()})


def cmd_verdict():
    """Robustness rule over primary + every assumed-input setting (each varied alone, at both ends of its range)."""
    sets = {}
    for name in ["primary"] + list(VARIANTS):
        f = os.path.join(RUNS, "eval-cmp-%s.json" % name)
        e = json.load(open(f))
        sets[name] = {k: v["ok"] for k, v in e["items"].items()}
    vs, vp, vsc = verdicts(sets)
    table = {it: {n: sets[n][it] for n in sets} for it in vs}
    out = dict(items=vs, note="P3_flux is a reported secondary, outside both verdicts", fit_for_prediction=vp, fit_for_screening=vsc, settings=list(sets), per_setting=table,
               primary={k: v for k, v in sets["primary"].items()})
    json.dump(out, open(os.path.join(RUNS, "verdict.json"), "w"), indent=1)
    print("done verdict prediction=%s screening=%s items=%s" % (vp, vsc, vs))


# ------------------------------------------------------------------------------------------------- selftest

def cmd_selftest():
    """Synthetic outcomes only: the real outcome channels are never opened here."""
    fc.init_warp()
    inp = fd.load_inputs()
    period = "check"
    P = dict(fc.DEFAULTS)
    r = run_model(inp, P, 2, period)
    base = dict(t=r["t"], Q=r["Q"], Tret=r["Tret"], qdown=r["qdown"])
    qm = quantities(inp, base, period)
    rng = np.random.default_rng(0)
    tests = []

    def mk(Qscale=1.0, Tshift=0.0, Fscale=1.0, noise=0.0, Foffset=0.0):
        Q = base["Q"] * Qscale * (1 + noise * rng.standard_normal(base["Q"].shape))
        Tr = base["Tret"] + Tshift
        Fl = base["qdown"] * Fscale + Foffset
        return dict(t=base["t"], Q=Q, Tret=Tr, qdown=Fl)

    def run(name, syn, expect):
        qs = quantities(inp, syn, period)
        res = evaluate_items(qm, qs)
        got = {k: v["ok"] for k, v in res.items()}
        ok = all(got[k] == v for k, v in expect.items())
        tests.append((name, ok, got))
    ALL = ITEMS_PRED + ITEMS_SCR + ITEMS_SEC
    all_true = {k: True for k in ALL}
    run("identical -> all agree", mk(), all_true)
    run("heat x1.3 -> P1 fails, P2/P3 hold", mk(Qscale=1.3), dict(P1_heat=False, P2_return=True, P3_flux=True))
    run("heat x1.10 -> P1 holds", mk(Qscale=1.10), dict(P1_heat=True, S1_order=True))
    run("return +0.7 K -> P2 fails", mk(Tshift=0.7), dict(P2_return=False, P1_heat=True))
    run("return +0.4 K -> P2 holds", mk(Tshift=0.4), dict(P2_return=True))
    run("flux +0.7 W/m2 offset -> P3 fails", mk(Foffset=0.7), dict(P3_flux=False, P1_heat=True))
    run("flux +0.2 W/m2 offset -> P3 holds", mk(Foffset=0.2), dict(P3_flux=True))
    shuf = mk()
    shuf["qdown"] = base["qdown"][::-1].copy()
    run("flux time-reversed -> P3 fails on order", shuf, dict(P3_flux=False))
    # rank-destroying: reverse the measured daily order by a time-reversed series
    rev = mk()
    rev["Q"] = base["Q"][:, ::-1].copy()
    run("reversed series -> S1 fails", rev, dict(S1_order=False))
    # robustness rule on made-up setting sets
    vs, vp, vsc = verdicts({"primary": {k: True for k in ALL}, "a": {k: True for k in ALL}})
    tests.append(("verdicts all agree -> fit/fit", vp == "fit" and vsc == "fit", (vp, vsc)))
    s1 = {k: True for k in ALL}
    s2 = dict(s1, P1_heat=False)
    vs, vp, vsc = verdicts({"primary": s1, "a": s2})
    tests.append(("one setting fails P1 -> not decidable", vs["P1_heat"] == "not decidable" and vp == "not decidable under the protocol", (vs["P1_heat"], vp)))
    s3 = dict(s1, P1_heat=False)
    vs, vp, vsc = verdicts({"primary": s3, "a": s3})
    tests.append(("all settings fail P1 -> disagrees/not fit", vs["P1_heat"] == "disagrees" and vp == "not fit", (vs["P1_heat"], vp)))
    s4 = dict(s1, P3_flux=False)
    vs, vp, vsc = verdicts({"primary": s4, "a": s4})
    tests.append(("P3 disagrees does not change the verdicts", vs["P3_flux"] == "disagrees" and vp == "fit" and vsc == "fit", (vs["P3_flux"], vp, vsc)))
    bad = 0
    for name, ok, got in tests:
        print("PASS" if ok else "FAIL", name)
        bad += (not ok)
    print("done selftest", "failures=%d" % bad)
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "predict":
        cmd_predict(sys.argv[2:])
    elif mode == "evaluate":
        cmd_evaluate(sys.argv[2:])
    elif mode == "baseline":
        cmd_baseline()
    elif mode == "verdict":
        cmd_verdict()
    elif mode == "selftest":
        cmd_selftest()
    else:
        raise SystemExit("modes: predict | evaluate | selftest")
