"""Campaign 11, post-hoc: the series behind the site guide's figures (no verdict, nothing solved).

Writes into the git-ignored results/11/private/site-fig/ (Annex 71 data, CC BY-SA 4.0):
  p2-pairs.csv       setting, circuit, stamp, model - measured return temperature (K), on the steady-flow intervals of the
                     comparison period, for the primary model and the naive baseline (the pairs behind item P2)
  step-profiles.csv  living power C1+C2+C3 (W) per 10-min interval of the day, averaged over the 14 comparison days, in the
                     two step windows 03:00-09:00 and 20:00-02:00, for measured, primary model and baseline
  baseline-days.csv  the naive baseline's daily living heat (kWh) on the 14 comparison days (its eval file keeps only the
                     summary); refuses unless the written values reproduce the stored P1 total ratio, days within the band
                     and S1 Spearman of eval-baseline.json

Reads the stored model series (results/11/private/runs/pred-cmp-primary.npz) and the outcome channels through the hashed
scripts' own functions (floor_compare, floor_data, floor_core: imported, not edited). The baseline series is built as
floor_compare.cmd_baseline builds it, without writing its eval file. Refuses to write unless the pairs reproduce the stored
P2 values (n, median, p90) of eval-cmp-primary.json and eval-baseline.json and the profiles reproduce the stored step
responses.
    .venv/bin/python scripts/site_fig_11.py
"""
import csv
import datetime as dt
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import floor_compare as fcmp  # noqa: E402
import floor_core as fc  # noqa: E402
import floor_data as fd  # noqa: E402

D = fcmp.D
T0 = dt.datetime(2018, 12, 7)  # stamp 0 of the data file; stamps are interval end times, in minutes
OUT = os.path.join(fd.PRIV, "site-fig")
STORED = os.path.join(fd.PRIV, "runs-json")
WINDOWS = {"03-09": (180, 540), "20-02": (1200, 1560)}  # minutes after the day's 00:00, (start, end]


def baseline_series(inp):
    """floor_compare.cmd_baseline's series, line for line, without the json.dump."""
    t = inp["t_min"]
    mdc = fc.RHO_C_WATER / 3.6e6
    flows = np.stack([inp["o5_UFH_livingC%d_VFR" % c] for c in (1, 2, 3)])
    o = fcmp.measured_series("check")
    d0, d1 = fcmp.PERIODS["check"]["days"]
    m = (t > d0 * D) & (t <= d1 * D)
    meas_kWh = float(np.nansum(o["Q"][:, m]) * 600.0 / 3.6e6)
    per_K = float((flows[:, m] * mdc).sum() * 600.0 / 3.6e6)
    dT = meas_kWh / per_K
    flux0 = float(np.nanmean(o["qdown"][m]))
    a, _ = fcmp.PERIODS["comp"]["days"]
    i0 = fcmp.idx_of(t, a * D + 10)
    i1 = fcmp.idx_of(t, fcmp.RUN_END["comp"])
    sl = slice(i0, i1 + 1)
    tt = t[sl]
    Q = flows[:, sl] * mdc * dT
    Tr = np.where(flows[:, sl] > 0, inp["o5_UFH_GF_Tsup"][sl][None, :] - dT, np.nan)
    return dict(t=tt, Q=Q, Tret=Tr, qdown=np.full(len(tt), flux0))


def pairs(qm, qs):
    """The pairs of floor_compare.evaluate_items' P2 block, with their circuit and stamp."""
    rows = []
    for c in ("C1", "C2", "C3"):
        a, b = qm["ret"][c], qs["ret"][c]
        sm = dict(zip(a["stamps"], a["T"]))
        ss = dict(zip(b["stamps"], b["T"]))
        for s in sorted(set(sm) & set(ss)):
            if np.isfinite(ss[s]) and np.isfinite(sm[s]):
                rows.append((c, int(s), sm[s] - ss[s]))
    return rows


def profile(series, days):
    """Mean living power per 10-min interval of the day over the given days; None where a value is missing."""
    Qs = {int(s): float(q) for s, q in zip(series["t"], series["Q"].sum(axis=0))}
    out = {}
    for w, (a, b) in WINDOWS.items():
        for off in range(a + 10, b + 1, 10):
            v = [Qs.get(x * D + off) for x in days]
            out[(w, off)] = (float(np.mean(v)) if all(u is not None and np.isfinite(u) for u in v) else None, len(v))
    return out


def main():
    inp = fd.load_inputs()
    z = np.load(os.path.join(fcmp.PRUNS, "pred-cmp-primary.npz"))
    prim = dict(t=z["t"], Q=z["Q"], Tret=z["Tret"], qdown=z["qdown"])
    base = baseline_series(inp)
    meas_full = fcmp.measured_series("comp")
    sets = {"primary": prim, "baseline": base}
    days = list(range(*fcmp.PERIODS["comp"]["days"]))

    pair_rows, prof = [], {}
    for name, ser in sets.items():
        qm = fcmp.quantities(inp, ser, "comp")
        ms = fcmp.restrict(meas_full, ser["t"])
        qs = fcmp.quantities(inp, ms, "comp")
        pr = pairs(qm, qs)
        d = np.array([r[2] for r in pr])
        stored = json.load(open(os.path.join(STORED, "eval-%s.json" % ("cmp-primary" if name == "primary" else "baseline"))))
        p2 = stored["items"]["P2_return"]
        got = (len(d), float(np.median(d)), float(np.percentile(np.abs(d), 90)))
        assert got[0] == p2["n"] and abs(got[1] - p2["median"]) < 1e-9 and abs(got[2] - p2["p90_abs"]) < 1e-9, (name, got, p2)
        print("%s P2 pairs n=%d median=%+.4f K p90|d|=%.4f K (match the stored eval)" % ((name,) + got))
        pair_rows += [(name,) + r for r in pr]
        prof[name] = profile(ser, days)
        if name == "baseline":
            base_days = (qm["days"], qm["heat_day_kWh"], qs["heat_day_kWh"], stored["items"])
        if name == "primary":
            prof["measured"] = profile(ms, days)
            ref = {"model": qm, "measured": qs}
        # the profiles reproduce the step responses: mean over days of (later window - earlier window). The up-step is
        # checked against the stored eval (floor_compare computes it as the protocol defines it); the down-step against
        # results/11/s2-window-check.json, because floor_compare.py:165 ends the later window at 03:00, not at the
        # protocol's 02:00 (see scripts/check_11_s2_window.py; run it first).
        chk = json.load(open(os.path.join(fd.ROOT, "results", "11", "s2-window-check.json")))["settings"][name]["protocol"]
        for key, q, ref_dn in ((name, qm, chk["model_down_W"]),) + ((("measured", qs, chk["measured_down_W"]),) if name == "primary" else ()):
            p = prof[key]
            up = np.mean([p[("03-09", o)][0] for o in range(370, 541, 10)]) - np.mean([p[("03-09", o)][0] for o in range(190, 361, 10)])
            dn = np.mean([p[("20-02", o)][0] for o in range(1390, 1561, 10)]) - np.mean([p[("20-02", o)][0] for o in range(1210, 1381, 10)])
            assert abs(up - np.mean(q["up_step_W"])) < 1e-6 and abs(dn - ref_dn) < 1e-6, (key, up, dn, ref_dn)
            print("%s step profile: mean up %+.1f W, mean down %+.1f W (protocol windows; match the step checks)" % (key, up, dn))
    stored_p = json.load(open(os.path.join(STORED, "eval-cmp-primary.json")))
    assert np.allclose(ref["model"]["up_step_W"], stored_p["model"]["up_step_W"]) and np.allclose(ref["measured"]["up_step_W"], stored_p["measured"]["up_step_W"])

    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, "p2-pairs.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["setting", "circuit", "stamp_min", "interval_end", "model_minus_measured_K"])
        for s, c, st, v in pair_rows:
            w.writerow([s, c, st, (T0 + dt.timedelta(minutes=st)).strftime("%Y-%m-%d %H:%M"), "%.4f" % v])
    with open(os.path.join(OUT, "step-profiles.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["window", "interval_end", "minutes_after_midnight", "days", "measured_W", "primary_W", "baseline_W"])
        for (win, off) in prof["primary"]:
            vals = [prof[k][(win, off)][0] for k in ("measured", "primary", "baseline")]
            w.writerow([win, "%02d:%02d" % ((off // 60) % 24, off % 60), off, prof["primary"][(win, off)][1]]
                       + ["" if v is None else "%.1f" % v for v in vals])
    # baseline daily heat: check the values as written (4 decimals) against the stored summary, with an own rank correlation
    dl, hb, hs, st = base_days
    hb_w = [float("%.4f" % v) for v in hb]
    hb_a, hs_a = np.array(hb_w), np.array(hs)
    tot = hb_a.sum() / hs_a.sum()
    within = int(np.sum(np.abs(hb_a / hs_a - 1) <= fcmp.RULES["heat_day_tol"]))
    rk = lambda a: np.argsort(np.argsort(a)).astype(float)  # no ties in these 14 values (asserted)
    assert len(set(hb_w)) == 14 and len(set(hs)) == 14
    rho = float(np.corrcoef(rk(hb_a), rk(hs_a))[0, 1])
    assert len(dl) == 14 and abs(tot - st["P1_heat"]["total_ratio"]) < 1e-6, (tot, st["P1_heat"])
    assert within == round(st["P1_heat"]["day_fraction_within"] * 14) == 11, within
    assert abs(rho - st["S1_order"]["spearman"]) < 1e-12, (rho, st["S1_order"])
    print("baseline days: total ratio %.4f, %d of 14 within, Spearman %.4f (match eval-baseline.json)" % (tot, within, rho))
    with open(os.path.join(OUT, "baseline-days.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["day", "baseline_heat_kWh"])
        for x, v in zip(dl, hb_w):
            w.writerow([(T0 + dt.timedelta(days=x)).strftime("%Y-%m-%d"), "%.4f" % v])
    print("wrote", os.path.join(OUT, "p2-pairs.csv"), len(pair_rows), "rows;", os.path.join(OUT, "step-profiles.csv") + ";",
          os.path.join(OUT, "baseline-days.csv"))


if __name__ == "__main__":
    main()
