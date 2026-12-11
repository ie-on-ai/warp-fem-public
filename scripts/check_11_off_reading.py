"""Campaign 11, post-hoc check: the measured calculated power while the living circuits carry no flow.

The outcome channels o5_UFH_livingC1..C3_calc_thP (W) read below zero at night, when the measured flow (an input) is zero
and the model and the naive baseline give 0 W. This reports, over the comparison period (days 28 to 41):
  - the 14-day mean of the measured living power (C1+C2+C3) for the end stamps 03:10-06:00 and 23:10-02:00, with the
    measured flow there;
  - per circuit, the intervals with zero measured flow, their mean reading and their sum in kWh, against the measured
    living heat of P1;
  - how much of the measured S2 steps (protocol windows) and of the P1 total comes from the zero-flow readings, by
    recomputing them with those readings set to 0 (an illustration, never a verdict: the protocol scores the data as given).
Reads the outcome channels through the hashed scripts' functions (imported, not edited).
Writes results/11/off-reading-check.json (means and sums only, no series).
    .venv/bin/python scripts/check_11_off_reading.py
"""
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import floor_compare as fcmp  # noqa: E402
import floor_data as fd  # noqa: E402

D = fcmp.D


def main():
    inp = fd.load_inputs()
    ms = fcmp.measured_series("comp")
    t = ms["t"]
    a, b = fcmp.PERIODS["comp"]["days"]
    days = list(range(a, b))
    it = np.array([fcmp.idx_of(inp["t_min"], int(s)) for s in t])
    flow = np.stack([inp["o5_UFH_livingC%d_VFR" % c][it] for c in (1, 2, 3)])
    assert np.array_equal(inp["t_min"][it], t)
    Q = ms["Q"]
    inper = (t > a * D) & (t <= b * D)
    idx = {int(s): i for i, s in enumerate(t)}

    def window_mean(arr, lo, hi):
        """14-day mean over the end stamps (lo, hi] minutes after each day's 00:00."""
        v = [arr[..., idx[x * D + o]] for x in days for o in range(lo + 10, hi + 1, 10)]
        return np.mean(v, axis=0)

    out = dict(note=__doc__.strip().split("\n")[0], period="comparison, days %d-%d (2019-01-04 to 2019-01-17)" % (a, b - 1))
    for name, (lo, hi) in {"03:10-06:00": (180, 360), "23:10-02:00": (1380, 1560)}.items():
        out["window " + name] = dict(measured_living_W=float(window_mean(Q.sum(axis=0), lo, hi)),
                                     measured_flow_per_circuit=[float(x) for x in window_mean(flow, lo, hi)],
                                     measured_W_per_circuit=[float(x) for x in window_mean(Q, lo, hi)])
    # zero-flow intervals over the period
    off = (flow <= 0.0) & inper[None, :]
    per = []
    for c in range(3):
        q = Q[c][off[c]]
        per.append(dict(circuit="C%d" % (c + 1), zero_flow_intervals=int(off[c].sum()), of_intervals=int(inper.sum()),
                        mean_reading_W=float(np.nanmean(q)), sum_kWh=float(np.nansum(q) * 600 / 3.6e6),
                        min_reading_W=float(np.nanmin(q)), max_reading_W=float(np.nanmax(q))))
    out["zero_flow"] = per
    heat = float(np.nansum(Q[:, inper]) * 600 / 3.6e6)
    zsum = sum(p["sum_kWh"] for p in per)
    out["measured_living_heat_kWh"] = heat
    out["zero_flow_sum_kWh"] = zsum
    # illustration: readings at zero flow set to 0
    Q0 = np.where(flow <= 0.0, 0.0, Q)
    heat0 = float(np.nansum(Q0[:, inper]) * 600 / 3.6e6)
    out["measured_living_heat_zero_flow_as_0_kWh"] = heat0
    ser0 = dict(t=t, Q=Q0, Tret=ms["Tret"], qdown=ms["qdown"])
    q_as = fcmp.quantities(inp, ms, "comp")
    q_0 = fcmp.quantities(inp, ser0, "comp")
    assert abs(sum(q_as["heat_day_kWh"]) - heat) < 1e-6
    chk = json.load(open(os.path.join(fd.ROOT, "results", "11", "s2-window-check.json")))["settings"]["primary"]["protocol"]

    def steps(series):
        Qs = {int(s): float(v) for s, v in zip(series["t"], series["Q"].sum(axis=0))}
        win = lambda lo, hi: np.mean([Qs[s] for s in range(int(lo) + 10, int(hi) + 1, 10)])
        up = np.mean([win(x * D + 360, x * D + 540) - win(x * D + 180, x * D + 360) for x in days])
        dn = np.mean([win(x * D + 1380, x * D + 1560) - win(x * D + 1200, x * D + 1380) for x in days])
        return float(up), float(dn)
    up_as, dn_as = steps(ms)
    assert abs(up_as - chk["measured_up_W"]) < 1e-6 and abs(dn_as - chk["measured_down_W"]) < 1e-6
    up_0, dn_0 = steps(ser0)
    out["S2_measured_as_given"] = dict(up_W=up_as, down_W=dn_as, model_up_W=chk["model_up_W"], model_down_W=chk["model_down_W"],
                                       ratio_up=chk["model_up_W"] / up_as, ratio_down=chk["model_down_W"] / dn_as)
    out["S2_measured_zero_flow_as_0"] = dict(up_W=up_0, down_W=dn_0, ratio_up=chk["model_up_W"] / up_0,
                                             ratio_down=chk["model_down_W"] / dn_0)
    ev = json.load(open(os.path.join(fd.PRIV, "runs-json", "eval-cmp-primary.json")))
    hm = float(sum(ev["model"]["heat_day_kWh"]))
    out["P1_total_ratio_as_given"] = hm / heat
    out["P1_total_ratio_zero_flow_as_0"] = hm / heat0
    dm = np.array(ev["model"]["heat_day_kWh"])
    for key, q in (("as_given", q_as), ("zero_flow_as_0", q_0)):
        hs = np.array(q["heat_day_kWh"])
        out["P1_days_within_" + key] = int(np.sum(np.abs(dm / hs - 1) <= fcmp.RULES["heat_day_tol"]))
    print(json.dumps(out, indent=1))
    json.dump(out, open(os.path.join(fd.ROOT, "results", "11", "off-reading-check.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
