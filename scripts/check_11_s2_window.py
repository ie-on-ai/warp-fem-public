"""Campaign 11, post-hoc check: item S2 (setpoint steps) with the down-step window as the hashed protocol defines it.

results/11-protocol.md line 168-169: "across the 23:00 down-step, (23:00, 02:00] minus (20:00, 23:00]".
scripts/floor_compare.py line 165 (hashed with the protocol) computes win(s0 + 1380, s0 + 1620), i.e. (23:00, 03:00].
Its comment says (23-02h]. The up-step (line 164, (06:00, 09:00] minus (03:00, 06:00]) matches the protocol.

For every setting of the robustness rule and for the naive baseline, this recomputes S2a-S2d under the protocol's windows
and under the code's, from the stored model series (results/11/private/runs/pred-cmp-<setting>.npz) and the outcome
channels, through the hashed scripts' functions (imported, not edited). Rules as in floor_compare.RULES. The code-window
values are asserted equal to the stored eval files, so the two columns differ only by the window.
Writes results/11/s2-window-check.json (means over the 14 days only, no series).
    .venv/bin/python scripts/check_11_s2_window.py
"""
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import floor_compare as fcmp  # noqa: E402
import floor_data as fd  # noqa: E402
from site_fig_11 import baseline_series  # noqa: E402

D = fcmp.D
DOWN = {"protocol": (1380, 1560), "code": (1380, 1620)}  # later window (start, end] in minutes after the day's 00:00
STORED = os.path.join(fd.PRIV, "runs-json")


def steps(series, days, down_end):
    Qs = {int(s): float(q) for s, q in zip(series["t"], series["Q"].sum(axis=0))}

    def win(a, b):
        v = [Qs.get(s) for s in range(int(a) + 10, int(b) + 1, 10)]
        return float(np.mean(v)) if all(u is not None for u in v) else float("nan")
    up = [win(x * D + 360, x * D + 540) - win(x * D + 180, x * D + 360) for x in days]
    dn = [win(x * D + 1380, x * D + down_end) - win(x * D + 1200, x * D + 1380) for x in days]
    return float(np.mean(up)), float(np.mean(dn))


def items(m, s):
    lo, hi = fcmp.RULES["step_ratio"]
    (mu, md), (su, sd) = m, s
    return dict(model_up_W=mu, measured_up_W=su, model_down_W=md, measured_down_W=sd,
                S2a_up_sign=bool(np.sign(mu) == np.sign(su)), S2b_up_ratio=mu / su, S2b_ok=bool(lo <= mu / su <= hi),
                S2c_down_sign=bool(np.sign(md) == np.sign(sd)), S2d_down_ratio=md / sd, S2d_ok=bool(lo <= md / sd <= hi))


def main():
    inp = fd.load_inputs()
    meas = fcmp.measured_series("comp")
    days = list(range(*fcmp.PERIODS["comp"]["days"]))
    sets = json.load(open(os.path.join(fd.ROOT, "results", "11", "runs", "verdict.json")))["settings"]
    out = dict(note=__doc__.strip().split("\n")[0], protocol_lines="results/11-protocol.md:168-169",
               code_line="scripts/floor_compare.py:165", rule_step_ratio=list(fcmp.RULES["step_ratio"]), settings={})
    for name in sets + ["cal", "baseline"]:
        if name == "baseline":
            ser = baseline_series(inp)
            ev = json.load(open(os.path.join(STORED, "eval-baseline.json")))
        else:
            z = np.load(os.path.join(fcmp.PRUNS, "pred-cmp-%s.npz" % name))
            ser = dict(t=z["t"], Q=z["Q"], Tret=z["Tret"], qdown=z["qdown"])
            ev = json.load(open(os.path.join(STORED, "eval-cmp-%s.json" % name)))
        ms = fcmp.restrict(meas, ser["t"])
        row = {}
        for w, (_, end) in DOWN.items():
            row[w] = items(steps(ser, days, end), steps(ms, days, end))
        st = ev["items"]
        assert abs(row["code"]["S2d_down_ratio"] - st["S2d_down_ratio"]["ratio"]) < 1e-9, (name, row["code"], st["S2d_down_ratio"])
        assert abs(row["code"]["S2b_up_ratio"] - st["S2b_up_ratio"]["ratio"]) < 1e-9, name
        out["settings"][name] = row
        p, c = row["protocol"], row["code"]
        print("%-10s down model/measured W: protocol %7.1f / %7.1f ratio %.4f %s | code %7.1f / %7.1f ratio %.4f %s | up ratio %.4f %s"
              % (name, p["model_down_W"], p["measured_down_W"], p["S2d_down_ratio"], "ok" if p["S2d_ok"] and p["S2c_down_sign"] else "FAIL",
                 c["model_down_W"], c["measured_down_W"], c["S2d_down_ratio"], "ok" if c["S2d_ok"] and c["S2c_down_sign"] else "FAIL",
                 p["S2b_up_ratio"], "ok" if p["S2b_ok"] and p["S2a_up_sign"] else "FAIL"))
    rs = [out["settings"][n]["protocol"] for n in sets]
    out["protocol_window_all_settings"] = dict(
        S2c_all=all(r["S2c_down_sign"] for r in rs), S2d_all=all(r["S2d_ok"] for r in rs),
        S2d_ratio_range=[min(r["S2d_down_ratio"] for r in rs), max(r["S2d_down_ratio"] for r in rs)])
    print("protocol window, all %d settings:" % len(sets), out["protocol_window_all_settings"])
    json.dump(out, open(os.path.join(fd.ROOT, "results", "11", "s2-window-check.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
