"""Campaign 12: evaluation of the joint-variation runs against the outcome channels, and the analysis (post-hash only).

  .venv/bin/python scripts/joint12_eval.py selftest   synthetic outcomes (the primary model's own series), no outcome channel
  .venv/bin/python scripts/joint12_eval.py eval       evaluate every finished run (P, A000.., B000..) and the 20 one-at-a-time
                                                       settings of 11 with the same code; refuses unless results/12/protocol.sha256
                                                       matches results/12-protocol.md and the hashed scripts
  .venv/bin/python scripts/joint12_eval.py analyze    counts, margins, worst settings, main effects and interactions of design A
Items and rules are 11's (floor_compare.RULES, evaluate_items, quantities: imported, not edited), except S2c/S2d, whose later
window is the protocol's (23:00, 02:00], not floor_compare.py:165's (23:00, 03:00].  Every item is recomputed from the model series
and the outcome channels, not from stored summaries; stored summaries of 11 are used only as an assertion on the 21 one-at-a-time settings.
Per-setting aggregates go to results/12/runs/eval-<id>.json; nothing per day or per interval is written outside results/12/private/.
"""
import hashlib
import itertools
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import floor_compare as fcmp  # noqa: E402
import floor_data as fd  # noqa: E402
import joint12_design as jd  # noqa: E402

ROOT = fd.ROOT
D = fcmp.D
R = fcmp.RULES
PRIV12 = os.path.join(ROOT, "results", "12", "private", "runs")
RUNS12 = os.path.join(ROOT, "results", "12", "runs")
DOWN_END = 1560          # protocol: (23:00, 02:00]; minutes after the day's 00:00
SELFTEST = False


def gate():
    """Refuse unless the protocol hash and the hashes of the scripts in results/12/protocol.sha256 match the files."""
    hf = os.path.join(ROOT, "results", "12", "protocol.sha256")
    if not os.path.exists(hf):
        raise PermissionError("results/12/protocol.sha256 does not exist: the protocol is not hashed")
    lines = [l.split() for l in open(hf).read().strip().split("\n")]
    for l in lines:
        if len(l) == 2 and "/" in l[1]:
            if hashlib.sha256(open(os.path.join(ROOT, l[1]), "rb").read()).hexdigest() != l[0]:
                raise PermissionError("hash mismatch: " + l[1])
    if not any(l[-1] == "results/12-protocol.md" for l in lines if len(l) == 2):
        raise PermissionError("protocol line missing")


def down_step(series, days):
    Qs = {int(s): float(q) for s, q in zip(series["t"], series["Q"].sum(axis=0))}

    def win(a, b):
        v = [Qs.get(s) for s in range(int(a) + 10, int(b) + 1, 10)]
        return float(np.mean(v)) if all(u is not None for u in v) else float("nan")
    return [win(x * D + 1380, x * D + DOWN_END) - win(x * D + 1200, x * D + 1380) for x in days]


def quant(inp, ser, period="comp"):
    q = fcmp.quantities(inp, ser, period)
    days = q["days"]
    q["down_step_W"] = down_step(ser, days)       # the protocol's window, not floor_compare.py:165
    return q


def margins(items):
    p1, p2, s1 = items["P1_heat"], items["P2_return"], items["S1_order"]
    m = dict(
        P1_total=min(p1["total_ratio"] - R["heat_total"][0], R["heat_total"][1] - p1["total_ratio"]),
        P1_days=p1["day_fraction_within"] - R["heat_day_frac"],
        P2_p90=R["ret_p90"] - p2["p90_abs"], P2_median=R["ret_bias"] - abs(p2["median"]),
        S1_spearman=s1["spearman"] - R["spearman"],
        S2b_up=min(items["S2b_up_ratio"]["ratio"] - R["step_ratio"][0], R["step_ratio"][1] - items["S2b_up_ratio"]["ratio"]),
        S2d_down=min(items["S2d_down_ratio"]["ratio"] - R["step_ratio"][0], R["step_ratio"][1] - items["S2d_down_ratio"]["ratio"]))
    return {k: float(v) for k, v in m.items()}


def evaluate_one(inp, ser, qs):
    qm = quant(inp, ser)
    items = fcmp.evaluate_items(qm, qs)
    return items, margins(items)


def load_model(path):
    z = np.load(path)
    return dict(t=z["t"], Q=z["Q"], Tret=z["Tret"], qdown=z["qdown"])


def measured_q(inp, t_model, synthetic=None):
    ms = synthetic if synthetic is not None else fcmp.measured_series("comp")
    return quant(inp, fcmp.restrict(ms, t_model))


def slim(items):
    return json.loads(json.dumps(items, default=float))


def cmd_eval():
    gate()
    inp = fd.load_inputs()
    ids = [i for i in jd.all_settings() if os.path.exists(os.path.join(PRIV12, "pred-%s.npz" % i))]
    sets = {i: os.path.join(PRIV12, "pred-%s.npz" % i) for i in ids}
    for name in fcmp.VARIANTS:
        sets["oat-" + name] = os.path.join(fcmp.PRUNS, "pred-cmp-%s.npz" % name)
    sets["oat-primary"] = os.path.join(fcmp.PRUNS, "pred-cmp-primary.npz")
    t_ref = load_model(sets["P"])["t"]
    qs = measured_q(inp, t_ref)
    os.makedirs(RUNS12, exist_ok=True)
    stored = os.path.join(fd.PRIV, "runs-json")
    s2w = json.load(open(os.path.join(ROOT, "results", "11", "s2-window-check.json")))["settings"]
    for sid, path in sets.items():
        ser = load_model(path)
        assert np.array_equal(ser["t"], t_ref), sid
        items, mg = evaluate_one(inp, ser, qs)
        if sid.startswith("oat-"):      # assertion against 11's stored evaluation (everything except the S2 down window)
            e = json.load(open(os.path.join(stored, "eval-cmp-%s.json" % sid[4:])))["items"]
            assert abs(e["P1_heat"]["total_ratio"] - items["P1_heat"]["total_ratio"]) < 1e-9, sid
            assert abs(e["P2_return"]["median"] - items["P2_return"]["median"]) < 1e-9, sid
            assert abs(e["P2_return"]["p90_abs"] - items["P2_return"]["p90_abs"]) < 1e-9, sid
            assert abs(e["S1_order"]["spearman"] - items["S1_order"]["spearman"]) < 1e-9, sid
            assert abs(e["S2b_up_ratio"]["ratio"] - items["S2b_up_ratio"]["ratio"]) < 1e-9, sid
            w = s2w[sid[4:]]["protocol"]
            assert items["S2c_down_sign"]["ok"] == w["S2c_down_sign"], sid
            assert abs(items["S2d_down_ratio"]["ratio"] - w["S2d_down_ratio"]) < 1e-9, sid
            assert abs(items["S2c_down_sign"]["model_mean_W"] - w["model_down_W"]) < 1e-9, sid
            assert abs(items["S2c_down_sign"]["measured_mean_W"] - w["measured_down_W"]) < 1e-9, sid
        out = dict(id=sid, items=slim(items), margins=mg, ok={k: v["ok"] for k, v in items.items()})
        json.dump(out, open(os.path.join(RUNS12, "eval-%s.json" % sid), "w"), indent=1)
    print("done eval", len(sets), "settings;", len(ids), "joint runs")


def cmd_selftest():
    """Synthetic outcomes: the primary model's own series (heat x1.0 / x1.3, return +0.7 K); no outcome channel is read."""
    fc_inp = fd.load_inputs()
    ser = load_model(os.path.join(fcmp.PRUNS, "pred-cmp-primary.npz"))
    syn = dict(t=ser["t"], Q=ser["Q"].copy(), Tret=ser["Tret"].copy(), qdown=ser["qdown"].copy())
    qs = quant(fc_inp, syn)
    items, mg = evaluate_one(fc_inp, ser, qs)
    ok = {k: v["ok"] for k, v in items.items()}
    assert all(ok.values()), ok
    assert abs(mg["P1_total"] - 0.15) < 1e-9 and abs(mg["S1_spearman"] - 0.20) < 1e-9 and abs(mg["P2_median"] - 0.5) < 1e-9, mg
    assert abs(items["S2d_down_ratio"]["ratio"] - 1.0) < 1e-12
    bad = dict(syn, Q=syn["Q"] * 1.3, Tret=syn["Tret"] + 0.7)
    items2, mg2 = evaluate_one(fc_inp, ser, quant(fc_inp, bad))
    assert items2["P1_heat"]["ok"] is False and items2["P2_return"]["ok"] is False, items2
    assert mg2["P1_total"] < 0 and mg2["P2_median"] < 0
    # contrasts: a pure two-factor interaction is recovered
    x = np.array(list(itertools.product([-1, 1], repeat=6)))
    y = 3.0 + 2.0 * x[:, 0] + 0.5 * x[:, 1] * x[:, 4]
    me, ia = contrasts(x, y)
    assert abs(me[0] - 4.0) < 1e-12 and abs(ia[(1, 4)] - 1.0) < 1e-12 and abs(ia[(0, 1)]) < 1e-12 and abs(me[3]) < 1e-12
    # design-A index mapping
    a = jd.design_A()
    assert a["A000"]["coords"] == {n: 0 for n in jd.FACTORS_A} and a["A063"]["coords"] == {n: 1 for n in jd.FACTORS_A}
    print("done selftest: items, margins, window and contrasts behave")


def contrasts(x, y):
    """x (64, 6) in -1/+1, y (64,). Main effect i = mean(y | x_i = +1) - mean(y | x_i = -1); interaction ij = mean(y | x_i x_j = +1) - mean(y | x_i x_j = -1)."""
    me = [float(y[x[:, i] > 0].mean() - y[x[:, i] < 0].mean()) for i in range(x.shape[1])]
    ia = {}
    for i, j in itertools.combinations(range(x.shape[1]), 2):
        s = x[:, i] * x[:, j]
        ia[(i, j)] = float(y[s > 0].mean() - y[s < 0].mean())
    return me, ia


def cmd_analyze():
    gate()
    S = jd.all_settings()
    ev = {}
    for sid in list(S) + ["oat-primary"] + ["oat-" + n for n in fcmp.VARIANTS]:
        f = os.path.join(RUNS12, "eval-%s.json" % sid)
        if os.path.exists(f):
            ev[sid] = json.load(open(f))
    joint = [s for s in ev if not s.startswith("oat-")]
    oat = [s for s in ev if s.startswith("oat-")]
    ITEMS = ["P1_heat", "P2_return", "S1_order", "S2a_up_sign", "S2b_up_ratio", "S2c_down_sign", "S2d_down_ratio", "P3_flux"]
    out = dict(n_joint=len(joint), n_A=sum(s.startswith("A") for s in joint), n_B=sum(s.startswith("B") for s in joint),
               note="post-hoc, not blind to 11's outcomes; nothing here changes 11's verdict of record", items={}, margins={}, effects={})
    for it in ITEMS:
        holds = {s: ev[s]["ok"][it] for s in joint}
        row = dict(holds=int(sum(1 for v in holds.values() if v)), of=len(holds),
                   holds_A=int(sum(1 for s, v in holds.items() if s.startswith("A") and v)), holds_B=int(sum(1 for s, v in holds.items() if s.startswith("B") and v)),
                   primary=holds.get("P"), survives=bool(all(holds.values())),
                   failing_ids=[s for s, v in holds.items() if not v][:200],
                   oat_holds=int(sum(1 for s in oat if ev[s]["ok"][it])), oat_of=len(oat))
        out["items"][it] = row
    mk = list(ev[joint[0]]["margins"])
    for k in mk:
        v = {s: ev[s]["margins"][k] for s in joint}
        vo = {s: ev[s]["margins"][k] for s in oat}
        arr = np.array(list(v.values()))
        worst = min(v, key=v.get)
        out["margins"][k] = dict(min=float(arr.min()), p10=float(np.percentile(arr, 10)), median=float(np.median(arr)), p90=float(np.percentile(arr, 90)), max=float(arr.max()),
                                 primary=v.get("P"), worst_setting=worst, worst_value=float(v[worst]),
                                 oat_min=float(min(vo.values())), oat_max=float(max(vo.values())), oat_worst=min(vo, key=vo.get),
                                 A_min=float(min(x for s, x in v.items() if s.startswith("A"))), B_min=float(min(x for s, x in v.items() if s.startswith("B"))))
        aid = ["A%03d" % i for i in range(64)]
        if all(a in ev for a in aid):
            x = np.array([[1 if jd.design_A()[a]["coords"][n] else -1 for n in jd.FACTORS_A] for a in aid])
            y = np.array([ev[a]["margins"][k] for a in aid])
            me, ia = contrasts(x, y)
            out["effects"][k] = dict(main={n: me[i] for i, n in enumerate(jd.FACTORS_A)},
                                     interaction={"%s x %s" % (jd.FACTORS_A[i], jd.FACTORS_A[j]): v for (i, j), v in ia.items()})
    json.dump(out, open(os.path.join(ROOT, "results", "12", "summary.json"), "w"), indent=1)
    for it, r in out["items"].items():
        print("%-15s holds %3d of %3d (A %2d, B %2d) primary %s survives %s | oat %d of %d" % (it, r["holds"], r["of"], r["holds_A"], r["holds_B"], r["primary"], r["survives"], r["oat_holds"], r["oat_of"]))
    for k, m in out["margins"].items():
        print("%-12s min %+.4f median %+.4f max %+.4f primary %+.4f worst %s | oat min %+.4f max %+.4f" % (k, m["min"], m["median"], m["max"], m["primary"], m["worst_setting"], m["oat_min"], m["oat_max"]))


if __name__ == "__main__":
    m = sys.argv[1]
    if m == "selftest":
        cmd_selftest()
    elif m == "eval":
        cmd_eval()
    elif m == "analyze":
        cmd_analyze()
    else:
        raise SystemExit("modes: selftest | eval | analyze")
