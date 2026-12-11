"""Campaign 15 part C: the 19 quantities, from a model series (11's run_model output) and from the measured channels.

Quantities (11's definitions, comparison period 2019-01-04 to 2019-01-18, level-3 model, uncalibrated):
  P1_total   total delivered heat of the three living circuits over the 14 days, kWh
  heat_d00..heat_d13   the 14 daily heats, kWh (day d = stamps in (d*1440, (d+1)*1440] minutes after 2018-12-07 00:00)
  Tret_mean  mean return temperature over the 1554 steady-flow pairs of 11 (pooled C1..C3), C; model and measurement at the same stamps
  flux_mean  mean over the 14 days of the daily mean downward heat flux at the cellar ceiling (11's P3 quantity), W/m2
  S2_up      mean over the days of the change of the living power across the 06:00 up-step, (06:00, 09:00] minus (03:00, 06:00], W
  S2_down    the same across the 23:00 down-step with the PROTOCOL window (23:00, 02:00] minus (20:00, 23:00], W
S2_down uses the protocol's window as campaign 12 did, not floor_compare.py:165's (23:00, 03:00], which 11's report records as a deviation.
The per-day and per-interval series stay in results/15C/private/.

Measured intervals (R1; protocol sec. 5): data scenarios for the heat channel's off-reading (as given; zero-flow readings set to 0; the
mean zero-flow reading removed from every reading), their hull, widened by the stated temperature accuracies, and an R4 flow-gain part that
scales with k. Tret and flux have their stated sensor accuracies only.
"""
from __future__ import annotations

import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import floor_compare as fcmp  # noqa: E402
import floor_core as fc  # noqa: E402
import floor_data as fd  # noqa: E402

D = fcmp.D
PERIOD = "comp"
DOWN_END = 1560                      # (23:00, 02:00] in minutes after the day's 00:00 (protocol window)
NDAYS = 14
QNAMES = ["P1_total"] + [f"heat_d{i:02d}" for i in range(NDAYS)] + ["Tret_mean", "flux_mean", "S2_up", "S2_down"]
T_OFFSET = 0.115                     # K, sensor 0.015 + acquisition 0.1 (Channel List), per PT100
FLUX_REL, FLUX_ABS = 0.05, 0.38      # Channel List: "0.05" read as 5 % of the reading (assumed), 0.38 W/m2
GAIN4 = 0.05                         # R4: flow-gain half-width of the measured heat (11's hashed +-5 %), scales with k
MDC = fc.RHO_C_WATER / 3.6e6         # W/K per l/h (11's constant)


def down_step(series, days):
    Qs = {int(s): float(q) for s, q in zip(series["t"], series["Q"].sum(axis=0))}

    def win(a, b):
        v = [Qs.get(s) for s in range(int(a) + 10, int(b) + 1, 10)]
        return float(np.mean(v)) if all(u is not None for u in v) else float("nan")
    return [win(x * D + 1380, x * D + DOWN_END) - win(x * D + 1200, x * D + 1380) for x in days]


def quantities_from_series(inp, ser):
    """ser: dict(t, Q (3,n) W, Tret (3,n), qdown (n)) on the model's stamps (11's run_model output)."""
    q = fcmp.quantities(inp, ser, PERIOD)
    heat = [float(h) for h in q["heat_day_kWh"]]
    assert len(heat) == NDAYS
    Tr = np.concatenate([np.array(q["ret"][c]["T"], float) for c in ("C1", "C2", "C3")])
    out = {"P1_total": float(sum(heat))}
    out.update({f"heat_d{i:02d}": heat[i] for i in range(NDAYS)})
    out["Tret_mean"] = float(np.nanmean(Tr))
    out["flux_mean"] = float(np.nanmean(q["flux_day"]))
    out["S2_up"] = float(np.nanmean(q["up_step_W"]))
    out["S2_down"] = float(np.nanmean(down_step(ser, q["days"])))
    return out, dict(n_pairs=int(len(Tr)), ret=q["ret"])


def model_quantities(inp, r):
    out, extra = quantities_from_series(inp, dict(t=r["t"], Q=r["Q"], Tret=r["Tret"], qdown=r["qdown"]))
    return out


# ------------------------------------------------------------------------------------------------ measured side
def _stamps(inp):
    t = inp["t_min"]
    i0 = fcmp.idx_of(t, fcmp.RUN_START)
    i1 = fcmp.idx_of(t, fcmp.RUN_END[PERIOD])
    return t[i0 + 1:i1 + 1], i0, i1


def measured_intervals(inp=None):
    """Measured values and their reading-uncertainty intervals for the 19 quantities (outcome channels: refused before 11's hash).
    Returns dict(q -> dict(value, hull_lo, hull_hi, r1, h4, scen)) and a private detail dict (per-day, per-scenario)."""
    inp = inp or fd.load_inputs()
    ms = fcmp.measured_series(PERIOD)
    stamps, i0, i1 = _stamps(inp)
    ser = fcmp.restrict(ms, stamps)
    t = inp["t_min"]
    flow = np.stack([inp["o5_UFH_livingC%d_VFR" % c][i0 + 1:i1 + 1] for c in (1, 2, 3)])
    a, b = fcmp.PERIODS[PERIOD]["days"]
    inper = (stamps > a * D) & (stamps <= b * D)
    # off-reading scenarios of the heat channel
    off = (flow <= 0.0) & inper[None, :]
    o_c = np.array([np.nanmean(ser["Q"][c][off[c]]) for c in range(3)])          # mean zero-flow reading per circuit, W
    scen = {}
    scen["as_given"] = ser
    scen["zero_flow_as_0"] = dict(ser, Q=np.where(flow <= 0.0, 0.0, ser["Q"]))
    scen["offset_removed"] = dict(ser, Q=ser["Q"] - o_c[:, None])
    qs = {}
    for name, s in scen.items():
        qq, ex = quantities_from_series(inp, s)
        qs[name] = qq
    heat_names = ["P1_total"] + [f"heat_d{i:02d}" for i in range(NDAYS)] + ["S2_up", "S2_down"]
    # fixed temperature-offset part of the heat quantities: 2 PT100 (supply, return), each T_OFFSET, times the measured flow x rho c
    mdc = flow * MDC                                                              # W/K per circuit and stamp
    days = np.arange(a, b)
    dk = (stamps - 1) // D
    per_day_kWh_per_K = np.array([float(mdc[:, inper & (dk == d)].sum() * 600.0 / 3.6e6) for d in days])
    tot_kWh_per_K = float(per_day_kWh_per_K.sum())
    idx = {int(s): i for i, s in enumerate(stamps)}
    msum = mdc.sum(axis=0)

    def win(lo, hi):
        return np.mean([[msum[idx[x * D + o]] for o in range(lo + 10, hi + 1, 10)] for x in days], axis=1)   # per day
    up_flow = float(np.mean(win(360, 540) - win(180, 360)))
    dn_flow = float(np.mean(win(1380, DOWN_END) - win(1200, 1380)))
    dTfix = 2 * T_OFFSET
    r1 = {"P1_total": dTfix * tot_kWh_per_K}
    for i in range(NDAYS):
        r1[f"heat_d{i:02d}"] = dTfix * per_day_kWh_per_K[i]
    r1["S2_up"] = dTfix * abs(up_flow)
    r1["S2_down"] = dTfix * abs(dn_flow)
    out = {}
    for q in heat_names:
        vals = [qs[s][q] for s in qs]
        v = qs["as_given"][q]
        lo, hi = min(vals), max(vals)
        out[q] = dict(value=v, hull_lo=lo, hull_hi=hi, r1=r1[q], h4=GAIN4 * max(abs(lo), abs(hi)),
                      scenarios={s: qs[s][q] for s in qs})
    # return temperature: pooled mean at the same stamps (R1: one PT100)
    qq, ex = quantities_from_series(inp, scen["as_given"])
    out["Tret_mean"] = dict(value=qq["Tret_mean"], hull_lo=qq["Tret_mean"], hull_hi=qq["Tret_mean"], r1=T_OFFSET, h4=0.0, n_pairs=ex["n_pairs"])
    fl = qq["flux_mean"]
    out["flux_mean"] = dict(value=fl, hull_lo=fl, hull_hi=fl, r1=FLUX_REL * abs(fl) + FLUX_ABS, h4=0.0)
    detail = dict(zero_flow_mean_reading_W=[float(x) for x in o_c], zero_flow_intervals=[int(off[c].sum()) for c in range(3)],
                  kWh_per_K_total=tot_kWh_per_K, up_flow_W_per_K=up_flow, down_flow_W_per_K=dn_flow,
                  zero_flow_sum_kWh=float(sum(np.nansum(ser["Q"][c][off[c]]) for c in range(3)) * 600 / 3.6e6),
                  heat_scenarios={s: qs[s]["P1_total"] for s in qs})
    return out, detail


def measured_interval_at(m, k):
    """m: one entry of measured_intervals. The interval at factor k: hull widened by the stated R1 part (fixed) and k times the R4 flow-gain part."""
    return (m["hull_lo"] - m["r1"] - k * m["h4"], m["hull_hi"] + m["r1"] + k * m["h4"])


# relative or absolute numerical uncertainty of the model, from 11's own convergence studies (results/11/runs/ladder.json)
def numerical_u(q0: dict) -> dict:
    lad = json.load(open(os.path.join(fd.ROOT, "results", "11", "runs", "ladder.json")))

    def err(study, key, idx):
        a = lad[study][key]
        return abs(a["richardson"] - a["values"][idx])
    # at 11's primary (level 3, N = 64, dt = 2.5 min): mesh level 3 (index 2), water cells N = 64 (index 3), time step 2.5 min (index 2)
    heat_rel = (err("mesh", "heat", 2) + err("cells", "heat", 3) + err("dt", "heat", 2)) / lad["mesh"]["heat"]["values"][2]
    T_abs = err("mesh", "Tret", 2) + err("cells", "Tret", 3) + err("dt", "Tret", 2)
    F_abs = err("mesh", "qdown", 2) + err("cells", "qdown", 3) + err("dt", "qdown", 2)
    u = {}
    for q, v in q0.items():
        if q in ("Tret_mean",):
            u[q] = T_abs
        elif q == "flux_mean":
            u[q] = F_abs
        else:
            u[q] = heat_rel * abs(v)
    return u, dict(heat_rel=heat_rel, T_abs=T_abs, F_abs=F_abs)
