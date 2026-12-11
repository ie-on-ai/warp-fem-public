"""Campaign 11 design check (model only, CHECK period, input channels only): spread of the model across the assumed-input settings
against each verdict item's band. An item whose spread already exceeds its band cannot "agree" under the robustness rule.
usage: floor_design.py <out.json>   (needs results/11/private/runs/pred-dc-primary.npz and pred-dc-<variant>.npz)"""
import json, os, sys
import numpy as np
from scipy.stats import spearmanr
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import floor_data as fd, floor_compare as cmp

if __name__ == "__main__":
    inp = fd.load_inputs()
    R = cmp.RULES
    names = ["primary"] + list(cmp.VARIANTS)
    Q = {n: cmp.load_pred("dc-" + n, "check", inp) for n in names}
    P = Q["primary"]
    ratio_tot = {n: sum(Q[n]["heat_day_kWh"]) / sum(P["heat_day_kWh"]) for n in names}
    H = np.array([Q[n]["heat_day_kWh"] for n in names])
    day_spread = H.max(axis=0) / H.min(axis=0)
    lo, hi = R["heat_total"]
    out = {}
    out["P1_total_ratio_to_primary"] = {n: round(ratio_tot[n], 4) for n in names}
    spread = max(ratio_tot.values()) / min(ratio_tot.values())
    out["P1_total"] = dict(spread_max_over_min=spread, band_factor=hi / lo, can_agree=bool(spread <= hi / lo))
    bf = (1 + R["heat_day_tol"]) / (1 - R["heat_day_tol"])
    out["P1_days"] = dict(day_spread=[round(float(x), 4) for x in day_spread], band_factor=bf,
                          days_within=int((day_spread <= bf).sum()), n_days=len(day_spread),
                          can_agree=bool((day_spread <= bf).mean() >= R["heat_day_frac"]))
    # P2: pooled return temperature on the steady-flow intervals of the check period
    med, p90 = {}, {}
    pooled = {}
    for n in names:
        ds = []
        for c in ("C1", "C2", "C3"):
            ds.append(np.array(Q[n]["ret"][c]["T"]))
        pooled[n] = np.concatenate(ds)
    for n in names:
        med[n] = float(np.median(pooled[n]))
        p90[n] = float(np.percentile(np.abs(pooled[n] - pooled["primary"]), 90))
    out["P2_median_K"] = {n: round(med[n] - med["primary"], 4) for n in names}
    sp = max(med.values()) - min(med.values())
    out["P2"] = dict(median_spread_K=sp, allowed_K=2 * R["ret_bias"], p90_abs_shift_max_K=max(p90.values()), p90_band_K=R["ret_p90"],
                     n_pairs_check=int(len(pooled["primary"])),
                     can_agree=bool(sp <= 2 * R["ret_bias"] and max(p90.values()) <= R["ret_p90"]))
    # S1
    rho = {n: float(spearmanr(Q[n]["heat_day_kWh"], P["heat_day_kWh"]).statistic) for n in names if n != "primary"}
    out["S1"] = dict(min_spearman_to_primary=min(rho.values()), band=R["spearman"], worst=min(rho, key=rho.get),
                     can_agree=bool(min(rho.values()) >= R["spearman"]), per_setting={k: round(v, 3) for k, v in rho.items()})
    # S2
    for nm, key in (("up", "up_step_W"), ("down", "down_step_W")):
        m = {n: float(np.nanmean(Q[n][key])) for n in names}
        signs = {int(np.sign(v)) for v in m.values()}
        rat = [m[n] / m["primary"] for n in names]
        lo2, hi2 = R["step_ratio"]
        out["S2_" + nm] = dict(mean_W={n: round(m[n], 2) for n in names}, sign_consistent=bool(len(signs) == 1),
                               ratio_spread=max(rat) / min(rat), band_factor=hi2 / lo2,
                               can_agree=bool(len(signs) == 1 and max(rat) / min(rat) <= hi2 / lo2))
    # P3 (secondary)
    fm = {n: float(np.nanmean(Q[n]["flux_day"])) for n in names}
    rf = {n: float(spearmanr(Q[n]["flux_day"], P["flux_day"]).statistic) for n in names if n != "primary"}
    out["P3_secondary"] = dict(mean_flux_Wm2={n: round(fm[n], 3) for n in names}, spread=max(fm.values()) - min(fm.values()),
                               allowed=2 * R["flux_mean_tol"], min_spearman_to_primary=min(rf.values()))
    # headroom: where the PRIMARY must lie for the item to be able to agree at every setting (a necessary condition)
    ratios = list(ratio_tot.values())
    out["P1_total"]["primary_over_measured_window"] = [lo / min(ratios), hi / max(ratios)]
    offs = [med[n] - med["primary"] for n in names]
    out["P2"]["primary_minus_measured_median_window_K"] = [-R["ret_bias"] - min(offs), R["ret_bias"] - max(offs)]
    for nm in ("up", "down"):
        m = {n: float(np.nanmean(Q[n]["up_step_W" if nm == "up" else "down_step_W"])) for n in names}
        rr = [m[n] / m["primary"] for n in names]
        out["S2_" + nm]["primary_over_measured_window"] = [R["step_ratio"][0] / min(rr), R["step_ratio"][1] / max(rr)]
    json.dump(out, open(sys.argv[1], "w"), indent=1)
    print("done design", {k: v.get("can_agree") for k, v in out.items() if isinstance(v, dict) and "can_agree" in v})
