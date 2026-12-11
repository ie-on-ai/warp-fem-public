"""Plot data for the site guide on campaign 11 (IEA EBC Annex 71 Twin House O5, Kersken and Strachan, Fordatis /161.2,
CC BY-SA 4.0). Reads the git-ignored evaluation files and writes the plot data back into the git-ignored folder:
nothing derived from the measured data leaves results/11/private/. Run from warp-fem/: python3 -I viz/site/annex71/derive.py"""
import json, datetime as dt
P = "results/11/private/"
SETTINGS = "Rtop-lo Rtop-hi Rbot-lo zc-hi Rp-lo Rp-hi L-hi lev-lo lev-hi lamscr-lo lamscr-hi cell-lo cell-hi room-lo room-hi delay fscale-lo fscale-hi dTsup-lo dTsup-hi".split()
ev = {s: json.load(open(f"{P}runs-json/eval-cmp-{s}.json")) for s in ["primary"] + SETTINGS}
e = ev["primary"]
day0 = dt.date(2018, 12, 7)  # protocol sec. 3: day d is (d x 1440, (d+1) x 1440] minutes after 2018-12-07 00:00; comparison = days 28..41
days = [(day0 + dt.timedelta(days=28 + i)).isoformat() for i in range(14)]
assert days[0] == "2019-01-04" and days[-1] == "2019-01-17"
flux_set = {s: ev[s]["model"]["flux_day"] for s in SETTINGS}
out = {
  "source": "results/11/private/runs-json/eval-cmp-*.json (per-day series), results/11/s2-window-check.json (steps, protocol window)",
  "days": days,
  "heat_measured_kWh": e["measured"]["heat_day_kWh"], "heat_model_kWh": e["model"]["heat_day_kWh"],
  "flux_measured": e["measured"]["flux_day"], "flux_model": e["model"]["flux_day"], "flux_valid": e["measured"]["flux_day_valid"],
  "flux_model_max": [max(flux_set[s][i] for s in SETTINGS) for i in range(14)],
  "p2": {s: {"median": ev[s]["items"]["P2_return"]["median"], "p90": ev[s]["items"]["P2_return"]["p90_abs"]} for s in ev},
  "p3_primary": e["items"]["P3_flux"],
  "steps_protocol": {k: json.load(open("results/11/s2-window-check.json"))["settings"][k]["protocol"] for k in ("primary", "baseline")},
}
out["flux_model_min"] = [min(flux_set[s][i] for s in SETTINGS) for i in range(14)]
assert all(out["flux_valid"])
tot = sum(out["heat_model_kWh"]) / sum(out["heat_measured_kWh"])
assert abs(tot - e["items"]["P1_heat"]["total_ratio"]) < 1e-12
json.dump(out, open(P + "site-fig/plot-data.json", "w"), indent=1)
print("total ratio", round(tot, 4), "| p2 primary", out["p2"]["primary"], "| flux mean meas/model",
      round(sum(out["flux_measured"]) / 14, 3), round(sum(out["flux_model"]) / 14, 3))
