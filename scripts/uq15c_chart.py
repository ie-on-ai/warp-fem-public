"""Campaign 15 part C: the one chart, viz/15C-intervals.png (model interval against measured interval, per headline quantity).

Needs matplotlib, which the warp-fem venv does not have: run with a Python that has it
  python scripts/uq15c_chart.py [summary.json] [out.png]
Reads only results/15C/summary.json (aggregates: no per-day or per-interval value). One panel per quantity, each with its own linear axis (units in the
title): model interval at k = 1 (light bar), k = 0.5 (dark bar), k = 2 (thin line), nominal (diamond), the extremes of the actual runs (black triangles);
measured interval at k = 1 (red bar). Titles carry the verdict, k* and U_m*. The 14 daily heats are summarised in the last panel as verdict counts and k* range.
"""
import json
import math
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
ROOT = _REPO
SRC = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "results/15C/summary.json"
OUT = Path(sys.argv[2]) if len(sys.argv) > 2 else ROOT / "viz/15C-intervals.png"
VCOL = {"inconsistent": "#b2182b", "consistent": "#1b7837", "not decidable under the protocol": "#8c6d00"}
LAB = {"P1_total": "P1 total delivered heat, kWh", "Tret_mean": "mean return temperature, C", "flux_mean": "P3 mean downward flux, W/m2",
       "S2_up": "S2 up-step change of living power, W", "S2_down": "S2 down-step change of living power, W"}


def main():
    s = json.load(open(SRC))
    fig, axs = plt.subplots(6, 1, figsize=(8.6, 9.6))
    for ax, q in zip(axs[:5], list(LAB)):
        h = s["headline"][q]
        col = VCOL[h["verdict"]]
        for iv, hh, a in ((h["model_k1"], 0.34, 0.35), (h["model_k05"], 0.17, 0.9)):
            ax.add_patch(plt.Rectangle((iv[0], -hh / 2), iv[1] - iv[0], hh, color=col, alpha=a, lw=0, zorder=2))
        ax.plot(h["model_k2"], [0, 0], color=col, lw=1.0, alpha=0.8, zorder=1)
        ax.plot([h["q0"]], [0], marker="D", color="black", ms=4, zorder=4)
        if h.get("observed"):
            ax.plot(h["observed"], [-0.3, -0.3], ls="none", marker="^", color="black", ms=4, zorder=5)
        m = h["measured_k1"]
        ax.add_patch(plt.Rectangle((m[0], 0.3), m[1] - m[0], 0.16, color="#d73027", lw=0, zorder=5))
        lo = min(h["model_k2"][0], m[0], h["observed"][0] if h.get("observed") else 1e300)
        hi = max(h["model_k2"][1], m[1], h["observed"][1] if h.get("observed") else -1e300)
        pad = 0.06 * (hi - lo)
        ax.set_xlim(lo - pad, hi + pad)
        ax.set_ylim(-0.5, 0.6)
        ax.set_yticks([])
        ks = "inf" if (h["k_star"] == "inf" or (isinstance(h["k_star"], float) and math.isinf(h["k_star"]))) else f"{float(h['k_star']):.3g}"
        ax.set_title(f"{LAB[q]}: {h['verdict'].replace(' under the protocol', '')}, k* {ks}, U_m* {float(h['U_m_star']):.3g}", fontsize=8.5, loc="left", color=col)
        ax.tick_params(labelsize=7.5)
        for sp in ("top", "right", "left"):
            ax.spines[sp].set_visible(False)
    ax = axs[5]
    d = s["daily"]
    ax.axis("off")
    ks = d["k_star_range"]
    ax.text(0, 0.7, f"14 daily heats (kWh per day): verdicts {d['verdict_counts']}; k* from {float(ks[0]):.3g} to {float(ks[1]):.3g}; "
                    f"largest U_m* {float(d['U_m_star_max']):.3g} kWh; {d['runs_reach']} of 14 reached by an actual run (per-day values stay in the private folder).", fontsize=8, wrap=True, va="top")
    ax.text(0, 0.1, "Bars: model interval at k = 1 (light), k = 0.5 (dark), k = 2 (line), nominal (diamond), actual-run extremes (triangles); red bar: measured interval at k = 1.\n"
                    "Each panel has its own linear axis. Interval = linear and one-sided corner, widened to the runs, plus numerical uncertainty. Model form is not propagated.", fontsize=7.5, va="bottom")
    fig.tight_layout()
    fig.savefig(OUT, dpi=140)
    print("chart written", OUT)


if __name__ == "__main__":
    main()
