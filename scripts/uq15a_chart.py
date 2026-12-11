"""Campaign 15A: the one chart, viz/15A-intervals.png (05, VE-P: model interval against the measured value per step).

Needs matplotlib, which the warp-fem venv does not have (nothing is installed): run with a Python that has it,
  python scripts/uq15a_chart.py   (after `uq15a_analyze.py report`)
Per step: model interval at k = 1 (light bar), k = 0.5 (dark bar), k = 2 (thin line), nominal (diamond), minimum and maximum over all
runs (black triangles), measured value with its reading uncertainty (red), 07's nonlinear plate at the extreme corners of steps 2 and 3
(crosses; no verdict), k* and the verdict beside each row. Axis: W in mm, + = crying face with carrier 1 on top; scale stated.
"""
import json
import os
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
R = _REPO
VCOL = {"inconsistent": "#b2182b", "consistent": "#1b7837", "not decidable under the protocol": "#8c6d00"}


def main():
    d = json.load(open(Path(os.environ.get("UQ15A_R", R / "results/15A")) / "uq-15A.json"))
    names = {"step1": "step 1\nafter PI 2 cure", "step2": "step 2\nafter moulding", "step3": "step 3\nafter grinding"}
    fig, ax = plt.subplots(figsize=(11, 4.6))
    for i, q in enumerate(("step1", "step2", "step3")):
        y = 2 - i
        e = d["quantities"][q]; v = e["verdict"]; col = VCOL[v["verdict"]]
        ax.plot(v["model_k2"], [y, y], color=col, lw=1.0, alpha=0.7, zorder=1)
        for iv, h, a in ((v["model_k1"], 0.30, 0.35), (v["model_k05"], 0.15, 0.9)):
            ax.add_patch(plt.Rectangle((iv[0], y - h / 2), iv[1] - iv[0], h, color=col, alpha=a, lw=0, zorder=2))
        ax.plot([e["q0"]], [y], marker="D", color="black", ms=4, zorder=4)
        ax.plot(e["observed"], [y - 0.2, y - 0.2], ls="none", marker="^", color="black", ms=5, zorder=5)
        m = v["measured"]
        ax.plot(m, [y + 0.28] * 2, color="#d73027", lw=3.5, solid_capstyle="butt", zorder=5)
        ax.plot([sum(m) / 2], [y + 0.28], marker="|", color="#d73027", ms=10, zorder=5)
        for tag, r in d.get("nonlinear_corners", {}).items():
            if q in ("step2", "step3") and tag.startswith(f"15A-nl-{q}"):
                ax.plot([r[q]], [y + 0.12], marker="x", color="#444444", ms=7, zorder=6)
        ks = "inf" if v["k_star"] == float("inf") else f"{v['k_star']:.3g}"
        ax.text(1.01, y, f"{v['verdict'].replace(' under the protocol', '')}\nk* {ks}   U_m* {v['U_m_star']:.3g} mm\nrun in the measured interval: {'yes' if e['runs_reach']['run_inside_interval'] else 'no'}\nruns bracket it: {'yes' if e['runs_reach']['bracketed'] else 'no'}",
                transform=ax.get_yaxis_transform(), va="center", fontsize=7, color=col)
    ax.set_yticks([2, 1, 0]); ax.set_yticklabels([names[q] for q in ("step1", "step2", "step3")], fontsize=8)
    ax.set_ylim(-0.6, 2.6); ax.grid(axis="x", alpha=0.3)
    ax.set_xlabel("W (mm, linear axis; + = crying face, carrier 1 on top)\n"
                  "diamond: model nominal (n = 12); light bar: interval at k = 1; dark bar: k = 0.5; line: k = 2\n"
                  "triangles: minimum and maximum over all runs; red: measured value +- printed digit (U_m = 0)\n"
                  "crosses: 07's nonlinear plate at the minimum corners (no verdict; the two maximum-corner plate runs failed)", fontsize=7)
    ax.set_title("Campaign 15A, 05 Chen wafer, viscoelastic model: model interval (inputs R1 to R4, numerics; model form not propagated) against the measurement", fontsize=9)
    fig.subplots_adjust(left=0.12, right=0.78, top=0.9, bottom=0.26)
    out = Path(os.environ.get("UQ15A_VIZ", R / "viz/15A-intervals.png"))
    out.parent.mkdir(exist_ok=True)
    fig.savefig(out, dpi=140)
    print("chart written")


if __name__ == "__main__":
    main()
