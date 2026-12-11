"""Campaign 16: the one chart, viz/16-ve-cheng.png (03 model with the paper's viscoelastic EMC against the measurements).

Needs matplotlib, which the warp-fem venv does not have (nothing is installed): run with a Python that has it,
  python scripts/ve16_chart.py      (after `ve16_analyze.py report`)
Left: W of TV1, TV2, TV3 (um, linear axis); right: the two trends dW_EMC = W(TV1) - W(TV2) and dW_die = W(TV2) - W(TV3) (um, own axis).
Per row: measured 'Warpage range' (red bar) and mean (red tick); 03's elastic W (square); the viscoelastic W at the primary inputs (diamond) with the
spread over the eight range-end settings (bar); the two scenarios beside (open circles); the paper's own viscoelastic FEM (triangle). Verdict text per row.
"""
import json
import os
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
R = _REPO
R16 = Path(os.environ.get("VE16_R", R / "results/16"))


def main():
    d = json.load(open(R16 / "ve-results.json"))
    M, V = d["measured"], d["verdict"]
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(14, 5), gridspec_kw=dict(width_ratios=[1.15, 1], wspace=0.75))
    for i, tv in enumerate(("TV1", "TV2", "TV3")):
        y = 2 - i
        m = M[tv]
        a1.plot([m["lo"], m["hi"]], [y + 0.25] * 2, color="#d73027", lw=4, solid_capstyle="butt")
        a1.plot([m["mean"]], [y + 0.25], marker="|", color="#d73027", ms=12)
        a1.plot([d["elastic_03"][tv]], [y], marker="s", color="black", ms=6)
        lo, hi = d["spread"][tv]
        a1.plot([lo, hi], [y - 0.02] * 2, color="#1b7837", lw=7, alpha=0.4, solid_capstyle="butt")
        a1.plot([d["W"]["primary"][tv]], [y - 0.02], marker="D", color="#1b7837", ms=7)
        for n, sc in d["scenarios"].items():
            a1.plot([sc["W"][tv]], [y - 0.02], marker="o", mfc="none", color="#555555", ms=7)
        a1.plot([d["paper_ve"][tv]], [y - 0.25], marker="^", color="#2166ac", ms=7)
        txt = f"hold-out: {'pass' if V['hold_'+tv]['primary'] else 'fail'} ({V['hold_'+tv]['verdict']})\ntowards the measurement: {'yes' if V['towards_'+tv]['primary'] else 'no'} ({V['towards_'+tv]['verdict']})"
        a1.text(1.02, y, txt, transform=a1.get_yaxis_transform(), va="center", fontsize=6.5)
    a1.set_yticks([2, 1, 0]); a1.set_yticklabels(["TV1", "TV2", "TV3"]); a1.set_ylim(-0.6, 2.6); a1.grid(axis="x", alpha=0.3)
    a1.set_title("W after mould cure (um, linear axis)", fontsize=9)
    a1.set_xlabel("um\nred: measured range and mean; black square: 03 elastic\ngreen diamond: viscoelastic, primary inputs; green bar: spread over\nthe eight range-end settings; open circles: the two scenarios beside;\nblue triangle: the paper's own viscoelastic FEM", fontsize=6.5)
    for i, k in enumerate(("dW_EMC", "dW_die")):
        y = 1 - i
        mt = d["measured_trends"][k]; band = d["trend_band"][k]
        a2.plot([mt - band, mt + band], [y + 0.25] * 2, color="#d73027", lw=4, solid_capstyle="butt")
        a2.plot([mt], [y + 0.25], marker="|", color="#d73027", ms=12)
        a2.plot([d["elastic_trends"][k]], [y], marker="s", color="black", ms=6)
        lo, hi = d["trend_spread"][k]
        a2.plot([lo, hi], [y - 0.02] * 2, color="#1b7837", lw=7, alpha=0.4, solid_capstyle="butt")
        a2.plot([d["primary_trends"][k]], [y - 0.02], marker="D", color="#1b7837", ms=7)
        for n, sc in d["scenarios"].items():
            a2.plot([sc["trends"][k]], [y - 0.02], marker="o", mfc="none", color="#555555", ms=7)
        pv = d["paper_ve"]
        a2.plot([(pv["TV1"] - pv["TV2"]) if k == "dW_EMC" else (pv["TV2"] - pv["TV3"])], [y - 0.25], marker="^", color="#2166ac", ms=7)
        v = V["trend_" + k]
        a2.text(1.02, y, f"trend test: {'pass' if v['primary'] else 'fail'}\n({v['verdict']})", transform=a2.get_yaxis_transform(), va="center", fontsize=6.5)
    a2.set_yticks([1, 0]); a2.set_yticklabels(["dW_EMC\n(TV1-TV2)", "dW_die\n(TV2-TV3)"]); a2.set_ylim(-0.6, 1.6); a2.grid(axis="x", alpha=0.3)
    a2.set_title("design-change trends (um); red: measured trend with the trend rule's band (+-10 % of the first vehicle's mean: +-4.94, +-4.12)", fontsize=7.5)
    a2.set_xlabel("um", fontsize=7)
    fig.suptitle("Campaign 16: model 03 with the paper's viscoelastic EMC (no cure shrinkage, no calibration) against the measured warpage", fontsize=10)
    fig.subplots_adjust(left=0.07, right=0.88, top=0.88, bottom=0.25)
    out = Path(os.environ.get("VE16_VIZ", R / "viz/16-ve-cheng.png")); out.parent.mkdir(exist_ok=True)
    fig.savefig(out, dpi=140); print("chart written")


if __name__ == "__main__":
    main()
