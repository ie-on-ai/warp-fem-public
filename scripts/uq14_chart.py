"""Campaign 14: the one chart, viz/14-intervals.png (model interval against measured interval, per quantity).

Edited after the protocol hash (presentation only, requested by the main session; see the report): three panels,
03 warpage values (linear axis), 03 trends (own linear axis, reading A and B), 04 (logarithmic axis, hashed text and A1).
Needs matplotlib, which the warp-fem venv does not have: run with a Python that has it
  python scripts/uq14_chart.py   (any Python with matplotlib)
Per row: model interval at k = 1 (thick light bar), k = 0.5 (dark bar), k = 2 (thin line), nominal (diamond); measured interval
(red bar, reading A for 03; reading B as a black tick on the trend panel); 04: the A1 k = 1 interval as an outlined bar under the
hashed-text bar, and the extremes of |q| over the A1 corner runs (forward runs at the predicted corners) as black triangles.
"""
import glob
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
R14 = _REPO / "results/14"
OUT = _REPO / "viz/14-intervals.png"
VCOL = {"inconsistent": "#b2182b", "consistent": "#1b7837", "not decidable under the protocol": "#8c6d00"}
short = lambda v: v.replace(" under the protocol", "")


def corner_extremes():
    runs = []
    for f in glob.glob(str(R14 / "runs/04-A2-corners.w*.jsonl")):
        runs += [json.loads(l) for l in open(f) if l.strip()]
    out = {}
    for k in range(1, 6):
        for q in "LSD":
            v = [abs(r["res"]["steps"][str(k)][q]) for r in runs if "error" not in r]
            out[f"s{k}{q}"] = (min(v), max(v))
    return out


def bars(ax, y, t, col, h, off=0.0, outline=False):
    for iv, hh, a in ((t["model_k1"], h, 0.35), (t["model_k05"], h * 0.5, 0.9)):
        lo, hi = iv
        kw = dict(fill=False, edgecolor=col, lw=1.2) if outline else dict(color=col, alpha=a, lw=0)
        ax.add_patch(plt.Rectangle((max(lo, 10) if ax.get_xscale() == "log" else lo, y + off - hh / 2), hi - max(lo, 10 if ax.get_xscale() == "log" else lo), hh, zorder=2, **kw))
    lo2, hi2 = t["model_k2"]
    ax.plot([max(lo2, 10) if ax.get_xscale() == "log" else lo2, hi2], [y + off] * 2, color=col, lw=0.9, alpha=0.7, zorder=1)


def panel(ax, data, names, labels, tierB=False, a1=None, ext=None, log=False, a1_data=None):
    n = len(names)
    for i, nm in enumerate(names):
        y = n - 1 - i
        e = data["quantities"][nm]
        t = e["tiers"]["A"]
        col = VCOL[t["verdict"]]
        bars(ax, y, t, col, 0.30, off=0.12 if a1_data else 0.0)
        if a1_data:
            ta = a1_data["quantities"][nm]["tiers"]["A"]
            bars(ax, y, ta, VCOL[ta["verdict"]], 0.20, off=-0.17, outline=True)
        ax.plot([abs(e["q0"])], [y + (0.12 if a1_data else 0)], marker="D", color="black", ms=3.5, zorder=4)
        if ext:
            lo, hi = ext[nm]
            ax.plot([lo, hi], [y - 0.17, y - 0.17], ls="none", marker="^", color="black", ms=4, zorder=5)
        m = t["measured"]
        ax.plot(m, [y + 0.38] * 2, color="#d73027", lw=3.2, solid_capstyle="butt", zorder=5)
        ax.plot([sum(m) / 2], [y + 0.38], marker="|", color="#d73027", ms=8, zorder=5)
        if tierB and "B" in e["tiers"]:
            mb = e["tiers"]["B"]["measured"]
            ax.plot(mb, [y + 0.38] * 2, color="black", lw=1.4, zorder=6)
            ax.plot([sum(mb) / 2], [y + 0.38], marker="o", color="black", ms=2.5, zorder=6)
        ks = lambda x: "inf" if x == float("inf") else f"{x:.3g}"
        txt = f"{short(t['verdict'])}, k* {ks(t['k_star'])}"
        if a1_data:
            txt += f"\nA1: {short(ta['verdict'])}, k* {ks(ta['k_star'])}"
        if tierB and "B" in e["tiers"]:
            txt += f"\nB: {short(e['tiers']['B']['verdict'])}, k* {ks(e['tiers']['B']['k_star'])}"
        ax.text(1.015, y + 0.05, txt, transform=ax.get_yaxis_transform(), va="center", fontsize=6.2, color=col, linespacing=1.15)
    ax.set_yticks(range(n))
    ax.set_yticklabels([labels[q] for q in reversed(names)], fontsize=7)
    ax.set_ylim(-0.7, n - 0.25)
    ax.grid(axis="x", alpha=0.3)
    if log:
        ax.set_xscale("log")
        ax.set_xlim(10.0, None)


def main():
    d3 = json.load(open(R14 / "uq-03.json"))
    d4, a1 = json.load(open(R14 / "uq-04.json")), json.load(open(R14 / "uq-04-A1.json"))
    fig = plt.figure(figsize=(16, 7.4))
    gs = fig.add_gridspec(2, 2, width_ratios=[1, 1.35], height_ratios=[3, 2], wspace=0.7, hspace=0.45)
    a1x, a2x, a3x = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[:, 1])
    panel(a1x, d3, ["W_TV1", "W_TV2", "W_TV3"], {"W_TV1": "W  TV1", "W_TV2": "W  TV2", "W_TV3": "W  TV3"})
    a1x.set_title("03 Cheng FCCSP, warpage W (um, linear axis); red = stated range", fontsize=8.5)
    a1x.set_xlabel("um   (diamond nominal; light bar k = 1; dark bar k = 0.5; line k = 2)", fontsize=7)
    panel(a2x, d3, ["dW_EMC", "dW_die"], {"dW_EMC": "dW EMC\n(TV1-TV2)", "dW_die": "dW die\n(TV2-TV3)"}, tierB=True)
    a2x.set_title("03 trends (um, own axis); red = reading A (ranges), black = reading B (means)", fontsize=8.5)
    a2x.set_xlabel("um", fontsize=7)
    lab4 = {f"s{k}{s}": f"step {k}  {s}" for k in range(1, 6) for s in "LSD"}
    panel(a3x, d4, list(lab4), lab4, a1_data=a1, ext=corner_extremes(), log=True)
    a3x.set_title("04 Hu RDL-first panel, |L|, |S|, |D| per step (um, log axis, left edge 10 um)", fontsize=8.5)
    a3x.set_xlabel("um   (upper bar hashed text, lower outlined bar A1, triangles = min and max |q| of the A1 corner runs; "
                   "steps 2 to 5: w/h 2.5 to 11, linear model's interval, not a prediction)", fontsize=6.5)
    fig.suptitle("Campaign 14: model interval (inputs R1 to R4, numerics; model form not propagated) against the measured interval (red; U_m = 0)", fontsize=10)
    fig.subplots_adjust(left=0.08, right=0.90, top=0.92, bottom=0.07)
    OUT.parent.mkdir(exist_ok=True)
    fig.savefig(OUT, dpi=140)
    print("chart written")


if __name__ == "__main__":
    main()
