"""Campaign 16, rule R2: two independent readings of the figures that give E0 and Tr (Cheng et al. 2023).

Reading A: by eye / the table in use (03's reading of Fig. 6a, results/03: scripts/cheng_warp.py E_T['emc']; Fig. 7 read by eye at the left end of the curve).
Reading B: pixel extraction (numpy; macOS sips converts the downloaded JPEG), as scripts/uq14_digitize.py.
  E0 (MPa): E(1e-8 s) of Fig. 7 / f, f = beta_inf + sum beta_i exp(-1e-8 / tau_i) (the Prony sum at the first plotted time).
  Tr (C): temperature where the storage modulus of Fig. 6a has fallen to the midpoint of its 25 C and 250 C values (first crossing, linear interpolation).
  Scenario value Tr_onset: intersection of the glassy tangent (least squares over 25-100 C) with the tangent at the steepest descent (pixel curve).
Output results/16/r2-fig67.json. Figure images stay in results/16/private/ (git-ignored).
  .venv/bin/python scripts/ve16_digitize.py
"""
import json
import subprocess
import sys
from pathlib import Path

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "scripts"))
import numpy as np

import uq14_digitize as D
from ve16_inputs import BETA, TAU

ROOT = _REPO
PRIV = ROOT / "results/16/private/cheng"
SCR = D.SCR
E_EYE_FIG7 = 18.3        # GPa, reading A of Fig. 7 at 1e-8 s (by eye, before the pixel reading)


def cross_mid(T, E, e25, e250):
    mid = 0.5 * (e25 + e250)
    for i in range(len(T) - 1):
        if E[i] >= mid >= E[i + 1] and E[i] != E[i + 1]:
            return float(T[i] + (E[i] - mid) / (E[i] - E[i + 1]) * (T[i + 1] - T[i])), float(mid)
    raise RuntimeError("no crossing")


def main():
    SCR.mkdir(parents=True, exist_ok=True)
    # ---- Fig. 7
    sub = lambda f: subprocess.run(["sips", "-s", "format", "bmp", str(PRIV / f), "--out", str(SCR / ("ve16-" + f + ".bmp"))], check=True, capture_output=True)
    sub("micromachines-14-01325-g007.jpg"); sub("micromachines-14-01325-g006.jpg")
    img7 = D.load_bmp(PRIV / "micromachines-14-01325-g007.jpg", SCR / "ve16-fig7.bmp").astype(int)
    # frame of the plot (found as the longest dark runs): x 98.5 (1e-8 s) .. 710.5 (1e13 s), y 387.5 (0 GPa) .. 60 (20 GPa)
    dark = img7.sum(2) < 250
    cols = [i for i in range(dark.shape[1]) if dark[:, i].sum() > 150]
    rows = [i for i in range(dark.shape[0]) if dark[i, :].sum() > 250]
    L, R = float(np.mean([c for c in cols if c < 200])), float(np.mean([c for c in cols if c > 600]))
    Tp, B = float(np.mean([r for r in rows if r < 200])), float(np.mean([r for r in rows if r > 300]))
    red = (img7[:, :, 0] > 170) & (img7[:, :, 1] < 110) & (img7[:, :, 2] < 110)
    xs, es = [], []
    for x in range(int(L) + 2, int(L) + 14):
        ys = np.flatnonzero(red[int(Tp) + 2: int(B) - 3, x]) + int(Tp) + 2
        if ys.size:
            xs.append(x); es.append(20.0 * (B - ys.mean()) / (B - Tp))
    logt = [-8.0 + (x - L) / (R - L) * 21.0 for x in xs]
    pf = np.polyfit(logt, es, 1)
    e_b = float(np.polyval(pf, -8.0))                      # extrapolated to 1e-8 s (the first plotted time)
    f = float(1.0 - BETA.sum() + np.sum(BETA * np.exp(-1e-8 / TAU)))
    px = 20.0 / (B - Tp)
    E0 = dict(A=E_EYE_FIG7 / f * 1e3, B=e_b / f * 1e3)
    half = abs(E0["A"] - E0["B"]) / 2.0
    floor = 0.5 * px / f * 1e3
    # ---- Fig. 6a
    img6 = D.load_bmp(PRIV / "micromachines-14-01325-g006.jpg", SCR / "ve16-fig6.bmp")
    (TE, E), _, _ = D.extract(img6, "emc")
    Tin, Ein = (np.array(a, float) for a in D.IN_USE["emc_E"])
    Tg = np.linspace(25, 250, 2251)
    ein = np.interp(Tg, Tin, Ein); epx = np.minimum.accumulate(np.interp(Tg, TE, E))   # E is non-increasing: removes one stray pixel column near 170 C
    tr_a, mid_a = cross_mid(Tg, ein, ein[0], ein[-1])
    tr_b, mid_b = cross_mid(Tg, epx, epx[0], epx[-1])
    # onset by tangents (scenario)
    m = (Tg >= 25) & (Tg <= 100)
    a1, b1 = np.polyfit(Tg[m], epx[m], 1)
    win = 25                                           # +-2.5 K least-squares slope
    sl = np.array([np.polyfit(Tg[max(j - win, 0): j + win + 1], epx[max(j - win, 0): j + win + 1], 1)[0] for j in range(len(Tg))])
    rng = (Tg > 100) & (Tg < 200)
    i = int(np.flatnonzero(rng)[np.argmin(sl[rng])])
    a2 = sl[i]; b2 = epx[i] - a2 * Tg[i]
    t_on = float((b2 - b1) / (a1 - a2))
    half_t = abs(tr_a - tr_b) / 2.0
    floor_t = 0.5 * D.TMAX_AXIS / (D.PANELS["emc"]["box"][1] - D.PANELS["emc"]["box"][0])
    out = dict(source="Cheng et al. 2023, doi:10.3390/mi14071325, Fig. 7 and Fig. 6a (PMC10383066 figure files g007, g006)",
               E0_MPa=dict(A=E0["A"], B=E0["B"], half_diff=half, floor=floor, R2_half_width=max(half, floor), prony_factor_f=f,
                           E_fig7_at_1e8s_GPa=dict(A=E_EYE_FIG7, B=e_b), beta_inf=float(1 - BETA.sum()), px_GPa=px),
               Tr_C=dict(A=tr_a, B=tr_b, half_diff=half_t, floor=floor_t, R2_half_width=max(half_t, floor_t), midpoint_E_GPa=dict(A=mid_a / 1e3 if mid_a > 100 else mid_a, B=mid_b),
                         E25=dict(A=float(ein[0]), B=float(epx[0])), E250=dict(A=float(ein[-1]), B=float(epx[-1]))),
               Tr_onset_C=t_on)
    json.dump(out, open(ROOT / "results/16/r2-fig67.json", "w"), indent=1)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
