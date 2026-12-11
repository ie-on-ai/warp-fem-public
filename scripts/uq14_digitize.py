"""Campaign 14, rule R2: an independent second reading of the figures that 03 and 04 read by eye.

Pixel-based digitising (numpy only; macOS `sips` converts the downloaded JPEG/PNG to BMP), so the second
reading does not depend on how the first (by eye) reading was made. The source images stay in
results/14/private/ (git-ignored). Output: results/14/r2-cheng-fig6.json, r2-hu-fig5.json.

  .venv/bin/python scripts/uq14_digitize.py

Cheng et al. 2023 (doi:10.3390/mi14071325), Figure 6 panels (a) EMC, (b) prepreg, (d) solder mask:
solid black curve = Young's modulus (left axis), dashed red curve = CTE (right axis).
Hu et al. 2026 (doi:10.1038/s41598-026-47275-2), Figure 5: gap between the two middle top Cu strips.
"""
import json
import os
import tempfile
import subprocess
import sys
from pathlib import Path

import numpy as np

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
ROOT = _REPO
PRIV = ROOT / "results/14/private"
OUT = ROOT / "results/14"
SCR = Path(os.environ.get("UQ14_SCRATCH", tempfile.gettempdir()))

# the reading in use (copied from scripts/cheng_warp.py, which is not imported to keep this script light)
IN_USE = dict(
    emc_E=([25, 100, 130, 150, 160, 175, 260], [20.7, 19.2, 17.5, 10, 4.5, 2.3, 2.0]),
    pp_E=([25, 100, 150, 175, 200, 220, 260], [24, 22.3, 20.5, 17.5, 12.5, 11, 11.5]),
    sm_E=([25, 50, 100, 125, 150, 175, 200, 260], [4.3, 3.9, 2.9, 2.0, 0.9, 0.4, 0.25, 0.2]),
    emc_cte=([25, 50, 75, 100, 115, 125, 135, 145, 150, 160, 175], [9.5, 12, 13, 14.5, 16.5, 22, 29, 34, 34, 33.5, 35]),
    pp_cte=([25, 155, 165, 175, 260], [5.8, 12.3, 16, 19, 19.5]),
    sm_cte=([25, 50, 75, 100, 125, 145, 175, 200, 230, 260], [36, 47, 55, 60, 70, 85, 115, 130, 128, 102]),
)
# integration windows (deg C) of the quantity each scale acts on: EMC 25..175 (cure to room), prepreg and
# solder mask 25..217 (substrate thermal history incl. the die-attach stage)
WINDOW = dict(emc=(25.0, 175.0), pp=(25.0, 217.0), sm=(25.0, 217.0))
# panel frames (px, found from the longest dark runs of the image) and axis ranges
PANELS = dict(
    emc=dict(box=(70, 320, 13, 151), E=(0, 25), CTE=(0, 50)),
    pp=dict(box=(474, 731, 13, 152), E=(0, 30), CTE=(0, 25)),
    sm=dict(box=(467, 722, 225, 363), E=(0, 5), CTE=(0, 150)),
)
TMAX_AXIS = 300.0


def load_bmp(src, dst):
    subprocess.run(["sips", "-s", "format", "bmp", str(src), "--out", str(dst)], check=True, capture_output=True)
    b = open(dst, "rb").read()
    off = int.from_bytes(b[10:14], "little"); w = int.from_bytes(b[18:22], "little")
    h = int.from_bytes(b[22:26], "little", signed=True); bpp = int.from_bytes(b[28:30], "little")
    assert bpp in (8, 24), bpp
    ch = bpp // 8
    rs = ((w * bpp // 8) + 3) // 4 * 4
    if bpp == 8:
        off = int.from_bytes(b[10:14], "little")
    a = np.frombuffer(b[off:off + rs * abs(h)], np.uint8).reshape(abs(h), rs)[:, : w * ch].reshape(abs(h), w, ch)
    if h > 0:
        a = a[::-1]
    return a[:, :, [2, 1, 0]] if ch == 3 else a        # BMP stores BGR


def extract(rgb, name):
    l, r, t, b = PANELS[name]["box"]
    dark = rgb.sum(2) < 200
    red = (rgb[:, :, 0] > 170) & (rgb[:, :, 1] < 110) & (rgb[:, :, 2] < 110)
    H, W = dark.shape
    tick_cols = [l + (r - l) * k / 6 for k in range(7)]
    legend_black = (l + 70, r - 18, t + 1, t + 18)
    legend_red = (l + 70, l + 150, t + 14, t + 32)

    def curve(mask, rect, axis):
        xs, ys = [], []
        for x in range(l + 8, r - 7):
            col = np.flatnonzero(mask[t + 2: b - 1, x]) + t + 2
            col = col[~((col >= rect[2]) & (col <= rect[3]) & (x >= rect[0]) & (x <= rect[1]))]
            if any(abs(x - tc) < 2.0 for tc in tick_cols):
                col = col[(col < b - 7) & (col > t + 7)]
            if col.size:
                xs.append(x); ys.append(col.mean())
        xs, ys = np.array(xs, float), np.array(ys, float)
        T = (xs - l) / (r - l) * TMAX_AXIS
        lo, hi = PANELS[name][axis]
        v = lo + (b - ys) / (b - t) * (hi - lo)
        return T, v

    TE, E = curve(dark, legend_black, "E")
    TC, C = curve(red, legend_red, "CTE")
    vpp = dict(E=(PANELS[name]["E"][1] - PANELS[name]["E"][0]) / (b - t), CTE=(PANELS[name]["CTE"][1] - PANELS[name]["CTE"][0]) / (b - t),
               T=TMAX_AXIS / (r - l))
    return (TE, E), (TC, C), vpp


def trap(T, v, lo, hi, n=2001):
    g = np.linspace(lo, hi, n)
    return float(np.trapezoid(np.interp(g, T, v), g))


def main():
    SCR.mkdir(parents=True, exist_ok=True)
    rgb = load_bmp(PRIV / "cheng/micromachines-14-01325-g006.jpg", SCR / "uq14-fig6.bmp")
    res = dict(source="Cheng et al. 2023, doi:10.3390/mi14071325, Fig. 6 (PMC10383066 figure file micromachines-14-01325-g006.jpg, 787 x 435 px)",
               method="pixel extraction of the black (E) and dashed red (CTE) curves; axis from the frame and tick pixels; "
                      "dashed gaps by linear interpolation", curves={})
    for name in ("emc", "pp", "sm"):
        (TE, E), (TC, C), vpp = extract(rgb, name)
        w0, w1 = WINDOW[name]
        for kind, (T, v), key, unit in (("E", (TE, E), f"{name}_E", "GPa"), ("CTE", (TC, C), f"{name}_cte", "ppm/K")):
            Tin, vin = (np.array(a, float) for a in IN_USE[key])
            lo, hi = max(w0, T.min(), Tin.min()), min(w1, T.max(), Tin.max())
            I1 = trap(Tin, vin, w0, w1)                          # reading in use over the window (clamped outside its table)
            I2 = trap(T, v, w0, w1)                              # second reading (clamped outside the digitised range)
            pt = [dict(T=float(t_), in_use=float(v_), second=float(np.interp(t_, T, v))) for t_, v_ in zip(Tin, vin)]
            floor_abs = 0.5 * vpp[kind]                          # half of the smallest readable step (1 px) in value units
            mean1 = I1 / (w1 - w0)
            half_rel = abs(I2 - I1) / (2.0 * I1)
            floor_rel = floor_abs / mean1
            res["curves"][key] = dict(unit=unit, window_C=[w0, w1], T_range_digitised=[float(T.min()), float(T.max())], n_points=int(T.size),
                                      value_per_px=vpp[kind], T_per_px=vpp["T"], integral_in_use=I1, integral_second=I2,
                                      rel_diff_second_over_in_use=I2 / I1 - 1.0, half_diff_rel=half_rel, floor_rel=floor_rel,
                                      R2_half_width_scale=max(half_rel, floor_rel), points=pt)
            print(f"{key:8s} window {w0:.0f}-{w1:.0f} C  digitised T {T.min():.0f}-{T.max():.0f} ({T.size} cols)  "
                  f"I_in_use {I1:9.3f}  I_second {I2:9.3f}  diff {100*(I2/I1-1):+6.2f} %  half {100*half_rel:5.2f} %  floor {100*floor_rel:5.2f} %  "
                  f"-> R2 {100*max(half_rel, floor_rel):5.2f} %", flush=True)
            for p in pt:
                print(f"           T {p['T']:5.0f}  in use {p['in_use']:8.3f}  second {p['second']:8.3f}")
    json.dump(res, open(OUT / "r2-cheng-fig6.json", "w"), indent=1)

    # Hu Fig. 5: gap between the two middle top strips, from pixels, against the frame (600.0 mm) and two labelled dimensions
    g = load_bmp(PRIV / "hu/Fig5.png", SCR / "uq14-hufig5.bmp")[:, :, 0].astype(int)
    dark = g < 110
    row = 180                                                     # through the top strips
    cols = np.flatnonzero(dark[row, :1050])               # panel only (dimension lines lie right of x = 1050)
    groups, cur = [], [cols[0]]
    for c in cols[1:]:
        if c == cur[-1] + 1:
            cur.append(c)
        else:
            groups.append(np.mean(cur)); cur = [c]
    groups.append(np.mean(cur))
    gx = np.array(groups)
    print("dark edges at row 180 (px):", np.round(gx, 1))
    frame_l, frame_r = gx[0], gx[-1]
    inner = gx[1:-1]
    assert inner.size == 8, inner
    gap_px = inner[4] - inner[3]
    scales = {"frame 600.0 mm": (frame_r - frame_l) / 600.0}
    # labelled dimensions: arrow-line extents found on rows 45 (170.5) and 75 (139.4) from the right frame edge
    for lab, rr, mm in (("170.5 label", 48, 170.5), ("139.4 label", 76, 139.4)):
        cc = np.flatnonzero(dark[rr, 700:1010]) + 700
        scales[lab] = (cc.max() - cc.min()) / mm
    out = dict(source="Hu et al. 2026, doi:10.1038/s41598-026-47275-2, Fig. 5 (media.springernature.com 41598_2026_47275_Fig5_HTML.png, 1200 px wide)",
               gap_px=float(gap_px), px_per_mm=scales, in_use_mm=31.1, readings_mm={k: float(gap_px / v) for k, v in scales.items()})
    second = float(np.mean(list(out["readings_mm"].values())))
    px_mm = float(np.mean(list(scales.values())))
    out["second_reading_mm"] = second
    out["half_diff_mm"] = abs(second - 31.1) / 2
    out["floor_mm"] = 0.5 / px_mm
    out["R2_half_width_mm"] = max(out["half_diff_mm"], out["floor_mm"])
    json.dump(out, open(OUT / "r2-hu-fig5.json", "w"), indent=1)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    sys.exit(main())
