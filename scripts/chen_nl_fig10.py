"""Shape of the measured warpage maps (Fig. 8c and Fig. 10c of Chen et al. 2022, CC BY 4.0): the paper's
colour maps are read back to heights through their colour bars and a quadratic surface
w = c + a x + b y + (Kxx x^2 + Kyy y^2)/2 + Kxy x y is fitted; principal curvatures K1 >= K2 (by magnitude)
and the ratio K2/K1 (1 = bowl, 0 = cylinder). Approximate: a 728-px JPEG, the display's pixel aspect is
taken from the drawn wafer outline (dashed circle), heights by nearest colour-bar colour.
Usage: python scripts/chen_nl_fig10.py OUT.json
"""
import json
import subprocess
import sys

import numpy as np

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
FIG = str(_REPO / "results/05/paper/materials-15-01683-g0%s.jpg")


def load(path):
    raw = subprocess.run(["convert", path, "-strip", "PPM:-"], capture_output=True, check=True).stdout
    parts = raw.split(maxsplit=4)
    w, h = int(parts[1]), int(parts[2])
    return np.frombuffer(parts[4][:w * h * 3], np.uint8).reshape(h, w, 3).astype(float)


def analyse(num, vmax, vmin, x0, out):
    a = load(FIG % num)
    sub = a[:, x0:]
    H, Wd = sub.shape[:2]
    sat = sub.max(2) - sub.min(2)
    # colour bar: the most saturated narrow column block in the right part of the panel
    cols = [c for c in range(int(Wd * 0.72), Wd - 2) if (sat[:, c] > 80).sum() > 0.45 * H]
    cb = int(np.median(cols))
    rows = np.flatnonzero(sat[:, cb] > 80)
    ytop, ybot = rows.min(), rows.max()
    bar = sub[ytop:ybot + 1, cb - 1:cb + 2].mean(1)                     # top = vmax
    vals = np.linspace(vmax, vmin, len(bar))
    # map: saturated pixels left of the bar
    mask = np.zeros((H, Wd), bool)
    mask[:, :cols[0] - 8] = sat[:, :cols[0] - 8] > 60
    mask[:max(ytop - 5, 0)] = False            # the panel header bar above the map
    mask[ybot + 6:] = False                    # axis labels below
    # measurement-point dots (Fig. 8c, pure green): not part of the colour field
    g = sub[..., 1] - 0.5 * (sub[..., 0] + sub[..., 2])
    mask &= ~((g > 90) & (sub[..., 0] < 90))
    ys, xs = np.nonzero(mask)
    px = sub[ys, xs]
    d = ((px[:, None, :] - bar[None, :, :]) ** 2).sum(2)
    hv = vals[np.argmin(d, 1)]
    # scale: the map's extent is the wafer minus an unknown edge exclusion; fix the pixel aspect from the
    # extents (a round wafer) and the size from the x extent = 2 x 150 mm (an approximation)
    xc, yc = 0.5 * (xs.min() + xs.max()), 0.5 * (ys.min() + ys.max())
    sx = 300.0 / (xs.max() - xs.min())
    sy = 300.0 / (ys.max() - ys.min())
    X, Y = (xs - xc) * sx, -(ys - yc) * sy
    A = np.stack([np.ones_like(X), X, Y, X**2 / 2, Y**2 / 2, X * Y], 1)
    c, *_ = np.linalg.lstsq(A, hv, rcond=None)
    Kxx, Kyy, Kxy = c[3], c[4], c[5]
    ev, evec = np.linalg.eigh(np.array([[Kxx, Kxy], [Kxy, Kyy]]))
    i1 = int(np.argmax(np.abs(ev)))
    K1, K2 = ev[i1], ev[1 - i1]
    res = dict(figure=f"Fig. {int(num) if num != '08' else 8}c", pixels=int(mask.sum()), pixel_aspect_y_over_x=float(sy / sx),
               K1_per_m=float(K1 * 1e3 / 1e3), K2_per_m=float(K2 * 1e3 / 1e3), K_ratio=float(K2 / K1),
               K1_dir_deg_from_x=float(np.degrees(np.arctan2(evec[1, i1], evec[0, i1]))),
               fit_rms_um=float(np.sqrt(np.mean((A @ c - hv) ** 2))), range_um=float(hv.max() - hv.min()))
    out.append(res)
    print(json.dumps(res), flush=True)


def main():
    out = []
    analyse("10", 460.95, -425.72, 480, out)      # Fig. 10c, after moulding
    analyse("08", -11471.93, -11631.46, 480, out)  # Fig. 8c, after PI 2 cure
    json.dump(out, open(sys.argv[1], "w"), indent=1)


if __name__ == "__main__":
    main()
