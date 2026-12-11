"""viz/chen-nls-compare.png from results/08/summary.json: W per step (plate against solid, EL and VE, measured
marks) and w along x at step 2. matplotlib is not installed here (nothing may be installed), so the figure is
written as SVG and rasterised with rsvg-convert."""
import json
import subprocess
from pathlib import Path

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
R = _REPO
S = json.load(open(R / "results/08/summary.json"))
MEAS = [0.160, 0.887, 0.620]
EL, VE, INK, GRID = "#2a6fb0", "#d2691e", "#222222", "#d9d9d9"
W, H = 1500, 640
o = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" font-family="Helvetica, Arial, sans-serif" font-size="15">',
     f'<rect width="{W}" height="{H}" fill="white"/>']


def txt(x, y, s, size=15, anchor="start", fill=INK, weight="normal", rot=None):
    t = f' transform="rotate({rot} {x} {y})"' if rot else ""
    o.append(f'<text x="{x}" y="{y}" font-size="{size}" text-anchor="{anchor}" fill="{fill}" font-weight="{weight}"{t}>{s}</text>')


def frame(x0, y0, x1, y1, xmin, xmax, ymin, ymax, xt, yt, xlab, ylab, xfmt=lambda v: f"{v:g}"):
    for v in yt:
        y = y1 - (v - ymin) / (ymax - ymin) * (y1 - y0)
        o.append(f'<line x1="{x0}" y1="{y}" x2="{x1}" y2="{y}" stroke="{GRID}"/>')
        txt(x0 - 8, y + 5, f"{v:g}", anchor="end")
    for v in xt:
        x = x0 + (v - xmin) / (xmax - xmin) * (x1 - x0)
        txt(x, y1 + 22, xfmt(v), anchor="middle")
    o.append(f'<rect x="{x0}" y="{y0}" width="{x1 - x0}" height="{y1 - y0}" fill="none" stroke="{INK}"/>')
    txt((x0 + x1) / 2, y1 + 50, xlab, anchor="middle")
    txt(x0 - 58, (y0 + y1) / 2, ylab, anchor="middle", rot=-90)


# panel A: W per step
x0, y0, x1, y1 = 90, 70, 690, 540
ymax = 1.8
frame(x0, y0, x1, y1, 0, 3, 0, ymax, [], [0, 0.4, 0.8, 1.2, 1.6], "", "W (mm)")
txt(x0, 40, "A  W after each step, 07 plate against 08 solid (n = 16), free wafer", 17, weight="bold")
bw = (x1 - x0) / 3
ser = []
for mode, col in (("el", EL), ("ve", VE)):
    rows = S["cases"].get(mode)
    if rows:
        ser.append((mode, col, rows))
for i in range(3):
    cx = x0 + bw * (i + 0.5)
    txt(cx, y1 + 22, ["step 1 (PI)", "step 2 (moulding)", "step 3 (grinding)"][i], anchor="middle")
    k = 0
    for mode, col, rows in ser:
        for kind, key, hatch in (("plate", "W_plate", True), ("solid", "W_solid", False)):
            v = rows[i][key]
            bx = cx - 0.36 * bw + k * 0.18 * bw
            h = v / ymax * (y1 - y0)
            fill = "white" if hatch else col
            o.append(f'<rect x="{bx:.1f}" y="{y1 - h:.1f}" width="{0.16 * bw:.1f}" height="{h:.1f}" fill="{fill}" stroke="{col}" stroke-width="2"/>')
            lift = 6 + (14 if (i == 0 and k % 2 == 1) else 0) + (30 if (i == 0 and k >= 2) else 0)
            txt(bx + 0.08 * bw, y1 - h - lift, f"{v:.3f}", 12, anchor="middle")
            k += 1
    m = MEAS[i]
    ym = y1 - m / ymax * (y1 - y0)
    o.append(f'<line x1="{cx - 0.42 * bw:.1f}" y1="{ym:.1f}" x2="{cx + 0.42 * bw:.1f}" y2="{ym:.1f}" stroke="{INK}" stroke-width="2.5" stroke-dasharray="6 4"/>')
    txt(cx + 0.43 * bw, ym + (-8 if i == 0 else 4), f"{m:.3f}", 12, fill=INK)
lx, ly = x0 + 12, y0 + 18
for j, (lab, col, hatch) in enumerate((("elastic, plate", EL, True), ("elastic, solid", EL, False), ("viscoelastic, plate", VE, True), ("viscoelastic, solid", VE, False))):
    o.append(f'<rect x="{lx}" y="{ly + 22 * j - 11}" width="16" height="14" fill="{"white" if hatch else col}" stroke="{col}" stroke-width="2"/>')
    txt(lx + 24, ly + 22 * j + 1, lab, 14)
o.append(f'<line x1="{lx}" y1="{ly + 88}" x2="{lx + 16}" y2="{ly + 88}" stroke="{INK}" stroke-width="2.5" stroke-dasharray="4 3"/>')
txt(lx + 24, ly + 92, "measured (paper)", 14)

# panel B: w along x, step 2
x0, y0, x1, y1 = 830, 70, 1450, 540
txt(x0 - 70, 40, "B  w along x at step 2 (outer face of carrier 1, centre = 0)", 17, weight="bold")
frame(x0, y0, x1, y1, 0, 150, 0, 1.4, [0, 25, 50, 75, 100, 125, 150], [0, 0.2, 0.4, 0.6, 0.8, 1.0, 1.2, 1.4], "x (mm)", "w (mm)")
P = S.get("profiles_step2", {})
for mode, col in (("el", EL), ("ve", VE)):
    if mode not in P:
        continue
    for key, dash, lw in (("w_plate_axis", "7 5", 2.5), ("w_solid_axis", None, 2.5)):
        pts = " ".join(f"{x0 + x / 150 * (x1 - x0):.1f},{y1 - w / 1.4 * (y1 - y0):.1f}" for x, w in zip(P[mode]["x_axis"], P[mode][key]))
        d = f' stroke-dasharray="{dash}"' if dash else ""
        o.append(f'<polyline points="{pts}" fill="none" stroke="{col}" stroke-width="{lw}"{d}/>')
    xe, we = P[mode]["x_axis"][-1], P[mode]["w_solid_axis"][-1]
    txt(x0 + 40, y0 + (34 if mode == "el" else 58), "elastic" if mode == "el" else "viscoelastic", 15, fill=col, weight="bold")
o.append(f'<line x1="{x0 + 14}" y1="{y1 - 24}" x2="{x0 + 54}" y2="{y1 - 24}" stroke="{INK}" stroke-width="2.5"/>')
txt(x0 + 62, y1 - 19, "solid (08)", 14)
o.append(f'<line x1="{x0 + 14}" y1="{y1 - 48}" x2="{x0 + 54}" y2="{y1 - 48}" stroke="{INK}" stroke-width="2.5" stroke-dasharray="7 5"/>')
txt(x0 + 62, y1 - 43, "plate (07)", 14)
txt(20, H - 14, f"verdict (protocol rule |plate/solid - 1| &lt;= 1 % at steps 1-3): plate {S.get('verdict')}", 14)
o.append("</svg>")
svg = R / "viz/chen-nls-compare.svg"
svg.write_text("\n".join(o))
subprocess.run(["rsvg-convert", "-o", str(R / "viz/chen-nls-compare.png"), str(svg)], check=True)
print("written viz/chen-nls-compare.png")
