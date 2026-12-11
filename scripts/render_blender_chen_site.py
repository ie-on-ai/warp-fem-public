"""Blender (headless) site clip of the Chen et al. 2022 wafer (CC BY 4.0 inputs; our model fields): the linear staged
model (05, viscoelastic, viz/chen-field.npz) and the geometrically nonlinear plate (07, viscoelastic, free,
viz/chen-nl-field.npz) side by side, the same quarter wafer, view and magnification, through the process stages.
No words in the frame: numbers with units, a step dot row and symbols only. Light or dark page theme.

  blender -b -P scripts/render_blender_chen_site.py -- frames <light|dark> <dir>
  blender -b -P scripts/render_blender_chen_site.py -- stills <light|dark> <dir> <frame> [<frame> ...]
  python scripts/render_blender_chen_site.py -- check      (no Blender: npz check, W per stage, frame plan, bounds)

Left: linear (05), right: nonlinear plate (07). Drawn: the quarter x >= 0, y >= 0 of the full-wafer drawing geometry
of scripts/chen_export_render.py (carrier 1, RDL/PI film layer, bump-underfill, dies at their layout positions,
mould), with section faces added on the planes y = 0 and x = 0. Every vertex takes w(x, y) of the outer face of
carrier 1 of its model (w - w(centre)); in-plane displacements are not drawn. Deflection x S_W, thickness x ZC
(carrier), x ZF (films), x ZM (mould and dies), as the presentation uses ZC/ZF/ZM. Between solved states the deflection is
interpolated linearly; the parts' entry (films, dies with their bump-underfill, then the mould rising from the layer below) and the grinding are drawing aids.
W per model at steps 1-3 (horizontal bars, filled) against the measured W (hollow bars, Chen et al. 2022):
0.160 / 0.887 / 0.620 mm (results/07-chen-nonlinear.md l. 26). W is the npz stage value, which equals the run
record (results/05/runs/P-ve-n16.json ptp; results/07/runs/nl-ve-h7.5.json W) and is checked here against the
max - min of w over the outer face of carrier 1 (05 l. 160-162).
Frames are 1920 x 1080 PNG; the site encode scales them to 1280 x 720.
"""
import json
import math
import shutil
import sys
from pathlib import Path

import numpy as np

if __name__ == "__main__" and "--" in sys.argv and sys.argv[sys.argv.index("--") + 1] == "check":
    bpy = None
else:
    import bpy
    from mathutils import Matrix, Vector

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
ROOT = _REPO
FIELDS = (ROOT / "viz/chen-field.npz", ROOT / "viz/chen-nl-field.npz")      # left: linear, right: nonlinear
S_W = 40.0                      # deflection magnification
ZC, ZF, ZM = 12.0, 150.0, 12.0  # thickness magnification: carrier; films; mould and dies (as the presentation)
U = 0.1                         # Blender units per drawn mm
FONT = str(__import__("pathlib").Path.home() / "Library/Fonts/Pretendard-SemiBold.otf")
RES = (1920, 1080)
MEAS = {"step1": 0.160, "step2": 0.887, "step3": 0.620}   # Chen et al. 2022, results/07-chen-nonlinear.md l. 26
PAGE = {0: {"step1": 0.128, "step2": 1.493, "step3": 1.006}, 1: {"step1": 0.128, "step2": 1.192, "step3": 0.851}}
SEQ = ["s0", "pi_hot", "step1", "mould_hot", "step2", "step3"]
# regions: 0 carrier 1, 1 films (SiO2/RDL/PI), 2 bump-underfill, 3 dies, 4 mould
VIS = {"s0": (1, 0, 0, 0, 0), "pi_hot": (1, 1, 0, 0, 0), "step1": (1, 1, 0, 0, 0),
       "mould_hot": (1, 1, 1, 1, 1), "step2": (1, 1, 1, 1, 1), "step3": (1, 1, 1, 1, 1)}
THEMES = {
    # gghanji palette; carrier and dies (both Si) blue, films green, bump-underfill red, mould orange
    "light": dict(bg="#F3EDDF", ink="#1C1C1E", layers=("#23438E", "#017939", "#C4181F", "#23438E", "#C25609")),
    "dark": dict(bg="#1E1C1A", ink="#DCD8D4", layers=("#5C8CFF", "#3DDC84", "#FF5C5C", "#5C8CFF", "#FEA413")),
}
SPEC = 0.0                      # no specular sheen (matte), both themes
LIGHT = (0.5, 2.0, 0.9)         # white world (lighting only), key sun, fill sun
# camera: orthographic, looking at the quarter's centre corner from outside both section planes
AZ, EL = -112.0, 20.0           # degrees; azimuth of the camera position about +z from +x
ORTHO = 48.9                    # Blender units across the frame
PANEL_DX = 24.0                 # Blender units between the two quarters along the screen x axis
SHIFT_Y = 1.2                   # camera shift along its y axis (Blender units): the wafers sit above the bars
SHIFT_X = 4.14                  # camera shift along its x axis: the pair centred in the frame
# overlay (pixels in the 1920 x 1080 frame)
DOT_X0, DOT_Y, DOT_DX, DOT_R = 132.0, 112.0, 34.0, 9.0
TEMP_X = DOT_X0 + 5 * DOT_DX + 40.0
BAR_Y = (712.0, 760.0)          # centre lines of the model bar and the measured bar
BAR_H = 30.0
KX = 330.0                      # px per mm of W
STROKE = 4.0
FPS = 30


def lin(h):
    c = [int(h[i:i + 2], 16) / 255 for i in (1, 3, 5)]
    return tuple(((v + 0.055) / 1.055) ** 2.4 if v > 0.04045 else v / 12.92 for v in c)


def mix_hex(a, b, t):
    ca = [int(a[i:i + 2], 16) for i in (1, 3, 5)]
    cb = [int(b[i:i + 2], 16) for i in (1, 3, 5)]
    return "#%02X%02X%02X" % tuple(round(x + (y - x) * t) for x, y in zip(ca, cb))


def smooth(u):
    u = min(max(u, 0.0), 1.0)
    return u * u * (3 - 2 * u)


def ease_out(u):
    u = min(max(u, 0.0), 1.0)
    return 1 - (1 - u) ** 3


# ---------------------------------------------------------------- data and geometry (numpy only)
def load():
    D = [np.load(f) for f in FIELDS]
    for k in ("pos", "zg", "quads", "region"):
        assert np.array_equal(D[0][k], D[1][k]), k             # same drawing geometry
    pos, zg, quads, region = D[0]["pos"], D[0]["zg"], D[0]["quads"], D[0]["region"]
    z = {k: float(D[0][k]) for k in ("z_c", "z_f", "z_m", "z_g")}
    st = [{s["name"]: s for s in json.loads(str(d["stages"]))} for d in D]
    w = [{s: d[f"w_{s}"] for s in SEQ} for d in D]
    # W as 05 defines it (l. 160-162): max - min of w on the outer face of carrier 1 (z = 0), + when the rim is above
    # the centre. The drawing vertices sample that face; the shown number is the npz stage value (= the run record).
    bot = np.flatnonzero(np.isclose(pos[:, 2], 0.0))
    r = np.hypot(pos[bot, 0], pos[bot, 1])
    rim, cen = bot[np.isclose(r, 150.0)], bot[np.argmin(r)]
    for m in (0, 1):
        for s in ("step1", "step2", "step3"):
            ww = w[m][s]
            Wv = np.sign(ww[rim].mean() - ww[cen]) * (ww[bot].max() - ww[bot].min())
            assert round(Wv, 3) == round(st[m][s]["W"], 3) == PAGE[m][s], (m, s, Wv, st[m][s]["W"])
    return pos, zg, quads, region, z, st, w


def quarter(pos, quads, region, eps=1e-6):
    """Quads of the quarter x >= 0, y >= 0, plus section faces on y = 0 and x = 0 for the polar slabs
    (carrier 0, films 1, mould 4) where the full-wafer drawing has none. Outward normals (-y and -x)."""
    inq = (pos[:, 0] >= -eps) & (pos[:, 1] >= -eps)
    keep = inq[quads].all(1)
    Q, R = [quads[keep]], [region[keep]]
    for g in (0, 1, 4):
        vg = np.unique(quads[region == g].ravel())
        zl = np.unique(np.round(pos[vg, 2], 9))
        assert len(zl) == 2, (g, zl)
        for plane in ("y0", "x0"):
            if plane == "y0":
                on = vg[(np.abs(pos[vg, 1]) < eps) & (pos[vg, 0] >= -eps)]; rr = pos[on, 0]
            else:
                on = vg[(np.abs(pos[vg, 0]) < eps) & (pos[vg, 1] >= -eps)]; rr = pos[on, 1]
            # does the drawing already have a face here? (the mould's cut face on y = 0)
            onset = set(on.tolist())
            have = sum(all(v in onset for v in q) for q in quads[region == g])
            if have:
                continue
            lines = []
            for zz in zl:
                sel = on[np.isclose(pos[on, 2], zz)]
                rs = np.round(np.where(plane == "y0", pos[sel, 0], pos[sel, 1]), 9)
                _, first = np.unique(rs, return_index=True)          # one vertex per radius (the centre repeats)
                sel = sel[first]
                lines.append(sel[np.argsort(np.where(plane == "y0", pos[sel, 0], pos[sel, 1]))])
            lo, hi = lines
            assert len(lo) == len(hi) and np.allclose(pos[lo, :2], pos[hi, :2]), (g, plane)
            for i in range(len(lo) - 1):
                q = [lo[i], lo[i + 1], hi[i + 1], hi[i]]          # y0: x-axis then z: normal -y
                Q.append(np.array([q if plane == "y0" else q[::-1]])); R.append(np.array([g]))
    return np.concatenate(Q), np.concatenate(R)


def zmap(zz, z):
    zc, zf = z["z_c"], z["z_f"]
    return np.where(zz <= zc, ZC * zz, np.where(zz <= zf, ZC * zc + ZF * (zz - zc), ZC * zc + ZF * (zf - zc) + ZM * (zz - zf)))


# ---------------------------------------------------------------- timeline
HOLD, TRANS, FADE, RISE, DROP, GROW, END = 24, 30, 6, 15, 15, 12, 60


def timeline():
    """One dict per frame: a, b, s (deflection a -> b), vis, films/dies/mould entry (0..1), grind (0..1), step (dot),
    num (alpha of the temperature), bars (0..1 growth of the W bars), st (stage whose numbers show)."""
    F = []

    def add(**k):
        base = dict(a="s0", b="s0", s=0.0, vis=VIS["s0"], films=1.0, dies=1.0, mould=1.0, grind=0.0, step=0,
                    num=1.0, bars=0.0, st="s0")
        base.update(k)
        F.append(base)

    for j in range(30):
        add()
    for k in range(1, len(SEQ)):
        prev, st = SEQ[k - 1], SEQ[k]
        g_prev = 1.0 if prev == "step3" else 0.0
        out = lambda j: 1.0 - smooth((j + 1) / FADE)                      # numbers of the previous stage fade out
        bars_prev = prev in MEAS
        n = 0
        if st == "pi_hot":                                                # films rise on carrier 1
            for j in range(RISE):
                add(a=prev, b=prev, vis=VIS[st], films=smooth((j + 1) / RISE), step=k, num=0.0, st=st); n += 1
        if st == "mould_hot":                                             # dies rise, then the mould rises
            for j in range(DROP):
                add(a=prev, b=prev, vis=VIS[st], dies=ease_out((j + 1) / DROP), mould=0.0, step=k, num=0.0,
                    bars=out(j) if bars_prev else 0.0, st=prev if j < FADE and bars_prev else st); n += 1
            for j in range(RISE):
                add(a=prev, b=prev, vis=VIS[st], mould=smooth((j + 1) / RISE), step=k, num=0.0, st=st); n += 1
        for j in range(TRANS):
            u = smooth((j + 1) / TRANS)
            fade_prev = bars_prev and n == 0 and j < FADE
            add(a=prev, b=st, s=u, vis=VIS[st], grind=(u if st == "step3" else g_prev), step=k, num=0.0,
                bars=out(j) if fade_prev else 0.0, st=prev if fade_prev else st)
        g = 1.0 if st == "step3" else 0.0
        if st in MEAS:
            hold = GROW + (END if st == "step3" else 33)
            for j in range(hold):
                add(a=st, b=st, vis=VIS[st], grind=g, step=k, num=smooth((j + 1) / FADE),
                    bars=smooth((j + 1) / GROW), st=st)
        else:
            for j in range(HOLD):
                add(a=st, b=st, vis=VIS[st], grind=g, step=k, num=smooth((j + 1) / FADE), st=st)
    return F


def key(f):
    return tuple((k, round(v, 6) if isinstance(v, float) else v) for k, v in sorted(f.items()))


# ---------------------------------------------------------------- camera (shared by the check and Blender)
def camera_basis():
    target = np.array([0.0, 0.0, 2.0])
    az, el, dist = math.radians(AZ), math.radians(EL), 300.0
    loc = target + np.array([dist * math.cos(az) * math.cos(el), dist * math.sin(az) * math.cos(el), dist * math.sin(el)])
    zc = (loc - target) / np.linalg.norm(loc - target)
    xc = np.cross([0.0, 0.0, 1.0], zc); xc /= np.linalg.norm(xc)
    yc = np.cross(zc, xc)
    loc = loc + SHIFT_Y * yc + SHIFT_X * xc
    return loc, xc, yc, zc


def drawn(pos, zg, z, w, f, m, used):
    """Drawn positions (Blender units, before the panel offset) of the vertices `used` of model m at frame f."""
    p = pos[used]
    zz = (1 - f["grind"]) * p[:, 2] + f["grind"] * zg[used]
    ww = (1 - f["s"]) * w[m][f["a"]][used] + f["s"] * w[m][f["b"]][used]
    return np.stack([U * p[:, 0], U * p[:, 1], U * (zmap(zz, z) + S_W * ww)], 1)


def check():
    pos, zg, quads, region, z, st, w = load()
    for m, name in enumerate(("linear (05, P-ve-n16)", "nonlinear plate (07, nl-ve-h7.5)")):
        print(name, " ".join("%s T=%g W=%+.4f" % (s, st[m][s]["T"], st[m][s]["W"]) for s in SEQ))
    Qq, Rq = quarter(pos, quads, region)
    print("quarter quads", len(Qq), "by region", np.bincount(Rq))
    F = timeline()
    print("frames", len(F), "seconds %.2f" % (len(F) / FPS), "unique", len({key(f) for f in F}))
    loc, xc, yc, zc = camera_basis()
    used = np.unique(Qq.ravel())
    allx, ally = [], []
    for s in SEQ:
        for m in (0, 1):
            for g in ((0.0, 1.0) if s == "step3" else (0.0,)):
                f = dict(a=s, b=s, s=0.0, grind=g)
                p = drawn(pos, zg, z, w, f, m, used) + (-1 if m == 0 else 1) * PANEL_DX / 2 * xc
                sx = (p - loc) @ xc; sy = (p - loc) @ yc
                px = (sx / ORTHO + 0.5) * RES[0]; py = (0.5 - sy / (ORTHO * RES[1] / RES[0])) * RES[1]
                allx.append((px.min(), px.max())); ally.append((py.min(), py.max()))
                print("  %-9s m%d grind %.0f: x %4.0f..%4.0f  y %4.0f..%4.0f" % (s, m, g, px.min(), px.max(), py.min(), py.max()))
    print("union x %.0f..%.0f y %.0f..%.0f" % (min(a for a, b in allx), max(b for a, b in allx), min(a for a, b in ally), max(b for a, b in ally)))


# ---------------------------------------------------------------- Blender scene
def build(theme):
    T = THEMES[theme]
    pos, zg, quads, region, z, st, w = load()
    Qq, Rq = quarter(pos, quads, region)
    bpy.ops.wm.read_factory_settings(use_empty=True)
    sc = bpy.context.scene
    sc.render.engine = "BLENDER_EEVEE"
    sc.render.resolution_x, sc.render.resolution_y = RES
    sc.render.resolution_percentage = 100
    sc.render.dither_intensity = 0.0
    sc.render.film_transparent = False
    sc.view_settings.view_transform = "Standard"
    sc.view_settings.look = "None"
    sc.view_settings.exposure = 0.0
    sc.view_settings.gamma = 1.0
    sc.display_settings.display_device = "sRGB"
    sc.render.image_settings.file_format = "PNG"
    sc.render.image_settings.color_mode = "RGB"
    sc.render.image_settings.color_depth = "8"
    try:
        sc.eevee.taa_render_samples = 24
    except Exception:
        pass
    wd = bpy.data.worlds.new("w"); sc.world = wd; wd.use_nodes = True
    nt = wd.node_tree; nt.nodes.clear()
    lp = nt.nodes.new("ShaderNodeLightPath")
    b_light = nt.nodes.new("ShaderNodeBackground"); b_light.inputs[0].default_value = (1, 1, 1, 1)
    b_light.inputs[1].default_value = LIGHT[0]
    b_cam = nt.nodes.new("ShaderNodeBackground"); b_cam.inputs[0].default_value = lin(T["bg"]) + (1.0,)
    b_cam.inputs[1].default_value = 1.0
    mx = nt.nodes.new("ShaderNodeMixShader"); out = nt.nodes.new("ShaderNodeOutputWorld")
    nt.links.new(lp.outputs["Is Camera Ray"], mx.inputs[0])
    nt.links.new(b_light.outputs[0], mx.inputs[1]); nt.links.new(b_cam.outputs[0], mx.inputs[2])
    nt.links.new(mx.outputs[0], out.inputs[0])

    def material(name, hexc, rough=0.55):
        mt = bpy.data.materials.new(name); mt.use_nodes = True
        b = mt.node_tree.nodes["Principled BSDF"]
        b.inputs["Base Color"].default_value = lin(hexc) + (1.0,)
        b.inputs["Roughness"].default_value = rough
        b.inputs["Specular IOR Level"].default_value = SPEC
        return mt

    loc, xc, yc, zc = camera_basis()
    mats = [material(f"m{g}", c) for g, c in enumerate(T["layers"])]
    objs = []                                                     # [model][region] -> (object, mesh, used)
    for m in (0, 1):
        row = []
        for g in range(5):
            sel = Qq[Rq == g]
            used = np.unique(sel.ravel())
            remap = -np.ones(len(pos), int); remap[used] = np.arange(len(used))
            me = bpy.data.meshes.new(f"p{m}{g}")
            me.from_pydata([(0, 0, 0)] * len(used), [], [list(remap[q]) for q in sel])
            me.materials.append(mats[g]); me.update()
            o = bpy.data.objects.new(f"p{m}{g}", me); sc.collection.objects.link(o)
            o.location = Vector(tuple((-1 if m == 0 else 1) * PANEL_DX / 2 * xc))
            row.append((o, me, used))
        objs.append(row)

    z_c, z_f = z["z_c"], z["z_f"]

    def set_state(f):
        for m in (0, 1):
            for g, (o, me, used) in enumerate(objs[m]):
                p = drawn(pos, zg, z, w, f, m, used)
                if g == 1 and f["films"] < 1.0:                     # films rise from the carrier's top
                    ww = (1 - f["s"]) * w[m][f["a"]][used] + f["s"] * w[m][f["b"]][used]
                    zz = z_c + max(f["films"], 0.02) * (pos[used, 2] - z_c)
                    p[:, 2] = U * (zmap(zz, z) + S_W * ww)
                if g in (2, 3) and f["dies"] < 1.0:                 # dies and bump-underfill rise from the films' top
                    ww = (1 - f["s"]) * w[m][f["a"]][used] + f["s"] * w[m][f["b"]][used]
                    zz = z_f + max(f["dies"], 0.02) * (pos[used, 2] - z_f)
                    p[:, 2] = U * (zmap(zz, z) + S_W * ww)
                if g == 4 and f["mould"] < 1.0:                     # mould rises from the films' top
                    ww = (1 - f["s"]) * w[m][f["a"]][used] + f["s"] * w[m][f["b"]][used]
                    zz = z_f + max(f["mould"], 0.02) * (pos[used, 2] - z_f)
                    p[:, 2] = U * (zmap(zz, z) + S_W * ww)
                me.vertices.foreach_set("co", p.ravel())
                me.update()
                o.hide_render = not f["vis"][g] or (g == 4 and f["mould"] <= 0.0)

    sun = bpy.data.lights.new("sun", "SUN"); sun.energy = LIGHT[1]; sun.angle = math.radians(12)
    so = bpy.data.objects.new("sun", sun); sc.collection.objects.link(so)
    so.rotation_euler = (math.radians(45), math.radians(0), math.radians(AZ + 90 - 35))
    fill = bpy.data.lights.new("fill", "SUN"); fill.energy = LIGHT[2]
    fo = bpy.data.objects.new("fill", fill); sc.collection.objects.link(fo)
    fo.rotation_euler = (math.radians(70), math.radians(0), math.radians(AZ + 90 + 60))

    cam = bpy.data.cameras.new("cam"); cam.type = "ORTHO"; cam.ortho_scale = ORTHO
    cam.clip_start, cam.clip_end = 0.1, 1000
    co = bpy.data.objects.new("cam", cam); sc.collection.objects.link(co); sc.camera = co
    co.location = Vector(tuple(loc))
    co.rotation_euler = Matrix((Vector(tuple(xc)), Vector(tuple(yc)), Vector(tuple(zc)))).transposed().to_euler()

    # ---- flat overlay in frame pixels, parented to the camera, emission only
    upp = ORTHO / RES[0]

    def at(px, py, depth=30.0):
        return ((px - RES[0] / 2) * upp, (RES[1] / 2 - py) * upp, -depth)

    def flat(o, color):
        mt = bpy.data.materials.new("flat"); mt.use_nodes = True
        n = mt.node_tree; n.nodes.clear()
        e = n.nodes.new("ShaderNodeEmission"); e.inputs["Color"].default_value = lin(color) + (1.0,)
        oo = n.nodes.new("ShaderNodeOutputMaterial"); n.links.new(e.outputs[0], oo.inputs[0])
        o.data.materials.append(mt); o.parent = co; sc.collection.objects.link(o)
        for attr in ("visible_shadow", "visible_diffuse", "visible_glossy", "visible_transmission", "visible_volume_scatter"):
            if hasattr(o, attr):
                setattr(o, attr, False)
        return e

    def quad(name, color, depth=29.9):
        me = bpy.data.meshes.new(name)
        me.from_pydata([(-0.5, -0.5, 0), (0.5, -0.5, 0), (0.5, 0.5, 0), (-0.5, 0.5, 0)], [], [(0, 1, 2, 3)])
        o = bpy.data.objects.new(name, me)
        return o, flat(o, color)

    def place(o, x0, y0, x1, y1, depth=29.9):
        o.location = at((x0 + x1) / 2, (y0 + y1) / 2, depth)
        o.scale = (max(x1 - x0, 0.01) * upp, max(y1 - y0, 0.01) * upp, 1.0)

    def disc(name, cx, cy, r, color, depth):
        me = bpy.data.meshes.new(name)
        n = 48
        me.from_pydata([(0, 0, 0)] + [(r * upp * math.cos(2 * math.pi * i / n), r * upp * math.sin(2 * math.pi * i / n), 0)
                                      for i in range(n)], [], [(0, i + 1, (i + 1) % n + 1) for i in range(n)])
        o = bpy.data.objects.new(name, me)
        e = flat(o, color); o.location = at(cx, cy, depth)
        return e

    font = bpy.data.fonts.load(FONT)

    def text(name, x, y, size_px, color, align="LEFT"):
        cu = bpy.data.curves.new(name, "FONT"); cu.body = ""; cu.font = font
        cu.size = size_px * upp; cu.align_x = align; cu.align_y = "CENTER"
        o = bpy.data.objects.new(name, cu)
        e = flat(o, color); o.location = at(x, y)
        return cu, o, e

    bg, ink = T["bg"], T["ink"]
    dots = []
    for i in range(len(SEQ)):
        disc(f"dot{i}", DOT_X0 + i * DOT_DX, DOT_Y, DOT_R, ink, 30.0)
        dots.append(disc(f"doti{i}", DOT_X0 + i * DOT_DX, DOT_Y, DOT_R - 3.0, bg, 29.9))
    temp, _, e_temp = text("temp", TEMP_X, DOT_Y, 46, ink)
    # bars under each quarter: x from the quarter's left edge, model bar filled, measured bar hollow (4 strokes)
    bars = []
    for m in (0, 1):
        sx0 = BAR_X0[m]
        zero, e_zero = quad(f"zero{m}", mix_hex(ink, bg, 0.45))
        place(zero, sx0 - 2, BAR_Y[0] - BAR_H / 2 - 8, sx0 + 1, BAR_Y[1] + BAR_H / 2 + 8, 30.0)
        fb, e_fb = quad(f"fb{m}", ink)
        hb = [quad(f"hb{m}{i}", ink) for i in range(4)]
        lm, lmo, e_lm = text(f"lm{m}", 0, BAR_Y[0], 38, ink)
        lx, lxo, e_lx = text(f"lx{m}", 0, BAR_Y[1], 38, ink)
        bars.append(dict(x0=sx0, zero=zero, e_zero=e_zero, fb=fb, e_fb=e_fb, hb=hb, lm=lm, lmo=lmo, e_lm=e_lm, lx=lx, lxo=lxo, e_lx=e_lx))

    def overlay(f):
        for i, e in enumerate(dots):
            e.inputs["Color"].default_value = lin(ink if i <= f["step"] else bg) + (1.0,)
        s = f["st"]
        temp.body = "%d °C" % round(st[0][s]["T"])
        e_temp.inputs["Color"].default_value = lin(mix_hex(bg, ink, f["num"])) + (1.0,)
        g = f["bars"]
        show = g > 0 and s in MEAS
        for m, B in enumerate(bars):
            for o in [B["zero"], B["fb"], B["lmo"], B["lxo"]] + [h[0] for h in B["hb"]]:
                o.hide_render = not show
            if not show:
                continue
            x0, Wm, Wx = B["x0"], st[m][s]["W"], MEAS[s]
            col = lin(mix_hex(bg, ink, g)) + (1.0,)
            B["e_zero"].inputs["Color"].default_value = lin(mix_hex(bg, ink, 0.55 * g)) + (1.0,)
            y0, y1 = BAR_Y[0] - BAR_H / 2, BAR_Y[0] + BAR_H / 2
            place(B["fb"], x0, y0, x0 + KX * Wm * g, y1)
            B["e_fb"].inputs["Color"].default_value = col
            y0, y1 = BAR_Y[1] - BAR_H / 2, BAR_Y[1] + BAR_H / 2
            xe = x0 + KX * Wx * g
            place(B["hb"][0][0], x0, y0, x0 + STROKE, y1)
            place(B["hb"][1][0], xe - STROKE, y0, xe, y1)
            place(B["hb"][2][0], x0, y0, xe, y0 + STROKE)
            place(B["hb"][3][0], x0, y1 - STROKE, xe, y1)
            for h in B["hb"]:
                h[1].inputs["Color"].default_value = col
            B["lm"].body = "%.3f mm" % Wm
            B["lmo"].location = at(x0 + KX * Wm * g + 18, BAR_Y[0] - 3)
            B["e_lm"].inputs["Color"].default_value = col
            B["lx"].body = "%.3f mm" % Wx
            B["lxo"].location = at(xe + 18, BAR_Y[1] - 3)
            B["e_lx"].inputs["Color"].default_value = col

    return set_state, overlay


BAR_X0 = (110.0, 1050.0)        # left ends of the bars of the left and right quarter (pixels)


def render(path):
    bpy.context.scene.render.filepath = str(path)
    bpy.ops.render.render(write_still=True)


def main():
    argv = sys.argv[sys.argv.index("--") + 1:]
    if argv[0] == "check":
        check()
        return
    F = timeline()
    theme, out = argv[1], Path(argv[2]); out.mkdir(parents=True, exist_ok=True)
    set_state, overlay = build(theme)
    if argv[0] == "stills":
        for idx in [int(a) for a in argv[3:]]:
            idx = idx if idx >= 0 else len(F) + idx
            f = F[idx]; set_state(f); overlay(f); render(out / ("still-%04d.png" % idx))
        return
    prev, prev_path = None, None
    for i, f in enumerate(F):
        p = out / ("f%04d.png" % i)
        k = key(f)
        if k == prev:
            shutil.copyfile(prev_path, p)
        else:
            set_state(f); overlay(f); render(p)
        prev, prev_path = k, p
    print("frames", len(F))


main()
