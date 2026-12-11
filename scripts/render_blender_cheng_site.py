"""Blender (headless) site clip of the staged FCCSP model (Cheng et al. 2023 inputs, CC BY 4.0; our warp result).
No words in the frame: numbers with units, a step dot row and symbols only. Light or dark page theme.

  blender -b -P scripts/render_blender_cheng_site.py -- frames <light|dark> <dir>
  blender -b -P scripts/render_blender_cheng_site.py -- stills <light|dark> <dir> <frame> [<frame> ...]
  blender -b -P scripts/render_blender_cheng_site.py -- timeline          (print the frame plan, no render)

Reads viz/cheng-field.npz (scripts/cheng_export_render.py): half package (y >= 0), cut at y = 0, TV1, baseline
inputs, 'aligned' N = 12; W = ptp of the substrate's bottom-face uz. Same geometry, camera direction and magnification
(displacement x10, thickness x5) as scripts/render_blender_cheng.py, which stays the presentation version; wider view and
softer lighting (see LIGHT).
Between solved stages the displacement is interpolated linearly (a drawing aid; only the stage states are solved);
the numbers show only at the solved stages. The die drop and the mould fill are drawing aids too.
At the end the measured TV1 warpage (49.4 um, Cheng et al. 2023; results/03-cheng2023-warp.md) appears as a hollow
bar beside the model's filled bar, on the same scale.
Frames are 1920 x 1080 PNG; the site encode scales them to 1280 x 720.
"""
import json
import math
import shutil
import sys
from pathlib import Path

import bmesh
import bpy
import numpy as np
from mathutils import Matrix, Vector

SCALE = 10.0          # displacement magnification (as the presentation version)
ZS = 5.0              # thickness magnification (as the presentation version)
FONT = str(__import__("pathlib").Path.home() / "Library/Fonts/Pretendard-SemiBold.otf")
_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
FIELD = _REPO / "viz/cheng-field.npz"
RES = (1920, 1080)
ORTHO = 28.6          # wider than the presentation's 23: the whole process fits above the bottom quarter
SHIFT = (2.086, -0.849)   # camera shift along its x and y axes (scene units): package left of the gauge
W_MEAS = 49.4         # measured TV1 warpage, um (results/03-cheng2023-warp.md, table "Measured")
LAYERS_DECK = ("#5E8F6B", "#B07D3C", "#3F6FA8", "#E8892B")    # substrate, bump layer, die, mould (presentation colours)
THEMES = {
    # light: as rendered, every layer keeps >= 3:1 against the page where it meets it (3-5 px inside the outline,
    # all frames). Needs the specular off (SPEC below: the sheen alone lifts lit top faces past 3:1) and, at the same
    # hue and saturation, a darker substrate (HLS lightness 0.465 -> 0.406) and mould (0.539 -> 0.396); bump layer and
    # die keep the presentation colours.
    "light": dict(bg="#F3EDDF", ink="#1C1C1E", layers=("#527D5D", "#B07D3C", "#3F6FA8", "#B66414"), spec=0.0),
    # dark: the same hue and saturation, HLS lightness +0.07 / +0.07 / +0.10 / +0 so that, as rendered, every layer
    # keeps >= 3:1 against the page where it meets it (measured on the frames: >= 3.0:1); Blender's default specular
    "dark": dict(bg="#1E1C1A", ink="#DCD8D4", layers=("#70A17D", "#C28F4D", "#5989C1", "#E8892B"), spec=None),
}
# lighting: white world (seen by lighting only, never by the camera), key sun, fill sun. Softer than the presentation's
# (1.0, 2.8, 1.0), whose washed-out top faces nearly vanish against the cream page; the faces render closer to the
# layer colours.
LIGHT = (0.5, 2.4, 1.0)
# gauge (pixels in the 1920 x 1080 frame): zero line at Y0, K px per um
Y0, K = 760.0, 1.5
BAR_M = (1545.0, 1585.0)      # model bar, filled
BAR_X = (1605.0, 1645.0)      # measured bar, hollow
LAB_X = 1690.0
STROKE = 4.0
DOT_X0, DOT_Y, DOT_DX, DOT_R = 132.0, 112.0, 34.0, 9.0
TEMP_X = DOT_X0 + 4 * DOT_DX + 40.0
FPS = 30


def lin(h):
    c = [int(h[i:i + 2], 16) / 255 for i in (1, 3, 5)]
    return tuple(((v + 0.055) / 1.055) ** 2.4 if v > 0.04045 else v / 12.92 for v in c)


def mix_hex(a, b, t):
    """sRGB mix a -> b (t = 0..1), returned as linear RGBA for an emission colour."""
    ca = [int(a[i:i + 2], 16) for i in (1, 3, 5)]
    cb = [int(b[i:i + 2], 16) for i in (1, 3, 5)]
    c = [round(x + (y - x) * t) for x, y in zip(ca, cb)]
    return lin("#%02X%02X%02X" % tuple(c)) + (1.0,)


def smooth(u):
    u = min(max(u, 0.0), 1.0)
    return u * u * (3 - 2 * u)


def ease_out(u):
    u = min(max(u, 0.0), 1.0)
    return 1 - (1 - u) ** 3


# ---------------------------------------------------------------- timeline
SEQ = ["S0", "S1", "S2", "S3", "S4"]
VIS = {"S0": (1, 0, 0, 0), "S1": (1, 1, 1, 0), "S2": (1, 1, 1, 0), "S3": (1, 1, 1, 1), "S4": (1, 1, 1, 1)}
HOLD, TRANS, FADE, DROP, FILL, MEAS, END = 36, 36, 6, 15, 20, 20, 60


def timeline():
    """One dict per frame. a/b/s: displacement state; vis; die (drop 0..1); fill (mould 0..1); step; num: alpha of
    the stage numbers; meas: alpha/growth of the measured bar."""
    F = []

    def add(**k):
        base = dict(a="S0", b="S0", s=0.0, vis=VIS["S0"], die=1.0, fill=1.0, step=0, num=1.0, meas=0.0, st="S0")
        base.update(k)
        F.append(base)

    for k, st in enumerate(SEQ):
        # entry of new parts (die and bump at S1, mould at S3), numbers fading in
        if st == "S1":
            for j in range(DROP):
                add(a=st, b=st, vis=VIS[st], die=ease_out((j + 1) / DROP), step=k, num=smooth((j + 1) / FADE), st=st)
        if st == "S3":
            for j in range(FILL):
                add(a=st, b=st, vis=VIS[st], fill=smooth((j + 1) / FILL), step=k, num=smooth((j + 1) / FADE), st=st)
        entered = st in ("S1", "S3")
        for j in range(HOLD - (0 if not entered else 6)):
            num = 1.0 if (entered or k == 0) else smooth((j + 1) / FADE)
            add(a=st, b=st, vis=VIS[st], step=k, num=num, st=st)
        if k + 1 < len(SEQ):
            nxt = SEQ[k + 1]
            for j in range(TRANS):
                u = smooth((j + 1) / TRANS)
                add(a=st, b=nxt, s=u, vis=VIS[st], step=k, num=1.0 - smooth((j + 1) / FADE), st=st)
    for j in range(MEAS):
        add(a="S4", b="S4", vis=VIS["S4"], step=4, meas=smooth((j + 1) / MEAS), st="S4")
    for j in range(END):
        add(a="S4", b="S4", vis=VIS["S4"], step=4, meas=1.0, st="S4")
    return F


# ---------------------------------------------------------------- scene
def build(theme):
    T = THEMES[theme]
    d = np.load(FIELD)
    pos, quads, region = d["pos"], d["quads"], d["region"]
    stages = json.loads(str(d["stages"]))
    by = {s["name"]: s for s in stages}
    disp = {s["name"]: d[f"d_{s['name']}"] for s in stages}
    bot = np.flatnonzero(np.isclose(pos[:, 2], 0.0))          # substrate bottom face: W = ptp of uz here
    for s in stages:                                          # the npz W is this ptp; check before drawing it
        u = disp[s["name"]][bot, 2]
        assert abs(1000 * (u.max() - u.min()) - s["W"]) < 1e-9, s
    z_sub = pos[np.unique(quads[region == 0].ravel()), 2].max()   # substrate top = mould bottom (0.168 mm)

    bpy.ops.wm.read_factory_settings(use_empty=True)
    sc = bpy.context.scene
    sc.render.engine = "BLENDER_EEVEE"
    sc.render.resolution_x, sc.render.resolution_y = RES
    sc.render.resolution_percentage = 100
    sc.render.dither_intensity = 0.0                          # no noise: the background stays the exact page colour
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
    # world: the camera sees the flat page colour; lighting stays the presentation's white world
    w = bpy.data.worlds.new("w"); sc.world = w; w.use_nodes = True
    nt = w.node_tree; nt.nodes.clear()
    lp = nt.nodes.new("ShaderNodeLightPath")
    b_light = nt.nodes.new("ShaderNodeBackground"); b_light.inputs[0].default_value = (1, 1, 1, 1)
    b_light.inputs[1].default_value = LIGHT[0]
    b_cam = nt.nodes.new("ShaderNodeBackground"); b_cam.inputs[0].default_value = lin(T["bg"]) + (1.0,)
    b_cam.inputs[1].default_value = 1.0
    mx = nt.nodes.new("ShaderNodeMixShader")
    out = nt.nodes.new("ShaderNodeOutputWorld")
    nt.links.new(lp.outputs["Is Camera Ray"], mx.inputs[0])
    nt.links.new(b_light.outputs[0], mx.inputs[1])
    nt.links.new(b_cam.outputs[0], mx.inputs[2])
    nt.links.new(mx.outputs[0], out.inputs[0])

    def material(name, hexc, rough=0.55):
        m = bpy.data.materials.new(name)
        m.use_nodes = True
        b = m.node_tree.nodes["Principled BSDF"]
        b.inputs["Base Color"].default_value = lin(hexc) + (1.0,)
        b.inputs["Roughness"].default_value = rough
        if T["spec"] is not None:
            b.inputs["Specular IOR Level"].default_value = T["spec"]
        return m

    objs = []
    for g, col in enumerate(T["layers"]):
        sel = np.flatnonzero(region == g)
        used = np.unique(quads[sel].ravel())
        remap = -np.ones(len(pos), int); remap[used] = np.arange(len(used))
        me = bpy.data.meshes.new(f"part{g}")
        me.from_pydata([(0, 0, 0)] * len(used), [], [list(remap[q]) for q in quads[sel]])
        me.materials.append(material(f"m{g}", col))
        me.update()
        o = bpy.data.objects.new(f"part{g}", me); sc.collection.objects.link(o)
        objs.append((o, me, used))

    def set_state(f):
        u = (1 - f["s"]) * disp[f["a"]] + f["s"] * disp[f["b"]]
        p = pos + SCALE * u
        p[:, 2] = ZS * pos[:, 2] + SCALE * u[:, 2]
        # The parts share their interface vertices, so the drop and the fill move each part's own copy only.
        for g, (o, me, used) in enumerate(objs):
            q = p[used].copy()
            if g in (1, 2) and f["die"] < 1.0:               # die and bump layer drop onto the substrate
                q[:, 2] += 2.2 * (1.0 - f["die"])
            if g == 3 and f["fill"] < 1.0:                    # mould rises from the substrate top
                q[:, 2] = ZS * (z_sub + max(f["fill"], 0.02) * (pos[used, 2] - z_sub)) + SCALE * u[used, 2]
                # the squeezed mould over the die would share the cut plane y = 0 with the die's and bump layer's
                # front faces (z-fighting); set its cut face back by 0.01 (under a pixel) while it rises
                q[pos[used, 1] == 0.0, 1] += 0.01
            me.vertices.foreach_set("co", q.ravel())
            me.update()
            o.hide_render = not f["vis"][g]
        ub = u[bot, 2]
        return 1000.0 * (ub.max() - ub.min())               # W of the drawn state, um

    sun = bpy.data.lights.new("sun", "SUN"); sun.energy = LIGHT[1]; sun.angle = math.radians(12)
    so = bpy.data.objects.new("sun", sun); sc.collection.objects.link(so)
    so.rotation_euler = (math.radians(55), math.radians(0), math.radians(-35))
    fill = bpy.data.lights.new("fill", "SUN"); fill.energy = LIGHT[2]
    fo = bpy.data.objects.new("fill", fill); sc.collection.objects.link(fo)
    fo.rotation_euler = (math.radians(80), math.radians(0), math.radians(160))

    cam = bpy.data.cameras.new("cam"); cam.type = "ORTHO"; cam.ortho_scale = ORTHO
    cam.clip_start, cam.clip_end = 0.1, 300
    co = bpy.data.objects.new("cam", cam); sc.collection.objects.link(co); sc.camera = co
    target = Vector((0.0, 3.0, 0.4))
    az, el, dist = math.radians(-22), math.radians(24), 80
    co.location = target + Vector((dist * math.sin(az) * math.cos(el), -dist * math.cos(az) * math.cos(el), dist * math.sin(el)))
    zc = (co.location - target).normalized()
    xc = Vector((0, 0, 1)).cross(zc).normalized()
    yc = zc.cross(xc)
    co.rotation_euler = Matrix((xc, yc, zc)).transposed().to_euler()
    co.location = co.location + SHIFT[0] * xc + SHIFT[1] * yc

    # ---- flat overlay, placed in frame pixels (1920 x 1080), parented to the camera, emission only
    upp = ORTHO / RES[0]                                      # scene units per pixel

    def at(px, py, depth=30.0):
        return ((px - RES[0] / 2) * upp, (RES[1] / 2 - py) * upp, -depth)

    def flat(o, color, depth=30.0):
        m = bpy.data.materials.new("flat"); m.use_nodes = True
        n = m.node_tree; n.nodes.clear()
        e = n.nodes.new("ShaderNodeEmission"); e.inputs["Color"].default_value = lin(color) + (1.0,)
        e.inputs["Strength"].default_value = 1.0
        oo = n.nodes.new("ShaderNodeOutputMaterial"); n.links.new(e.outputs[0], oo.inputs[0])
        o.data.materials.append(m)
        o.parent = co
        sc.collection.objects.link(o)
        for attr in ("visible_shadow", "visible_diffuse", "visible_glossy", "visible_transmission", "visible_volume_scatter"):
            if hasattr(o, attr):
                setattr(o, attr, False)
        return e

    def rect(name, x0, y0, x1, y1, color, depth=30.0):
        me = bpy.data.meshes.new(name)
        me.from_pydata([(-0.5, -0.5, 0), (0.5, -0.5, 0), (0.5, 0.5, 0), (-0.5, 0.5, 0)], [], [(0, 1, 2, 3)])
        o = bpy.data.objects.new(name, me)
        e = flat(o, color, depth)
        o.location = at((x0 + x1) / 2, (y0 + y1) / 2, depth)
        o.scale = ((x1 - x0) * upp, (y1 - y0) * upp, 1.0)
        return o, e

    def disc(name, cx, cy, r, color, depth=30.0):
        bm = bmesh.new(); bmesh.ops.create_circle(bm, cap_ends=True, segments=48, radius=r * upp)
        me = bpy.data.meshes.new(name); bm.to_mesh(me); bm.free()
        o = bpy.data.objects.new(name, me)
        e = flat(o, color, depth)
        o.location = at(cx, cy, depth)
        return o, e

    def text(name, x, y, size_px, color, align="LEFT"):
        cu = bpy.data.curves.new(name, "FONT"); cu.body = ""; cu.font = font
        cu.size = size_px * upp; cu.align_x = align; cu.align_y = "CENTER"
        o = bpy.data.objects.new(name, cu)
        e = flat(o, color)
        o.location = at(x, y)
        return cu, e

    font = bpy.data.fonts.load(FONT)
    bg, ink = T["bg"], T["ink"]
    # step dots: outer ring in ink, inner disc in ink (done) or page colour (to come)
    dots = []
    for i in range(5):
        disc(f"dot{i}", DOT_X0 + i * DOT_DX, DOT_Y, DOT_R, ink, 30.0)
        _, e_in = disc(f"doti{i}", DOT_X0 + i * DOT_DX, DOT_Y, DOT_R - 3.0, bg, 29.9)
        dots.append(e_in)
    temp, e_temp = text("temp", TEMP_X, DOT_Y, 46, ink)
    # gauge
    rect("zero", BAR_M[0] - 14, Y0, BAR_X[1] + 14, Y0 + 3, mix_hex_hex(ink, bg, 0.45))
    bar_m, _ = rect("barm", BAR_M[0], Y0 - 10, BAR_M[1], Y0, ink, 29.95)
    lab_m, e_lab_m = text("labm", LAB_X, Y0, 40, ink)
    lead_m, e_lead_m = rect("leadm", BAR_M[1] + 6, Y0 - 1, LAB_X - 10, Y0 + 1, ink, 29.95)
    # measured: hollow bar (four strokes), its leader and label
    hm = [rect(f"hm{i}", 0, 0, 1, 1, ink, 29.9) for i in range(4)]
    lead_x, e_lead_x = rect("leadx", BAR_X[1] + 6, Y0 - 1, LAB_X - 10, Y0 + 1, ink, 29.95)
    lab_x, e_lab_x = text("labx", LAB_X, Y0, 40, ink)
    lab_x.body = "%.1f µm" % W_MEAS

    def place_rect(o, x0, y0, x1, y1, depth=29.9):
        h = max(y1 - y0, 0.01)
        o.location = at((x0 + x1) / 2, (y0 + y1) / 2, depth)
        o.scale = ((x1 - x0) * upp, h * upp, 1.0)

    def overlay(f, Wd):
        st = f["st"]
        for i, e in enumerate(dots):
            e.inputs["Color"].default_value = lin(ink if i <= f["step"] else bg) + (1.0,)
        a = f["num"]
        temp.body = "%d °C" % round(by[st]["T"])
        e_temp.inputs["Color"].default_value = mix_hex(bg, ink, a)
        # model bar follows the drawn state; its number shows at the solved stages only
        ytop = Y0 - K * Wd
        place_rect(bar_m, BAR_M[0], ytop, BAR_M[1], Y0, 29.95)
        lab_m.body = "%.1f µm" % by[st]["W"]
        lab_m_obj = bpy.data.objects["labm"]
        lab_m_obj.location = at(LAB_X, ytop - 4)
        e_lab_m.inputs["Color"].default_value = mix_hex(bg, ink, a)
        place_rect(lead_m, BAR_M[1] + 6, ytop - 1, LAB_X - 12, ytop + 1, 29.95)
        e_lead_m.inputs["Color"].default_value = mix_hex(bg, ink, 0.55 * a)
        # measured, on the same scale, growing in at the end
        g = f["meas"]
        yx = Y0 - K * W_MEAS * g
        show = g > 0
        for o, _ in hm + [(lead_x, None)]:
            o.hide_render = not show
        bpy.data.objects["labx"].hide_render = not show
        if show:
            x0, x1 = BAR_X
            place_rect(hm[0][0], x0, yx, x0 + STROKE, Y0)              # left
            place_rect(hm[1][0], x1 - STROKE, yx, x1, Y0)              # right
            place_rect(hm[2][0], x0, yx, x1, yx + STROKE)              # top
            place_rect(hm[3][0], x0, Y0 - STROKE, x1, Y0)              # bottom
            place_rect(lead_x, BAR_X[1] + 6, yx - 1, LAB_X - 12, yx + 1, 29.95)
            e_lead_x.inputs["Color"].default_value = mix_hex(bg, ink, 0.55 * g)
            bpy.data.objects["labx"].location = at(LAB_X, yx - 4)
            e_lab_x.inputs["Color"].default_value = mix_hex(bg, ink, g)

    return set_state, overlay, by


def mix_hex_hex(a, b, t):
    ca = [int(a[i:i + 2], 16) for i in (1, 3, 5)]
    cb = [int(b[i:i + 2], 16) for i in (1, 3, 5)]
    return "#%02X%02X%02X" % tuple(round(x + (y - x) * t) for x, y in zip(ca, cb))


def render(path):
    bpy.context.scene.render.filepath = str(path)
    bpy.ops.render.render(write_still=True)


def key(f):
    return (f["a"], f["b"], round(f["s"], 6), f["vis"], round(f["die"], 6), round(f["fill"], 6), f["step"],
            round(f["num"], 4), round(f["meas"], 4), f["st"])


def main():
    argv = sys.argv[sys.argv.index("--") + 1:]
    F = timeline()
    if argv[0] == "timeline":
        print("frames", len(F), "seconds %.2f" % (len(F) / FPS), "unique", len({key(f) for f in F}))
        for i, f in enumerate(F):
            print(i, f["st"], f["a"], f["b"], "%.3f" % f["s"], "die %.2f fill %.2f num %.2f meas %.2f" % (f["die"], f["fill"], f["num"], f["meas"]))
        return
    theme, out = argv[1], Path(argv[2]); out.mkdir(parents=True, exist_ok=True)
    set_state, overlay, by = build(theme)
    if argv[0] == "stills":
        for idx in [int(a) for a in argv[3:]]:
            idx = idx if idx >= 0 else len(F) + idx
            f = F[idx]; Wd = set_state(f); overlay(f, Wd); render(out / ("still-%04d.png" % idx))
        return
    prev, prev_path = None, None
    for i, f in enumerate(F):
        p = out / ("f%04d.png" % i)
        k = key(f)
        if k == prev:
            shutil.copyfile(prev_path, p)
        else:
            Wd = set_state(f); overlay(f, Wd); render(p)
        prev, prev_path = k, p
    print("frames", len(F))


main()
