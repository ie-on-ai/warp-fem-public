"""Blender (headless) renderer for the Hu et al. 2026 RDL-first panel, model P (our warp result).

  blender -b -P scripts/render_blender_hu.py -- still  viz/hu-still.png
  blender -b -P scripts/render_blender_hu.py -- frames <dir> [hold=12] [move=24]

Reads viz/hu-render.npz (scripts/hu_export_render.py). Full 600 x 700 mm panel, front quarter cut away
to show the section. The glass carrier is drawn with its thickness x10; the RDL build-up as one band
of fixed drawn thickness on top, coloured by what it contains; the true layer stack is the inset on
the right (not to scale, true thicknesses written). Displacement x2. Between solved stages the
displacement is interpolated linearly (a drawing aid; only the stage states are solved).
Style follows scripts/render_blender_cheng_large.py (large text, measured value on the frame where the
paper gives one, scales stated).
"""
import json
import math
import sys
from pathlib import Path

import bmesh
import bpy
import numpy as np
from mathutils import Matrix, Vector

U = 0.085             # Blender units per mm
SCALE = 5.0           # displacement magnification
TZ = 10.0             # glass thickness magnification
BAND = 3.0            # drawn thickness of the RDL band, mm
FONT = "/System/Library/Fonts/AppleSDGothicNeo.ttc"
FONT_LATIN = "/System/Library/Fonts/Helvetica.ttc"
_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
FIELD = _REPO / "viz/hu-render.npz"
RES = (1920, 1080)
C_GLASS, C_WAL, C_REL, C_DIEL, C_CU = "#8FA3B5", "#7E5AA6", "#B79AD6", "#5E8F6B", "#C8834A"
C_TEXT, C_GREY, C_RED = "#1F2933", "#5B6670", "#B42318"
STAGE_TXT = {"g360": "360 °C: WAL(질화규소) 증착", "a_rel": "230 °C: 이형층 도포", "step1": "1단계 후 25 °C",
             "b_cure": "230 °C: RP1 유전체 경화", "step2": "2단계 후 25 °C",
             "c_cure": "230 °C: RM1 구리(25 °C 도금) 위 RP2 경화", "step3": "3단계 후 25 °C",
             "d_cure": "230 °C: RM2 구리 위 RP3 경화", "step4": "4단계 후 25 °C",
             "e_cure": "230 °C: RM3 구리 위 RP4 경화", "step5": "5단계 후 25 °C (최종)"}
# inset layers: (key, label, true thickness, colour, first stage where it exists)
LAYERS = [("glass", "유리 캐리어", "1100 µm", C_GLASS, "g360"), ("wal", "WAL", "0.91 µm", C_WAL, "g360"),
          ("rel", "이형층", "1.56 µm", C_REL, "a_rel"), ("rp1", "RP1 유전체", "9.1 µm", C_DIEL, "b_cure"),
          ("rm1", "RM1 구리 26.6 %", "9.1 µm", C_CU, "c_cure"), ("rp2", "RP2 유전체", "3.9 µm", C_DIEL, "c_cure"),
          ("rm2", "RM2 구리 10.4 %", "5.2 µm", C_CU, "d_cure"), ("rp3", "RP3 유전체", "3.9 µm", C_DIEL, "d_cure"),
          ("rm3", "RM3 구리 5.4 %", "5.2 µm", C_CU, "e_cure"), ("rp4", "RP4 유전체", "3.9 µm", C_DIEL, "e_cure")]
ORDER = ["g360", "a_rel", "step1", "b_cure", "step2", "c_cure", "step3", "d_cure", "step4", "e_cure", "step5"]


def srgb(h):
    c = [int(h[i:i + 2], 16) / 255 for i in (1, 3, 5)]
    return tuple(((v + 0.055) / 1.055) ** 2.4 if v > 0.04045 else v / 12.92 for v in c) + (1.0,)


def material(name, hexc, rough=0.5):
    m = bpy.data.materials.new(name)
    m.use_nodes = True
    b = m.node_tree.nodes["Principled BSDF"]
    b.inputs["Base Color"].default_value = srgb(hexc)
    b.inputs["Roughness"].default_value = rough
    return m


def emissive(name, hexc):
    m = bpy.data.materials.new(name)
    m.use_nodes = True
    nt = m.node_tree
    nt.nodes.clear()
    e = nt.nodes.new("ShaderNodeEmission")
    e.inputs["Color"].default_value = srgb(hexc)
    out = nt.nodes.new("ShaderNodeOutputMaterial")
    nt.links.new(e.outputs[0], out.inputs[0])
    return m


def build():
    d = np.load(FIELD)
    X, Y, bot, top, cu = d["X"], d["Y"], d["bot"], d["top"], d["cu"]
    stages = json.loads(str(d["stages"]))
    sidx = {s["name"]: i for i, s in enumerate(stages)}
    tg = float(d["t_glass"])
    nX, nY = len(X), len(Y)
    cx, cy = 0.5 * (X[1:] + X[:-1]), 0.5 * (Y[1:] + Y[:-1])
    keep = ~((cx[:, None] < 0) & (cy[None, :] < 0))           # front quarter cut away
    ix0 = int(np.flatnonzero(np.isclose(X, 0))[0]); iy0 = int(np.flatnonzero(np.isclose(Y, 0))[0])

    bpy.ops.wm.read_factory_settings(use_empty=True)
    sc = bpy.context.scene
    sc.render.engine = "BLENDER_EEVEE"
    sc.render.resolution_x, sc.render.resolution_y = RES
    sc.render.resolution_percentage = 100
    sc.view_settings.view_transform = "Standard"
    try:
        sc.eevee.taa_render_samples = 24
    except Exception:
        pass
    w = bpy.data.worlds.new("w"); sc.world = w; w.use_nodes = True
    bg = w.node_tree.nodes["Background"]
    bg.inputs[0].default_value = (1, 1, 1, 1); bg.inputs[1].default_value = 1.0

    # vertex sets: (surface, i, j, level) with level 0 glass bottom, 1 glass top, 2 band top
    def slab_faces(levels, top_cells_mask, with_bottom):
        verts, vi, faces = [], {}, []

        def v(i, j, lev):
            k = (i, j, lev)
            if k not in vi:
                vi[k] = len(verts); verts.append(k)
            return vi[k]
        lo, hi = levels
        for i in range(nX - 1):
            for j in range(nY - 1):
                if not keep[i, j]:
                    continue
                if top_cells_mask is None or top_cells_mask[i, j]:
                    faces.append([v(i, j, hi), v(i + 1, j, hi), v(i + 1, j + 1, hi), v(i, j + 1, hi)])
                if with_bottom:
                    faces.append([v(i, j, lo), v(i, j + 1, lo), v(i + 1, j + 1, lo), v(i + 1, j, lo)])
        if top_cells_mask is None:
            # outer walls and cut walls
            edges = []
            for i in range(nX - 1):
                edges.append(((i, nY - 1), (i + 1, nY - 1)))                        # back y = +350
                if cx[i] > 0:
                    edges.append(((i + 1, 0), (i, 0)))                             # front y = -350, right half
                else:
                    edges.append(((i + 1, iy0), (i, iy0)))                         # cut wall y = 0, left half
            for j in range(nY - 1):
                edges.append(((nX - 1, j + 1), (nX - 1, j)))                       # right x = +300
                if cy[j] > 0:
                    edges.append(((0, j), (0, j + 1)))                             # left x = -300, back half
                else:
                    edges.append(((ix0, j), (ix0, j + 1)))                         # cut wall x = 0, front half
            for (a, b) in edges:
                faces.append([v(*a, lo), v(*b, lo), v(*b, hi), v(*a, hi)])
        return verts, faces

    objs = []

    def make(name, levels, mask, with_bottom, col):
        verts, faces = slab_faces(levels, mask, with_bottom)
        me = bpy.data.meshes.new(name)
        me.from_pydata([(0, 0, 0)] * len(verts), [], faces)
        me.materials.append(material("m" + name, col))
        me.update()
        o = bpy.data.objects.new(name, me); sc.collection.objects.link(o)
        objs.append((o, me, np.array(verts)))
        return o
    o_glass = make("glass", (0, 1), None, True, C_GLASS)
    o_wal = make("band_wal", (1, 2), None, False, C_WAL)
    o_diel = make("band_diel", (1, 2), None, False, C_DIEL)
    o_cu = make("band_cu", (3, 3), cu, False, C_CU)            # copper regions drawn on the band top

    def set_state(a, b, s, vis):
        ua, ub = sidx[a], sidx[b]
        ubot = (1 - s) * bot[ua] + s * bot[ub]
        utop = (1 - s) * top[ua] + s * top[ub]
        for o, me, vv in objs:
            i, j, lev = vv[:, 0], vv[:, 1], vv[:, 2]
            u = np.where((lev == 0)[:, None], ubot[i, j], utop[i, j])
            zv = np.select([lev == 0, lev == 1, lev == 2, lev == 3], [0.0, TZ * tg, TZ * tg + BAND, TZ * tg + BAND + 0.08])
            p = np.stack([X[i] + SCALE * u[:, 0], Y[j] + SCALE * u[:, 1], zv + SCALE * u[:, 2]], 1) * U
            me.vertices.foreach_set("co", p.ravel())
            me.update()
        o_glass.hide_render = False
        o_wal.hide_render = not vis["wal"]
        o_diel.hide_render = not vis["diel"]
        o_cu.hide_render = not vis["cu"]

    sun = bpy.data.lights.new("sun", "SUN"); sun.energy = 2.6; sun.angle = math.radians(10)
    so = bpy.data.objects.new("sun", sun); sc.collection.objects.link(so)
    so.rotation_euler = (math.radians(50), math.radians(0), math.radians(-30))
    fill = bpy.data.lights.new("fill", "SUN"); fill.energy = 1.1
    fo = bpy.data.objects.new("fill", fill); sc.collection.objects.link(fo)
    fo.rotation_euler = (math.radians(75), math.radians(0), math.radians(150))

    cam = bpy.data.cameras.new("cam"); cam.type = "ORTHO"; cam.ortho_scale = 132.0
    cam.clip_start, cam.clip_end = 0.1, 800
    co = bpy.data.objects.new("cam", cam); sc.collection.objects.link(co); sc.camera = co
    target = Vector((0.0, 0.0, 0.5))
    az, el, dist = math.radians(-38), math.radians(30), 300
    co.location = target + Vector((dist * math.sin(az) * math.cos(el), -dist * math.cos(az) * math.cos(el), dist * math.sin(el)))
    zc = (co.location - target).normalized()
    xc = Vector((0, 0, 1)).cross(zc).normalized()
    yc = zc.cross(xc)
    co.rotation_euler = Matrix((xc, yc, zc)).transposed().to_euler()
    co.location = co.location + 25.0 * xc - 2.0 * yc        # shift so the panel sits left, inset right

    font = bpy.data.fonts.load(FONT)
    font_latin = bpy.data.fonts.load(FONT_LATIN)

    def text(body, x, y, size, color=C_TEXT, align="LEFT", latin=False):
        cu_ = bpy.data.curves.new("txt", "FONT"); cu_.body = body; cu_.font = font_latin if latin else font
        cu_.size = size; cu_.align_x = align; cu_.align_y = "CENTER"
        o = bpy.data.objects.new("txt", cu_); sc.collection.objects.link(o)
        o.parent = co; o.location = (x, y, -100)
        cu_.materials.append(emissive("tx", color))
        return o, cu_

    def rect(x0, y0, x1, y1, color):
        bm = bmesh.new(); bmesh.ops.create_cube(bm, size=1.0)
        me = bpy.data.meshes.new("r"); bm.to_mesh(me); bm.free()
        o = bpy.data.objects.new("r", me); sc.collection.objects.link(o)
        o.parent = co; o.location = ((x0 + x1) / 2, (y0 + y1) / 2, -100); o.scale = (x1 - x0, y1 - y0, 0.01)
        me.materials.append(emissive("rc", color))
        return o

    L = -63.0     # left text margin (camera units; frame is 132 x 74.25)
    text("RDL-first 패널 공정 단계별 휨: 600 × 700 mm, 유리 캐리어 1.1 mm", L, 33.0, 3.0)
    text("입력: Hu 외 2026 (CC BY 4.0) · 응력 0 온도는 공정 온도로 고정, 보정 없음 · 선형 탄성 (Warp 재해석)", L, 28.6, 1.85, C_GREY)
    _, stage = text("", L, 23.6, 2.9)
    _, wlab = text("", L, -22.3, 2.3)
    _, wval = text("", L + 29.0, -22.3, 2.3)
    _, mlab = text("", L, -26.3, 2.3)
    _, mval = text("", L + 29.0, -26.3, 2.3, C_RED, latin=True)
    _, whn = text("", L, -30.2, 1.85, C_GREY)
    lx = L
    for nm, col in (("유리 캐리어", C_GLASS), ("WAL·이형층", C_WAL), ("유전체 (RP)", C_DIEL), ("구리 포함 영역 (RM, 그림 5)", C_CU)):
        rect(lx, -18.6, lx + 2.2, -16.6, col); text(nm, lx + 3.0, -17.6, 1.7)
        lx += 7.0 + 1.25 * len(nm)
    text("변위 %d배 · 유리 두께 %d배 · 재배선층은 두께 %d mm 띠로 그림 · 앞쪽 1/4 절개 · 단계 사이 선형 보간"
         % (SCALE, TZ, BAND), L, -34.4, 1.7, C_GREY)

    # inset: layer stack (not to scale)
    ix, iw = 33.0, 9.0
    text("층 구성 (두께 비례 아님)", ix, 23.6, 2.1)
    inset = []
    yb = -20.0
    for k, (key, lab, thk, col, first) in enumerate(LAYERS):
        hgt = 9.0 if key == "glass" else 3.0
        r = rect(ix, yb, ix + iw, yb + hgt - 0.35, col)
        if key.startswith("rm"):
            # Cu (copper) lines within dielectric
            subs = [rect(ix + iw * (0.12 + 0.22 * q), yb + 0.3, ix + iw * (0.22 + 0.22 * q), yb + hgt - 0.65, C_DIEL)
                    for q in range(4)]
        else:
            subs = []
        t1, _ = text(lab, ix + iw + 1.2, yb + hgt / 2 + 0.55, 1.55)
        t2, _ = text(thk, ix + iw + 1.2, yb + hgt / 2 - 1.15, 1.35, C_GREY, latin=True)
        mk, _ = text("◀ 추가", ix + iw + 13.5, yb + hgt / 2, 1.5, C_RED)
        inset.append((first, [r, t1, t2] + subs, mk))
        yb += hgt

    def label(name, interp, nxt=None):
        s = stages[sidx[name]]
        stage.body = STAGE_TXT[name]
        if interp:
            wlab.body = wval.body = mlab.body = mval.body = whn.body = ""
        else:
            wlab.body = "해석 대각 휨 D"
            wval.body = ("%.2f mm" % (abs(s["D"]) / 1e3)) + ("  (모서리 아래)" if s["D"] < 0 else "")
            if s["measured_D"] is not None:
                mlab.body = "논문 측정값 (대각)"
                mval.body = "%.4g µm = %.3f mm" % (s["measured_D"], s["measured_D"] / 1e3)
            else:
                mlab.body = mval.body = ""
            whn.body = "w/h = %.2f%s" % (s["w_over_h"], " · 소변형 한계 0.3 초과: 기하 비선형 해석 필요 (미수행)" if s["w_over_h"] > 0.3 else "")
        cur = ORDER.index(name)
        for first, items, mk in inset:
            on = ORDER.index(first) <= cur
            for it in items:
                it.hide_render = not on
            mk.hide_render = not (first == name and not interp)

    def vis_for(name):
        cur = ORDER.index(name)
        return dict(wal=cur < ORDER.index("b_cure"), diel=cur >= ORDER.index("b_cure"), cu=cur >= ORDER.index("c_cure"))

    return set_state, label, vis_for


def render(path):
    bpy.context.scene.render.filepath = str(path)
    bpy.context.scene.render.image_settings.file_format = "PNG"
    bpy.ops.render.render(write_still=True)


def main():
    argv = sys.argv[sys.argv.index("--") + 1:]
    set_state, label, vis_for = build()
    if argv[0] == "still":
        nm = argv[2] if len(argv) > 2 else "step5"
        set_state(nm, nm, 0.0, vis_for(nm)); label(nm, False); render(argv[1])
        return
    out = Path(argv[1]); out.mkdir(parents=True, exist_ok=True)
    hold = int(argv[2]) if len(argv) > 2 else 12
    move = int(argv[3]) if len(argv) > 3 else 24
    i = 0
    for k, s in enumerate(ORDER):
        for _ in range(hold if s.startswith("step") else hold // 2):
            set_state(s, s, 0.0, vis_for(s)); label(s, False); render(out / ("f%04d.png" % i)); i += 1
        if k + 1 < len(ORDER):
            nxt = ORDER[k + 1]
            for j in range(move):
                u = (j + 1) / move
                u = u * u * (3 - 2 * u)
                set_state(s, nxt, u, vis_for(nxt)); label(nxt, True); render(out / ("f%04d.png" % i)); i += 1
    for _ in range(2 * hold):
        set_state("step5", "step5", 0.0, vis_for("step5")); label("step5", False); render(out / ("f%04d.png" % i)); i += 1


main()
