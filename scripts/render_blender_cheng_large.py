"""Blender (headless) renderer for the staged FCCSP model (Cheng et al. 2023 inputs, our warp result).

  blender -b -P scripts/render_blender_cheng_large.py -- still  viz/cheng-still.png
  blender -b -P scripts/render_blender_cheng_large.py -- frames <dir> [frames_per_segment=30]

Reads viz/cheng-field.npz (scripts/cheng_export_render.py): half package (y >= 0), cut at y = 0, TV1,
baseline inputs, 'aligned' N = 12. Parts appear in process order. Between solved stages the
displacement is interpolated linearly (a drawing aid; only the stage states are solved).
Style follows scripts/render_blender.py.
"""
import json
import math
import sys
from pathlib import Path

import bmesh
import bpy
import numpy as np
from mathutils import Matrix, Vector

SCALE = 10.0          # displacement magnification
ZS = 5.0              # thickness magnification
ZOOM = 1.05           # frame 5 % wider so the package clears the legend row; label sizes/positions scale with it (unchanged on screen)
FONT = "/System/Library/Fonts/AppleSDGothicNeo.ttc"
FONT_LATIN = "/System/Library/Fonts/Helvetica.ttc"
_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
FIELD = _REPO / "viz/cheng-field.npz"
RES = (1920, 1080)
C_SUB, C_BUMP, C_DIE, C_EMC = "#5E8F6B", "#B07D3C", "#3F6FA8", "#E8892B"
C_TEXT, C_GREY = "#1F2933", "#5B6670"
NAMES = ["기판", "범프층", "다이 (Si)", "몰딩 컴파운드"]
STAGE_TXT = {"S0": "기판만, 25 °C", "S1": "다이 접합 (%d °C), 다이·범프층 추가", "S2": "다이 접합 후 25 °C",
             "S3": "몰딩 경화 175 °C, 몰딩 컴파운드 추가", "S4": "경화 후 25 °C (최종)"}


def srgb(h):
    c = [int(h[i:i + 2], 16) / 255 for i in (1, 3, 5)]
    return tuple(((v + 0.055) / 1.055) ** 2.4 if v > 0.04045 else v / 12.92 for v in c) + (1.0,)


def material(name, hexc, rough=0.55):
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
    pos, quads, region = d["pos"], d["quads"], d["region"]
    stages = json.loads(str(d["stages"]))
    disp = {s["name"]: d[f"d_{s['name']}"] for s in stages}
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

    objs = []
    for g, col in enumerate((C_SUB, C_BUMP, C_DIE, C_EMC)):
        sel = np.flatnonzero(region == g)
        used = np.unique(quads[sel].ravel())
        remap = -np.ones(len(pos), int); remap[used] = np.arange(len(used))
        me = bpy.data.meshes.new(f"part{g}")
        me.from_pydata([(0, 0, 0)] * len(used), [], [list(remap[q]) for q in quads[sel]])
        me.materials.append(material(f"m{g}", col))
        me.update()
        o = bpy.data.objects.new(f"part{g}", me); sc.collection.objects.link(o)
        objs.append((o, me, used))

    def set_state(a, b, s, visible):
        u = (1 - s) * disp[a] + s * disp[b]
        p = pos + SCALE * u
        p[:, 2] = ZS * pos[:, 2] + SCALE * u[:, 2]
        # display frame: x right, z up, y into the screen
        for g, (o, me, used) in enumerate(objs):
            me.vertices.foreach_set("co", p[used].ravel())
            me.update()
            o.hide_render = not visible[g]

    sun = bpy.data.lights.new("sun", "SUN"); sun.energy = 2.8; sun.angle = math.radians(12)
    so = bpy.data.objects.new("sun", sun); sc.collection.objects.link(so)
    so.rotation_euler = (math.radians(55), math.radians(0), math.radians(-35))
    fill = bpy.data.lights.new("fill", "SUN"); fill.energy = 1.0
    fo = bpy.data.objects.new("fill", fill); sc.collection.objects.link(fo)
    fo.rotation_euler = (math.radians(80), math.radians(0), math.radians(160))

    cam = bpy.data.cameras.new("cam"); cam.type = "ORTHO"; cam.ortho_scale = 23.0 * ZOOM
    cam.clip_start, cam.clip_end = 0.1, 300
    co = bpy.data.objects.new("cam", cam); sc.collection.objects.link(co); sc.camera = co
    target = Vector((0.0, 3.0, 0.4))
    az, el, dist = math.radians(-22), math.radians(24), 80
    co.location = target + Vector((dist * math.sin(az) * math.cos(el), -dist * math.cos(az) * math.cos(el), dist * math.sin(el)))
    zc = (co.location - target).normalized()
    xc = Vector((0, 0, 1)).cross(zc).normalized()
    yc = zc.cross(xc)
    co.rotation_euler = Matrix((xc, yc, zc)).transposed().to_euler()
    # shift the view a little up so the text rows fit (2026-11-30: 0.6 -> 0.45 with ZOOM; camera scale keeps label size)
    co.location = co.location + 0.45 * yc; co.scale = (ZOOM, ZOOM, ZOOM)

    font = bpy.data.fonts.load(FONT)

    font_latin = bpy.data.fonts.load(FONT_LATIN)   # AppleSDGothicNeo has no micro sign

    def text(body, x, y, size, color=C_TEXT, align="LEFT", latin=False):
        cu = bpy.data.curves.new("txt", "FONT"); cu.body = body; cu.font = font_latin if latin else font
        cu.size = size; cu.align_x = align; cu.align_y = "CENTER"
        o = bpy.data.objects.new("txt", cu); sc.collection.objects.link(o)
        o.parent = co; o.location = (x, y, -30)
        cu.materials.append(emissive("tx", color))
        return cu

    def rect(x0, y0, x1, y1, color):
        bm = bmesh.new(); bmesh.ops.create_cube(bm, size=1.0)
        me = bpy.data.meshes.new("r"); bm.to_mesh(me); bm.free()
        o = bpy.data.objects.new("r", me); sc.collection.objects.link(o)
        o.parent = co; o.location = ((x0 + x1) / 2, (y0 + y1) / 2, -30); o.scale = (x1 - x0, y1 - y0, 0.01)
        me.materials.append(emissive("rc", color))

    # Large-text layout for slides (the author): fewer, bigger labels; the measured value on the
    # final frame so the gap between this uncalibrated elastic model and the measurement is visible.
    text("FCCSP 공정 단계별 휨: TV1, 중앙 단면 (Warp 재해석)", -10.6, 5.6, 0.72)
    text("입력: Cheng 외 2023 (CC BY 4.0) · 선형 탄성, 보정 전", -10.6, 4.8, 0.46, C_GREY)
    stage = text("", -10.6, 3.85, 0.72)
    wtxt = text("", 10.6, 3.85, 0.72, C_TEXT, "RIGHT", latin=True)
    meas = text("", 10.6, 4.8, 0.64, C_TEXT, "RIGHT", latin=True)
    meas_k = text("", 8.45, 4.8, 0.5, C_TEXT, "RIGHT")
    wk = text("", 6.35, 3.85, 0.56, C_TEXT, "RIGHT")
    note = text("", 10.6, 3.85, 0.5, C_GREY, "RIGHT")
    text("변위 %d배, 두께 %d배 확대 · W = 기판 아랫면 최고점과 최저점의 차" % (SCALE, ZS), -10.6, -5.75, 0.46, C_GREY)
    lx = -10.6
    for g, (nm, col) in enumerate(zip(NAMES, (C_SUB, C_BUMP, C_DIE, C_EMC))):
        rect(lx, -5.25, lx + 0.7, -4.65, col); text(nm, lx + 0.95, -4.95, 0.56)
        lx += 4.4

    def label(st_name, T, W, interp):
        t = STAGE_TXT[st_name]
        stage.body = (t % T) if "%d" in t else t
        wtxt.body = "W = %.1f µm" % W if (W is not None and not interp) else ""
        wk.body = "해석" if (W is not None and not interp) else ""
        fin = st_name == "S4" and not interp
        meas.body = "49.4 µm" if fin else ""
        meas_k.body = "논문 측정값 (TV1)" if fin else ""
        note.body = "단계 사이는 선형 보간" if interp else ""

    return set_state, label, stages


def render(path):
    bpy.context.scene.render.filepath = str(path)
    bpy.context.scene.render.image_settings.file_format = "PNG"
    bpy.ops.render.render(write_still=True)


VIS = {"S0": (1, 0, 0, 0), "S1": (1, 1, 1, 0), "S2": (1, 1, 1, 0), "S3": (1, 1, 1, 1), "S4": (1, 1, 1, 1)}


def main():
    argv = sys.argv[sys.argv.index("--") + 1:]
    set_state, label, stages = build()
    by = {s["name"]: s for s in stages}
    if argv[0] == "still":
        set_state("S4", "S4", 0.0, VIS["S4"]); label("S4", by["S4"]["T"], by["S4"]["W"], False); render(argv[1])
        return
    out = Path(argv[1]); out.mkdir(parents=True, exist_ok=True)
    nseg = int(argv[2]) if len(argv) > 2 else 30
    seq = ["S0", "S1", "S2", "S3", "S4"]
    i = 0
    for k, s in enumerate(seq):
        # hold at the stage (new parts visible), then move to the next stage
        for _ in range(nseg // 2):
            set_state(s, s, 0.0, VIS[s]); label(s, by[s]["T"], by[s]["W"], False); render(out / ("f%04d.png" % i)); i += 1
        if k + 1 < len(seq):
            nxt = seq[k + 1]
            for j in range(nseg):
                u = (j + 1) / nseg
                u = u * u * (3 - 2 * u)
                set_state(s, nxt, u, VIS[s]); label(s, by[s]["T"], None, True); render(out / ("f%04d.png" % i)); i += 1
    for _ in range(nseg):
        set_state("S4", "S4", 0.0, VIS["S4"]); label("S4", by["S4"]["T"], by["S4"]["W"], False); render(out / ("f%04d.png" % i)); i += 1


main()
