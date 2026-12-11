"""Blender (headless) renderer for the Chen et al. 2022 wafer model (our warp result, viscoelastic protocol model).

  blender -b -P scripts/render_blender_chen.py -- still  viz/chen-still.png
  blender -b -P scripts/render_blender_chen.py -- frames <dir> [frames_per_segment=30]

Reads viz/chen-field.npz (scripts/chen_export_render.py): full wafer, carrier 1, film layer (SiO2 / RDL / PI),
bump-underfill, dies at their layout positions, mould; the mould is left out over the front quadrant so the
dies and the film layer show. Parts appear in process order; at grinding the mould top and the die tops come
down to 250 um. Between solved states the deflection is interpolated linearly (a drawing aid; only the
states are solved). Large-text style as scripts/render_blender_cheng_large.py.
"""
import json
import math
import os
import sys
from pathlib import Path

import bmesh
import bpy
import numpy as np
from mathutils import Matrix, Vector

S_W = 20.0                      # deflection magnification
ZC, ZF, ZM = 12.0, 150.0, 12.0  # thickness magnification: carrier, films, mould and dies
U = 0.079                       # Blender units per mm (all three directions; sets the drawn size)
FONT = "/System/Library/Fonts/AppleSDGothicNeo.ttc"
FONT_LATIN = "/System/Library/Fonts/Helvetica.ttc"
_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
FIELD = Path(os.environ.get("CHEN_FIELD", str(_REPO / "viz/chen-field.npz")))
TITLE = os.environ.get("CHEN_TITLE", "12인치 다중 다이 FOWLP 웨이퍼: 공정 단계별 휨 (Warp 재해석)")
SUB = os.environ.get("CHEN_SUB", "입력: Chen 외 2022 (CC BY 4.0) · 점탄성 EMC·PI, 보정 전 · 앞쪽 1/4은 몰드를 빼고 그림")
RES = (1920, 1080)
COLS = ["#8C96A0", "#7B4FA0", "#B07D3C", "#3F6FA8", "#E8892B"]
C_TEXT, C_GREY = "#1F2933", "#5B6670"
NAMES = ["캐리어 1 (Si)", "RDL·PI", "범프·언더필", "다이 (Si)", "몰딩 컴파운드"]
STAGE_TXT = {"s0": "캐리어 1 (Si, 두께 0.775 mm), 25 °C", "pi_hot": "RDL·PI 경화 120 °C: 막 추가",
             "step1": "1단계: PI 2 경화 후 25 °C", "mould_hot": "몰딩 125 °C: 다이·범프·언더필·EMC 추가",
             "step2": "2단계: 몰딩 후 25 °C", "step3": "3단계: 몰드 연삭 후 (두께 0.25 mm), 25 °C"}
MEAS = {"step1": "0.160 mm", "step2": "0.887 mm", "step3": "0.620 mm"}
VIS = {"s0": (1, 0, 0, 0, 0), "pi_hot": (1, 1, 0, 0, 0), "step1": (1, 1, 0, 0, 0),
       "mould_hot": (1, 1, 1, 1, 1), "step2": (1, 1, 1, 1, 1), "step3": (1, 1, 1, 1, 1)}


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
    pos, zg, quads, region = d["pos"], d["zg"], d["quads"], d["region"]
    stages = json.loads(str(d["stages"]))
    by_name = {s_["name"]: s_ for s_ in stages}
    z_c, z_f = float(d["z_c"]), float(d["z_f"])
    W = {s["name"]: d[f"w_{s['name']}"] for s in stages}

    def zmap(z):
        return np.where(z <= z_c, ZC * z, np.where(z <= z_f, ZC * z_c + ZF * (z - z_c), ZC * z_c + ZF * (z_f - z_c) + ZM * (z - z_f)))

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
    for g, col in enumerate(COLS):
        sel = np.flatnonzero(region == g)
        used = np.unique(quads[sel].ravel())
        remap = -np.ones(len(pos), int); remap[used] = np.arange(len(used))
        me = bpy.data.meshes.new(f"part{g}")
        me.from_pydata([(0, 0, 0)] * len(used), [], [list(remap[q]) for q in quads[sel]])
        me.materials.append(material(f"m{g}", col))
        me.update()
        o = bpy.data.objects.new(f"part{g}", me); sc.collection.objects.link(o)
        objs.append((o, me, used))

    def set_state(a, b, s, visible, grind_frac=0.0):
        wv = (1 - s) * W[a] + s * W[b]
        z = (1 - grind_frac) * pos[:, 2] + grind_frac * zg
        p = np.empty_like(pos)
        p[:, 0] = U * pos[:, 0]; p[:, 1] = U * pos[:, 1]
        p[:, 2] = U * (zmap(z) + S_W * wv)
        for g, (o, me, used) in enumerate(objs):
            me.vertices.foreach_set("co", p[used].ravel())
            me.update()
            o.hide_render = not visible[g]

    sun = bpy.data.lights.new("sun", "SUN"); sun.energy = 2.8; sun.angle = math.radians(12)
    so = bpy.data.objects.new("sun", sun); sc.collection.objects.link(so)
    so.rotation_euler = (math.radians(50), math.radians(0), math.radians(20))
    fill = bpy.data.lights.new("fill", "SUN"); fill.energy = 1.1
    fo = bpy.data.objects.new("fill", fill); sc.collection.objects.link(fo)
    fo.rotation_euler = (math.radians(75), math.radians(0), math.radians(200))

    cam = bpy.data.cameras.new("cam"); cam.type = "ORTHO"; cam.ortho_scale = 40.0
    cam.clip_start, cam.clip_end = 0.1, 400
    co = bpy.data.objects.new("cam", cam); sc.collection.objects.link(co); sc.camera = co
    target = Vector((0.0, 0.0, 1.5))
    az, el, dist = math.radians(-55), math.radians(24), 150   # camera over the cut-away quadrant (x > 0, y < 0)
    co.location = target + Vector((dist * math.cos(az) * math.cos(el), dist * math.sin(az) * math.cos(el), dist * math.sin(el)))
    zc_ = (co.location - target).normalized()
    xc = Vector((0, 0, 1)).cross(zc_).normalized()
    yc = zc_.cross(xc)
    co.rotation_euler = Matrix((xc, yc, zc_)).transposed().to_euler()
    co.location = co.location + 0.55 * yc

    font = bpy.data.fonts.load(FONT)
    font_latin = bpy.data.fonts.load(FONT_LATIN)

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

    X0 = -19.0
    text(TITLE, X0, 10.3, 1.25)
    text(SUB, X0, 8.95, 0.78, C_GREY)
    extra = text("", X0, 6.15, 0.8, C_GREY)
    stage = text("", X0, 7.3, 1.2)
    wtxt = text("", 19.0, 7.3, 1.2, C_TEXT, "RIGHT", latin=True)
    wk = text("", 11.2, 7.3, 0.95, C_TEXT, "RIGHT")
    meas = text("", 19.0, 5.75, 1.1, C_TEXT, "RIGHT", latin=True)
    meas_k = text("", 13.0, 5.75, 0.85, C_TEXT, "RIGHT")
    note = text("", 19.0, 7.3, 0.85, C_GREY, "RIGHT")
    text("휨 %d배 · 두께: 캐리어·몰드 %d배, RDL·PI %d배 확대 · 캐리어 1이 아래 (논문은 캐리어 1을 위로 놓고 측정)" % (S_W, ZC, ZF),
         X0, -9.7, 0.72, C_GREY)
    text("W = 캐리어 1 바깥면의 최고점과 최저점의 차, 양수 = 캐리어 1을 위로 놓았을 때 가운데가 볼록", X0, -10.65, 0.72, C_GREY)
    lx = X0
    for g, (nm, col) in enumerate(zip(NAMES, COLS)):
        rect(lx, -8.55, lx + 1.0, -7.65, col); text(nm, lx + 1.35, -8.1, 0.85)
        lx += 7.6

    def label(st_name, W_, interp):
        stage.body = STAGE_TXT[st_name]
        show = (W_ is not None) and (not interp) and st_name != "s0"
        wtxt.body = "W = %.3f mm" % W_ if show else ""
        wk.body = "해석" if show else ""
        has_m = st_name in MEAS and not interp
        meas.body = MEAS[st_name] if has_m else ""
        meas_k.body = "논문 측정값" if has_m else ""
        note.body = "단계 사이는 선형 보간" if interp else ""
        kr = by_name.get(st_name, {}).get("K_ratio")
        extra.body = ("중앙부 주곡률비 K2/K1 = %.2f (1 = 그릇, 0 = 원통)" % kr) if (kr is not None and not interp and st_name != "s0") else ""

    return set_state, label, stages


def render(path):
    bpy.context.scene.render.filepath = str(path)
    bpy.context.scene.render.image_settings.file_format = "PNG"
    bpy.ops.render.render(write_still=True)


def plan(by, nseg):
    """Every frame as (a, b, u, visible, grind_fraction, heading stage, W or None, interpolated)."""
    seq = ["s0", "pi_hot", "step1", "mould_hot", "step2", "step3"]
    fr = []
    for k, s in enumerate(seq):
        gf = 1.0 if s == "step3" else 0.0
        for _ in range(nseg // 2 if s not in MEAS else nseg):
            fr.append((s, s, 0.0, VIS[s], gf, s, by[s]["W"], False))
        if k + 1 < len(seq):
            nxt = seq[k + 1]
            for j in range(nseg):
                u = (j + 1) / nseg
                u = u * u * (3 - 2 * u)
                g2 = u if nxt == "step3" else 0.0
                vis = VIS[nxt] if nxt in ("pi_hot", "mould_hot") else VIS[s]
                # the heading names the stage being moved to, so it switches as soon as that stage's
                # parts appear or its deflection starts
                fr.append((s, nxt, u, vis, g2, nxt, None, True))
    for _ in range(nseg):
        fr.append(("step3", "step3", 0.0, VIS["step3"], 1.0, "step3", by["step3"]["W"], False))
    return fr


def main():
    argv = sys.argv[sys.argv.index("--") + 1:]
    set_state, label, stages = build()
    by = {s["name"]: s for s in stages}
    if argv[0] == "still":
        st = argv[2] if len(argv) > 2 else "step2"
        set_state(st, st, 0.0, VIS[st], 1.0 if st == "step3" else 0.0); label(st, by[st]["W"], False); render(argv[1])
        return
    out = Path(argv[1]); out.mkdir(parents=True, exist_ok=True)
    nseg = int(argv[2]) if len(argv) > 2 else 30
    fr = plan(by, nseg)
    pick = [int(x) for x in argv[3].split(",")] if len(argv) > 3 else range(len(fr))   # optional subset
    for i in pick:
        a, b, u, vis, gf, head, W, interp = fr[i]
        set_state(a, b, u, vis, gf); label(head, W, interp); render(out / ("f%04d.png" % i))


main()
