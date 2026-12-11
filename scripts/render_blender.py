"""Blender (headless) renderer for the bilayer thermal-warpage strip. Synthetic data only.

  blender -b -P scripts/render_blender.py -- still  viz/warpage-still.png
  blender -b -P scripts/render_blender.py -- frames <dir> [n_cool=180 n_hold=30]
  blender -b -P scripts/render_blender.py -- frame  <png> <fraction 0..1>      (test one frame)

Reads viz/field.npz (scripts/export_field.py). The 2-D FEM strip is drawn as a thin 3-D slab;
displacement = SCALE * (dT fraction) * solved displacement (linear model, so exact).
"""
import math
import sys
from pathlib import Path

import bpy
import bmesh
import numpy as np
from mathutils import Matrix, Vector

SCALE = 50.0           # displacement magnification
WIDTH = 2.0            # slab depth (z), mm - drawing aid only
FONT = "/System/Library/Fonts/AppleSDGothicNeo.ttc"
ROOT = Path(bpy.data.filepath or __file__).resolve().parent
_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
FIELD = _REPO / "viz/field.npz"
RES = (1920, 1080)
PXMM = RES[0] / 24.0   # ortho camera shows 24 mm across


def srgb(h):
    c = [int(h[i:i + 2], 16) / 255 for i in (1, 3, 5)]
    return tuple(((v + 0.055) / 1.055) ** 2.4 if v > 0.04045 else v / 12.92 for v in c) + (1.0,)


C_SI, C_EMC = "#3F6FA8", "#E8892B"
C_TEXT, C_SUB, C_OUT = "#1F2933", "#5B6670", "#B5BCC4"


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


def build(scene_args):
    d = np.load(FIELD)
    nodes, quads, disp, layer = d["nodes"], d["quads"], d["disp"], d["layer"]
    L, t_si, t_emc = float(d["length"]), float(d["t_si"]), float(d["t_emc"])
    N = len(nodes)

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

    m_si, m_emc = material("Si", C_SI), material("EMC", C_EMC)

    # ---- slab mesh
    mesh = bpy.data.meshes.new("strip")
    verts = [(0, 0, 0)] * (2 * N)
    faces, fmat = [], []
    edge_owner = {}
    for qi, q in enumerate(quads):
        q = [int(v) for v in q]
        faces.append(q); fmat.append(int(layer[qi]))
        faces.append([v + N for v in q[::-1]]); fmat.append(int(layer[qi]))
        for k in range(4):
            a, b = q[k], q[(k + 1) % 4]
            key = (min(a, b), max(a, b))
            edge_owner.setdefault(key, []).append((a, b, qi))
    for key, lst in edge_owner.items():
        if len(lst) == 1:
            a, b, qi = lst[0]
            faces.append([a, a + N, b + N, b]); fmat.append(int(layer[qi]))
    mesh.from_pydata(verts, [], faces)
    mesh.materials.append(m_si); mesh.materials.append(m_emc)
    mesh.polygons.foreach_set("material_index", fmat)
    mesh.update()
    obj = bpy.data.objects.new("strip", mesh)
    sc.collection.objects.link(obj)

    def set_fraction(s):
        p = nodes + SCALE * s * disp
        co = np.zeros((2 * N, 3))
        co[:N, 0], co[:N, 1], co[:N, 2] = p[:, 0], p[:, 1], 0.0
        co[N:, 0], co[N:, 1], co[N:, 2] = p[:, 0], p[:, 1], -WIDTH
        mesh.vertices.foreach_set("co", co.ravel())
        mesh.update()

    # ---- faint undeformed outline (thin beams in the front plane)
    m_out = emissive("outline", C_OUT)
    def beam(x0, y0, x1, y1, th=0.04):
        bm = bmesh.new()
        bmesh.ops.create_cube(bm, size=1.0)
        me = bpy.data.meshes.new("b"); bm.to_mesh(me); bm.free()
        o = bpy.data.objects.new("b", me); sc.collection.objects.link(o)
        o.location = ((x0 + x1) / 2, (y0 + y1) / 2, 0.03)
        o.scale = (abs(x1 - x0) + th, abs(y1 - y0) + th, 0.02)
        me.materials.append(m_out)
    h = t_si + t_emc
    for seg in ((0, 0, L, 0), (0, h, L, h), (0, 0, 0, h), (L, 0, L, h)):
        beam(*seg)

    # ---- lights
    sun = bpy.data.lights.new("sun", "SUN"); sun.energy = 2.6; sun.angle = math.radians(12)
    so = bpy.data.objects.new("sun", sun); sc.collection.objects.link(so)
    so.rotation_euler = (math.radians(-35), math.radians(-25), 0)
    so.rotation_euler = (math.radians(35), math.radians(-30), math.radians(0))
    so.location = (0, 10, 10)

    # ---- camera (orthographic, slightly above and to the left of the front view)
    cam = bpy.data.cameras.new("cam"); cam.type = "ORTHO"; cam.ortho_scale = 24.0
    cam.clip_start, cam.clip_end = 0.1, 200
    co = bpy.data.objects.new("cam", cam); sc.collection.objects.link(co); sc.camera = co
    target = bpy.data.objects.new("t", None); sc.collection.objects.link(target)
    target.location = (L / 2, -0.6, -WIDTH / 2)
    az, el, dist = math.radians(0), math.radians(20), 60
    co.location = target.location + Vector((dist * math.sin(az) * math.cos(el), dist * math.sin(el),
                                            dist * math.cos(az) * math.cos(el)))
    zc = (co.location - target.location).normalized()          # camera backward axis
    xc = Vector((0, 1, 0)).cross(zc).normalized()              # image right (world +Y is up)
    yc = zc.cross(xc)
    co.rotation_euler = Matrix((xc, yc, zc)).transposed().to_euler()

    # ---- screen-aligned text and swatches (children of the camera; units = mm of the image)
    font = bpy.data.fonts.load(FONT)
    def text(body, x, y, size, color=C_TEXT, align="LEFT"):
        cu = bpy.data.curves.new("txt", "FONT"); cu.body = body; cu.font = font
        cu.size = size; cu.align_x = align; cu.align_y = "CENTER"
        o = bpy.data.objects.new("txt", cu); sc.collection.objects.link(o)
        o.parent = co; o.location = (x, y, -30)
        cu.materials.append(emissive("tx", color))
        return cu
    def rect(x0, y0, x1, y1, color, z=-30):
        bm = bmesh.new()
        bmesh.ops.create_cube(bm, size=1.0)
        me = bpy.data.meshes.new("r"); bm.to_mesh(me); bm.free()
        o = bpy.data.objects.new("r", me); sc.collection.objects.link(o)
        o.parent = co; o.location = ((x0 + x1) / 2, (y0 + y1) / 2, z)
        o.scale = (x1 - x0, y1 - y0, 0.01)
        me.materials.append(emissive("rc", color))
        return o

    text("Si/몰딩 컴파운드 이층 스트립의 냉각 휨", -11.2, 6.0, 0.62, C_TEXT)
    text("평면 응력 모델 · 길이 20 mm · 지지: 한쪽 고정, 반대쪽 롤러", -11.2, 5.2, 0.38, C_SUB)

    # legend (centered row at y = -3.4)
    ly = -3.5
    rect(-8.6, ly - 0.25, -8.0, ly + 0.25, C_SI);  text("Si 0.5 mm", -7.8, ly, 0.42)
    rect(-3.4, ly - 0.25, -2.8, ly + 0.25, C_EMC); text("몰딩 컴파운드 0.3 mm", -2.6, ly, 0.42)
    rect(3.9, ly - 0.03, 4.5, ly + 0.03, C_OUT);   text("변형 전 형상", 4.7, ly, 0.42)

    text("합성 데이터 · 변위 %d배 확대" % SCALE, -11.2, -5.3, 0.40, C_SUB)
    text("Warp 1.19 FEM, Timoshenko 이론식과 곡률 상대 오차 2.0e-8 이내", -11.2, -5.95, 0.40, C_SUB)
    note = text("", 11.2, -5.3, 0.40, C_SUB, "RIGHT")
    temp = text("", 0, 3.7, 0.95, C_TEXT, "CENTER")
    temp.materials.clear(); temp.materials.append(emissive("temp", "#1F2933"))
    # temperature bar
    bar_x0, bar_x1, by = -5.0, 5.0, -4.45
    rect(bar_x0, by - 0.06, bar_x1, by + 0.06, "#E1E5EA")
    fill = rect(bar_x0, by - 0.1, bar_x1, by + 0.1, C_SI, z=-29.9)
    text("0 K", bar_x0 - 0.2, by, 0.36, C_SUB, "RIGHT")
    text("–100 K", bar_x1 + 0.2, by, 0.36, C_SUB, "LEFT")

    def set_label(s, anim):
        T = -100.0 * s
        temp.body = "ΔT = 0 K" if abs(T) < 0.5 else "ΔT = –%d K" % round(-T)
        wdt = max(bar_x1 - bar_x0, 1e-6) * s
        fill.scale.x = max(wdt, 1e-4)
        fill.location.x = bar_x0 + wdt / 2
        note.body = "선형 모델이라 변위를 온도에 비례해 보간" if anim else ""
    return set_fraction, set_label, sc


def render(path):
    bpy.context.scene.render.filepath = str(path)
    bpy.context.scene.render.image_settings.file_format = "PNG"
    bpy.ops.render.render(write_still=True)


def main():
    argv = sys.argv[sys.argv.index("--") + 1:]
    mode = argv[0]
    set_fraction, set_label, sc = build(argv)
    if mode == "still":
        set_fraction(1.0); set_label(1.0, False); render(argv[1])
    elif mode == "frame":
        s = float(argv[2]); set_fraction(s); set_label(s, True); render(argv[1])
    elif mode == "frames":
        out = Path(argv[1]); out.mkdir(parents=True, exist_ok=True)
        n_cool = int(argv[2]) if len(argv) > 2 else 180
        n_hold = int(argv[3]) if len(argv) > 3 else 30
        for i in range(n_cool + n_hold):
            u = min(i / (n_cool - 1), 1.0)
            s = u * u * (3 - 2 * u)            # smooth start and stop
            set_fraction(s); set_label(s, True)
            render(out / ("f%04d.png" % i))


main()
