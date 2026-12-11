"""Blender (headless) renderer for the geometrically nonlinear Hu panel (results/06), large-text style of
scripts/render_blender_cheng_large.py.

  blender -b -P scripts/render_blender_hu_nl.py -- still  viz/hu-nl-still.png
  blender -b -P scripts/render_blender_hu_nl.py -- frames <dir> [hold=18]

Reads viz/hu-nl-render.npz (scripts/hu_nl_export_render.py): quarter-panel w on the glass bottom at every
converged temperature step of model P's process path (free panel, no gravity), mirrored to the full
600 x 700 mm panel. Every frame is a solved state (no interpolation). Labels Korean, as 03/04.
"""
import json
import math
import sys
from pathlib import Path

import bmesh
import bpy
import numpy as np
from mathutils import Matrix, Vector

S = 1 / 50.0          # mm -> Blender units
MAG = 10.0            # displacement magnification
TMAG = 10.0           # glass thickness magnification
FONT = "/System/Library/Fonts/AppleSDGothicNeo.ttc"
FONT_LATIN = "/System/Library/Fonts/Helvetica.ttc"
_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
FIELD = _REPO / "viz/hu-nl-render.npz"
RES = (1920, 1080)
C_GLASS, C_CU, C_DIEL, C_TEXT, C_GREY, C_RED = "#7FA9B8", "#E8892B", "#B9B2D6", "#1F2933", "#5B6670", "#C0392B"
SEG_TXT = {"a_rel": "WAL 증착(360 °C) 후 냉각", "step1": "이형층 추가 후 냉각 → 1단계", "b_cure": "가열: RP1 경화 230 °C",
           "step2": "냉각 → 2단계", "c_cure": "가열: RM1 · RP2 경화 230 °C", "step3": "냉각 → 3단계",
           "d_cure": "가열: RM2 · RP3 경화 230 °C", "step4": "냉각 → 4단계", "e_cure": "가열: RM3 · RP4 경화 230 °C",
           "step5": "냉각 → 5단계 (최종)"}
HOLD_TXT = {"step1": "1단계 후 25 °C", "step2": "2단계 후 25 °C", "step3": "3단계 후 25 °C", "step4": "4단계 후 25 °C",
            "step5": "5단계 후 25 °C (최종)"}
STEP_OF = {"step1": 0, "step2": 1, "step3": 2, "step4": 3, "step5": 4}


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


def mirror(xs, ys, Wq):
    X = np.concatenate([-xs[:0:-1], xs])
    Y = np.concatenate([-ys[:0:-1], ys])
    W = np.concatenate([Wq[:0:-1, :], Wq], 0)
    W = np.concatenate([W[:, :0:-1], W], 1)
    return X, Y, W


def fit_curv(X, Y, W):
    # same fit as hu_nl_plate.Model.measures: quarter nodes |x| <= 150, |y| <= 175 mm,
    # w = c + (Kx x^2 + Ky y^2)/2 + Kxy x y + a x + b y; curvatures 1/m
    XX, YY = np.meshgrid(X, Y, indexing="ij")
    sel = (XX >= -1e-9) & (YY >= -1e-9) & (XX <= 150 + 1e-9) & (YY <= 175 + 1e-9)
    x, y, z = XX[sel], YY[sel], W[sel]
    A = np.stack([np.ones_like(x), x**2 / 2, y**2 / 2, x * y, x, y], 1)
    c = np.linalg.lstsq(A, z, rcond=None)[0]
    return 1e3 * c[1], 1e3 * c[2]


def build():
    d = np.load(FIELD)
    xs, ys, Wq = d["xs"], d["ys"], d["W"]
    seg, Ts = [str(s) for s in d["seg"]], d["T"]
    incu_q = d["incu"]
    meas = json.loads(str(d["measured"]))
    lin5 = json.loads(str(d["lin5"]))
    X, Y, _ = mirror(xs, ys, Wq[0])
    nx, ny = len(X), len(Y)
    inc = np.concatenate([incu_q[::-1, :], incu_q], 0)
    inc = np.concatenate([inc[:, ::-1], inc], 1)
    bpy.ops.wm.read_factory_settings(use_empty=True)
    sc = bpy.context.scene
    sc.render.engine = "BLENDER_EEVEE"
    sc.render.resolution_x, sc.render.resolution_y = RES
    sc.render.resolution_percentage = 100
    sc.view_settings.view_transform = "Standard"
    try:
        sc.eevee.taa_render_samples = 16
    except Exception:
        pass
    w = bpy.data.worlds.new("w"); sc.world = w; w.use_nodes = True
    bg = w.node_tree.nodes["Background"]
    bg.inputs[0].default_value = (1, 1, 1, 1); bg.inputs[1].default_value = 1.0

    def grid_faces():
        f = []
        for i in range(nx - 1):
            for j in range(ny - 1):
                f.append((i * ny + j, (i + 1) * ny + j, (i + 1) * ny + j + 1, i * ny + j + 1))
        return f
    faces = grid_faces()
    # glass slab: bottom surface + solidify upward
    me_g = bpy.data.meshes.new("glass")
    me_g.from_pydata([(0, 0, 0)] * (nx * ny), [], faces)
    me_g.materials.append(material("mg", C_GLASS, 0.3))
    o_g = bpy.data.objects.new("glass", me_g); sc.collection.objects.link(o_g)
    mod = o_g.modifiers.new("solid", "SOLIDIFY"); mod.thickness = 1.1 * TMAG * S; mod.offset = 1.0
    # top band (RDL), coloured by the Fig. 5 Cu regions
    me_t = bpy.data.meshes.new("top")
    me_t.from_pydata([(0, 0, 0)] * (nx * ny), [], faces)
    me_t.materials.append(material("mdi", C_DIEL, 0.6))
    me_t.materials.append(material("mcu", C_CU, 0.45))
    for k, poly in enumerate(me_t.polygons):
        i, j = divmod(k, ny - 1)
        poly.material_index = 1 if inc[i, j] else 0
    o_t = bpy.data.objects.new("top", me_t); sc.collection.objects.link(o_t)
    mod2 = o_t.modifiers.new("solid", "SOLIDIFY"); mod2.thickness = 0.04; mod2.offset = 1.0

    XX, YY = np.meshgrid(X, Y, indexing="ij")

    def set_state(Wfull):
        z = MAG * Wfull * S
        p = np.stack([XX * S, YY * S, z], -1).reshape(-1, 3)
        me_g.vertices.foreach_set("co", p.ravel()); me_g.update()
        pt = p.copy(); pt[:, 2] += 1.1 * TMAG * S + 0.002
        me_t.vertices.foreach_set("co", pt.ravel()); me_t.update()

    sun = bpy.data.lights.new("sun", "SUN"); sun.energy = 3.0; sun.angle = math.radians(10)
    so = bpy.data.objects.new("sun", sun); sc.collection.objects.link(so)
    so.rotation_euler = (math.radians(50), math.radians(0), math.radians(-40))
    fill = bpy.data.lights.new("fill", "SUN"); fill.energy = 1.0
    fo = bpy.data.objects.new("fill", fill); sc.collection.objects.link(fo)
    fo.rotation_euler = (math.radians(75), math.radians(0), math.radians(150))
    cam = bpy.data.cameras.new("cam"); cam.type = "ORTHO"; cam.ortho_scale = 32.0
    cam.clip_start, cam.clip_end = 0.1, 400
    co = bpy.data.objects.new("cam", cam); sc.collection.objects.link(co); sc.camera = co
    target = Vector((0.0, 0.0, 0.3))
    az, el, dist = math.radians(-35), math.radians(26), 100
    co.location = target + Vector((dist * math.sin(az) * math.cos(el), -dist * math.cos(az) * math.cos(el), dist * math.sin(el)))
    zc = (co.location - target).normalized(); xc = Vector((0, 0, 1)).cross(zc).normalized(); yc = zc.cross(xc)
    co.rotation_euler = Matrix((xc, yc, zc)).transposed().to_euler()
    co.location = co.location + 0.27 * yc
    font = bpy.data.fonts.load(FONT)
    font_latin = bpy.data.fonts.load(FONT_LATIN)

    F = 32.0 / 27.0   # text laid out for ortho scale 27; scaled so it keeps its size on the frame

    def text(body, x, y, size, color=C_TEXT, align="LEFT", latin=False):
        x, y, size = F * x, F * y, F * size
        cu = bpy.data.curves.new("txt", "FONT"); cu.body = body; cu.font = font_latin if latin else font
        cu.size = size; cu.align_x = align; cu.align_y = "CENTER"
        o = bpy.data.objects.new("txt", cu); sc.collection.objects.link(o)
        o.parent = co; o.location = (x, y, -40)
        cu.materials.append(emissive("tx" + color, color))
        return cu

    def rect(x0, y0, x1, y1, color):
        x0, y0, x1, y1 = F * x0, F * y0, F * x1, F * y1
        bm = bmesh.new(); bmesh.ops.create_cube(bm, size=1.0)
        me = bpy.data.meshes.new("r"); bm.to_mesh(me); bm.free()
        o = bpy.data.objects.new("r", me); sc.collection.objects.link(o)
        o.parent = co; o.location = ((x0 + x1) / 2, (y0 + y1) / 2, -40); o.scale = (x1 - x0, y1 - y0, 0.01)
        me.materials.append(emissive("rc" + color, color))

    L0 = -12.6
    text("FOPLP 패널 휨: 대변형(기하 비선형) 해석", L0, 6.85, 0.78)
    text("입력: Hu 외 2026 (CC BY 4.0) · 모델 P · 자유 상태, 중력 없음 · 600 × 700 mm, 유리 1.1 mm", L0, 6.0, 0.44, C_GREY)
    st = text("", L0, 5.05, 0.66)
    tt = text("", L0, 4.25, 0.56, C_GREY, latin=False)
    dm = text("", 12.6, 5.05, 0.7, C_TEXT, "RIGHT", latin=True)
    dmk = text("", 12.6, 4.25, 0.46, C_TEXT, "RIGHT")
    ms = text("", 12.6, 3.35, 0.66, C_RED, "RIGHT", latin=True)
    msk = text("", 12.6, 2.6, 0.46, C_RED, "RIGHT")
    ln = text("선형 모델(같은 입력) 5단계: D = %.2f mm" % (abs(lin5["D"]) / 1e3), 12.6, -5.7, 0.46, C_GREY, "RIGHT")
    kk = text("", L0, -5.7, 0.46, C_GREY, latin=False)
    text("변위 %d배, 유리 두께 %d배 확대 · RDL 층 두께 과장 · D = 모서리와 중심의 높이 차 (유리 아랫면)" % (MAG, TMAG), L0, -6.55, 0.42, C_GREY)
    rect(L0, -4.95, L0 + 0.6, -4.45, C_CU); text("Cu 영역 (Fig. 5)", L0 + 0.8, -4.7, 0.46)
    rect(L0 + 6.0, -4.95, L0 + 6.6, -4.45, C_DIEL); text("유전체", L0 + 6.8, -4.7, 0.46)
    rect(L0 + 10.0, -4.95, L0 + 10.6, -4.45, C_GLASS); text("유리 캐리어", L0 + 10.8, -4.7, 0.46)

    def label(k, hold):
        s = seg[k]
        Wf = mirror(xs, ys, Wq[k])[2]
        D = Wf[-1, -1] - Wf[nx // 2, ny // 2]
        st.body = SEG_TXT.get(s, s) if not (hold and s in STEP_OF) else HOLD_TXT[s]
        tt.body = "T = %.0f °C" % Ts[k]
        dm.body = ("D = %+.2f mm" % D) if abs(D) >= 1.0 else ("D = %+.0f µm" % (D * 1e3))
        dmk.body = "모델 (비선형, 자유)"
        if hold and s in STEP_OF and abs(Ts[k] - 25.0) < 1e-6:
            mv = meas["D"][STEP_OF[s]]
            ms.body = "%.3f mm" % (mv / 1e3)
            msk.body = "논문 측정값 (%d단계, 부호 없음)" % (STEP_OF[s] + 1)
        else:
            ms.body = ""; msk.body = ""
        kx, ky = fit_curv(X, Y, Wf)
        kk.body = "중앙부 곡률 x / y: %+.3f / %+.3f 1/m" % (kx, ky)
        set_state(Wf)
    return label, seg, Ts


def render(path):
    bpy.context.scene.render.filepath = str(path)
    bpy.context.scene.render.image_settings.file_format = "PNG"
    bpy.ops.render.render(write_still=True)


def main():
    argv = sys.argv[sys.argv.index("--") + 1:]
    label, seg, Ts = build()
    last = len(seg) - 1
    if argv[0] == "still":
        label(last, True); render(argv[1]); return
    out = Path(argv[1]); out.mkdir(parents=True, exist_ok=True)
    hold = int(argv[2]) if len(argv) > 2 else 18
    i = 0
    for k in range(len(seg)):
        end = (k == last) or (seg[k + 1] != seg[k])
        label(k, False); render(out / ("f%04d.png" % i)); i += 1
        if end and seg[k] in STEP_OF:
            for _ in range(hold if k != last else 3 * hold):
                label(k, True); render(out / ("f%04d.png" % i)); i += 1


main()
