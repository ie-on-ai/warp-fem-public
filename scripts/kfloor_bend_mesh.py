"""Campaign 11B amendment A1: tetrahedral mesh of the Korean standard floor with a serpentine U-bend (gmsh OCC).

Exploration, model only. gmsh 4.15.2 (GPLv2+) is used through its Python API; nothing else is installed.

Geometry (m): x in [0, 2p] (lateral planes x = 0 and x = 2p adiabatic, midway to the neighbouring legs), y in [0, Ly], z from the bottom of
the concrete. Layers: concrete, cushion, aerated concrete, mortar (conformal interfaces). Pipe axis at z_c = top of aerated concrete +
d_o/2 + clearance. Bend model: leg a (full tube at x = p/2, y = 0 to y_b), a half torus of radius p/2 centred at (p, y_b) (a bend of 180
degrees, full tube), leg b (x = 3p/2, y = y_b to 0); Ly = y_b + p/2 + d_o/2 + 10 mm. Straight model (no bend): legs a and b over y = 0 to
Ly. The pipe is a hole; its wall carries the Robin condition (kfloor_bend.py).
"""
from __future__ import annotations

import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))


def layers(P):
    th = [P["th_conc"], P["th_lev"], P["th_pur1"] + P["th_pur2"], P["th_scr"]]
    z = np.concatenate([[0.0], np.cumsum(th)])
    ro = 0.5 * P["d_o"]
    zc = z[3] + ro + P["zc_clear"]
    return z, zc, ro


def build(P, hp, yb=None, Ly=None, bend=True, hmax_factor=5.0, grow=14.0, verbose=False):
    """hp: mesh size at the pipe wall (m). Returns dict with nodes, tets, layer of each tet, top/bottom/pipe triangles."""
    import gmsh
    p = P["p"]
    z, zc, ro = layers(P)
    H = z[-1]
    R = 0.5 * p
    if bend:
        Ly = yb + R + ro + 0.010          # 10 mm of material beyond the outer edge of the bend tube
    else:
        yb = Ly
    gmsh.initialize()
    try:
        gmsh.option.setNumber("General.Terminal", 1 if verbose else 0)
        gmsh.model.add("bend")
        occ = gmsh.model.occ
        W = 2.0 * p
        boxes = [occ.addBox(0, 0, z[i], W, Ly, z[i + 1] - z[i]) for i in range(4)]
        # pipe tool
        a = occ.addCylinder(0.5 * p, 0, zc, 0, yb, 0, ro)
        b_start = Ly if not bend else yb
        b = occ.addCylinder(1.5 * p, b_start, zc, 0, -b_start, 0, ro)
        tool = [(3, a), (3, b)]
        if bend:
            t = occ.addTorus(p, yb, zc, R, ro, angle=math.pi)
            tool.append((3, t))
        occ.synchronize()
        out, _ = occ.cut([(3, boxes[3])], tool, removeTool=True)
        mort = out
        occ.synchronize()
        allv = [(3, boxes[0]), (3, boxes[1]), (3, boxes[2])] + mort
        occ.fragment(allv, [])
        occ.synchronize()
        vols = gmsh.model.getEntities(3)
        surfs = gmsh.model.getEntities(2)
        top, bot, pipe = [], [], []
        eps = 1e-4
        for d, s in surfs:
            bb = gmsh.model.getBoundingBox(d, s)
            typ = gmsh.model.getType(d, s)
            if typ != "Plane":
                pipe.append(s)
            elif abs(bb[2] - H) < eps and abs(bb[5] - H) < eps:
                top.append(s)
            elif abs(bb[2]) < eps and abs(bb[5]) < eps:
                bot.append(s)
        # size fields
        hmax = hmax_factor * hp
        f = gmsh.model.mesh.field
        f1 = f.add("Distance")
        f.setNumbers(f1, "SurfacesList", pipe)
        f.setNumber(f1, "Sampling", 200)
        f2 = f.add("Threshold")
        f.setNumber(f2, "InField", f1)
        f.setNumber(f2, "SizeMin", hp)
        f.setNumber(f2, "SizeMax", hmax)
        f.setNumber(f2, "DistMin", 1.5 * hp)
        f.setNumber(f2, "DistMax", grow * hp)
        f3 = f.add("Box")
        f.setNumber(f3, "VIn", max(2.0 * hp, 0.004))
        f.setNumber(f3, "VOut", hmax)
        f.setNumber(f3, "XMin", -1)
        f.setNumber(f3, "XMax", W + 1)
        f.setNumber(f3, "YMin", -1)
        f.setNumber(f3, "YMax", Ly + 1)
        f.setNumber(f3, "ZMin", z[1] - 1e-3)
        f.setNumber(f3, "ZMax", H + 1e-3)
        f.setNumber(f3, "Thickness", 0.02)
        f4 = f.add("Min")
        f.setNumbers(f4, "FieldsList", [f2, f3])
        f.setAsBackgroundMesh(f4)
        gmsh.option.setNumber("Mesh.MeshSizeFromPoints", 0)
        gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 0)
        gmsh.option.setNumber("Mesh.MeshSizeExtendFromBoundary", 0)
        gmsh.option.setNumber("Mesh.Algorithm3D", 1)
        gmsh.option.setNumber("Mesh.Optimize", 1)
        gmsh.model.mesh.generate(3)
        tags, xyz, _ = gmsh.model.mesh.getNodes()
        xyz = xyz.reshape(-1, 3)
        idx = {int(t): i for i, t in enumerate(tags)}
        order = np.argsort(tags)
        # tets by volume
        tet_nodes, tet_layer = [], []
        for d, v in vols:
            cm = gmsh.model.occ.getCenterOfMass(3, v)
            lay = int(np.searchsorted(z, cm[2]) - 1)
            et, _, nt = gmsh.model.mesh.getElements(3, v)
            for e, nn in zip(et, nt):
                if e == 4:
                    arr = np.array([idx[int(x)] for x in nn], dtype=np.int64).reshape(-1, 4)
                    tet_nodes.append(arr)
                    tet_layer.append(np.full(len(arr), lay, dtype=np.int8))
        tets = np.vstack(tet_nodes)
        tlay = np.concatenate(tet_layer)

        def tris(sl):
            res = []
            for s in sl:
                et, _, nt = gmsh.model.mesh.getElements(2, s)
                for e, nn in zip(et, nt):
                    if e == 2:
                        res.append(np.array([idx[int(x)] for x in nn], dtype=np.int64).reshape(-1, 3))
            return np.vstack(res)
        if verbose:
            print('top', top, 'bot', bot, 'pipe', pipe)
        T_top, T_bot, T_pipe = tris(top), tris(bot), tris(pipe)
        info = dict(p=p, W=W, hp=hp, yb=yb, Ly=Ly, R=R, bend=bend, H=H, zc=zc, ro=ro, z=z.tolist(), n_nodes=len(xyz), n_tets=len(tets),
                    n_pipe_tris=len(T_pipe))
    finally:
        gmsh.finalize()
    return dict(xyz=xyz, tets=tets, layer=tlay, top=T_top, bot=T_bot, pipe=T_pipe, info=info)


if __name__ == "__main__":
    import time
    import kfloor_core as kc
    P = kc.make_P(p=0.2)
    for hp in (0.006, 0.004):
        t = time.time()
        m = build(P, hp, yb=0.5, bend=True)
        print(hp, m["info"]["n_nodes"], m["info"]["n_tets"], m["info"]["n_pipe_tris"], round(time.time() - t, 1))
