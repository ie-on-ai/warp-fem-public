"""Laminate data of model P per measured step (results/06): A, B, D (reference plane = glass bottom) and
the thermal force and moment resultants N*, M* at 25 C of the stack born by that step (s0 in
hu_nl_plate: N = A eps0 + B kappa - N*), outside and inside the Fig. 5 Cu regions, and the
small-deflection curvature they imply. Each group is stress-free in the state of the laminate at its
birth (staged, uniform small-deflection laminate solved per region type, as the closed-form check of
results/04), so the WAL inherits the glass expansion at 360 C. No FEM.
Usage: python scripts/hu_nl_laminate_table.py OUT.json"""
import json
import sys

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "scripts"))
import numpy as np

import hu_foplp as hu
import hu_nl_plate as nl

sc = hu.scenario_process("P")
groups, C, TH, MS = nl.laminate(sc)
th = sc.theta
Ts, segs, born = nl.segments(sc)
names = [s["name"] for s in sc.stages]
Tb = {}
for g, b in sc.birth.items():
    st = sc.stages[names.index(b)]
    Tb[g] = th[hu.PI[st["T"]]] if st["T"] else hu.T_ROOM
Tb["glass"] = hu.T_ROOM
rows = []
# staged small-deflection laminate per region type: e (6) at every stage, births record it
eb = {typ: {} for typ in (0, 1)}
active = ["glass"]
for typ in (0, 1):
    eb[typ]["glass"] = np.zeros(6)
state = {}
for si, st in enumerate(sc.stages):
    T = th[hu.PI[st["T"]]] if st["T"] else hu.T_ROOM
    act = [g for g in groups if g in st["active"]]
    for typ in (0, 1):
        Ct = sum(C[groups.index(g), typ] for g in act)
        s0 = sum(C[groups.index(g), typ] @ eb[typ][g] + TH[groups.index(g), typ] * (T - Tb[g]) for g in act)
        e = np.linalg.solve(Ct, s0)
        state[(st["name"], typ)] = (Ct, s0, e)
        for g, b in sc.birth.items():
            if b == st["name"]:
                eb[typ][g] = e.copy()
print("| step | region | A11 (N/mm) | A12 (N/mm) | B11 (N) | D11 (N mm) | D12 (N mm) | N* (N/mm) | M* (N) | kappa_lin (1/m) | areal mass (kg/m2) |")
print("|---|---|---|---|---|---|---|---|---|---|---|")
for k in range(1, 6):
    for typ, nm in ((0, "outside"), (1, "inside")):
        Ct, s0, e = state[(f"step{k}", typ)]
        st = sc.stages[names.index(f"step{k}")]
        act = [g for g in groups if g in st["active"]]
        kap = -1e3 * e[3]                  # w_xx = -kappa_x, 1/m; + = corners up
        mass = 1e9 * sum(MS[groups.index(g), typ] for g in act)   # t/mm2 -> kg/m2
        r = dict(step=k, region=nm, groups=act, A11=Ct[0, 0], A12=Ct[0, 1], B11=Ct[0, 3], D11=Ct[3, 3], D12=Ct[3, 4],
                 N_star=s0[0], M_star=s0[3], kappa_lin_per_m=kap, mass_kg_m2=mass)
        rows.append(r)
        print(f"| {k} | {nm} | {Ct[0, 0]:.5e} | {Ct[0, 1]:.5e} | {Ct[0, 3]:.5e} | {Ct[3, 3]:.5e} | "
              f"{Ct[3, 4]:.5e} | {s0[0]:+.4f} | {s0[3]:+.4f} | {kap:+.5f} | {mass:.4f} |")
layers = []
zb = np.concatenate([[0.0], np.cumsum([t for _, t in hu.SLABS])])
for si, (nm, t) in enumerate(hu.SLABS):
    ins, outs = sc.layout[nm]
    desc = lambda lst: " + ".join(f"{sc.parts[p][1]}({sc.parts[p][0]}, f={'1' if fc == 0 else ('%.4f' % hu.COVF[fc] if fc <= 3 else '%.4f' % (1 - hu.COVF[fc - 3]))}, T0={Tb[sc.parts[p][0]]:.0f} C)" for p, fc in lst)
    layers.append(dict(slab=nm, t_um=t * 1e3, z0_um=zb[si] * 1e3, inside=desc(ins), outside=desc(outs)))
    print(f"{nm:6s} t {t * 1e3:8.2f} um  inside: {desc(ins)} | outside: {desc(outs)}")
print("N*, M*: thermal + birth-strain resultants at 25 C (N = A eps0 + B kappa - N*), x-component; M* about the "
      "glass bottom. kappa_lin: free laminate, small deflection, + = corners up.")
json.dump(dict(rows=rows, layers=layers, T_stressfree=Tb), open(sys.argv[1], "w"), indent=1)
