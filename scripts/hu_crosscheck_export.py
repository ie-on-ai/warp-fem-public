"""Cross-code check (c), warp side: run model P on the h = 50 mm mesh and export the mesh, the per-stage
cell data (moduli, Poisson ratios, eigenstrains, transverse moduli, birth-field selectors) and the
warp results, for scripts/hu_skfem_reference.py.
Usage: python scripts/hu_crosscheck_export.py OUT.npz [H]
"""
import json
import sys

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "scripts"))
import numpy as np

import hu_foplp as hu

out = sys.argv[1]
h = float(sys.argv[2]) if len(sys.argv) > 2 else 50.0
hu.init_warp()
sc = hu.scenario_process("P")
m = hu.build_mesh(h)
st = hu.Staged(m, sc)
dump = {}
r = st.run(dump=dump)
names = [s["name"] for s in sc.stages]
analytic = [bool(s.get("analytic")) for s in sc.stages]
th = sc.theta
T_an = th[hu.PI[sc.stages[0]["T"]]]
data = dict(xs=m.xs, ys=m.ys, zs=m.zs, cnu=st.cnu.numpy(), stage_names=np.array(names), analytic=np.array(analytic),
            birth_slots=np.array(st.birth_slots), glass_cte=th[hu.PI["glass_cte"]] * 1e-6, T_analytic=T_an,
            results=json.dumps(r["stages"]), warp_nodes=st.nodes)
for nm, dd in dump.items():
    for k, v in dd.items():
        data[f"{k}__{nm}"] = v
for nm, u in r["u"].items():
    data[f"u__{nm}"] = u
np.savez(out, **data)
print(out, st.dofs, json.dumps({k: [round(v[q], 4) for q in "LSD"] for k, v in r["stages"].items()}))
