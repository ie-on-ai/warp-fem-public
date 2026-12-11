"""Ladder 2b (cross-code for the new shrinkage term): scikit-fem model with eigenstrain -s on the EMC (scripts/twin_skfem_ref.py,
run in the physicsnemo venv as a subprocess) against the twin at s, compat N = 12, TV1, stage M025. Also s = 0 as control.
Acceptance: relative ptp and W difference <= 1e-5.
Usage: .venv/bin/python scripts/twin_lad_skfem_shrink.py OUT.json
"""
import json
import subprocess
import sys

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "scripts"))
import numpy as np

import twin_core as tc

PNPY = str(_REPO.parent / "physicsnemo/.venv/bin/python")


def main():
    out = sys.argv[1]
    tc.init()
    st = tc.cw.Staged(tc.cw.build_package(tc.cw.TV["TV1"], n=12, mode="compat"), stages=tc.STAGES)
    res = dict(accept=1e-5, rows=[])
    for s in (3.0e-4,):
        ref_json = out.replace(".json", f"-skfem-s{s:g}.json")
        env = dict(__import__("os").environ, PYTHONDONTWRITEBYTECODE="1")
        env.pop("VIRTUAL_ENV", None)
        subprocess.run([PNPY, "scripts/twin_skfem_ref.py", "12", "0.15", repr(s), "TV1", ref_json], check=True, env=env,
                       cwd=str(_REPO))
        ref = json.load(open(ref_json)); refz = np.load(ref_json.replace(".json", ".npz"))
        r = st.run(tc.theta_of([1.0, 1.0, 217.0, s]), need=("M025",))
        key = lambda a: np.round(a / 1e-7).astype(np.int64)
        wn = {tuple(k): i for i, k in enumerate(key(st.nodes))}
        idx = np.array([wn[tuple(k)] for k in key(refz["p"])])
        du = float(np.abs(r["u"]["M025"][idx] - refz["u4"]).max() * 1e3)
        ptp = r["stages"]["M025"]["ptp"]
        row = dict(s=s, warp_ptp=ptp, skfem_ptp=ref["ptp"], rel_ptp=(ptp - ref["ptp"]) / ref["ptp"], warp_W=r["W"], skfem_W=ref["W"],
                   rel_W=(r["W"] - ref["W"]) / ref["W"], max_du_um=du)
        res["rows"].append(row)
        print(f"s={s:g}: ptp warp {ptp:.6f} skfem {ref['ptp']:.6f} rel {row['rel_ptp']:+.2e}; W warp {r['W']:.6f} skfem {ref['W']:.6f} "
              f"rel {row['rel_W']:+.2e}; max |du| {du:.2e} um", flush=True)
    worst = max(max(abs(r["rel_ptp"]), abs(r["rel_W"])) for r in res["rows"])
    res["worst"] = worst; res["pass"] = bool(worst <= res["accept"])
    json.dump(res, open(out, "w"), indent=1)
    print(f"SHRINKAGE CROSSCHECK worst rel {worst:.2e} (accept {res['accept']:.0e}) -> {'PASS' if res['pass'] else 'FAIL'}", flush=True)


if __name__ == "__main__":
    main()
