"""Driver for the Hu et al. 2026 panel model (scripts/hu_foplp.py).

  python scripts/hu_run.py forward SCEN H OUT.json [nzg=1] [degree=2] [thin_et=1] [save=FIELD.npz] [param=value ...]

SCEN: P | P-cu230 | P-whole | paper-actual | paper-eqref | paper-avgref | paper-actual-whole.
param=value overrides one entry of theta (names in hu_foplp.PARAMS), e.g. diel_cte=0.
Writes every stage's L, S, D, ptp, max|w| and residual, the step table, the mesh and timings.
"""
import json
import sys
import time

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "scripts"))
import numpy as np

import hu_foplp as hu


def scenario(name):
    if name == "P":
        return hu.scenario_process("P")
    if name == "P-cu230":
        return hu.scenario_process("P-cu230", cu_with_fill=True)
    if name == "P-whole":
        return hu.scenario_process("P-whole", whole_layer=True)
    if name.startswith("paper-"):
        parts = name.split("-")
        return hu.scenario_paper(parts[1], whole_layer=len(parts) > 2 and parts[2] == "whole")
    raise ValueError(name)


def main():
    cmd, scn, h, out = sys.argv[1], sys.argv[2], float(sys.argv[3]), sys.argv[4]
    assert cmd == "forward"
    opts = dict(nzg="1", degree="2", thin_et="1", save="")
    over = {}
    for a in sys.argv[5:]:
        k, v = a.split("=")
        if k in opts:
            opts[k] = v
        else:
            over[k] = float(v)
    hu.THIN_ET = float(opts["thin_et"])
    hu.init_warp()
    sc = scenario(scn)
    for k, v in over.items():
        sc.theta[hu.PI[k]] = v
    nzg, deg = int(opts["nzg"]), int(opts["degree"])
    m = hu.build_mesh(h, nz_glass=nzg)
    t0 = time.perf_counter()
    st = hu.Staged(m, sc, degree=deg)
    t_setup = time.perf_counter() - t0
    r = st.run(keep_fields=bool(opts["save"]))
    res = dict(scenario=scn, h=h, nz_glass=nzg, degree=deg, thin_et=hu.THIN_ET, overrides=over, note=sc.note,
               meta=r["meta"], theta=dict(zip(hu.PNAME, r["theta"])), stages=r["stages"],
               steps={str(k): v for k, v in r["steps"].items()}, timings=r["timings"], setup_s=t_setup,
               w_over_h={str(k): v["maxabs"] / 1e3 / hu.T_TOTAL for k, v in r["steps"].items()})
    with open(out, "w") as fh:
        json.dump(res, fh, indent=1)
    if opts["save"]:
        np.savez(opts["save"], nodes=st.nodes, xs=m.xs, ys=m.ys, zs=m.zs, degree=deg,
                 stage_names=np.array([s["name"] for s in sc.stages]), **{f"u_{k}": v for k, v in r["u"].items()})
    line = " | ".join(f"step{k}: L {v['L']:+.1f} S {v['S']:+.1f} D {v['D']:+.1f} um (w/h {res['w_over_h'][str(k)]:.2f})"
                      for k, v in r["steps"].items())
    print(f"{scn} h={h} nzg={nzg} deg={deg} thin_et={hu.THIN_ET} {over} dofs {st.dofs} "
          f"{r['timings']['total']:.1f} s (factor {r['timings']['factor']:.1f} s) || {line}", flush=True)


if __name__ == "__main__":
    main()
