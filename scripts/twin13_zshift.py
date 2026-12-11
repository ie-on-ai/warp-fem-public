"""Campaign 13 (model only): through-thickness discretisation shift. TV1 at the truth values, aligned N, nz elements per slab.
Usage: .venv/bin/python scripts/twin13_zshift.py OUT.json N NZ"""
import json, sys, time
_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "scripts"))
import twin_core as tc

out, n, nz = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
tc.init()
st = tc.make_solver(tc.DESIGNS[0], n=n, nz=nz)
th = tc.theta_of(tc.TRUTH)
res = dict(n=n, nz=nz, dofs=st.dofs, rows=[])
for T in tc.TEMPS:
    t0 = time.perf_counter(); r = tc.evaluate(st, T, th)
    res["rows"].append(dict(T=T, W=r["W"], ptp=r["ptp"], s=time.perf_counter() - t0, rss_gb=tc.peak_rss_gb()))
    print(f"N={n} nz={nz} dofs={st.dofs} T={T}: W={r['W']:+.6f} ptp={r['ptp']:.6f} ({time.perf_counter()-t0:.0f} s, rss {tc.peak_rss_gb():.2f} GB)", flush=True)
    json.dump(res, open(out, "w"), indent=1)
