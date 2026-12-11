"""Campaign 13: independent-truth twin. Noise-free truth W (forward only) from the twin's truth kernel on a finer, aligned
N = 16 mesh (not nested with the fit's aligned N = 8), at the protocol truth values, 3 temperatures, for the designs given.
Usage: .venv/bin/python scripts/twin13_truth.py OUT.json N DESIGN_INDICES(comma)   (index 9 = held-out design)
"""
import json, sys, time
_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "scripts"))
import twin_core as tc


def main():
    out, n, des = sys.argv[1], int(sys.argv[2]), [int(x) for x in sys.argv[3].split(",")]
    tc.init()
    th = tc.theta_of(tc.TRUTH)
    res = dict(n=n, mode="aligned", truth=tc.TRUTH.tolist(), theta=th.tolist(), rows=[])
    for di in des:
        st = tc.make_solver(tc.ALL_DESIGNS[di], n=n)
        for T in tc.TEMPS:
            t0 = time.perf_counter()
            r = tc.evaluate(st, T, th)
            res["rows"].append(dict(design=di, emc=tc.ALL_DESIGNS[di][0], die=tc.ALL_DESIGNS[di][1], T=T, W=r["W"], ptp=r["ptp"],
                                    rel_residual=r["rel_residual"], dofs=r["dofs"], s=time.perf_counter() - t0, rss_gb=tc.peak_rss_gb()))
            print(f"design {di} {tc.ALL_DESIGNS[di]} T={T}: W={r['W']:+.6f} ptp={r['ptp']:.6f} ({time.perf_counter()-t0:.0f} s, rss {tc.peak_rss_gb():.2f} GB)", flush=True)
            json.dump(res, open(out, "w"), indent=1)
        del st


if __name__ == "__main__":
    main()
