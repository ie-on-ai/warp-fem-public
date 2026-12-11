"""POST HOC (not part of the protocol; its verdict is unchanged): hold-out predictions at earlier
iterates of each calibration, to show how flat the least-squares valley is and how much the hold-out
prediction depends on where along it the fit stops. Usage: python scripts/cheng_valley_posthoc.py OUT.json"""
import json
import sys

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "scripts"))
import numpy as np

import cheng_warp as cw

cw.init_warp()
res = {}
for split, hold in (("A", "TV3"), ("B", "TV1")):
    c = json.load(open(str(_REPO / f"results/03/calib-{split}.json")))
    st = cw.Staged(cw.build_package(cw.TV[hold], n=12, mode="aligned"))
    rows = []
    for k in (3, 5, 7):           # 1-based evaluation numbers along the path
        ev = c["evals"][k - 1]
        th = cw.THETA0.copy()
        th[[cw.PARAMS.index(p) for p in c["params"]]] = ev["x"]
        W = st.run(th, need=("S4",))["W"]
        ssr = float(np.sum(np.square(ev["residual_um"])))
        rows.append(dict(eval=k, x=ev["x"], fit_ssr_um2=ssr, hold_W=W, hold_error_um=W - cw.PAPER["measured"][hold]))
        print(split, json.dumps(rows[-1]), flush=True)
    rows.append(dict(eval="final", x=c["fitted"], fit_ssr_um2=float(np.sum(np.square(list(c["fit_residuals_um"].values())))),
                     hold_W=c["predicted_calibrated"][hold], hold_error_um=c["hold_out_error_um"]["calibrated"]))
    print(split, json.dumps(rows[-1]), flush=True)
    res[split] = rows
json.dump(res, open(sys.argv[1], "w"), indent=1)
