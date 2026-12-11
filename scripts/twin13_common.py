"""Campaign 13: merge of the N = 16 truth runs and a load_truth() for the strategies (imports twin_*.py unchanged)."""
import glob, json, sys
_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "scripts"))
import numpy as np
import twin_emul as te
import twin_strategies as ts

R13 = te.ROOT + "/results/13/runs"
MERGED = R13 + "/truth-n16.json"


def merge():
    rows = []
    for f in sorted(glob.glob(R13 + "/truth-n16-d*.json")):
        rows += json.load(open(f))["rows"]
    rows.sort(key=lambda r: (r["design"], r["T"]))
    assert len(rows) == 30 and len({(r["design"], r["T"]) for r in rows}) == 30
    json.dump(dict(n=16, mode="aligned", truth=te.TRUTH.tolist(), rows=rows), open(MERGED, "w"), indent=1)
    return rows


def load_truth16():
    W = np.zeros(30)
    for r in json.load(open(MERGED))["rows"]:
        W[3 * r["design"] + te.TEMPS.index(r["T"])] = r["W"]
    return W


_orig_load_truth = ts.load_truth


def load_truth8():
    return _orig_load_truth()


ts.load_truth = load_truth16     # the strategies read the independent truth
