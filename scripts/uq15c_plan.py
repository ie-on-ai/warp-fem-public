"""Campaign 15 part C: job lists for the propagation runs (written before the runs; the corner list comes from uq15c_analyze corners).

  .venv/bin/python scripts/uq15c_plan.py ends | rv | scen
ends -> results/15C/jobs/ends.jsonl : nominal, then one job per input and end of its k = 1 interval that differs from the nominal.
rv   -> results/15C/jobs/rv.jsonl   : 32 random vertices of the k = 1 box (seed 15, numpy.random.default_rng(15), every input at its lower or upper
        end with equal probability).
scen -> results/15C/jobs/scen.jsonl : the four discrete scenarios of 11 (delay, start stamp, 21 mm pipe, 118 mm pitch).
The planner asserts every vector it writes (uq15c_model.assert_vector); the worker asserts it again before running.
"""
import json
import sys
from pathlib import Path

import numpy as np

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "scripts"))
import uq15c_inputs as I
from uq15c_model import assert_vector

JOBS = Path(_REPO / "results/15C/jobs")


def main():
    JOBS.mkdir(parents=True, exist_ok=True)
    c = sys.argv[1]
    lst = I.inputs()
    if c == "ends":
        n = 0
        with open(JOBS / "ends.jsonl", "w") as fh:
            fh.write(json.dumps(dict(id="nominal", kind="nominal", x={})) + "\n")
            for sp in lst:
                lo, hi = sp.interval(1.0)
                for end, v in (("lo", lo), ("hi", hi)):
                    if v != sp.nominal:
                        kind = f"end-{sp.name}-{end}"
                        x = {sp.name: v}
                        assert_vector(x, kind)
                        fh.write(json.dumps(dict(id=kind, kind=kind, x=x)) + "\n")
                        n += 1
        print("ends:", n, "end jobs + nominal")
    elif c == "rv":
        rng = np.random.default_rng(15)
        with open(JOBS / "rv.jsonl", "w") as fh:
            for j in range(32):
                x = {}
                for sp in lst:
                    lo, hi = sp.interval(1.0)
                    x[sp.name] = float(hi if rng.integers(2) else lo)
                assert_vector(x, "vertex")
                fh.write(json.dumps(dict(id=f"vertex{j:02d}", kind="vertex", x=x)) + "\n")
        print("rv: 32 vertices")
    elif c == "scen":
        with open(JOBS / "scen.jsonl", "w") as fh:
            for sid in I.SCENARIOS:
                fh.write(json.dumps(dict(id=sid, kind=sid, x={})) + "\n")
        print("scen:", len(I.SCENARIOS))
    else:
        sys.exit("usage: uq15c_plan.py ends|rv|scen")


if __name__ == "__main__":
    main()
