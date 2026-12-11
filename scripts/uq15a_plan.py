"""Campaign 15A: job lists (written before the runs; the corner list comes from uq15a_analyze corners).

  .venv/bin/python scripts/uq15a_plan.py ends | rv | nl
ends -> results/15A/jobs/ends.jsonl: the nominal run and one job per input and end of its k = 1 interval that differs from nominal
        (VE-P, n = 12, 120 steps per cooling).
rv   -> results/15A/jobs/rv.jsonl: 16 random vertices of the k = 1 box (seed 15, each input at its lower or upper end with equal
        probability), one run each (the three steps come from one run: one input vector shared by the steps).
nl   -> built by `uq15a_analyze nlcorners` (07's nonlinear plate at the extreme corners of steps 2 and 3).
"""
import json
import os
import sys
from pathlib import Path

import numpy as np

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "scripts"))
from uq15a_inputs import chen_inputs

JOBS = Path(os.environ.get("UQ15A_R", str(_REPO / "results/15A"))) / "jobs"
PROTO = "15A-hashed"


def main():
    JOBS.mkdir(parents=True, exist_ok=True)
    lst = chen_inputs()
    c = sys.argv[1]
    if c == "ends":
        with open(JOBS / "ends.jsonl", "w") as fh:
            fh.write(json.dumps(dict(id="15A-nominal", protocol=PROTO, x={}, n=12, ncool=120)) + "\n")
            for sp in lst:
                lo, hi = sp.interval(1.0)
                for end, v in (("lo", lo), ("hi", hi)):
                    if v != sp.nominal:
                        fh.write(json.dumps(dict(id=f"15A-{sp.name}-{end}", protocol=PROTO, x={sp.name: v}, n=12, ncool=120)) + "\n")
    elif c == "rv":
        rng = np.random.default_rng(15)
        with open(JOBS / "rv.jsonl", "w") as fh:
            for j in range(16):
                x = {}
                for sp in lst:
                    lo, hi = sp.interval(1.0)
                    x[sp.name] = float(hi if rng.integers(2) else lo)
                fh.write(json.dumps(dict(id=f"15A-rv{j:02d}", protocol=PROTO, x=x, n=12, ncool=120)) + "\n")
    else:
        sys.exit("usage: uq15a_plan.py ends|rv")
    print(c, "written")


if __name__ == "__main__":
    main()
