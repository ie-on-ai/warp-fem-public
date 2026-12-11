"""Campaign 14: job lists for the propagation runs (written before the runs; the corner lists come from uq14_analyze corners0x).

  .venv/bin/python scripts/uq14_plan.py ends03 | ends04
ends03 -> results/14/jobs/03-ends.jsonl (one job per input and end of its k = 1 interval, all three vehicles for a shared input, the
          one vehicle for a per-vehicle thickness) and results/14/jobs/03-rv.jsonl (32 random vertices of the k = 1 box, seed 14,
          each run for all three vehicles with one input vector).
ends04 -> results/14/jobs/04-ends.jsonl: nominal (h = 50 mm), one job per input and end, and the step-by-step adjoint runs
          04-ad-step1..5 (h = 50 mm; the stored step-5 gradient is at h = 25 mm and needs 9.5 GB, above the 8 GB budget).
"""
import json
import sys
from pathlib import Path

import numpy as np

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "scripts"))
from uq14_inputs import cheng_inputs, hu_inputs

import os

JOBS = Path(os.environ.get("UQ14_R14", str(_REPO / "results/14"))) / "jobs"
TVS = ["TV1", "TV2", "TV3"]


def ends(lst):
    for sp in lst:
        lo, hi = sp.interval(1.0)
        for end, v in (("lo", lo), ("hi", hi)):
            if v != sp.nominal:
                yield sp, end, v


def main():
    JOBS.mkdir(parents=True, exist_ok=True)
    c = sys.argv[1]
    if c == "ends03":
        lst = cheng_inputs()
        with open(JOBS / "03-ends.jsonl", "w") as fh:
            for sp, end, v in ends(lst):
                fh.write(json.dumps(dict(id=f"03-{sp.name}-{end}", x={sp.name: v}, vehicles=[sp.vehicle] if sp.vehicle else TVS, n=12)) + "\n")
        rng = np.random.default_rng(14)
        with open(JOBS / "03-rv.jsonl", "w") as fh:
            for j in range(32):
                x = {}
                for sp in lst:
                    lo, hi = sp.interval(1.0)
                    x[sp.name] = float(hi if rng.integers(2) else lo)
                fh.write(json.dumps(dict(id=f"03-rv{j:02d}", x=x, vehicles=TVS, n=12)) + "\n")
    elif c == "ends04":
        lst = hu_inputs()
        with open(JOBS / "04-ends.jsonl", "w") as fh:
            fh.write(json.dumps(dict(id="04-nominal", x={}, h=50.0)) + "\n")
            for k in range(1, 6):
                fh.write(json.dumps(dict(id=f"04-ad-step{k}", x={}, h=50.0, grad=True, final=f"step{k}")) + "\n")
            for sp, end, v in ends(lst):
                fh.write(json.dumps(dict(id=f"04-{sp.name}-{end}", x={sp.name: v}, h=50.0)) + "\n")
    elif c == "ends04A1":
        import uq14_inputs
        assert uq14_inputs.VARIANT == "A1", "run with UQ14_VARIANT=A1 (amendment A2)"
        with open(JOBS / "04-A2-ends.jsonl", "w") as fh:
            for sp, end, v in ends([x for x in hu_inputs() if x.name in ("T_diel", "T_rel")]):
                if end == "lo":
                    fh.write(json.dumps(dict(id=f"04-A2-{sp.name}-lo", x={sp.name: v}, h=50.0)) + "\n")
    else:
        sys.exit("usage: uq14_plan.py ends03|ends04")
    print(c, "written")


if __name__ == "__main__":
    main()
