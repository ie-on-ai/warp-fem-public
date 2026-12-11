"""Campaign 15 part C: the model wrapper. One forward run of 11's model at an input vector, returning the 19 quantities.

  from uq15c_model import run, assert_vector

`run(x, kind, expect)`: x is a dict name -> value (names absent = nominal). Before the run the vector is ASSERTED against the protocol (campaign 14's
A2 lesson): every name is an input of the inventory; every value lies inside the k = 1 interval; for kind 'nominal' x is empty, for 'end-<name>-<lo|hi>' exactly
that one input is set, at that end of its interval; for 'vertex' every input is at one end of its interval; for 'corner' every value is an end (or nominal).
The resolved overrides of 11's parameters are returned and printed so that the log shows what ran.
11's model is imported (floor_compare.run_model at level 3, comparison period, N = 64, dt = 2.5 min), never edited.
"""
from __future__ import annotations

import json
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import floor_compare as fcmp  # noqa: E402
import floor_core as fc  # noqa: E402
import floor_data as fd  # noqa: E402
import uq15c_inputs as I  # noqa: E402
import uq15c_quant as Q  # noqa: E402

LEVEL, PERIOD = 3, "comp"
_INP = None


def assert_vector(x: dict, kind: str):
    sp = I.specs()
    for n, v in x.items():
        assert n in sp, f"unknown input {n}"
        lo, hi = sp[n].interval(1.0)
        assert lo - 1e-12 <= v <= hi + 1e-12, f"{n}={v} outside the k = 1 interval [{lo}, {hi}]"
    if kind == "nominal":
        assert not x, "the nominal run must not set any input"
    elif kind.startswith("end-"):
        _, n, end = kind.split("-", 2)
        assert list(x) == [n], f"end run {kind} must set exactly {n}, got {list(x)}"
        lo, hi = sp[n].interval(1.0)
        want = lo if end == "lo" else hi
        assert abs(x[n] - want) <= 1e-12 * max(1.0, abs(want)), f"{kind}: {n}={x[n]} is not the {end} end {want}"
        assert abs(want - sp[n].nominal) > 0.0, f"{kind}: the {end} end equals the nominal"
    elif kind in ("vertex", "corner"):
        for n, v in x.items():
            lo, hi = sp[n].interval(1.0)
            assert abs(v - lo) <= 1e-12 * max(1.0, abs(lo)) or abs(v - hi) <= 1e-12 * max(1.0, abs(hi)), f"{kind}: {n}={v} is not an end of [{lo}, {hi}]"
        if kind == "vertex":
            assert set(x) == set(n for n in sp if sp[n].interval(1.0)[0] != sp[n].interval(1.0)[1]), "a vertex sets every input that has a range"
    elif kind == "check":
        pass            # ladder only: any vector inside the k = 1 box (finite-difference steps); never used for the propagation
    elif kind.startswith("sc-"):
        assert not x and kind in I.SCENARIOS, kind
    else:
        raise AssertionError("unknown kind " + kind)


def run(x: dict, kind: str, save_series: str | None = None):
    global _INP
    assert_vector(x, kind)
    if kind.startswith("sc-"):
        P, extra = I.scenario_run(kind)
    else:
        P, extra = I.to_run(x)
    ov = {k: v for k, v in P.items() if v != fc.DEFAULTS[k]}
    ex = {k: v for k, v in extra.items() if v != (1.0 if k == "fscale" else 0.0)}
    fc.init_warp()
    if _INP is None:
        _INP = fd.load_inputs()
    t0 = time.time()
    r = fcmp.run_model(_INP, P, LEVEL, PERIOD, check_energy=False, **extra)
    wall = time.time() - t0
    q = Q.model_quantities(_INP, r)
    if save_series:
        np.savez(save_series, t=r["t"], Q=r["Q"], Tret=r["Tret"], qdown=r["qdown"], qup=r["qup"])
    return dict(q=q, overrides={k: float(v) if not isinstance(v, bool) else v for k, v in ov.items()}, extra=ex, wall_s=wall, nodes=int(r["nodes"]))


if __name__ == "__main__":
    out = run({}, "nominal")
    print(json.dumps({k: v for k, v in out.items() if k != "q"}), "P1_total", out["q"]["P1_total"])
