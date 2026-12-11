"""Campaign 15A: plumbing check of the wrapper (a coarse-mesh run, n = 4 and 24 steps per cooling, no information on the intervals at n = 12):
every input, set to the upper end of its k = 1 interval (the lower end where the upper is nominal), must change W of at least one step against the
nominal run of the same coarse setting; a change below 1e-9 relative is reported as "no effect" and must be explained in the protocol
(expected: the CTE above Tg and the glass-transition temperature of the EMC, which a cooling from 125 C never reaches).
  .venv/bin/python scripts/uq15a_plumb.py
"""
import json
import sys

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "scripts"))
import uq15a_chen as M

M.init()
nom = M.run({}, n=4, ncool=24)["steps"]
rows = []
for n, sp in M.SPECS.items():
    lo, hi = sp.interval(1.0)
    v = hi if hi != sp.nominal else lo
    r = M.run({n: v}, n=4, ncool=24)["steps"]
    eff = {k: (r[k]["W"] - nom[k]["W"]) / abs(nom[k]["W"]) for k in nom}
    ok = max(abs(e) for e in eff.values()) > 1e-9
    rows.append(dict(name=n, value=v, rel_change=eff, effect=ok))
    print(f"{n:10s} {v:10.4g}  " + "  ".join(f"{k} {e:+.2e}" for k, e in eff.items()) + ("" if ok else "   NO EFFECT"), flush=True)
json.dump(dict(nominal=nom, rows=rows, no_effect=[r["name"] for r in rows if not r["effect"]]), open(str(_REPO / "results/15A/ladder/plumb.json"), "w"), indent=1)
print("no effect:", [r["name"] for r in rows if not r["effect"]])
