"""Campaign 13 diagnostic (model only, declared 'seen before the hash'): zero-noise MAP fit of the N = 8 emulator, all 27
candidates, against the N = 16 truth. Reports parameter bias in tolerance units and held-out error; also the truth shift W16 - W8.
Usage: .venv/bin/python scripts/twin13_zero_noise.py OUT.json
"""
import json, sys
_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "scripts"))
import numpy as np
import twin13_common as c
import twin_emul as te
import twin_strategies as ts

c.merge()
emu = te.Emulator()
W16, W8 = c.load_truth16(), c.load_truth8()
d = W16 - W8
print("W16 - W8 over 27 candidates: mean %+.3f um, min %+.3f, max %+.3f, rms %.3f; held-out %s" % (d[:27].mean(), d[:27].min(), d[:27].max(), np.sqrt((d[:27]**2).mean()), np.array2string(d[27:], precision=3)))
for T in te.TEMPS:
    i = [3*k + te.TEMPS.index(T) for k in range(9)]
    print(f"  T={T}: dW mean {d[i].mean():+.3f} (min {d[i].min():+.3f}, max {d[i].max():+.3f})")
res = dict(dW_16_minus_8=d.tolist())
for tag, sig in (("sigma1", 1.0), ("sigma1e-3", 1e-3)):
    u = te.fit_map(emu, list(range(27)), W16[:27], sig)
    th = te.CENTRE + te.HALF * u
    err = th - te.TRUTH
    held = emu.eval_all(u, jac=False)[27:30] - W16[27:30]
    res[tag] = dict(theta=th.tolist(), err=err.tolist(), err_over_tol=(err/ts.TOL).tolist(), held_err=held.tolist(),
                    held_over_tol=(held/ts.HELD_TOL).tolist(), resid_rms=float(np.sqrt(np.mean((emu.eval_all(u, jac=False)[:27]-W16[:27])**2))),
                    at_bound=bool(np.any(np.abs(u) > 1 - 1e-9)))
    print(f"zero noise, weights {tag}: theta {np.array2string(th, precision=5)} err {np.array2string(err, precision=4)}")
    print(f"   err/tol {np.array2string(err/ts.TOL, precision=3)} held err {np.array2string(held, precision=3)} um (tol 2.0), fit residual rms {res[tag]['resid_rms']:.3f} um, at bound {res[tag]['at_bound']}")
json.dump(res, open(sys.argv[1], "w"), indent=1)
