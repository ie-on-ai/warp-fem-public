"""Comparison runs of results/09-protocol.md: three strategies over 100 evaluation seeds on the emulator.
Usage: .venv/bin/python scripts/twin_strategies.py OUT.json STRATS SIGMA TOLSCALE
  STRATS: comma list of seq, rand, all.  SIGMA in um (protocol 1.0).  TOLSCALE multiplies the four tolerances (protocol 1.0).
Truth measurements: W_truth from results/09/runs/truth-n8.json (FEM at the truth values) + sigma x z, z = default_rng(seed).standard_normal(27).
Count = smallest k (1..27) such that the criteria hold at k and at every later k' along the strategy's own order; 28 if not at 27.
"""
import json
import sys
import time

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "scripts"))
import numpy as np

import twin_emul as te

SEEDS = list(range(1000, 1100))
TOL = np.array([0.05, 0.11, 9.0, 2.1e-4])
HELD_TOL = 2.0
NC = 27


def load_truth():
    d = json.load(open(te.ROOT + "/results/09/runs/truth-n8.json"))
    W = np.zeros(30)
    for r in d["rows"]:
        W[3 * r["design"] + te.TEMPS.index(r["T"])] = r["W"]
    return W


def criteria(emu, u_hat, Wtruth, tolscale):
    th = te.CENTRE + te.HALF * u_hat
    par_ok = bool(np.all(np.abs(th - te.TRUTH) <= TOL * tolscale))
    Wp = emu.eval_all(u_hat, jac=False)
    held_err = Wp[27:30] - Wtruth[27:30]
    return par_ok and bool(np.all(np.abs(held_err) <= HELD_TOL * tolscale)), th, held_err


def count_from(flags):
    """flags[k-1] = criteria hold at step k (k = 1..27)."""
    n = len(flags)
    for k in range(1, n + 1):
        if all(flags[k - 1:]):
            return k
    return n + 1


def choose_next(emu, u_hat, measured, sigma):
    W, J = emu.eval_all(u_hat)
    M = np.eye(4)
    for j in measured:
        M = M + np.outer(J[j], J[j]) / sigma**2
    best, bj = -np.inf, -1
    for c in range(NC):
        if c in measured:
            continue
        v = np.linalg.slogdet(M + np.outer(J[c], J[c]) / sigma**2)[1]
        if v > best + 1e-12:
            best, bj = v, c
    return bj


def run_seed(emu, Wtruth, seed, strat, sigma, tolscale):
    z = np.random.default_rng(seed).standard_normal(NC)
    y = Wtruth[:NC] + sigma * z
    flags, ests, held, order = [], [], [], []
    if strat == "all":
        u = te.fit_map(emu, list(range(NC)), y, sigma)
        ok, th, he = criteria(emu, u, Wtruth, tolscale)
        return dict(seed=seed, count=27 if ok else 28, order=list(range(NC)), final_theta=th.tolist(), final_held_err=he.tolist(),
                    final_ok=bool(ok))
    perm = np.random.default_rng(10_000_000 + seed).permutation(NC).tolist() if strat == "rand" else None
    measured, u = [], np.zeros(4)                               # k = 0: prior centre
    for k in range(1, NC + 1):
        c = choose_next(emu, u, measured, sigma) if strat == "seq" else perm[k - 1]
        measured.append(c); order.append(c)
        u = te.fit_map(emu, measured, y[measured], sigma)
        ok, th, he = criteria(emu, u, Wtruth, tolscale)
        flags.append(ok); ests.append(th.tolist()); held.append(he.tolist())
    return dict(seed=seed, count=count_from(flags), order=order, flags=flags, theta_k=ests, held_err_k=held)


def main():
    out, strats, sigma, tolscale = sys.argv[1], sys.argv[2].split(","), float(sys.argv[3]), float(sys.argv[4])
    emu = te.Emulator()
    Wtruth = load_truth()
    res = dict(sigma=sigma, tolscale=tolscale, tol=(TOL * tolscale).tolist(), held_tol=HELD_TOL * tolscale, seeds=SEEDS, strategies={})
    for st in strats:
        t0 = time.perf_counter()
        runs = [run_seed(emu, Wtruth, s, st, sigma, tolscale) for s in SEEDS]
        cnt = np.array([r["count"] for r in runs])
        res["strategies"][st] = dict(runs=runs, counts=cnt.tolist())
        q = np.percentile(cnt, [25, 50, 75])
        print(f"{st}: sigma={sigma} tolscale={tolscale} median {q[1]:.1f} q25 {q[0]:.1f} q75 {q[2]:.1f} min {cnt.min()} max {cnt.max()} "
              f"not-reached(28) {int((cnt == 28).sum())}/100 ({time.perf_counter() - t0:.0f} s)", flush=True)
        json.dump(res, open(out, "w"))
    json.dump(res, open(out, "w"))


if __name__ == "__main__":
    main()
