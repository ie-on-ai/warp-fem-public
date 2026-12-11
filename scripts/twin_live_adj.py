"""Sequential D-optimal strategy for ONE seed with live Warp adjoint Jacobians at every step (instead of the emulator's
derivatives); the estimate theta_hat_k still comes from the emulator fit (protocol estimator). Compares the chosen
order with the emulator-based run of the same seed (results/09/runs/strat-seq.json).
Usage: .venv/bin/python scripts/twin_live_adj.py OUT.json SEED NSTEPS
"""
import json
import sys
import time

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "scripts"))
import numpy as np

import twin_core as tc
import twin_emul as te
import twin_strategies as ts


def main():
    out, seed, nsteps = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    tc.init()
    emu = te.Emulator()
    Wt = ts.load_truth()
    sigma = 1.0
    z = np.random.default_rng(seed).standard_normal(27)
    y = Wt[:27] + sigma * z
    solvers = [tc.make_solver(tc.ALL_DESIGNS[d], n=8) for d in range(9)]
    ref = json.load(open(te.ROOT + "/results/09/runs/strat-seq.json"))["strategies"]["seq"]["runs"]
    ref_order = [r for r in ref if r["seed"] == seed][0]["order"]
    measured, u, rows = [], np.zeros(4), []
    for k in range(1, nsteps + 1):
        t0 = time.perf_counter()
        th = te.CENTRE + te.HALF * u
        thf = tc.theta_of(th)
        Jlive = np.zeros((27, 4))
        for d in range(9):
            for ti, T in enumerate(tc.TEMPS):
                g = tc.evaluate(solvers[d], T, thf, grad=True)["grad"]
                Jlive[3 * d + ti] = g[tc.UNK] * te.HALF
        _, Jemu = emu.eval_all(u)
        M = np.eye(4)
        for j in measured:
            M = M + np.outer(Jlive[j], Jlive[j]) / sigma**2
        best, bj = -np.inf, -1
        for c in range(27):
            if c in measured:
                continue
            v = np.linalg.slogdet(M + np.outer(Jlive[c], Jlive[c]) / sigma**2)[1]
            if v > best + 1e-12:
                best, bj = v, c
        rel = float(np.abs(Jlive - Jemu[:27]).max() / np.abs(Jlive).max())
        measured.append(bj)
        u = te.fit_map(emu, measured, y[measured], sigma)
        rows.append(dict(step=k, chosen_live=bj, chosen_emulator_run=ref_order[k - 1], J_rel_diff_emulator_vs_live=rel, s=time.perf_counter() - t0))
        print(f"step {k}: live-adjoint choice {bj} (design {bj // 3}, T {tc.TEMPS[bj % 3]}), emulator-run choice {ref_order[k - 1]}; "
              f"max |J_emu - J_live| / max|J| = {rel:.2e}  ({time.perf_counter() - t0:.0f} s)", flush=True)
        json.dump(dict(seed=seed, rows=rows), open(out, "w"), indent=1)
    agree = sum(r["chosen_live"] == r["chosen_emulator_run"] for r in rows)
    print(f"LIVE ADJOINT seed {seed}: {agree}/{len(rows)} steps choose the same candidate as the emulator run", flush=True)


if __name__ == "__main__":
    main()
