"""Rank and conditioning of J^T J at the truth (normalised columns, sigma = 1 um) for several candidate subsets, from the
emulator Jacobian (and, for the 27 candidates, from the Warp adjoint of truth-n8 as a cross-check).
Usage: .venv/bin/python scripts/twin_info_rank.py OUT.json
"""
import json
import sys

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "scripts"))
import numpy as np

import twin_emul as te

NAMES = ["emc_cte", "emc_E", "T_bond", "shrink"]


def describe(J, label):
    M = J.T @ J
    w, V = np.linalg.eigh(M)
    sv = np.linalg.svd(J, compute_uv=False)
    rank = int((sv > sv[0] * 1e-8).sum())
    cond = float(sv[0] / sv[-1]) if sv[-1] > 0 else float("inf")
    out = dict(label=label, n_rows=int(J.shape[0]), eig=w.tolist(), rank=rank, cond_J=cond, cond_JtJ=float(w[-1] / max(w[0], 1e-300)),
               weakest_direction=dict(zip(NAMES, V[:, 0].tolist())))
    try:
        C = np.linalg.inv(M)
        out["crb_sd_physical"] = dict(zip(NAMES, (np.sqrt(np.diag(C)) * te.HALF).tolist()))
    except np.linalg.LinAlgError:
        out["crb_sd_physical"] = None
    return out


def main():
    emu = te.Emulator()
    W, J = emu.eval_all(te.U_TRUTH)
    d = json.load(open(te.ROOT + "/results/09/runs/truth-n8.json"))
    Jadj = np.zeros((30, 4))
    for r in d["rows"]:
        Jadj[3 * r["design"] + te.TEMPS.index(r["T"])] = np.array(r["grad"])[[0, 1, 6, 7]] * te.HALF
    sets = {"all 27 candidates": list(range(27)),
            "TV1-TV3 x 3 temperatures": [3 * dd + t for dd in range(3) for t in range(3)],
            "25 C only (9 designs)": [3 * dd for dd in range(9)],
            "100 C only": [3 * dd + 1 for dd in range(9)], "150 C only": [3 * dd + 2 for dd in range(9)],
            "25 and 150 C": [3 * dd + t for dd in range(9) for t in (0, 2)],
            "TV1 x 3 temperatures": [0, 1, 2]}
    res = dict(emulator_vs_adjoint_max_rel=float(np.abs(J[:27] - Jadj[:27]).max() / np.abs(Jadj[:27]).max()), sets=[])
    for k, idx in sets.items():
        o = describe(J[idx], k)
        res["sets"].append(o)
        print(f"{k:28s} rows {o['n_rows']:2d} rank {o['rank']} cond(J) {o['cond_J']:.3g} eig(J^T J) {np.array2string(np.array(o['eig']), precision=3)}"
              + (f"  CRB sd {np.array2string(np.array(list(o['crb_sd_physical'].values())), precision=3)}" if o["crb_sd_physical"] else ""), flush=True)
    res["per_design_rows"] = []
    for dd in range(10):
        sv = np.linalg.svd(J[3 * dd:3 * dd + 3], compute_uv=False)
        res["per_design_rows"].append(dict(design=dd, rank=int((sv > sv[0] * 1e-8).sum()), sv=sv.tolist()))
        print(f"design {dd} alone (3 temperatures): rank {res['per_design_rows'][-1]['rank']}, singular values {np.array2string(sv, precision=3)}")
    print(f"emulator Jacobian vs truth-n8 adjoint Jacobian (max over 27 x 4, relative to max): {res['emulator_vs_adjoint_max_rel']:.2e}")
    json.dump(res, open(sys.argv[1], "w"), indent=1)


if __name__ == "__main__":
    main()
