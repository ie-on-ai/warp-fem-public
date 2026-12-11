"""Emulator of the twin FEM built from Warp adjoint runs (see results/09-protocol.md, "Fitting model").
For every (design, temperature): W(u) = A(u1, u2) + B(u1, u2) cte + C(u1, u2) s with A, B, C tensor-Chebyshev interpolants
on the Lobatto nodes of results/09/runs/emu-d<k>-n<N>.json. u = (theta - centre) / half-range for the four unknowns.
Index of a combination: 3 * design + temperature index (designs 0-8 candidates, 9 held out; 30 in all).
"""
import json
import sys

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "scripts"))
import numpy as np
from numpy.polynomial import chebyshev as C

ROOT = str(_REPO)
TEMPS = (25, 100, 150)
PRIOR_LO = np.array([0.7, 0.7, 200.0, 0.0])
PRIOR_HI = np.array([1.3, 1.3, 220.0, 6.0e-4])
CENTRE = 0.5 * (PRIOR_LO + PRIOR_HI)
HALF = 0.5 * (PRIOR_HI - PRIOR_LO)
TRUTH = np.array([1.12, 0.86, 213.4, 2.2e-4])
U_TRUTH = (TRUTH - CENTRE) / HALF
ND = 10


class Emulator:
    def __init__(self, n=8, nn=5, runs=ROOT + "/results/09/runs"):
        self.nn = nn
        k = np.arange(nn)
        x = -np.cos(np.pi * k / (nn - 1))                     # Lobatto nodes in [-1, 1], ascending
        V = C.chebvander(x, nn - 1)
        Vinv = np.linalg.inv(V)
        coef = np.zeros((3 * ND, 3, nn, nn))
        for d in range(ND):
            r = json.load(open(f"{runs}/emu-d{d}-n{n}.json" if nn == 5 else f"{runs}/emu7-d{d}-n{n}.json"))
            assert r["nn"] == nn and len(r["nodes"]) == nn * nn * 3, (d, len(r["nodes"]))
            for nd in r["nodes"]:
                t = TEMPS.index(nd["T"])
                A = nd["W"] - nd["B"]
                for f, v in enumerate((A, nd["B"], nd["C"])):
                    coef[3 * d + t, f, nd["i"], nd["j"]] = v
        # nodal values -> Chebyshev coefficients: c = Vinv F Vinv^T
        self.coef = np.einsum("ab,cfbd,ed->cfae", Vinv, coef, Vinv)
        D = np.zeros((nn, nn))                                  # d/dx on coefficient vectors
        for j in range(nn):
            e = np.zeros(nn); e[j] = 1.0
            de = C.chebder(e)
            D[: len(de), j] = de
        self.D = D

    def tv(self, x):
        return C.chebvander(np.array([x]), self.nn - 1)[0]

    def eval_all(self, u, jac=True):
        """W (30,), and dW/du (30, 4) if jac, at u (4,) normalised. Clips nothing: u is expected in [-1, 1]."""
        Vx, Vy = self.tv(u[1]), self.tv(u[2])
        cte = CENTRE[0] + HALF[0] * u[0]
        s = CENTRE[3] + HALF[3] * u[3]
        ABC = np.einsum("i,cfij,j->cf", Vx, self.coef, Vy)
        W = ABC[:, 0] + ABC[:, 1] * cte + ABC[:, 2] * s
        if not jac:
            return W
        Vxd, Vyd = Vx @ self.D, Vy @ self.D
        dABC_dx = np.einsum("i,cfij,j->cf", Vxd, self.coef, Vy)
        dABC_dy = np.einsum("i,cfij,j->cf", Vx, self.coef, Vyd)
        J = np.zeros((3 * ND, 4))
        J[:, 0] = ABC[:, 1] * HALF[0]
        J[:, 1] = dABC_dx[:, 0] + dABC_dx[:, 1] * cte + dABC_dx[:, 2] * s
        J[:, 2] = dABC_dy[:, 0] + dABC_dy[:, 1] * cte + dABC_dy[:, 2] * s
        J[:, 3] = ABC[:, 2] * HALF[3]
        return W, J


def fit_map(emu, idx, y, sigma, u0=None):
    """MAP estimate: min sum ((W_j(u) - y_j)/sigma)^2 + |u|^2, u in [-1, 1]^4. idx: combination indices (list), y data."""
    from scipy.optimize import least_squares
    idx = np.asarray(idx, int)
    y = np.asarray(y, float)
    u0 = np.zeros(4) if u0 is None else u0

    def fun(u):
        return np.concatenate([(emu.eval_all(u, jac=False)[idx] - y) / sigma, u])

    def jac(u):
        W, J = emu.eval_all(u)
        return np.vstack([J[idx] / sigma, np.eye(4)])

    sol = least_squares(fun, u0, jac=jac, bounds=(-np.ones(4), np.ones(4)), method="trf", ftol=1e-12, xtol=1e-12, gtol=1e-12)
    return sol.x
