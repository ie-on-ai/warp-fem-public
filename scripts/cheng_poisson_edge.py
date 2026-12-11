"""Step 2 control: one-stage bilayer plate (a + b of scripts/cheng_staged_check.py) against the plate-theory closed form,
for equal and unequal Poisson ratios and two plate sizes. Shows that the closed form is exact only for equal nu
(edge-strip effect of the Poisson mismatch, which falls with plate size). Usage: python scripts/cheng_poisson_edge.py"""
import sys
_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "scripts"))
import numpy as np
import cheng_warp as cw
import cheng_staged_check as sc
cw.init_warp()
STG = [("A", 1, ("sub",), {})]
def run(nu_a, nu_b, n, lx, nz=1, fitfrac=0.5):
    ta, tb = 0.168, 0.200
    xs = np.linspace(0, lx, n + 1)
    zs = np.concatenate([[0.0], np.linspace(0, ta, nz + 1)[1:], np.linspace(ta, ta + tb, nz + 1)[1:]])
    IX, IY, IZ = (a.ravel() for a in np.meshgrid(np.arange(n), np.arange(n), np.arange(2 * nz), indexing="ij"))
    cpart = -np.ones((IX.size, 2), np.int32)
    cpart[IZ // nz == 0, 0] = 2; cpart[IZ // nz == 1, 0] = 1
    m = cw.Model("d", xs, xs.copy(), zs, IZ // nz, cpart, np.zeros_like(cpart))
    nu = np.full(6, 0.3); nu[2] = nu_a; nu[1] = nu_b
    st = cw.Staged(m, stages=STG, nu_part=nu)
    S, P = 1, 6
    tabE = np.zeros((S, P)); tabEps = np.zeros((S, P)); tabE0 = np.zeros((S, P))
    tabE[0, 2] = 17500; tabE[0, 1] = 160000; tabEps[0, 2] = 15e-6 * -42; tabEps[0, 1] = 2.8e-6 * -42
    r = st.run(cw.THETA0, tables_override=dict(tabE=tabE, tabEps=tabEps, tabE0=tabE0))
    kc = sc.laminate([(0, ta, 17500 / (1 - nu_a), 15e-6 * -42, 0), (ta, ta + tb, 160000 / (1 - nu_b), 2.8e-6 * -42, 0)])[1]
    uz = r["u"]["A"][:, 2]; xy = st.nodes[st.bottom_vtx, :2]; w = uz[st.bottom_vtx] - uz[st.centre]
    inner = (xy[:, 0] <= lx * fitfrac + 1e-9) & (xy[:, 1] <= lx * fitfrac + 1e-9)
    A = np.stack([np.ones(inner.sum()), -0.5 * (xy[inner] ** 2).sum(1)], 1)
    coef = np.linalg.lstsq(A, w[inner], rcond=None)[0]
    # also along the diagonal-free line y=0: fit w(x,0)
    print(f"nu_a={nu_a} nu_b={nu_b} n={n} lx={lx} nz={nz} fit<={fitfrac}: kappa fem {coef[1]:+.8e} closed {kc:+.8e} rel {(coef[1]-kc)/kc:+.2e}")
for args in [(0.2, 0.28, 12, 7.5), (0.3, 0.3, 12, 7.5), (0.0, 0.0, 12, 7.5), (0.2, 0.28, 12, 15.0), (0.2, 0.28, 24, 15.0)]:
    run(*args)
run(0.2, 0.28, 12, 7.5, fitfrac=0.25)
run(0.2, 0.28, 12, 7.5, nz=3)
