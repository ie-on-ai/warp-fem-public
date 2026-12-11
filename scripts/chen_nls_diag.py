"""Diagnosis of campaign 08's two shape anomalies (the author, 2026-11-28: investigate before any shape study relies
on the plate). Imports scripts/chen_nls_core.py unchanged; nothing here can change a W value or a decision of 08.

  kfit   K2/K1 from the stored fields of results/08/runs/*.npz, two ways: 08's quadratic fit over the quarter's
         nodes (r <= 75 mm), and the same fit over the full disc (the quarter mirrored by its symmetry planes,
         which is how 07 fits its full-wafer plate).
  eig    an EL n = 8 rerun of 08's S-el-n8 with the record eigenvalues computed two ways.

Hypotheses, written before the eig run (the kfit results were seen first):
  H1  08's lowest_eigs restricts K and M to the dofs that carry mass (K[act][:, act]), which fixes every
      node of the unborn (step 1) or removed (step 3) mould at zero. Those nodes stay tied to the wafer by the
      1e-6 residual stiffness, which then acts as a spring bed under the whole face, so every eigenvalue is
      raised by about k_f / (rho h). At step 2 the whole mould is active and nothing is fixed.
      Predictions: (a) the clamped eigenvalues reproduce S-el-n8 to 1e-6 relative; (b) with the inactive
      dofs left free and massless (static condensation), step 2 is unchanged to 1e-6 and steps 1 and 3 fall
      by more than a factor of 10; (c) in the clamped system, the Rayleigh quotient of a uniform u_z of the
      active part (a pure spring-bed mode) is within 10 % of the lowest clamped eigenvalue.
  H2  (from kfit) the solid's K2/K1 = 0.960 is a fit artefact: on the quarter (x, y >= 0) the XY term picks
      up the r^4 part of a round bowl, and the principal axes come out at 45 deg; mirrored to the full disc
      the ratio is 1 (model S is exactly mirror-symmetric under x <-> y).

Usage: python scripts/chen_nls_diag.py kfit | eig
"""
import json
import sys
import time
from pathlib import Path

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "scripts"))
import numpy as np
from scipy import sparse
import scipy.sparse.linalg as spla
from scipy.spatial import cKDTree

ROOT = _REPO
RUNS = ROOT / "results/08/runs"
OUT = ROOT / "results/08/diag"


def quad_fit(X, Y, Z):
    A = np.stack([np.ones(len(X)), X, Y, X**2 / 2, Y**2 / 2, X * Y], 1)
    c = np.linalg.lstsq(A, Z, rcond=None)[0]
    H = np.array([[c[3], c[5]], [c[5], c[4]]])
    ev, vec = np.linalg.eigh(H)
    i1 = int(np.argmax(np.abs(ev)))
    ang = float(np.degrees(np.arctan2(vec[1, i1], vec[0, i1])) % 180)
    return dict(Kxx=c[3] * 1e3, Kyy=c[4] * 1e3, Kxy=c[5] * 1e3, K_ratio=float(ev[1 - i1] / ev[i1]), axis_deg=ang)


def kfit():
    res = {}
    for f in sorted(RUNS.glob("*.npz")):
        if f.stem.startswith("bug-"):
            continue
        d = np.load(f)
        N = d["nodes"]
        f0 = np.flatnonzero(np.abs(N[:, 2]) < 1e-12)
        n0 = N[f0]
        s = np.hypot(n0[:, 0], n0[:, 1]) <= 75.0 + 1e-9
        X, Y = n0[s, 0], n0[s, 1]
        res[f.stem] = {}
        for k in d.files:
            if not k.startswith("x_"):
                continue
            Z = d[k][2::3][f0][s]
            q = quad_fit(X, Y, Z)
            full = quad_fit(np.r_[X, -X, X, -X], np.r_[Y, Y, -Y, -Y], np.r_[Z, Z, Z, Z])
            res[f.stem][k[2:]] = dict(quarter=q, full_disc=full)
    syn = {}
    d = np.load(RUNS / "S-el-n16.npz")
    N = d["nodes"]
    n0 = N[np.abs(N[:, 2]) < 1e-12]
    s = np.hypot(n0[:, 0], n0[:, 1]) <= 75.0 + 1e-9
    X, Y = n0[s, 0], n0[s, 1]
    for b in (0.0, 0.05, 0.1, 0.2):
        Z = (X**2 + Y**2) / 2 * 1e-4 * (1 + b * (X**2 + Y**2) / 75.0**2)
        syn[str(b)] = quad_fit(X, Y, Z)["K_ratio"]
    OUT.mkdir(parents=True, exist_ok=True)
    json.dump(dict(runs=res, synthetic_quarter_fit_w_r2_plus_b_r4=syn), open(OUT / "kfit.json", "w"), indent=1)
    for tag in ("S-el-n8", "S-el-n16", "S-el-n24", "S-ve-n12", "S-ve-n16", "S-ve-n24"):
        r = res.get(tag, {})
        print(tag, " ".join(f"{k}: {v['quarter']['K_ratio']:.4f}/{v['full_disc']['K_ratio']:.5f}"
                            f" ({v['quarter']['axis_deg']:.0f} deg)" for k, v in r.items()))
    print("synthetic quarter fits:", syn)


def eig():
    import chen_fowlp as cf
    import chen_nls_core as nc

    class DiagSolver(nc.NLSolver):
        diag = []

        def lowest_eigs(self, K, c, k=3):
            t0 = time.perf_counter()
            clamped = super().lowest_eigs(K, c, k=k)
            M, act = self.mass_active(c)
            K = K.tocsc()
            nf = K.shape[0]
            ina = np.setdiff1d(np.arange(nf), act)
            Kaa = K[act][:, act].tocsc()
            Maa = M[act][:, act].tocsc()
            m = self.m
            # uniform u_z of the active part (minus the fixed centre dof): a pure spring-bed mode when clamped
            zfree = (m.free % 3) == 2
            v = zfree[act].astype(float)
            rq_clamped = float(v @ (Kaa @ v) / (v @ (Maa @ v)))
            out = dict(n_active=int(len(act)), n_inactive=int(len(ina)), clamped=clamped, rq_uz_clamped=rq_clamped)
            sig = -1e-9
            if len(ina):
                Kai = K[act][:, ina].tocsc()
                Kii_lu = spla.splu(K[ina][:, ina].tocsc())

                def keff(xa):
                    return Kaa @ xa - Kai @ Kii_lu.solve(np.asarray(Kai.T @ xa))
                Mfull = M.tocsc()
                full_lu = spla.splu((K - sig * Mfull).tocsc())

                def opinv(b):
                    rhs = np.zeros(nf)
                    rhs[act] = b
                    return full_lu.solve(rhs)[act]
                A = spla.LinearOperator(Kaa.shape, matvec=keff, dtype=float)
                OP = spla.LinearOperator(Kaa.shape, matvec=opinv, dtype=float)
                vals, vecs = spla.eigsh(A, k=k, M=Maa, sigma=sig, which="LM", OPinv=OP)
                out["rq_uz_condensed"] = float(v @ keff(v) / (v @ (Maa @ v)))
            else:
                vals, vecs = spla.eigsh(Kaa, k=k, M=Maa, sigma=sig, which="LM")
            o = np.argsort(vals)
            vals, vecs = vals[o], vecs[:, o]
            out["condensed"] = vals.tolist()
            # mode content on the outer face of carrier 1: share of u_z antisymmetric under x <-> y (cos 2 theta)
            f0 = m.face0
            n0 = m.nodes[f0]
            j = cKDTree(n0[:, :2]).query(n0[:, [1, 0]])[1]
            shares = []
            for i in range(vecs.shape[1]):
                z = np.zeros(m.dofs)
                z[m.free[act]] = vecs[:, i]
                uz = z[2::3][f0]
                anti = 0.5 * (uz - uz[j])
                shares.append(float(np.linalg.norm(anti) / max(np.linalg.norm(uz), 1e-300)))
            out["anti_share_condensed"] = shares
            out["s"] = time.perf_counter() - t0
            DiagSolver.diag.append(out)
            print(f"   DIAG eig: clamped {np.round(clamped, 6).tolist()} condensed {vals.tolist()} "
                  f"rq_uz_clamped {rq_clamped:.4f} cos2theta share {np.round(shares, 3).tolist()} "
                  f"inactive dofs {len(ina)}", flush=True)
            return clamped

    p = cf.Params()
    cf.init_warp()
    ev = cf.history_P(ve=False, n_cool=120)
    model, _ = nc.nl_wafer_model(p, n=8, ve=False)
    print(f"diag eig: n=8 dofs={model.dofs} free={len(model.free)}", flush=True)
    sol = DiagSolver(model, dTmax=10.0, stab_every=1, log=lambda s: print(s, flush=True))
    t0 = time.perf_counter()
    run = sol.run(ev, keep=False)
    recs = run["records"]
    names = [k for k in recs]
    ref = json.load(open(RUNS / "S-el-n8.json"))["records"]
    res = dict(tag="diag-eig-el-n8", run_s=time.perf_counter() - t0, records={})
    for name, dg in zip([k for k in names if "eigs" in recs[k]], DiagSolver.diag):
        res["records"][name] = dict(W=recs[name]["W"], W_08=ref[name]["W"], eigs_08=ref[name].get("eigs"), **dg)
    OUT.mkdir(parents=True, exist_ok=True)
    json.dump(res, open(OUT / "eig-el-n8.json", "w"), indent=1)
    for k, r in res["records"].items():
        print(f"{k}: W {r['W']:+.6f} (08 {r['W_08']:+.6f}) clamped {r['clamped'][0]:.4e} (08 {r['eigs_08'][0]:.4e}) "
              f"condensed {r['condensed'][0]:.4e} {r['condensed'][1]:.4e} {r['condensed'][2]:.4e} "
              f"rq_uz_clamped {r['rq_uz_clamped']:.4e}", flush=True)


if __name__ == "__main__":
    {"kfit": kfit, "eig": eig}[sys.argv[1]]()
