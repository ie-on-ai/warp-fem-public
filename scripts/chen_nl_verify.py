"""Verification (c) of the circular-wafer plate code (scripts/chen_nl_plate.py): bifurcation of a free
circular homogeneous substrate with a thin mismatched film, against the published closed forms.

Source opened and quoted (results/07-chen-nonlinear.md): US patent 6,781,702 B2 (S. Suresh et al., 2004),
section "Thin Films on Circular Substrates": "A circular substrate of radius R and thickness h with a thin
film deposited on it (hf<<h) can also be analyzed ..."; eq. (47) "K_cr R^2/(4h) = 0.8717 sqrt(1 - v)" and
eq. (48) "|e|_cr 3R^2 h_f E_f/(2h^3 E) = 1.7435 sqrt(1 - v)" (Rayleigh-Ritz, uniform curvature); "Equations
(47) and (48) are close to the results of Masters and Salomon in Int. J. Solids and Struct., volume 32, page
473 (1995) and Freund in J. Mech. Phys. Solids, volume 48, page 1159(2000): R_cr = K_cr R^2/(4h) =
1/sqrt(1 + v), (49) |e|_cr = 2/(1 + v)^(3/2). (50)"; and "At |e|=|e|cr, Kcr=0.5KStoney/(1+v)."
Case: Si substrate (E 131 GPa, v 0.28, h 0.775 mm, R 150 mm), film of the same material, 5 um, carrying an
equibiaxial eigenstrain e (load parameter; same E and v, so plain, biaxial and plane-strain moduli ratios
cancel in eqs. 48/50). Perfect plate (axisymmetric path): bifurcation where the tangent first has a
negative pivot (bisection, 14 steps); curvature reported at the centre (fit r <= 0.1 R) and as the mean
2 W / R^2. Imperfect plate (stress-free imperfection 1 um): curvature anisotropy along the path.
Usage: python scripts/chen_nl_verify.py OUT.json h [h ...]
"""
import json
import sys
import time

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "scripts"))
import numpy as np

import chen_fowlp as cf
import chen_nl_plate as nl

E, NU, H, HF, R = 131e3, 0.28, 0.775, 5e-3, cf.R_WAFER


def combos():
    out = []
    for g, m, z0, z1 in (("c1", "sub", 0.0, H), ("pi", "film", H, H + HF)):
        t, I1, I2 = z1 - z0, (z1**2 - z0**2) / 2, (z1**3 - z0**3) / 3
        Q = nl.qmat(E, NU)
        C = np.block([[Q * t, Q * I1], [Q * I1, Q * I2]])
        C4 = np.stack([C, C, nl.FICT * C, 0 * C])
        out.append(dict(g=g, m=m, C=C4, mass=np.zeros(4)))
    return out


def make(h, w0amp=0.0):
    w = nl.Wafer(h=h)
    w.set_fixed(w.bc_free())
    w0 = w.imperfection(w0amp) if w0amp else None
    m = nl.Model(w, cf.Params(), ve=False, w0=w0, combos=combos())
    m.eth = lambda mat, Tb, T: (T - Tb) if mat == "film" else 0.0
    for g in ("c1", "pi"):
        m.active[m.gi(g)] = True
        m.Tb[m.gi(g)] = 0.0
    q = np.zeros(w.ndof) if w0 is None else w0.copy()
    return w, m, q


def centre_K(m, q, frac=0.1):
    p = m.p
    _, d = p.strains(q, None, True)
    x, y, wv = p.gpx[p.inside], p.gpy[p.inside], d["w"][p.inside]
    sel = np.hypot(x, y) <= frac * p.R
    A = np.stack([np.ones(sel.sum()), x[sel], y[sel], x[sel]**2 / 2, y[sel]**2 / 2, x[sel] * y[sel]], 1)
    c = np.linalg.lstsq(A, wv[sel], rcond=None)[0]
    return 0.5 * (c[3] + c[4]), c[3], c[4], c[5]


def neg_pivots(m, q, e):
    r, K, en, s = m.assemble(q, e)
    lu, _ = m.factor(K)
    return m.inertia(lu)[0]


def main():
    out_path = sys.argv[1]
    hs = [float(a) for a in sys.argv[2:]] or [10.0]
    norm_e = 3 * R**2 * HF / (2 * H**3)          # ebar = e * norm_e (E_f = E)
    ref = dict(Kbar_ritz_47=0.8717 * np.sqrt(1 - NU), ebar_ritz_48=1.7435 * np.sqrt(1 - NU),
               Kbar_freund_49=1 / np.sqrt(1 + NU), ebar_freund_50=2 / (1 + NU) ** 1.5)
    res = dict(case=dict(E=E, nu=NU, h=H, hf=HF, R=R), published=ref, runs=[])
    print("published:", json.dumps({k: round(v, 5) for k, v in ref.items()}), flush=True)
    e_ref = ref["ebar_freund_50"] / norm_e
    for h in hs:
        t0 = time.perf_counter()
        w, m, q = make(h)
        # small-load: linear curvature per unit eigenstrain (Stoney-type, exact CLT of the two layers)
        es = e_ref * np.array([0.02, 0.2, 0.4, 0.6, 0.8, 0.9, 1.0, 1.1, 1.2, 1.4])
        rows, prev, crit = [], None, None
        for e in es:
            q, its, ok, _ = m.newton(q, e)
            assert ok, e
            K0, kx, ky, kxy = centre_K(m, q)
            mm = m.measures(q)
            neg = neg_pivots(m, q, e)
            Kmean = 2 * mm["W_edge"] / R**2
            rows.append(dict(e=e, ebar=e * norm_e, K_centre=K0, Kbar_centre=abs(K0) * R**2 / (4 * H),
                             Kbar_mean=abs(Kmean) * R**2 / (4 * H), W=mm["W"], neg=neg, its=its))
            print(f"  h={h} ebar={e * norm_e:.4f} Kbar_centre {abs(K0) * R**2 / (4 * H):.4f} Kbar_mean "
                  f"{abs(Kmean) * R**2 / (4 * H):.4f} neg {neg}", flush=True)
            if prev is not None and prev[2] == 0 and neg > 0:
                ea, qa, eb = prev[0], prev[1], e
                for _ in range(14):
                    em = 0.5 * (ea + eb)
                    qm, its, ok, _ = m.newton(qa, em)
                    if ok and neg_pivots(m, qm, em) == 0:
                        ea, qa = em, qm
                    else:
                        eb = em
                K0, kx, ky, kxy = centre_K(m, qa)
                mm = m.measures(qa)
                Kmean = 2 * mm["W_edge"] / R**2
                # Stoney (small-deflection) curvature at e_cr from the linear limit
                Ks_per_e = abs(rows[0]["K_centre"]) / rows[0]["e"]
                crit = dict(e_cr=0.5 * (ea + eb), ebar_cr=0.5 * (ea + eb) * norm_e,
                            Kbar_cr_centre=abs(K0) * R**2 / (4 * H), Kbar_cr_mean=abs(Kmean) * R**2 / (4 * H),
                            K_over_KStoney_centre=abs(K0) / (Ks_per_e * 0.5 * (ea + eb)))
                print("  -> bifurcation:", json.dumps({k: round(v, 5) for k, v in crit.items()}), flush=True)
                break
            prev = (e, q.copy(), neg)
        res["runs"].append(dict(h=h, rows=rows, crit=crit, meta=w.meta, stats=m.stats, seconds=time.perf_counter() - t0))
        json.dump(res, open(out_path, "w"), indent=1, default=float)
    if crit:
        for k_pub, k_fe in (("Kbar_freund_49", "Kbar_cr_centre"), ("ebar_freund_50", "ebar_cr"), ("Kbar_ritz_47", "Kbar_cr_centre"),
                            ("ebar_ritz_48", "ebar_cr")):
            print(f"  {k_fe} / {k_pub} = {res['runs'][-1]['crit'][k_fe] / ref[k_pub]:.4f}")


if __name__ == "__main__":
    main()
