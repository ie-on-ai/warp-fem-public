"""Verification (b) of the von Karman plate code (scripts/hu_nl_plate.py) against a published large-
deflection result: bifurcation of a free square substrate with a thin mismatched film.

Source opened and quoted (results/06-hu-nonlinear.md): US patent 6,781,702 B2 (S. Suresh et al., 2004),
"Determining large deformations and stresses of layered and graded structures to include effects of
body forces", eq. (40) "|K_cr| = h/L^2 sqrt(120(1 - v))" (square plate of side L, homogeneous substrate,
thin film; "the critical curvature is independent of gravity and of the geometric and material
properties of the film"), eq. (36) for a rectangle |K_cr| = sqrt(|A4 - A5| / (A3 (Lx^4 + Ly^4))) with
eq. (39) A5 = v A4 = v E_pe h^3/6, A3 = h E_pe/1440, and eq. (43) for the critical eigenstrain ("identical
to that of Masters and Salamon in J. Appl. Mech., volume 61, page 872 (1994)").
These are Rayleigh-Ritz results (uniform curvatures); the patent compares them with finite elements.

Case: glass substrate (E 77 GPa, v 0.22, h 1.1 mm, Hu's Glass_1), 9.1 um film (E 3.5 GPa, v 0.30, Hu's
dielectric) carrying an equibiaxial eigenstrain e (load parameter), square L = 600 mm, quarter model.
Two routes to the bifurcation point: (1) the symmetric path of the perfect plate (K1 = K2), the point
where the lowest eigenvalue of the tangent stiffness crosses zero, located by bisection; (2) the
imperfect plate (stress-free saddle w0 = d (x^2 - y^2)/(L/2)^2, d = 1 um), where K1 - K2 grows.
Mesh h = 50, 25, 12.5 mm.
Usage: python scripts/hu_nl_verify.py OUT.json [h=25,12.5] [L=600] [rect=0]
"""
import json
import sys
import time

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "scripts"))
import numpy as np

import hu_nl_plate as nl

E_G, NU_G, H = 77000.0, 0.22, 1.1
E_F, NU_F, HF = 3500.0, 0.30, 9.1e-3


def film_laminate():
    zb = [0.0, H, H + HF]
    C = np.zeros((2, 2, 6, 6)); TH = np.zeros((2, 2, 6)); MS = np.zeros((2, 2))
    for gi, (E, nu, al) in enumerate(((E_G, NU_G, 0.0), (E_F, NU_F, 1.0))):
        z0, z1 = zb[gi], zb[gi + 1]
        t, I1, I2 = z1 - z0, (z1**2 - z0**2) / 2, (z1**3 - z0**3) / 3
        Q = E / (1 - nu**2) * np.array([[1, nu, 0], [nu, 1, 0], [0, 0, (1 - nu) / 2]])
        for typ in (0, 1):
            C[gi, typ] = np.block([[Q * t, Q * I1], [Q * I1, Q * I2]])
            TH[gi, typ, :3] = Q @ [1, 1, 0] * al * t
            TH[gi, typ, 3:] = Q @ [1, 1, 0] * al * I1
    return ["glass", "film"], C, TH, MS


def kcr_patent(Lx, Ly):
    Epe = E_G / (1 - NU_G**2)
    A4 = Epe * H**3 / 6
    A5 = NU_G * A4
    A3 = H * Epe / 1440
    return np.sqrt(abs(A4 - A5) / (A3 * (Lx**4 + Ly**4)))          # 1/mm, eq. (36); square: eq. (40)


def ecr_patent(L):
    # eq. (43): |e|_cr = E (1 - v_f) / (E_f (1 - v^2)) * h^3 / (3 L^2 h_f) * sqrt(120 (1 - v))
    return E_G * (1 - NU_F) / (E_F * (1 - NU_G**2)) * H**3 / (3 * L**2 * HF) * np.sqrt(120 * (1 - NU_G))


def k_lin_per_e():
    # small-deflection laminate curvature per unit film eigenstrain (exact CLT of the two layers)
    g, C, TH, MS = film_laminate()
    Ct = C[0, 0] + C[1, 0]
    e = np.linalg.solve(Ct, TH[1, 0])      # e = (eps0, kappa) for a unit eigenstrain
    return -e[3]                           # w_xx = -kappa_x


def make(h, Lx, Ly, w0amp=0.0):
    p = nl.Plate(h=h, full=False, square=(Lx / 2, Ly / 2))
    p.set_fixed(p.bc_symmetry())
    w0 = None
    if w0amp:
        a2 = (Lx / 2) ** 2
        w0 = p.hermite_field(lambda x, y: w0amp * (x**2 - y**2) / a2, lambda x, y: w0amp * 2 * x / a2,
                             lambda x, y: -w0amp * 2 * y / a2, lambda x, y: 0 * x)
    m = nl.Model(p, single_film=film_laminate(), w0=w0)
    m.active[:] = True
    m.Tb[:] = 0.0
    q = np.zeros(p.ndof) if w0 is None else w0.copy()
    return p, m, q


def lowest(m, q, T):
    r, K, en, s = m.assemble(q, T)
    vals, vecs = m.lowest_eig(K, k=2)
    lu, _ = m.factor(K)
    return vals, m.inertia(lu)[0]


def symmetric_path(h, Lx, Ly, e_max, n, log):
    p, m, q = make(h, Lx, Ly)
    rows = []
    es = np.linspace(0, e_max, n + 1)[1:]
    prev = None
    for e in es:
        q, its, ok, _ = m.newton(q, -e)
        assert ok, e
        meas = m.measures(q)
        vals, neg = lowest(m, q, -e)
        rows.append(dict(e=e, K1=meas["K1"], K2=meas["K2"], D=meas["D"], lam=float(vals[0]), neg=neg, its=its))
        log(f"  sym h={h:5.1f} e={e:.5f}  K1 {meas['K1']:.5f} K2 {meas['K2']:.5f} 1/m  D {meas['D']:9.1f} um  "
            f"lam_min {vals[0]:+.3e}  neg {neg}")
        if prev is not None and prev[2] == 0 and neg > 0:
            # bisection between prev and e on the inertia
            ea, qa = prev[0], prev[1]
            eb = e
            for _ in range(14):
                em = 0.5 * (ea + eb)
                qm, its, ok, _ = m.newton(qa, -em)
                vm, nm = lowest(m, qm, -em)
                if nm == 0:
                    ea, qa = em, qm
                else:
                    eb = em
            meas = m.measures(qa)
            vals, neg = lowest(m, qa, -ea)
            crit = dict(e_cr=0.5 * (ea + eb), K_cr_K1=meas["K1"], K_cr_K2=meas["K2"], D=meas["D"], lam=float(vals[0]))
            log(f"  -> bifurcation (inertia change) at e = {crit['e_cr']:.6f}, centre curvature {meas['K1']:.5f} 1/m")
            return rows, crit, p.meta
        prev = (e, q.copy(), neg)
    return rows, None, p.meta


def imperfect_path(h, Lx, Ly, e_max, n, log, amp=1e-3):
    p, m, q = make(h, Lx, Ly, w0amp=amp)
    rows = []
    qprev, eprev, e0 = None, None, 0.0
    for e in np.linspace(0, e_max, n + 1)[1:]:
        qp = q if qprev is None else q + (q - qprev) * (e - e0) / (e0 - eprev)
        qn, its, ok, _ = m.newton(qp, -e)
        if not ok:
            qn, its, ok, _ = m.newton(q, -e)
        assert ok, e
        qprev, eprev, q, e0 = q, e0, qn, e
        meas = m.measures(q)
        vals, neg = lowest(m, q, -e)
        rows.append(dict(e=e, K1=meas["K1"], K2=meas["K2"], D=meas["D"], L=meas["L"], S=meas["S"], its=its,
                         lam=float(vals[0]), neg=neg))
    log(f"  imperfect h={h}: " + " ".join(f"e={r['e']:.4f}:K1={r['K1']:.4f}/K2={r['K2']:.4f}/neg{r['neg']}" for r in rows[::max(1, n // 12)]))
    return rows


def ritz_q(p, a):
    """Hermite dofs of the patent's displacement family, eqs. (4)-(5) (Harper and Wu): w = (K1 x^2 + K2 y^2)/2,
    u = c1 x - K1^2 x^3/6 - K1 K2 x y^2/4, v = c2 y - K2^2 y^3/6 - K1 K2 y x^2/4 (K in 1/mm)."""
    K1, K2, c1, c2 = a
    X, Y = np.meshgrid(p.xs, p.ys, indexing="ij")
    X, Y = X.ravel(), Y.ravel()
    q = np.zeros(p.ndof)
    q[0::12] = c1 * X - K1**2 * X**3 / 6 - K1 * K2 * X * Y**2 / 4
    q[1::12] = c1 - K1**2 * X**2 / 2 - K1 * K2 * Y**2 / 4
    q[2::12] = -K1 * K2 * X * Y / 2
    q[3::12] = -K1 * K2 * Y / 2
    q[4::12] = c2 * Y - K2**2 * Y**3 / 6 - K1 * K2 * Y * X**2 / 4
    q[5::12] = -K1 * K2 * X * Y / 2
    q[6::12] = c2 - K2**2 * Y**2 / 2 - K1 * K2 * X**2 / 4
    q[7::12] = -K1 * K2 * X / 2
    q[8::12] = (K1 * X**2 + K2 * Y**2) / 2
    q[9::12] = K1 * X
    q[10::12] = K2 * Y
    return q


def ritz_check(Lx, Ly, log, h=100.0, soft=1e-6):
    """The patent's Ritz model evaluated with this code's energy (film stiffness x soft, eigenstrain / soft,
    so that the film force is unchanged and its stiffness negligible: the patent's thin-film limit).
    Symmetric branch K1 = K2, c1 = c2; bifurcation where the 4 x 4 Hessian loses positive definiteness."""
    p = nl.Plate(h=h, full=False, square=(Lx / 2, Ly / 2))
    p.set_fixed([])
    g, C, TH, MS = film_laminate()
    C[1] *= soft
    TH[1] *= soft
    m = nl.Model(p, single_film=(g, C, TH, MS))
    m.active[:] = True
    m.Tb[:] = 0.0

    def Pi(a, e):
        return m.assemble(ritz_q(p, a), -e / soft, want_K=False)[2]

    def grad_hess(a, e, n):
        a = np.asarray(a, float)
        st = np.array([1e-7, 1e-7, 1e-6, 1e-6])[:n]
        f0 = Pi(a, e)
        gr = np.zeros(n); H = np.zeros((n, n))
        for i in range(n):
            ei = np.zeros(4); ei[i] = st[i]
            fp, fm = Pi(a + ei, e), Pi(a - ei, e)
            gr[i] = (fp - fm) / (2 * st[i]); H[i, i] = (fp - 2 * f0 + fm) / st[i]**2
            for j in range(i):
                ej = np.zeros(4); ej[j] = st[j]
                H[i, j] = H[j, i] = (Pi(a + ei + ej, e) - Pi(a + ei - ej, e) - Pi(a - ei + ej, e) + Pi(a - ei - ej, e)) / (4 * st[i] * st[j])
        return gr, H

    def sym_branch(e, K0):
        # Newton in (K, c) on the symmetric branch, via the 4-parameter derivatives
        a = np.array([K0, K0, 0.0, 0.0])
        for _ in range(60):
            gr, H = grad_hess(a, e, 4)
            gs = np.array([gr[0] + gr[1], gr[2] + gr[3]])
            Hs = np.array([[H[0, 0] + H[0, 1] + H[1, 0] + H[1, 1], H[0, 2] + H[0, 3] + H[1, 2] + H[1, 3]],
                           [H[2, 0] + H[2, 1] + H[3, 0] + H[3, 1], H[2, 2] + H[2, 3] + H[3, 2] + H[3, 3]]])
            d = -np.linalg.solve(Hs, gs)
            a += np.array([d[0], d[0], d[1], d[1]])
            if abs(d[0]) < 1e-12 * max(abs(a[0]), 1e-9):
                break
        gr, H = grad_hess(a, e, 4)
        return a, np.linalg.eigvalsh(H)[0]
    kc = kcr_patent(Lx, Ly)
    e_lo, e_hi = 0.3 * ecr_patent(Lx), 3.0 * ecr_patent(Lx)
    a_lo, l_lo = sym_branch(e_lo, kc * 0.3)
    a_hi, l_hi = sym_branch(e_hi, kc)
    assert l_lo > 0 > l_hi, (l_lo, l_hi)
    for _ in range(40):
        em = 0.5 * (e_lo + e_hi)
        am, lm = sym_branch(em, a_lo[0])
        if lm > 0:
            e_lo, a_lo = em, am
        else:
            e_hi = em
    K_ritz = abs(a_lo[0]) * 1e3
    log(f"  Ritz family of the patent with this code's energy: K_cr {K_ritz:.6f} 1/m (eq. (36)/(40): {kc * 1e3:.6f}, "
        f"ratio {K_ritz / (kc * 1e3):.6f}); e_cr {e_lo:.6f} (eq. (43): {ecr_patent(Lx):.6f}, ratio {e_lo / ecr_patent(Lx):.6f})")
    return dict(K_cr_ritz=K_ritz, K_cr_patent=kc * 1e3, ratio=K_ritz / (kc * 1e3), e_cr_ritz=e_lo, e_cr_patent=ecr_patent(Lx),
                e_ratio=e_lo / ecr_patent(Lx))


def slender_check(log, Lx=600.0, Ly=200.0, h=12.5, Klin_target=1.0, n=40):
    """Patent eq. (37): for a slender plate far beyond bifurcation the centre curvature in the long
    direction tends to the plane-strain beam value -fe/A4 = (1 + v) x the small-deflection curvature, the
    other to 0 (Finot and Suresh: Lx > 6 sqrt(h/|K|)). Imperfect quarter plate, load up to K_lin = 1 1/m."""
    p, m, q = make(h, Lx, Ly, w0amp=1e-3)
    kl = abs(k_lin_per_e())     # 1/mm per unit eigenstrain
    e_max = Klin_target * 1e-3 / kl
    rows = []
    qprev, e0, eprev = None, 0.0, None
    for e in np.linspace(0, e_max, n + 1)[1:]:
        qp = q if qprev is None else q + (q - qprev) * (e - e0) / (e0 - eprev)
        qn, its, ok, _ = m.newton(qp, -e)
        if not ok:
            qn, its, ok, _ = m.newton(q, -e)
        assert ok, e
        qprev, eprev, q, e0 = q, e0, qn, e
        meas = m.measures(q)
        Kl = kl * e * 1e3
        rows.append(dict(e=e, K_lin=Kl, K1=meas["K1"], K2=meas["K2"], ratio1=meas["K1"] / Kl, ratio2=meas["K2"] / Kl,
                         sixroot=6 * np.sqrt(H / max(abs(meas["K1"]) * 1e-3, 1e-12))))
    r = rows[-1]
    log(f"  slender {Lx:.0f} x {Ly:.0f} mm: at K_lin {r['K_lin']:.3f} 1/m, centre K1/K_lin {r['ratio1']:.4f} (1 + v = {1 + NU_G:.2f}), "
        f"K2/K_lin {r['ratio2']:+.4f}; plane-strain value with that K2: {1 + NU_G - NU_G * r['ratio2']:.4f}; "
        f"6 sqrt(h/K1) = {r['sixroot']:.0f} mm vs Lx {Lx:.0f}; boundary layer 3.066 sqrt(h/K1) = {3.066 * np.sqrt(H / (r['K1'] * 1e-3)):.0f} mm vs Ly/2 {Ly / 2:.0f}")
    return rows


def main():
    out = sys.argv[1]
    o = dict(h="50,25,12.5", L="600", Ly="", emax_f="3.0", n="30", ritz="1", slender="1")
    for a in sys.argv[2:]:
        k, v = a.split("=")
        o[k] = v
    Lx = float(o["L"]); Ly = float(o["Ly"]) if o["Ly"] else Lx
    lines = []

    def log(s):
        print(s, flush=True); lines.append(s)
    kc = kcr_patent(Lx, Ly) * 1e3
    ecr = ecr_patent(Lx) if Lx == Ly else None
    kl = k_lin_per_e() * 1e3
    log(f"patent eq. (36)/(40): K_cr = {kc:.5f} 1/m (Lx {Lx}, Ly {Ly}); eq. (43) e_cr = {ecr}; linear curvature "
        f"per unit eigenstrain {kl:.4f} 1/m")
    res = dict(source="US 6,781,702 B2 eqs. (36), (39), (40), (43)", Lx=Lx, Ly=Ly, K_cr_patent=kc, e_cr_patent=ecr,
               k_lin_per_e=kl, runs=[])
    if o.get("ritz", "1") == "1":
        res["ritz"] = ritz_check(Lx, Ly, log)
    if o.get("slender", "1") == "1":
        res["slender"] = {f"{a:.0f}x{b:.0f}-Klin{k}": slender_check(log, Lx=a, Ly=b, Klin_target=k, h=hh)
                          for (a, b, k, hh) in ((600.0, 200.0, 1.0, 12.5), (1200.0, 600.0, 0.3, 20.0), (1200.0, 600.0, 1.0, 20.0), (1200.0, 600.0, 3.0, 20.0))}
    json.dump(dict(res, log=lines), open(out, "w"), indent=1)
    e_max = float(o["emax_f"]) * (ecr if ecr else kc / kl)
    for h in [float(v) for v in o["h"].split(",")]:
        t0 = time.perf_counter()
        rows, crit, meta = symmetric_path(h, Lx, Ly, e_max, int(o["n"]), log)
        imp = imperfect_path(h, Lx, Ly, e_max, int(o["n"]), log)
        run = dict(h=h, meta=meta, symmetric=rows, critical=crit, imperfect=imp, time_s=time.perf_counter() - t0)
        if crit:
            run["K_cr_fe_over_patent"] = crit["K_cr_K1"] / kc
            if ecr:
                run["e_cr_fe_over_patent"] = crit["e_cr"] / ecr
            log(f"  h={h}: FE K_cr {crit['K_cr_K1']:.5f} 1/m vs patent {kc:.5f} (ratio {crit['K_cr_K1'] / kc:.4f}); "
                f"e_cr FE {crit['e_cr']:.5f} vs eq. (43) {ecr} ({time.perf_counter() - t0:.0f} s)")
        res["runs"].append(run)
        json.dump(dict(res, log=lines), open(out, "w"), indent=1)


if __name__ == "__main__":
    main()
