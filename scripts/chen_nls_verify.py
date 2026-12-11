"""Verification ladder of the nonlinear solid (results/08-protocol.md): tangent by central finite differences,
Newton convergence order, rigid rotation / uniaxial stretch closed form, bifurcation of a free Si disc with a
mismatched film.
Usage: scripts/chen_nls_exec.sh chen_nls_verify.py TAG tangent|rigid|conv|disc [N]   -> results/08/verify-<name>.json"""
import json
import math
import sys
import time
from pathlib import Path

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "scripts"))
import numpy as np
import warp as wp
import warp.fem as fem

import chen_fowlp as cf
import chen_nls_core as nc

OUT = _REPO / "results/08"
rng = np.random.default_rng(7)


def smooth_field(nodes, amp_in=4e-3, amp_w=2.0, seed=0):
    r = np.random.default_rng(seed)
    X, Y, Z = nodes[:, 0] / 150.0, nodes[:, 1] / 150.0, nodes[:, 2]
    c = r.uniform(-1, 1, 12)
    ux = amp_in * 150 * (c[0] * X + c[1] * Y + c[2] * X * Y + c[3] * X**2) + 0.01 * c[4] * Z * X
    uy = amp_in * 150 * (c[5] * X + c[6] * Y + c[7] * X * Y + c[8] * Y**2) + 0.01 * c[9] * Z * Y
    uz = amp_w * (c[10] * (X**2 + Y**2) + c[11] * X * Y * (X + Y))
    return np.stack([ux, uy, uz], 1).reshape(-1)


def test_tangent():
    cf.init_warp()
    p = cf.Params()
    res = {}
    for ve in (False, True):
        model, _ = nc.nl_wafer_model(p, n=4, ve=ve)
        sol = nc.NLSolver(model, log=lambda s: None)
        ng = len(cf.GROUPS)
        active = np.ones(ng, np.int32)
        slot = np.array([0, 0, 0, 0, 1, 1, 0], np.int32)
        slot[cf.GID["c1"]] = -1
        tab = rng.uniform(-2e-3, 2e-3, (len(cf.MATS), ng))
        mr = np.ones(len(cf.MATS))
        hist = np.zeros((model.nqp, 3))
        if ve:
            mr[cf.MID["emc"]], mr[cf.MID["pi"]] = 0.37, 0.61
            hist = rng.uniform(-5, 5, (model.nqp, 3))
        bf = []
        for sd in (11, 12):
            f = fem.make_discrete_field(space=model.space)
            f.dof_values.assign(wp.array(smooth_field(model.nodes, 2e-3, 0.6, sd).reshape(-1, 3), dtype=wp.vec3d))
            bf.append(f)
        bf += [model.zero_field] * (nc.NB - 2)
        slot[cf.GID["c1"]] = -1
        c = nc.make_ctx(model, active, tab, mr, hist, bf, slot)
        x = smooth_field(model.nodes, 4e-3, 2.0, 5)
        fixed = np.setdiff1d(np.arange(model.dofs), model.free)
        x[fixed] = 0.0
        v = smooth_field(model.nodes, 1e-3, 0.5, 9)
        v[fixed] = 0.0
        sol.set_u(x)
        S = sol.stress(x, c)
        R0 = sol.residual(x, c, S)
        K = sol.tangent(c, S)
        Kv = K @ v[model.free]
        asym = abs(K - K.T).max() / abs(K).max()
        errs = {}
        for h in (1e-3, 1e-4, 1e-5, 1e-6):
            def Rat(y):
                S_ = sol.stress(y, c)
                return sol.residual(y, c, S_)
            Rp, Rm = Rat(x + h * v), Rat(x - h * v)
            fd = (Rp - Rm) / (2 * h)
            errs[f"{h:g}"] = float(np.linalg.norm(fd - Kv) / np.linalg.norm(Kv))
        name = "ve" if ve else "el"
        res[name] = dict(errs=errs, asym=float(asym), best=min(errs.values()), nfree=len(model.free),
                         max_E=sol.strain_stats(x, c)["maxprin"])
        print(name, res[name], flush=True)
    res["pass"] = bool(all(res[k]["best"] <= 1e-6 for k in ("el", "ve")))
    json.dump(res, open(OUT / "verify-tangent.json", "w"), indent=1)
    print("tangent pass", res["pass"])


def test_rigid():
    cf.init_warp()
    p = cf.Params()
    model, _ = nc.nl_wafer_model(p, n=4, ve=False)
    sol = nc.NLSolver(model, log=lambda s: None)
    ng = len(cf.GROUPS)
    c = nc.make_ctx(model, np.ones(ng), np.zeros((len(cf.MATS), ng)))
    out = {}
    th = 0.35
    R = np.array([[math.cos(th), 0, math.sin(th)], [0, 1, 0], [-math.sin(th), 0, math.cos(th)]])
    x = ((R - np.eye(3)) @ model.nodes.T).T.reshape(-1)
    S = sol.stress(x, c)
    st = sol.strain_stats(x, c)
    out["rigid_rotation_0.35rad"] = dict(max_E=st["maxE"], max_S=float(np.abs(S.numpy()).max()))
    lam = 1.02
    x = np.zeros(model.dofs).reshape(-1, 3)
    x[:, 0] = (lam - 1) * model.nodes[:, 0]
    S = sol.stress(x.reshape(-1), c).numpy().reshape(-1, 3, 3)
    ncell_pts = model.npts
    cell_of = np.arange(model.nqp) // ncell_pts
    carrier = (np.asarray(model.claw.numpy())[cell_of] == 0) & (model.qw_np > 0)
    Exx = 0.5 * (lam**2 - 1)
    E_, nu = 131e3, 0.28
    lm = E_ * nu / ((1 + nu) * (1 - 2 * nu))
    mu = E_ / (2 * (1 + nu))
    Sxx, Syy = (lm + 2 * mu) * Exx, lm * Exx
    out["uniaxial_stretch_1.02"] = dict(Sxx_err=float(np.abs(S[carrier, 0, 0] / Sxx - 1).max()),
                                         Syy_err=float(np.abs(S[carrier, 1, 1] / Syy - 1).max()),
                                         Sxx=Sxx, n_pts=int(carrier.sum()))
    out["pass"] = bool(out["rigid_rotation_0.35rad"]["max_E"] <= 1e-12 and out["uniaxial_stretch_1.02"]["Sxx_err"] <= 1e-10)
    json.dump(out, open(OUT / "verify-rigid.json", "w"), indent=1)
    print(out)


def test_conv(n=8):
    cf.init_warp()
    p = cf.Params()
    model, _ = nc.nl_wafer_model(p, n=n, ve=False)
    sol = nc.NLSolver(model, tol=1e-12, maxit=16, dTmax=1e9, stab_every=0, log=print)
    ev = [e for e in cf.history_P(ve=False)]
    # stop after the moulding cooling (step2): one Newton solve per ramp, full temperature jump
    k = [i for i, e in enumerate(ev) if e.kind == "record" and e.name == "step2"][0]
    run = sol.run(ev[:k + 1], keep=False, eig_at_records=False)
    out = dict(n=n, steps=[])
    for cl in sol.conv_log:
        rn, dn = cl["rn"], cl["dn"]
        pr = [math.log(dn[i + 1]) / math.log(dn[i]) for i in range(len(dn) - 1) if dn[i] < 0.5 and dn[i + 1] > 0]
        out["steps"].append(dict(T=cl["T"], t=cl["t"], rn=rn, dn=dn, exponent=pr))
    last = out["steps"][-1]
    out["W_step2"] = run["records"]["step2"]["W"]
    ex = [e for e in last["exponent"] if e > 0]
    out["pass"] = bool(len(ex) >= 2 and max(ex[:2]) >= 1.8)
    json.dump(out, open(OUT / "verify-conv.json", "w"), indent=1)
    for s in out["steps"]:
        print(f"T->{s['T']:.0f}: |r| " + " ".join(f"{v:.1e}" for v in s["rn"]) + " | |dx| " + " ".join(f"{v:.1e}" for v in s["dn"]))
        print("   exponents log|d_k+1|/log|d_k|:", [round(v, 2) for v in s["exponent"]])
    print("conv pass", out["pass"])


def disc_model(n, nel_c1=2, hf=5e-3):
    p = cf.Params()
    V, Q, meta = cf.quarter_disk(n)
    T_C1 = cf.T_C1
    rows = [cf.Row("c1", 0.0, T_C1, nel_c1, 0, [(0.0, T_C1, "film", [("si", 1.0, "c1")])]),
            cf.Row("films", T_C1, T_C1 + hf, 1, 1, [(T_C1, T_C1 + hf, "film", [("si", 1.0, "ox")])])]
    return nc.NLModel(V, Q, rows, lambda sub: None, p, None, cf.fixed_quarter, nz_gauss=2, meta=meta)


def test_disc(n=12):
    cf.init_warp()
    hf, h, R = 5e-3, cf.T_C1, 150.0
    model = disc_model(n, hf=hf)
    sol = nc.NLSolver(model, tol=1e-10, maxit=25, log=lambda s: None)
    ng = len(cf.GROUPS)
    active = np.zeros(ng, np.int32)
    active[cf.GID["c1"]] = 1
    active[cf.GID["ox"]] = 1
    pref = 3 * R**2 * hf / (2 * h**3)           # e_bar = e * pref   (E_f / E = 1)

    def solve_at(ebar, x0):
        tab = np.zeros((len(cf.MATS), ng))
        tab[cf.MID["si"], cf.GID["ox"]] = ebar / pref
        c = nc.make_ctx(model, active, tab)
        ok, x, info = sol.newton(x0, c)
        if not ok:
            return False, x0, None
        neg, same = sol.inertia()
        return True, x, dict(neg=neg, same=same, its=len(info["dn"]), c=c, Kl=sol.K_last[0])

    t0 = time.perf_counter()
    x = np.zeros(model.dofs)
    lo, xlo, hi = 0.0, x.copy(), None
    first = None; last_ok = None
    path = []
    for eb in np.arange(0.2, 2.01, 0.2):
        ok, xn, inf = solve_at(eb, xlo)
        if not ok:
            hi = eb
            break
        path.append((float(eb), inf["neg"], float(model.w_stats(xn)["ptp_z0"])))
        if inf["neg"] > 0:
            hi = eb
            break
        lo, xlo = eb, xn
        last_ok = (xn, inf)
        first = first or (eb, inf)
    assert hi is not None, path
    nb = 0
    for _ in range(14):
        mid = 0.5 * (lo + hi)
        ok, xn, inf = solve_at(mid, xlo)
        nb += 1
        if ok and inf["neg"] == 0:
            lo, xlo = mid, xn
            last_ok = (xn, inf)
        else:
            hi = mid
    ecr = 0.5 * (lo + hi)
    # curvature at the last stable state, and lowest eigenvalues just below the bifurcation
    xs, inf = last_ok
    eig_lo = sol.lowest_eigs(inf["Kl"], inf["c"])
    shp = model.shape_stats(xs)
    eig_half = [first[0], sol.lowest_eigs(first[1]["Kl"], first[1]["c"])]
    Kstoney_ratio = None
    out = dict(n=n, dofs=model.dofs, ebar_cr=ecr, bracket=[lo, hi], path=path, eig_below=eig_lo, eig_half=eig_half,
               K_below=shp, wall_s=time.perf_counter() - t0,
               ref=dict(plate_07=1.474, ritz=1.479, masters_salamon_freund=1.381))
    out["dev_plate07"] = ecr / 1.474 - 1
    out["dev_ritz"] = ecr / 1.479 - 1
    out["dev_msf"] = ecr / 1.381 - 1
    json.dump(out, open(OUT / f"verify-disc-n{n}.json", "w"), indent=1)
    print(f"disc n={n} dofs={model.dofs}: e_bar_cr = {ecr:.5f}  vs plate 1.474 ({out['dev_plate07']:+.2%}), Ritz 1.479 "
          f"({out['dev_ritz']:+.2%}), M-S/Freund 1.381 ({out['dev_msf']:+.2%})  eig below {eig_lo}", flush=True)


if __name__ == "__main__":
    cmd = sys.argv[2]
    if cmd == "tangent":
        test_tangent()
    elif cmd == "rigid":
        test_rigid()
    elif cmd == "conv":
        test_conv(int(sys.argv[3]) if len(sys.argv) > 3 else 8)
    elif cmd == "disc":
        test_disc(int(sys.argv[3]))
