"""Verification of the viscoelastic implementation (scripts/chen_fowlp.py) against closed-form Prony responses.

The full FE pipeline is used (Model + Solver: layered quadrature, staged birth, recursive update, the same
code as the wafer runs) on a small block of one viscoelastic material (2 x 2 x 1 Q2 hexahedra, 1 x 1 x
0.5 mm), with u_x = 0 on x = 0 and x = 1, u_y = 0 on y = 0 and y = 1 (biaxially constrained, free in z).
Then eps_xx = eps_yy = 0, the mechanical strain is -eps_th, and the plane-stress law gives
sigma_xx = sigma_yy = -1/(1 - nu) * int E(xi(t) - xi(s)) d eps_th(s).

Tests (EMC: Table 4 + Fig. 5a; PI: Table 6 + Eq. 10):
  R  relaxation: born at T0 + 1, an instantaneous step to T0 (dt = 0), then held at T0 for 28 decades of
     time; closed form sigma(t) = alpha E_b(t / aT(T0)), E_b = (E_inf + sum E_i exp(-t/tau_i)) / (1 - nu).
     Done at the reference temperature (aT = 1) and at a lower temperature.
  C  constant-rate cooling: born at the stress-free temperature (EMC 125 C, PI 120 C), cooled linearly to
     25 C in 3 h with n steps. Closed form for log aT linear in T (the printed WLF constants are linear to
     < 1e-6 in log aT over 25-200 C; the verification uses the exactly linear form with the same slope):
     sigma(t) = alpha r / (1 - nu) [E_inf t + sum_i E_i I_i(t)],
     I_i(t) = (1/lam) [f(a y_t) - exp(-a (1 - y_t)) f(a)], f(x) = e^x E1(x),
     c = 10^(k (T0 - Tr)), lam = k r ln 10, a = c / (lam tau_i), y_t = exp(-lam t).
Usage: python scripts/chen_ve_verify.py OUT.json
"""
import json
import math
import sys
import time

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "scripts"))
import numpy as np
from scipy.special import exp1

import chen_fowlp as cf


def f_scaled(x):
    x = np.asarray(x, float)
    out = np.empty_like(x)
    small = x < 50.0
    out[small] = np.exp(x[small]) * exp1(x[small])
    xb = x[~small]
    s = np.zeros_like(xb); term = np.ones_like(xb)
    for k in range(0, 16):
        if k > 0:
            term = term * (-k) / xb
        s = s + term
    out[~small] = s / xb
    return out


def closed_rate(vm, alpha, T0, rate, t, k):
    lam = k * rate * math.log(10.0)
    c = 10.0 ** (k * (T0 - vm.wlf["Tref"]))
    yt = math.exp(-lam * t)
    a = c / (lam * vm.tau)
    I = (f_scaled(a * yt) - np.exp(-a * (1.0 - yt)) * f_scaled(a)) / lam
    return alpha * rate / (1.0 - vm.nu) * (vm.Einf * t + np.sum(vm.Ei * I))


def block(mat):
    p = cf.Params()
    grp = "mlow" if mat == "emc" else "pi"
    rows = [cf.Row("blk", 0.0, 0.5, 1, 2, [(0.0, 0.5, "film", [(mat, 1.0, grp)])])]
    V, Q, meta = cf.rect_grid([0.0, 0.5, 1.0], [0.0, 0.5, 1.0])

    def fixed(nodes):
        tol = 1e-9
        fx = 3 * np.flatnonzero((np.abs(nodes[:, 0]) < tol) | (np.abs(nodes[:, 0] - 1) < tol))
        fy = 3 * np.flatnonzero((np.abs(nodes[:, 1]) < tol) | (np.abs(nodes[:, 1] - 1) < tol)) + 1
        c = np.flatnonzero(np.linalg.norm(nodes, axis=1) < tol)
        return np.unique(np.concatenate([fx, fy, [3 * c[0] + 2]]))
    vm = cf.ve_materials(p, cf.materials(p))
    k = vm[mat].wlf["C1"] / vm[mat].wlf["C2"]           # slope: log aT ~ -k (T - Tr), k > 0
    lin = dict(C1=k * 1e200, C2=1e200, Tref=vm[mat].wlf["Tref"])
    lin["C1"] = k * 1e200
    printed = vm[mat].wlf
    TT = np.linspace(25, 200, 351)
    dev = float(np.max(np.abs(cf.log_aT(TT, printed) - cf.log_aT(TT, lin))))
    vm[mat].wlf = lin
    model = cf.Model(V, Q, rows, None, p, {mat: vm[mat]}, fixed, meta=meta)
    return model, vm[mat], k, dev, grp


def sigma_of(st, vm, mat):
    S = st[mat]
    e = S["e"]; q = S["q"]
    s = (vm.Einf / vm.E0) * cf.c0_apply(vm.E0, vm.nu, e) + q.sum(1)
    return s  # (n, 3)


def main():
    out = dict(tests=[])
    cf.init_warp()
    alpha = dict(emc=7e-6, pi=54e-6)
    T_sf = dict(emc=125.0, pi=120.0)
    for mat in ("emc", "pi"):
        model, vm, k, dev, grp = block(mat)
        out[f"{mat}_wlf_linear_vs_printed_max_dlogaT_25_200C"] = dev
        print(f"{mat}: WLF slope k = {k:.6f} /C, printed vs linear max |d log aT| = {dev:.2e}", flush=True)
        # ---- R: relaxation at Tref and at a lower temperature
        for T0 in (vm.wlf["Tref"], vm.wlf["Tref"] - 40.0):
            aT = 10.0 ** cf.log_aT(T0, vm.wlf)
            times = np.logspace(-17, 11, 113) * aT
            ev = [cf.Event("birth", ("c1",), T=T0 + 1.0), cf.Event("birth", (grp,)), cf.Event("ramp", T=T0, dt=0.0, n=1)]
            tp = 0.0
            for tt in times:
                ev.append(cf.Event("ramp", T=T0, dt=tt - tp, n=1)); tp = tt
            samples = []
            sol = cf.Solver(model, refactor_ratio=1e9)
            sol.run(ev, on_step=lambda d: samples.append((d["t"], sigma_of(d["st"], vm, mat)[:, 0].copy())))
            ts = np.array([s[0] for s in samples]); sg = np.array([s[1] for s in samples])
            ref = alpha[mat] * vm.relax(ts / aT) / (1 - vm.nu)        # alpha * (+1 C step down) * E_b
            err = np.abs(sg - ref[:, None]).max(1) / np.abs(ref)
            rec = dict(mat=mat, test="relaxation", T=T0, aT=aT, n_points=len(ts), max_rel_err=float(err.max()),
                       sigma_t0=float(ref[0]), sigma_end=float(ref[-1]), spread_over_points=float(np.ptp(sg[-1]) / abs(ref[-1])))
            out["tests"].append(rec); print(json.dumps(rec), flush=True)
        # ---- C: constant-rate cooling
        T0 = T_sf[mat]; t_end = 3 * 3600.0; rate = (T0 - 25.0) / t_end
        for n in (15, 30, 60, 120, 240):
            ev = [cf.Event("birth", ("c1",), T=T0), cf.Event("birth", (grp,)), cf.Event("ramp", T=25.0, dt=t_end, n=n)]
            samples = []
            t0 = time.perf_counter()
            cf.Solver(model, refactor_ratio=1e9).run(ev, on_step=lambda d: samples.append((d["t"], sigma_of(d["st"], vm, mat)[:, 0].copy())))
            ts = np.array([s[0] for s in samples]); sg = np.array([s[1] for s in samples])
            pick = [n // 4 - 1, n // 2 - 1, 3 * n // 4 - 1, n - 1] if n % 4 == 0 else [n // 2 - 1, n - 1]
            rows = []
            for i in pick:
                ref = closed_rate(vm, alpha[mat], T0, rate, ts[i], k)
                rows.append(dict(t=float(ts[i]), T=float(T0 - rate * ts[i]), sigma_fem=float(sg[i].mean()), sigma_ref=float(ref),
                                 rel_err=float(np.abs(sg[i] - ref).max() / abs(ref))))
            el_end = alpha[mat] * (T0 - 25.0) * vm.E0 / (1 - vm.nu)
            rec = dict(mat=mat, test="constant_rate", n_steps=n, points=rows, max_rel_err=max(r["rel_err"] for r in rows),
                       end_rel_err=rows[-1]["rel_err"], sigma_end_ref=rows[-1]["sigma_ref"], sigma_end_elastic_E0=el_end,
                       seconds=time.perf_counter() - t0)
            out["tests"].append(rec); print(json.dumps(rec), flush=True)
    # observed order of the constant-rate error
    for mat in ("emc", "pi"):
        e = [(t["n_steps"], t["end_rel_err"]) for t in out["tests"] if t["mat"] == mat and t["test"] == "constant_rate"]
        out[f"{mat}_observed_order"] = [float(math.log(e[i][1] / e[i + 1][1], 2)) for i in range(len(e) - 1)]
        print(mat, "observed order:", out[f"{mat}_observed_order"], flush=True)
    json.dump(out, open(sys.argv[1], "w"), indent=1)


if __name__ == "__main__":
    main()
