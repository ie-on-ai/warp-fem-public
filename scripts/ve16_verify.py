"""Campaign 16: verification ladder (check runs; no run of the package with the viscoelastic EMC at any comparison setting).

  .venv/bin/python scripts/ve16_verify.py elastic | block
elastic: the elastic limit (every Prony weight in E_inf, E0 = 03's EMC modulus at 25 C, 20.7 GPa; relaxation off), N = 12 aligned, three
         sub-steps, TV1..TV3, against 03's stored W (results/03/gradients-n12-TV{1,2,3}.json, 92.7561 / 78.9873 / 66.9904 um); pass <= 1e-6.
block  : closed form on a 2 x 2 x 1 EMC block, laterally fixed, through the same code (unit matrices, recursion, solve, interpolation):
         R relaxation after a 1 K step, at Tr and at Tr - 40 K, against alpha E_b(t / lambda) / (1 - nu); C constant-rate cooling 175 -> 25 C in 1 h
         with n = 15, 30, 60, 120, 240 steps against the exponential-integral closed form (log10 lambda linear in T with the printed slope),
         end error and observed order. The Prony series is the paper's Table 3 (ve16_inputs.BETA), Tr 147 C, E0 18.4 GPa for this test.
"""
import json
import math
import sys
import time

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "scripts"))
import numpy as np
from scipy.special import exp1

import cheng_warp as cw
import ve16_cheng as V
from ve16_inputs import BETA, KAPPA1, KAPPA2, TAU

ROOT = str(_REPO)
OUT = f"{ROOT}/results/16/ladder"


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


def main():
    step = sys.argv[1]
    V.init()
    res = dict(step=step, checks=[], not_blind=True)

    def check(name, got, ref, tol):
        r = abs(got - ref) / max(abs(ref), 1e-300)
        res["checks"].append(dict(name=name, got=float(got), ref=float(ref), rel=float(r), tol=tol, ok=bool(r <= tol)))
        print(f"{'PASS' if r <= tol else 'FAIL'} {name:50s} got {got:+.10e} ref {ref:+.10e} rel {r:.2e} (tol {tol:g})", flush=True)

    if step == "elastic":
        ve = V.VEParams(E0=20700.0, beta=np.zeros(21), tau=TAU, kappa1=KAPPA1, kappa2=KAPPA2, Tr=147.0)
        printed = dict(TV1=92.7561, TV2=78.9873, TV3=66.9904)
        for tv in ("TV1", "TV2", "TV3"):
            st = V.make(tv, n=12)
            r = st.run_ve(ve, n_steps=3, t_cool=3600.0)
            ref = json.load(open(f"{ROOT}/results/03/gradients-n12-{tv}.json"))["tvs"][0]["W"]
            check(f"{tv} W (elastic limit) vs 03 stored json", r["W"], ref, 1e-6)
            check(f"{tv} W (elastic limit) vs printed", r["W"], printed[tv], 1e-6)
            res.setdefault("W", {})[tv] = r["W"]; res.setdefault("timing", {})[tv] = r["timing"]
    else:
        nu = cw.NU["emc"]; alpha = 7e-6; k = KAPPA1 / KAPPA2
        TR0 = 147.0
        lin = lambda T: -k * (np.asarray(T, float) - TR0)
        E0 = 18400.0
        ve = V.VEParams(E0=E0, beta=BETA, tau=TAU, kappa1=KAPPA1, kappa2=KAPPA2, Tr=TR0, log_lambda=lin)
        TT = np.linspace(25, 175, 301)
        printed = V.VEParams(E0=E0, beta=BETA, tau=TAU, kappa1=KAPPA1, kappa2=KAPPA2, Tr=TR0)
        res["wlf_linear_vs_printed_max_dlog_lambda_25_175C"] = float(np.max(np.abs(lin(TT) - printed.log_lambda(TT))))
        print("max |d log lambda| printed vs linear over 25-175 C:", res["wlf_linear_vs_printed_max_dlog_lambda_25_175C"], flush=True)
        st = V.make_block()
        nn = st.nn
        zero = np.zeros((nn, 3))
        # R: relaxation
        for T0 in (TR0, TR0 - 40.0):
            ve.eps_fn = lambda T, Tb=T0 + 1.0: alpha * (T - Tb)
            aT = 10.0 ** float(lin(T0))
            times = np.logspace(-17, 11, 57) * aT
            sched, tp = [(T0, 0.0)], 0.0
            for tt in times:
                sched.append((T0, tt)); tp = tt
            samples = []
            def cb(d):
                e, q = d["e"], d["q"]
                sig = (ve.beta_inf) * V.c0_apply(ve.E0, ve.nu, e) + q.sum(1)
                samples.append((d["t"], sig[:, 0, 0].copy()))
            st.run_ve(ve, schedule=sched, T_start=T0 + 1.0, fields_s=dict(S1=zero, S3=zero), on_step=cb)
            ts = np.array([s[0] for s in samples[1:]]); sg = np.array([s[1] for s in samples[1:]])
            relax = ve.Einf + np.sum(ve.Ei[None, :] * np.exp(-(ts / aT)[:, None] / ve.tau[None, :]), 1)
            ref = alpha * relax / (1 - nu)
            err = np.abs(sg - ref[:, None]).max(1) / np.abs(ref)
            res.setdefault("relaxation", []).append(dict(T=T0, n=len(ts), max_rel_err=float(err.max())))
            check(f"relaxation at {T0:.0f} C, worst of {len(ts)} times", 1.0 + float(err.max()), 1.0, 1e-9)
        # C: constant-rate cooling 175 -> 25 C
        T0 = cw.T_EMC; t_end = 3600.0; rate = (T0 - 25.0) / t_end
        ve.eps_fn = lambda T: alpha * (T - T0)
        errs = []
        for n in (15, 30, 60, 120, 240):
            samples = []
            def cb(d):
                sig = (ve.beta_inf) * V.c0_apply(ve.E0, ve.nu, d["e"]) + d["q"].sum(1)
                samples.append((d["t"], sig[:, 0, 0].mean()))
            st.run_ve(ve, n_steps=n, t_cool=t_end, T_start=T0, fields_s=dict(S1=zero, S3=zero), on_step=cb)
            t_n, s_n = samples[-1]
            lam = k * rate * math.log(10.0)
            c = 10.0 ** (k * (T0 - TR0)); yt = math.exp(-lam * t_n)
            a = c / (lam * ve.tau)
            I = (f_scaled(a * yt) - np.exp(-a * (1.0 - yt)) * f_scaled(a)) / lam
            ref = alpha * rate / (1 - nu) * (ve.Einf * t_n + np.sum(ve.Ei * I))
            e = abs(s_n - ref) / abs(ref)
            errs.append((n, e)); print(f"cooling n = {n:4d}: end error {e:.3e} (sigma {s_n:.4f} MPa, closed form {ref:.4f})", flush=True)
            res.setdefault("cooling", []).append(dict(n=n, end_rel_err=float(e), sigma_fem=float(s_n), sigma_ref=float(ref)))
        order = [math.log(errs[i][1] / errs[i + 1][1], 2) for i in range(len(errs) - 1)]
        res["observed_order"] = order
        print("observed order:", order, flush=True)
        check("cooling end error at 120 steps", 1.0 + errs[3][1], 1.0, 1e-3)
        check("observed order (last pair) >= 1.8", 1.0 if order[-1] >= 1.8 else 0.0, 1.0, 1e-12)
    res["all_pass"] = all(c["ok"] for c in res["checks"])
    json.dump(res, open(f"{OUT}/verify-{step}.json", "w"), indent=1, default=float)
    print(f"{step}: {'ALL PASS' if res['all_pass'] else 'FAILURES'} ({len(res['checks'])} checks)")
    sys.exit(0 if res["all_pass"] else 1)


if __name__ == "__main__":
    main()
