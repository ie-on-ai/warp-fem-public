"""Campaign 14: verification ladder (check runs, declared 'not blind': every baseline value and gradient was known).

  .venv/bin/python scripts/uq14_verify.py STEP        STEP = 03-ad | 03-fd | 04-fwd | 04-ad | 04-fd

03-ad : TV1..TV3 at the nominal inputs through the wrapper, forward + adjoint, N = 12 aligned. Stored: W 92.7561 / 78.9873 / 66.9904 um
        (printed) and results/03/gradients-n12-TV{1,2,3}.json; pass: relative difference <= 1e-6 (W and the seven gradients).
03-fd : central finite differences of TV1 (relative step 1e-3) for E_si and the stiffness-type EMC modulus (against the stored adjoint
        of 03, and for the new inputs against the wrapper's own adjoint), pass <= 1e-4; rho_cu one-sided.
04-fwd: step values L, S, D of all five steps at h = 25 mm against results/04/runs/P-h25.json (pass <= 1e-6) and the printed step-5
        5335.37 / 7271.19 / 12661.91 um.
04-ad : forward + adjoint for step 5 at h = 50 mm (the h = 25 mm adjoint run needs 9.5 GB, above the 8 GB per-solve budget), against
        the stored h = 25 mm gradients: pass <= 1e-4 for the dielectric CTE and the glass modulus (the two gradients of the brief),
        <= 1e-3 for the others shown (mesh difference <= 4.5e-5 and the round-off floor, 04 report Sec. 4.2).
04-ad35: the same at h = 35.355 mm (est. 4 GB), same tolerances (closer to the stored mesh; evidence only).
04-fd : central FD of the dielectric CTE (relative step 1e-2, h = 25 mm) against the stored adjoint, pass <= 1e-6.
"""
import json
import sys
import time

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "scripts"))
import numpy as np

ROOT = str(_REPO)
OUT = f"{ROOT}/results/14/ladder"


def rel(a, b):
    return abs(a - b) / max(abs(b), 1e-300)


def save(name, d):
    json.dump(d, open(f"{OUT}/{name}.json", "w"), indent=1)


def main():
    step = sys.argv[1]
    t0 = time.perf_counter()
    if step.startswith("03"):
        import uq14_cheng as M
    else:
        import uq14_hu as M
    M.init()
    res = dict(step=step, not_blind=True, checks=[])

    def check(name, got, ref, tol):
        r = rel(got, ref)
        res["checks"].append(dict(name=name, got=got, ref=ref, rel=r, tol=tol, ok=bool(r <= tol)))
        print(f"{'PASS' if r <= tol else 'FAIL'} {name:46s} got {got:+.10e} ref {ref:+.10e} rel {r:.2e} (tol {tol:g})", flush=True)

    if step == "03-ad":
        printed = dict(TV1=92.7561, TV2=78.9873, TV3=66.9904)
        for tv in ("TV1", "TV2", "TV3"):
            r = M.run({}, tv, grad=True)
            st = json.load(open(f"{ROOT}/results/03/gradients-n12-{tv}.json"))["tvs"][0]
            check(f"{tv} W vs stored json", r["W"], st["W"], 1e-6)
            check(f"{tv} W vs printed", r["W"], printed[tv], 1e-6)
            for i, n in enumerate(["emc_cte", "emc_E", "pp_cte", "pp_E", "sm_cte", "phi", "T_bond"]):
                check(f"{tv} dW/d{n} vs stored adjoint", r["grad"][n], st["ad"][i], 1e-6)
            res.setdefault("grad", {})[tv] = r["grad"]
            res.setdefault("W", {})[tv] = r["W"]
            res.setdefault("ptp", {})[tv] = r["ptp"]
    elif step == "03-fd":
        base = M.run({}, "TV1", grad=True)
        st = json.load(open(f"{ROOT}/results/03/gradients-n12-TV1.json"))["tvs"][0]
        h = 1e-3
        for n, stored in (("emc_E", st["ad"][1]), ("E_si", None), ("sm_E", None)):
            x0 = M.NOMINAL[n]
            rp = M.run({n: x0 * (1 + h)}, "TV1")["W"]
            rm = M.run({n: x0 * (1 - h)}, "TV1")["W"]
            fd = (rp - rm) / (2 * h * x0)
            check(f"TV1 FD dW/d{n} vs wrapper adjoint", fd, base["grad"][n], 1e-4)
            if stored is not None:
                check(f"TV1 FD dW/d{n} vs stored adjoint of 03", fd, stored, 1e-4)
        for n, d in (("rho_cu", -1e-3),):
            rp = M.run({n: 1.0 + d}, "TV1")["W"]
            fd = (rp - base["W"]) / d
            check(f"TV1 one-sided FD dW/d{n} vs wrapper adjoint", fd, base["grad"][n], 2e-3)
        res["grad_TV1"] = base["grad"]
    elif step == "04-fwd":
        r = M.run({}, h=25.0)
        st = json.load(open(f"{ROOT}/results/04/runs/P-h25.json"))["steps"]
        for k in "12345":
            for q in "LSD":
                check(f"step {k} {q} vs stored P-h25.json", r["steps"][k][q], st[k][q], 1e-6)
        for q, v in zip("LSD", (5335.37, 7271.19, 12661.91)):
            check(f"step 5 {q} vs printed", r["steps"]["5"][q], v, 1e-6)
        res["steps"] = r["steps"]
    elif step in ("04-ad", "04-ad35"):
        hh = 50.0 if step == "04-ad" else 35.355339059327378
        r = M.run({}, h=hh, grad=True, final="step5")
        sg = json.load(open(f"{ROOT}/results/04/gradients-P-h25.json"))
        for q in "LSD":
            for n in ("diel_cte", "glass_E", "diel_E", "T_diel", "cov", "glass_cte", "wal_cte"):
                tol = 1e-4 if n in ("diel_cte", "glass_E") else 1e-3
                check(f"step 5 d{q}/d{n} (h={hh:g}) vs stored (h=25)", r["grad"][q][n], sg["ad"][q][n], tol)
        res["grad"] = r["grad"]
        res["steps"] = r["steps"]
    elif step == "04-fd":
        base = M.run({}, h=25.0)
        sg = json.load(open(f"{ROOT}/results/04/gradients-P-h25.json"))
        n, h = "diel_cte", 1e-2
        x0 = M.NOMINAL[n]
        rp = M.run({n: x0 * (1 + h)}, h=25.0)
        rm = M.run({n: x0 * (1 - h)}, h=25.0)
        for q in "LSD":
            fd = (rp["steps"]["5"][q] - rm["steps"]["5"][q]) / (2 * h * x0)
            check(f"step 5 {q} FD d/d{n} vs stored adjoint", fd, sg["ad"][q][n], 1e-6)
    res["all_pass"] = all(c["ok"] for c in res["checks"])
    res["wall_s"] = time.perf_counter() - t0
    save(f"verify-{step}", res)
    print(f"{step}: {'ALL PASS' if res['all_pass'] else 'FAILURES'} ({len(res['checks'])} checks, {res['wall_s']:.0f} s)")
    sys.exit(0 if res["all_pass"] else 1)


if __name__ == "__main__":
    main()
