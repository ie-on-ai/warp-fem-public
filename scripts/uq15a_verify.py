"""Campaign 15A: verification ladder (check runs, declared 'not blind': every stored value was known).

  .venv/bin/python scripts/uq15a_verify.py STEP        STEP = nom16 | a | b | c | nl
nom16: nominal VE-P at the reporting mesh n = 16 through the wrapper against results/05/runs/P-ve-n16.json (signed ptp, three steps), <= 1e-6.
a    : nominal n = 12 (P-ve-n12), emc_Efac +-5 % (S-Escale+/-): the stored runs, and the central difference S = (theta/W) dW/dtheta of the two
       runs against 05's stored sensitivity (results/05/summary.json, sens.emc_Escale), <= 1e-6.
b    : pi_shift +-0.25 decade (S-pishift+/-), emc_a1 +-5 % (S-a1+/-), die thicknesses x 1.01 (S-diet+): stored setting runs, <= 1e-6.
c    : f_cu 0.6 (B-ve-fcu0.6), f_cu 0 (B-ve-fcu0), ox_T 300 (B-ve-ox300), cu_T 120 (B-ve-cu120): stored bound runs, <= 1e-6.
nl   : 07's nonlinear VE plate at the nominal inputs through the wrapper against results/07/runs/nl-ve-h7.5.json, <= 1e-6.
"""
import json
import math
import sys
import time

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "scripts"))
import uq15a_chen as M

ROOT = str(_REPO)
OUT = f"{ROOT}/results/15A/ladder"


def stored(tag, base="results/05/runs"):
    d = json.load(open(f"{ROOT}/{base}/{tag}.json"))
    return {k: math.copysign(d["records"][k]["ptp"], d["records"][k]["W"]) for k in ("step1", "step2", "step3")}


def main():
    step = sys.argv[1]
    t0 = time.perf_counter()
    M.init()
    res = dict(step=step, not_blind=True, checks=[], runs={})

    def check(name, got, ref, tol):
        r = abs(got - ref) / max(abs(ref), 1e-300)
        res["checks"].append(dict(name=name, got=got, ref=ref, rel=r, tol=tol, ok=bool(r <= tol)))
        print(f"{'PASS' if r <= tol else 'FAIL'} {name:46s} got {got:+.10e} ref {ref:+.10e} rel {r:.2e} (tol {tol:g})", flush=True)

    def compare(tag, x, n=12, base="results/05/runs", stored_tag=None):
        r = M.run(x, n=n)
        s = stored(stored_tag or tag, base)
        for k in ("step1", "step2", "step3"):
            check(f"{tag} {k} vs stored {stored_tag or tag}", r["steps"][k]["W"], s[k], 1e-6)
        res["runs"][tag] = dict(x=x, n=n, W={k: r["steps"][k]["W"] for k in r["steps"]}, s=r["s"])
        return r

    N = M.NOMINAL
    if step == "nom16":
        compare("nominal-n16", {}, n=16, stored_tag="P-ve-n16")
    elif step == "a":
        r0 = compare("nominal-n12", {}, stored_tag="P-ve-n12")
        rp = compare("emc_Efac+5%", {"emc_Efac": 1.05}, stored_tag="S-Escale+")
        rm = compare("emc_Efac-5%", {"emc_Efac": 0.95}, stored_tag="S-Escale-")
        sens = json.load(open(f"{ROOT}/results/05/summary.json"))["sens"]["emc_Escale"]
        for k in ("step2", "step3"):
            W0 = r0["steps"][k]["W"]
            S = ((rp["steps"][k]["W"] - rm["steps"][k]["W"]) / (2 * 0.05)) / W0
            check(f"FD S(emc_Efac) {k} vs stored sensitivity", S, sens[k]["S"], 1e-6)
    elif step == "b":
        compare("pi_shift+0.25", {"pi_shift": 0.25}, stored_tag="S-pishift+")
        compare("pi_shift-0.25", {"pi_shift": -0.25}, stored_tag="S-pishift-")
        compare("emc_a1+5%", {"emc_a1": 7.35}, stored_tag="S-a1+")
        compare("emc_a1-5%", {"emc_a1": 6.65}, stored_tag="S-a1-")
        compare("die thickness x1.01", {"die1_t": 252.5, "die2_t": 353.5, "die3_t": 202.0}, stored_tag="S-diet+")
    elif step == "c":
        compare("f_cu=0.6", {"f_cu": 0.6}, stored_tag="B-ve-fcu0.6")
        compare("f_cu=0", {"f_cu": 0.0}, stored_tag="B-ve-fcu0")
        compare("ox_T=300", {"ox_T": 300.0}, stored_tag="B-ve-ox300")
        compare("cu_T=120", {"cu_T": 120.0}, stored_tag="B-ve-cu120")
    elif step == "nl":
        r = M.run_nl({})
        d = json.load(open(f"{ROOT}/results/07/runs/nl-ve-h7.5.json"))
        for k in ("step1", "step2", "step3"):
            check(f"nonlinear plate {k} vs stored nl-ve-h7.5", r["steps"][k]["W"], d["records"][k]["W"], 1e-6)
        res["runs"]["nl-nominal"] = r
    res["all_pass"] = all(c["ok"] for c in res["checks"])
    res["wall_s"] = time.perf_counter() - t0
    json.dump(res, open(f"{OUT}/verify-{step}.json", "w"), indent=1)
    print(f"{step}: {'ALL PASS' if res['all_pass'] else 'FAILURES'} ({len(res['checks'])} checks, {res['wall_s']:.0f} s)")
    sys.exit(0 if res["all_pass"] else 1)


if __name__ == "__main__":
    main()
