"""Tables for results/02-bilayer-gradients.md, printed from results/02-main.json."""
import json
import sys

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
src = sys.argv[1] if len(sys.argv) > 1 else str(_REPO / "results/02-main.json")
d = json.load(open(src))
ex = d["exact"]
MAIN = ["alpha_EMC", "E_EMC", "dT", "t_EMC"]
BONUS = ["E_Si", "alpha_Si", "t_Si", "nu_Si", "nu_EMC"]
BASE = {"E_Si": 130e3, "nu_Si": 0.28, "alpha_Si": 2.6e-6, "t_Si": 0.5,
        "E_EMC": 20e3, "nu_EMC": 0.30, "alpha_EMC": 10e-6, "t_EMC": 0.3, "dT": -100.0}
steps = [float(s) for s in d["args"]["fd_steps"].split(",")]
rows = {r["level"]: r for r in d["rows"]}


def rel(a, e):
    return f"{(a - e) / e:+.1e}" if e else "n/a"


for L in (3, 5):
    r = rows[L]
    print(f"\n### level {L}: {r['dofs']:,} unknowns; kappa FEM rel err vs formula {r['kappa_rel_err_exact']:+.1e}")
    print("| Parameter | Warp AD dκ/dθ | Exact dκ/dθ | AD rel. error | FD h=1e-3 (rel. error) | FD h=1e-5 (rel. error) | (θ/κ)·dκ/dθ |")
    print("|---|---|---|---|---|---|---|")
    for n in MAIN + BONUS:
        ad, e = r["grads"][n], ex[n]
        fds = " | ".join(f"{r['fd'][f'{n}@{h:g}']:+.6e} ({rel(r['fd'][f'{n}@{h:g}'], e)})" for h in steps)
        print(f"| {n} | {ad:+.10e} | {e:+.10e} | {rel(ad, e)} | {fds} | {BASE[n] / r['kappa'] * ad:+.4f} |")

print("\n### AD relative error vs exact, all levels")
print("| Level | Unknowns | κ itself | " + " | ".join(MAIN) + " | t_EMC, top-only field | max over 5 bonus (non-ν) |")
print("|---|---|---|" + "---|" * (len(MAIN) + 2))
for L, r in sorted(rows.items()):
    errs = " | ".join(f"{(r['grads'][n] - ex[n]) / ex[n]:+.1e}" for n in MAIN)
    top = (r["grads"]["t_EMC_top_only"] - ex["t_EMC"]) / ex["t_EMC"]
    bmax = max(abs((r["grads"][n] - ex[n]) / ex[n]) for n in ["E_Si", "alpha_Si", "t_Si"])
    print(f"| {L} | {r['dofs']:,} | {r['kappa_rel_err_exact']:+.1e} | {errs} | {top:+.1e} | {bmax:.1e} |")

print("\n### FD relative error vs exact, worst over the 4 main parameters")
print("| Level | " + " | ".join(f"h={h:g}" for h in steps) + " |")
print("|---|" + "---|" * len(steps))
for L, r in sorted(rows.items()):
    print(f"| {L} | " + " | ".join(
        f"{max(abs((r['fd'][f'{n}@{h:g}'] - ex[n]) / ex[n]) for n in MAIN):.1e}" for h in steps) + " |")

print("\n### |AD| for nu (exact 0) and max |dκ/dX_x|")
for L, r in sorted(rows.items()):
    print(f"level {L}: nu_Si {r['grads']['nu_Si']:+.1e}, nu_EMC {r['grads']['nu_EMC']:+.1e}; "
          f"(nu/kappa)dk/dnu {BASE['nu_Si'] / r['kappa'] * r['grads']['nu_Si']:+.1e}, {BASE['nu_EMC'] / r['kappa'] * r['grads']['nu_EMC']:+.1e}")

print("\n### Timings (s), warm, single runs")
print("| Level | Unknowns | Forward only | AD total (forward + adjoint + backward) | of which factorisation | adjoint solve | backward kernels | AD overhead over forward | FD per parameter, measured mean (2 solves) | FD, 4 main params, one step size | FD, all 9, one step size | FD(4) / AD |")
print("|---|---|---|---|---|---|---|---|---|---|---|---|")
for L, r in sorted(rows.items()):
    t, f = r["timings"], r["timings_forward_only"]
    per = [v for v in r["fd_time"].values()]
    mean_pair = sum(per) / len(per)
    fd4 = {h: sum(r["fd_time"][f"{n}@{h:g}"] for n in MAIN) for h in steps}
    fd9 = {h: sum(r["fd_time"][f"{n}@{h:g}"] for n in MAIN + BONUS) for h in steps}
    fd4m = sum(fd4.values()) / len(fd4)
    fd9m = sum(fd9.values()) / len(fd9)
    print(f"| {L} | {r['dofs']:,} | {f['total']:.4f} | {t['total']:.4f} | {t['factor']:.4f} | {t['solve_adj']:.4f} | "
          f"{t['backward_kernels']:.4f} | {t['total'] / f['total'] - 1:+.0%} | {mean_pair:.4f} | {fd4m:.4f} | {fd9m:.4f} | {fd4m / t['total']:.1f} |")

print("\n### Euler-homogeneity checks on AD (level 5)")
r = rows[5]
S = {n: BASE[n] / r["kappa"] * r["grads"][n] for n in MAIN + BONUS}
print(f"S_alpha_Si + S_alpha_EMC = {S['alpha_Si'] + S['alpha_EMC']:.9f} (formula: 1)")
print(f"S_E_Si + S_E_EMC = {S['E_Si'] + S['E_EMC']:+.2e} (formula: 0)")
print(f"S_t_Si + S_t_EMC = {S['t_Si'] + S['t_EMC']:.9f} (formula: -1)")
print(f"S_dT = {S['dT']:.9f} (formula: 1)")

nw = d["newton"]
print(f"\n### Newton on t_EMC (level {nw['level']}), target kappa {nw['target']:+.10e}, exact root {nw['t_exact']:.12f} mm")
for it in nw["iters"]:
    print(f"iter {it['iter']}: t {it['t_EMC']:.12f} mm, kappa {it['kappa']:+.10e}, miss {it['rel_miss']:+.2e}, "
          f"dk/dt {it['dkdt']:+.6e}, t - t_exact {it['t_EMC'] - nw['t_exact']:+.2e}")

cg = d.get("cg_level1")
if cg:
    print(f"\n### warp-only CG forward + adjoint, level 1 (main run, includes first-use overhead)")
    print(f"kappa {cg['kappa']:+.12e}; fwd {cg['timings']['solve_fwd']:.2f} s {cg['timings']['cg_iters_fwd']} it; "
          f"adj {cg['timings']['solve_adj']:.2f} s {cg['timings']['cg_iters_adj']} it")
    print("max AD rel err (non-nu): " + f"{max(abs((cg['grads'][n] - ex[n]) / ex[n]) for n in MAIN + ['E_Si', 'alpha_Si', 't_Si']):.1e}")
print(f"\nwarm-up in main run {d['warmup_s']:.2f} s")
