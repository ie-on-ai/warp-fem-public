"""Print the Markdown tables of results/01-bilayer-timoshenko.md from the run JSON files."""
import json
import math
import sys
from pathlib import Path

R = Path(sys.argv[1] if len(sys.argv) > 1 else "results")


def load(name):
    return json.loads((R / f"01-{name}.json").read_text())


def direct_wall(r):
    t = r["timings"]
    return t["mesh_space"] + t["assembly"] + t["direct_solve"] + t["post"]


def rows_desc(r):
    if r.get("uniform_ny", 0):
        return f"{r['uniform_ny']} rows (uniform)"
    return f"{r['n_per_layer']} + {r['n_per_layer']}"


main = load("main-ps-q2")
print(f"warm-up (cold kernel cache) {main['warmup_s']:.2f} s\n")
print("| Level | Rows (Si + EMC) × columns | Cells | Unknowns | κ FEM, bottom (1/mm) | Rel. error bottom | Rel. error top | "
      "Assembly (s) | Direct solve (s) | Wall, direct path (s) | Warp CG: iterations / time (s) / rel. error |")
print("|---|---|---|---|---|---|---|---|---|---|---|")
for i, r in enumerate(main["rows"], 1):
    t = r["timings"]
    cg = (f"{r['cg_iterations']} / {t['cg_solve']:.2f} / {r['cg_rel_err']:+.1e}" if "cg_iterations" in r else "not run")
    print(f"| {i} | {rows_desc(r)} × {r['nx']} | {r['cells']} | {r['dofs']} | {r['kappa_bottom']:+.6e} | "
          f"{r['rel_err_bottom']:+.1e} | {r['rel_err_top']:+.1e} | {t['assembly']:.3f} | {t['direct_solve']:.3f} | "
          f"{direct_wall(r):.3f} | {cg} |")
r0 = main["rows"][0]
print(f"\nTimoshenko plane stress κ = {r0['kappa_ref']:+.6e}; peak w/h = {r0['peak_over_thickness']:.4f} "
      f"(peak w = {r0['peak_deflection']:.6f} mm at x = {r0['x_peak']} mm)")
for r in main["rows"]:
    print(f"  k={r['n_per_layer']}: mid-80% κ {r['kappa_bottom_mid80']:+.6e}, fit rms {r['fit_rms_bottom']:.1e} mm, "
          f"direct residual {r['direct_rel_residual']:.1e}, K asym {r['K_rel_asymmetry']:.1e}, "
          f"cg max|u_cg-u|/max|u| {r.get('cg_max_rel_diff_vs_direct', float('nan')):.1e}, "
          f"cg project {r['timings'].get('cg_project', float('nan')):.3f} s, w/h {r['peak_over_thickness']:.5f}")


def simple(name, title, ratio=False):
    d = load(name)
    print(f"\n### {title}\n")
    print("| Rows × columns | Unknowns | κ FEM (1/mm) | κ Timoshenko | Rel. error |" + (" Error ratio |" if ratio else ""))
    print("|---|---|---|---|---|" + ("---|" if ratio else ""))
    prev = None
    for r in d["rows"]:
        e = r["rel_err_bottom"]
        rat = f" {prev / e:.2f} |" if (ratio and prev is not None) else (" |" if ratio else "")
        print(f"| {rows_desc(r)} × {r['nx']} | {r['dofs']} | {r['kappa_bottom']:+.6e} | {r['kappa_ref']:+.6e} | {e:+.2e} |{rat}")
        prev = e
    return d


simple("plane-strain-q2", "plane strain, Q2")
simple("q1-locking", "Q1, plane stress", ratio=True)
simple("q2-sweep-length", "Q2, 1+1 rows, columns varied")
simple("q2-sweep-thickness", "Q2, 50 columns, rows varied")
simple("q1-sweep-length", "Q1, 1+1 rows, columns varied", ratio=True)
simple("q1-sweep-thickness", "Q1, 50 columns, rows varied")
simple("q2-nonaligned", "Q2, uniform rows (interface inside cells)", ratio=True)
thin = simple("thin", "thin strip (thicknesses × 0.1)")

print("\n### deflection / thickness and end rotation (from the FEM curvature)\n")
for label, d in (("base", main), ("thin", thin)):
    r = d["rows"][-1]
    k, L = r["kappa_bottom"], r["length"]
    h = r["bottom"]["t"] + r["top"]["t"]
    theta = k * L / 2  # end slope of the parabola, rad
    sag_lin = k * L**2 / 8
    R = 1 / k
    sag_arc = R * (1 - math.cos(L / (2 * R)))  # circular arc of the same curvature and arc length L
    print(f"{label}: h={h:.3f} mm L/h={L / h:.0f} w_peak={r['peak_deflection']:.6f} mm w/h={r['peak_over_thickness']:.4f} "
          f"kappaL^2/8={sag_lin:.6f} end slope={theta:.4e} rad ({math.degrees(theta):.3f} deg) "
          f"arc sag={sag_arc:.6f} (arc vs parabola {(sag_arc - sag_lin) / sag_lin:+.2e})")
