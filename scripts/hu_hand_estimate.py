"""Post-hoc diagnostic (not part of the protocol): hand estimates of the panel curvature and corner
deflection after steps 1 and 5 from the paper's layer data, to rule out a unit or input error in the FE
model. No FEM. SI units throughout (m, Pa, 1/K), converted explicitly from the paper's um, GPa, ppm/K.

1. Stoney (thin films on a thick substrate): kappa = 6 sum(N_i) / (E'_g h_g^2), film force per width
   N_i = E'_i h_i (alpha_i - alpha_g)(T_ref,i - 25 C) with biaxial moduli E' = E / (1 - nu).
   (Sign: N > 0 = tensile film at 25 C, panel concave on the film side, corners up.)
2. Timoshenko-type multilayer laminate (exact for a free laminate in linear theory, interior, all
   layers bonded at once): force and moment balance for (eps0, kappa), each film carrying the mismatch
   strain (alpha_i - alpha_g)(25 - T_ref,i) relative to the glass. No staging.
Corner deflection relative to the centre: kappa (0.300^2 + 0.350^2) / 2.
Both for model P (whole-layer mixture: Cu stress-free at 25 C carries no mismatch force; dielectric
fill (1 - f) and RP layers at 230 C; WAL 360 C; release 230 C) and for the paper's 'actual' setting
(whole-layer Table 3 equivalents at 230 C; WAL + release equivalent at 360 C).
Usage: python scripts/hu_hand_estimate.py OUT.json
"""
import json
import sys

import numpy as np

UM, GPA, PPM = 1e-6, 1e9, 1e-6
TR = 25.0
G = dict(h=1100 * UM, E=77 * GPA, nu=0.22, a=3.8 * PPM)
CU = (120.0, 17.0, 0.36)
DI = (3.5, 65.0, 0.30)
R2 = 0.300 ** 2 + 0.350 ** 2   # corner radius squared, m^2


def layer(name, t_um, E_gpa, a_ppm, nu, Tref):
    return dict(name=name, h=t_um * UM, E=E_gpa * GPA, a=a_ppm * PPM, nu=nu, Tref=Tref)


def voigt_parts(name, t_um, f):
    # Cu (fraction f, stress-free at 25 C: no mismatch force) + dielectric fill (1 - f) at 230 C
    return [layer(name + "-Cu", t_um * 1.0, CU[0] * f, CU[1], CU[2], TR),
            layer(name + "-fill", t_um * 1.0, DI[0] * (1 - f), DI[1], DI[2], 230.0)]


def stack(model, step):
    L = []
    if model == "P":
        L += [layer("WAL", 0.91, 112, 2.9, 0.24, 360), layer("release", 1.56, 3.54, 3.78, 0.23, 230)]
        seq = [("RP1", 9.1, None), ("RM1", 9.1, 0.266), ("RP2", 3.9, None), ("RM2", 5.2, 0.1043),
               ("RP3", 3.9, None), ("RM3", 5.2, 0.0539), ("RP4", 3.9, None)]
        n = {1: 0, 5: 7}[step]
        for nm, t, f in seq[:n]:
            L += voigt_parts(nm, t, f) if f else [layer(nm, t, *DI[:2], DI[2], 230)]
    else:
        E = [(112 * 0.91 + 3.54 * 1.56) / 2.47, (2.9 * 0.91 + 3.78 * 1.56) / 2.47, (0.24 * 0.91 + 0.23 * 1.56) / 2.47]
        L += [layer("WAL+release eq", 2.47, E[0], E[1], E[2], 360)]
        seq = [("RP1", 9.1, DI), ("RM1", 9.1, (34.23, 33.88, 0.316)), ("RP2", 3.9, DI), ("RM2", 5.2, (15.30, 37.60, 0.306)),
               ("RP3", 3.9, DI), ("RM3", 5.2, (9.40, 38.76, 0.303)), ("RP4", 3.9, DI)]
        n = {1: 0, 5: 7}[step]
        for nm, t, m in seq[:n]:
            L.append(layer(nm, t, m[0], m[1], m[2], 230))
    return L


def stoney(L):
    Eg = G["E"] / (1 - G["nu"])
    N = [l["E"] / (1 - l["nu"]) * l["h"] * (l["a"] - G["a"]) * (l["Tref"] - TR) for l in L]
    # film in tension (N > 0 here means alpha_f > alpha_g after cooling): kappa sign = corners up
    return 6 * sum(N) / (Eg * G["h"] ** 2), N


def laminate_parallel(L):
    # Voigt parts of one RM layer share the same z-range: group consecutive "-Cu"/"-fill" pairs
    A = np.zeros((2, 2)); r = np.zeros(2)
    z = 0.0

    def add(z0, z1, B, e):
        nonlocal A, r
        I0, I1, I2 = z1 - z0, (z1 ** 2 - z0 ** 2) / 2, (z1 ** 3 - z0 ** 3) / 3
        A += B * np.array([[I0, I1], [I1, I2]]); r += B * np.array([e * I0, e * I1])
    add(0.0, G["h"], G["E"] / (1 - G["nu"]), 0.0)
    z = G["h"]
    i = 0
    while i < len(L):
        l = L[i]
        group = [l]
        if l["name"].endswith("-Cu"):
            group.append(L[i + 1]); i += 1
        for g in group:
            add(z, z + l["h"], g["E"] / (1 - g["nu"]), (g["a"] - G["a"]) * (TR - g["Tref"]))
        z += l["h"]
        i += 1
    e0, k = np.linalg.solve(A, r)
    return -k   # strain e0 + k z with mismatch-negative films: report so that + = corners up like Stoney


FE = {("P", 1): -215.03, ("P", 5): 12314.9, ("paper-actual", 1): -86.0, ("paper-actual", 5): 28890.1}
FE_SRC = {("P", 1): "P h=12.5 (regions; step 1 has no RM)", ("P", 5): "P-whole h=25",
          ("paper-actual", 1): "paper-actual h=12.5", ("paper-actual", 5): "paper-actual-whole h=25"}


def main():
    out = []
    for model in ("P", "paper-actual"):
        for step in (1, 5):
            L = stack(model, step)
            ks, N = stoney(L)
            kl = laminate_parallel(L)
            row = dict(model=model, step=step, kappa_stoney_per_m=ks, kappa_laminate_per_m=kl,
                       D_stoney_um=ks * R2 / 2 * 1e6, D_laminate_um=kl * R2 / 2 * 1e6,
                       R_laminate_m=1 / abs(kl), N_total_N_per_m=sum(N),
                       film_stress_MPa={l["name"]: l["E"] / (1 - l["nu"]) * (l["a"] - G["a"]) * (l["Tref"] - TR) / 1e6 *
                                        (1.0 if l["E"] > 0 else 0) for l in L},
                       FE_D_um=FE[(model, step)], FE_source=FE_SRC[(model, step)])
            out.append(row)
            print(f"{model:13s} step {step}: Stoney kappa {ks:+.4e} 1/m, D {row['D_stoney_um']:+10.1f} um | laminate kappa "
                  f"{kl:+.4e} 1/m (R = {row['R_laminate_m']:.1f} m), D {row['D_laminate_um']:+10.1f} um | FE D "
                  f"{row['FE_D_um']:+10.1f} um ({row['FE_source']}) | sum N = {sum(N):+.1f} N/m")
    # film stress of a 9.1 um dielectric layer alone, and the plain-number check of RP1
    Ed = DI[0] * GPA / (1 - DI[2])
    s = Ed * (DI[1] - 3.8) * PPM * 205
    print(f"dielectric film stress at 25 C (cured 230 C on 3.8 ppm/K glass): {s / 1e6:.1f} MPa; "
          f"RP1 alone: N = {s * 9.1e-6:.1f} N/m, Stoney corner deflection "
          f"{6 * s * 9.1e-6 / (G['E'] / (1 - G['nu']) * G['h'] ** 2) * R2 / 2 * 1e6:.0f} um")
    json.dump(out, open(sys.argv[1], "w"), indent=1)


if __name__ == "__main__":
    main()


# ---------------------------------------------------------------------------------------------------
# Post-hoc, own rough estimate (not a published closed form, not modelled in FE): a panel lying on a
# flat support under its own weight. 1-D beam per unit width, glass only, natural curvature kappa0 =
# the FE bowl curvature 2 D / (a^2 + b^2), cylindrical shape assumed (as a plate this far beyond
# w/h ~ 1 is expected to take; not verified here). Where it touches the support it is flat, which
# needs the moment D_b kappa0; the overhang of length l carries q l^2 / 2, so l = sqrt(2 D_b kappa0 / q)
# and the edge lift is kappa0 l^2 / 4 = D_b kappa0^2 / (2 q) while l is shorter than the half-span.
def gravity_flat_support(run_json, out):
    rho = 2400.0                                   # Glass_1 density 2.4 g/cm3, Table 3
    Db = G["E"] * G["h"] ** 3 / (12 * (1 - G["nu"] ** 2))
    q = rho * 9.81 * G["h"]
    run = json.load(open(run_json))
    meas = {2: 41.83, 3: 30.36, 4: 161.73, 5: 459.75}
    rows = []
    for s in (2, 3, 4, 5):
        D = run["steps"][str(s)]["D"] * 1e-6
        k0 = 2 * D / R2
        l = np.sqrt(2 * Db * k0 / q)
        lift = Db * k0 ** 2 / (2 * q) if l < 0.300 else k0 * 0.3 ** 2 / 2 - q * 0.3 ** 4 / (8 * Db)
        rows.append(dict(step=s, kappa0=k0, contact_free_length_m=l, lift_um=lift * 1e6, free_D_um=D * 1e6,
                         measured_D_um=meas[s]))
        print(f"gravity on a flat support (own 1-D estimate), step {s}: kappa0 {k0:.4f} 1/m, overhang {l * 1e3:.0f} mm, "
              f"edge lift {lift * 1e6:.0f} um (free bowl corner {D * 1e6:.0f} um, measured D {meas[s]} um)")
    out.append(dict(gravity_flat_support=rows, D_bending_Nm=Db, q_Pa=q))


if __name__ == "__main__" and len(sys.argv) > 2:
    extra = []
    gravity_flat_support(sys.argv[2], extra)
    prev = json.load(open(sys.argv[1]))
    json.dump(prev + extra, open(sys.argv[1], "w"), indent=1)
