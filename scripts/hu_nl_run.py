"""Driver for the von Karman laminated-plate model of the Hu et al. 2026 panel (scripts/hu_nl_plate.py).

  python scripts/hu_nl_run.py path OUT.json [h=10] [full=0] [linear=0] [imp=0] [alpha=1] [nu=] [whole=0]
         [supports=0] [kc=1] [save=FILE.npz] [dT0=10] [dTmax=25] [eig=1] [cu230=0]

path: model P's staged temperature history (results/04-protocol.md) as a geometrically nonlinear plate.
  full=1 whole panel (rigid modes fixed at the centre), else the quarter with symmetry conditions.
  linear=1 small-deflection CLT plate (verification against results/04).
  imp=A: full panel with a stress-free initial imperfection of amplitude A (mm) at the corner,
    w0 = A/4.5 [(x/a)^2 - (y/b)^2 + (x/a)(y/b) + (x/a)^3 + (y/b)^3]/... (breaks every symmetry).
  alpha=s scales every CTE (small-load limit); nu=0.3 sets every Poisson ratio; whole=1 RM mixture over
    the whole layer (closed-form check case of results/04).
  supports=1: at the 25 C state of every measured step, gravity (Table 3 densities) with four supports
    on the quarter model: flat rigid plate under the glass (unilateral, penalty kc N/mm^3), the same with
    the panel turned over (RDL side down), four pins at the corners, the same turned over.
Every run writes JSON (stages, steps, path, supports, timings) and optionally the fields (npz).
"""
import copy
import json
import sys
import time

_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "scripts"))
import numpy as np

import hu_foplp as hu
import hu_nl_plate as nl

STEP_STAGE = {1: "step1", 2: "step2", 3: "step3", 4: "step4", 5: "step5"}
G_RAMP = [0.001, 0.003, 0.01, 0.03, 0.06, 0.1, 0.15, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0]


def imperfection(p, A):
    a, b = p.xs[-1], p.ys[-1]
    c = A / 5.0          # the five terms sum to 5 c at the (+a, +b) corner

    def f(x, y):
        X, Y = x / a, y / b
        return c * (X**2 - Y**2 + 2 * X * Y + X**3 + Y**3 + 1.0)   # constant shifts the corner value, harmless
    fx = lambda x, y: c * (2 * x / a**2 + 2 * y / (a * b) + 3 * x**2 / a**3)
    fy = lambda x, y: c * (-2 * y / b**2 + 2 * x / (a * b) + 3 * y**2 / b**3)
    fxy = lambda x, y: c * (2 / (a * b)) + 0 * x
    return p.hermite_field(lambda x, y: f(x, y) - c, fx, fy, fxy)


def snap(m2, q, T, log):
    """Load control has reached a limit point (no equilibrium nearby at the current gravity m2.gravity).
    Look for a stable equilibrium at that gravity away from the current branch (the state the panel
    jumps to): Newton from q perturbed along the two lowest eigenvectors (amplitudes 0.2, 1, 3 mm, both
    signs) and from the shape inverted about the centre height; keep the stable state (no negative
    pivot) of lowest energy that differs from q by > 0.05 mm."""
    p = m2.p
    r, K, en, s = m2.assemble(q, T)
    vals, vecs = m2.lowest_eig(K, k=2)
    guesses = []
    for v in vecs.T:
        v = v / max(np.abs(v[8::12]).max(), 1e-30)
        for amp in (0.2, 1.0, 3.0):
            for sg in (1.0, -1.0):
                guesses.append(q + sg * amp * v)
    wc = q[p.dof(0, 0, 2, 0)]
    qi = q.copy()
    qi[8::12] = 2 * wc - q[8::12]
    for k in (9, 10, 11):
        qi[k::12] = -q[k::12]
    guesses.append(qi)
    best = None
    for gq in guesses:
        qn, its, ok, _ = m2.newton(gq, T, maxit=80)
        if not ok:
            continue
        rr, Kn, enn, _ = m2.assemble(qn, T)
        neg = m2.inertia(m2.factor(Kn)[0])[0]
        if neg == 0 and np.abs(qn[8::12] - q[8::12]).max() > 0.05 and (best is None or enn < best[0]):
            best = (enn, qn)
    return None if best is None else best[1], vals


def supported(model, q_free, T, case, kc, log):
    """gravity + support on the quarter model at state q_free (births frozen). Returns measures."""
    p = model.p
    fixed_save = p.fixed.copy()
    m2 = copy.copy(model)
    m2.contact, m2.Pext = None, None
    q = q_free.copy()
    flip = case.endswith("down")
    m2.gsign = -1.0 if flip else 1.0
    if p.full:   # in-plane rigid modes at the centre; w and the tilts are held by the support
        fx = [p.dof(0, 0, 0, 0), p.dof(0, 0, 1, 0), p.dof(0, 0, 0, 2)]
    else:
        fx = p.bc_symmetry(fix_centre_w=False)
    e, d = p.strains(q, model.w0, model.linear)
    if case.startswith("flat"):
        side = -1.0 if flip else 1.0
        # table plane touching the lowest (RDL up) / highest (RDL down) Gauss point, 1e-6 mm penetration
        z = (d["w"].min() + 1e-6) if not flip else (d["w"].max() - 1e-6)
        m2.contact = dict(k=kc, z=z, side=side)
        p.set_fixed(fx)
    else:   # four pins at the corners (quarter: the corner node), bilateral
        X, Y = p.xs[-1], p.ys[-1]
        pins = [p.dof(X, Y, 2, 0)] if not p.full else [p.dof(sx * X, sy * Y, 2, 0) for sx in (1, -1) for sy in (1, -1)]
        p.set_fixed(fx + pins)
    t0 = time.perf_counter()
    gl = list(G_RAMP)
    gdone, its_tot = 0.0, 0
    snaps = []
    while gl:
        g = gl[0]
        m2.gravity = g
        qn, its, ok, fac = m2.newton(q, T, maxit=40)
        if not ok:
            mid = 0.5 * (gdone + g)
            if g - gdone < 2e-3:
                # limit point between gdone and g: jump to the stable state at g (snap-through)
                qs, vals = snap(m2, q, T, log)
                if qs is None:
                    p.set_fixed(fixed_save)
                    raise RuntimeError(f"gravity ramp failed at g = {g} ({case}); no stable state found beyond the limit point")
                m0, m1 = m2.measures(q), m2.measures(qs)
                snaps.append(dict(g_limit=gdone, g_after=g, lam_min_before=float(vals[0]), D_before=m0["D"], D_after=m1["D"],
                                  L_after=m1["L"], S_after=m1["S"]))
                log(f"      snap-through ({case}) at g = {gdone:.4f} -> {g:.4f}: D {m0['D']:+.1f} -> {m1['D']:+.1f} um "
                    f"(lambda_min before {vals[0]:+.2e})")
                q, gdone = qs, g
                gl.pop(0)
                continue
            gl.insert(0, mid)
            continue
        q, gdone = qn, g
        its_tot += its
        gl.pop(0)
    r, K, en, s = m2.assemble(q, T)
    lu, _ = m2.factor(K)
    neg = m2.inertia(lu)[0]
    meas = m2.measures(q)
    W = p.node_values(q, 2, 0) * 1e3
    meas.update(case=case, neg=neg, newton_its=its_tot, time_s=time.perf_counter() - t0, snaps=snaps,
                ptp=float(W.max() - W.min()), contact_area_mm2_quarter=getattr(m2, "contact_area", None) if m2.contact else None)
    if m2.contact:
        meas["table_z_um"] = 1e3 * m2.contact["z"]
        meas["lift_corner_um"] = 1e3 * m2.contact["side"] * (q[p.dof(p.xs[-1], p.ys[-1], 2, 0)] - m2.contact["z"])
        meas["lift_L_um"] = 1e3 * m2.contact["side"] * (q[p.dof(p.xs[-1], 0, 2, 0)] - m2.contact["z"])
        meas["lift_S_um"] = 1e3 * m2.contact["side"] * (q[p.dof(0, p.ys[-1], 2, 0)] - m2.contact["z"])
        meas["lift_centre_um"] = 1e3 * m2.contact["side"] * (q[p.dof(0, 0, 2, 0)] - m2.contact["z"])
    p.set_fixed(fixed_save)
    log(f"    support {case:9s}: L {meas['L']:+9.1f} S {meas['S']:+9.1f} D {meas['D']:+9.1f} um  ptp {meas['ptp']:.1f}  "
        f"neg {neg}  its {its_tot}  ({meas['time_s']:.1f} s)")
    return meas, q


def main():
    cmd, out = sys.argv[1], sys.argv[2]
    assert cmd == "path"
    o = dict(h="10", full="0", linear="0", imp="0", alpha="1", nu="", whole="0", supports="0", kc="1", save="",
             dT0="10", dTmax="25", eig="1", cu230="0", eigstep="0", supsteps="12345")
    for a in sys.argv[3:]:
        k, v = a.split("=")
        assert k in o, k
        o[k] = v
    h, full, linear = float(o["h"]), o["full"] == "1", o["linear"] == "1"
    t_all = time.perf_counter()
    lines = []

    def log(s):
        print(s, flush=True)
        lines.append(s)
    sc = hu.scenario_process("P", whole_layer=o["whole"] == "1", cu_with_fill=o["cu230"] == "1",
                             nu_override=float(o["nu"]) if o["nu"] else None)
    p = nl.Plate(h=h, full=full)
    p.set_fixed(p.bc_free_centre() if full else p.bc_symmetry())
    w0 = imperfection(p, float(o["imp"])) if float(o["imp"]) != 0 else None
    model = nl.Model(p, sc=sc, linear=linear, alpha_scale=float(o["alpha"]), w0=w0)
    log(f"hu_nl_run path h={h} full={full} linear={linear} imp={o['imp']} alpha={o['alpha']} nu={o['nu'] or 'paper'} "
        f"whole={o['whole']} cu230={o['cu230']}: {p.nel} elements, {p.ndof} dofs, cell <= {p.meta['xs_max_cell']:.1f} mm")
    sup = {}
    sup_q = {}

    def on_stage(name, q, T):
        if o["supports"] == "1" and name in STEP_STAGE.values() and name[-1] in o["supsteps"] and (
                not full or name in ("step4", "step5")):
            s = int(name[-1])
            sup[s] = {}
            for case in ("flat-up", "flat-down", "pins-up", "pins-down"):
                try:
                    sup[s][case], qq = supported(model, q, T, case, float(o["kc"]), log)
                    sup_q[f"{name}_{case}"] = qq
                except RuntimeError as ex:
                    log(f"    support {case}: FAILED {ex}")
                    sup[s][case] = dict(error=str(ex))
    res = nl.run_path(model, dT0=float(o["dT0"]), dTmax=float(o["dTmax"]), log=log, on_stage=on_stage,
                      eig_at_stages=o["eig"] == "1", eig_every_step=o["eigstep"] == "1")
    steps = {str(k): res["stages"][v] for k, v in STEP_STAGE.items()}
    ret = dict(cmd="path", options=o, meta=p.meta, scenario=sc.name, note=sc.note, linear=linear,
               stages=res["stages"], steps=steps, path=res["path"], switches=res["switches"], supports={str(k): v for k, v in sup.items()},
               stats=model.stats, total_s=time.perf_counter() - t_all, log=lines,
               meas=hu.MEAS, linear_P_h12_5={"1": [-91.1, -124.0, -215.0], "5": [5335.4, 7271.1, 12661.9]})
    json.dump(ret, open(out, "w"), indent=1)
    if o["save"]:
        np.savez(o["save"], xs=p.xs, ys=p.ys, full=full, stage_names=np.array(list(res["states"].keys())),
                 **{f"q_{k}": v for k, v in res["states"].items()}, **{f"qs_{k}": v for k, v in sup_q.items()})
    log(f"done in {ret['total_s']:.0f} s; assemble {model.stats['assemble']:.0f} s, factor {model.stats['factor']:.0f} s, "
        f"{model.stats['newton_its']} Newton iterations")


if __name__ == "__main__":
    main()
