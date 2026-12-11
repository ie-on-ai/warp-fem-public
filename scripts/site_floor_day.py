"""Campaign 11, post-hoc export for the site clip: one comparison day of the primary model, with the temperature field.

Nothing here is a verdict. The model is the hashed one (floor_core, floor_compare, floor_data: imported, not edited) at the
primary setting (fc.DEFAULTS, level 3, as cmd_predict runs it). floor_core.run_circuits returns only aggregates, so its
time loop is repeated below line for line, with snapshots added; the script refuses to write unless the C1 return
temperature of the whole march equals the stored primary run (results/11/private/runs/pred-cmp-primary.npz).

Day rule (input channels only): for each of the 14 comparison days, the C1 flow on-fraction = share of the day's 144
10-min intervals with measured C1 flow > 0; days sorted by on-fraction, ties by date; the 7th of 14 (lower median).

Sections. A circuit of N = 64 water cells is a counterflow spiral, so section j holds cell j (pipe a, x = 0) and cell
N-1-j (pipe b, x = p). Section 0 is the manifold end (pipe a carries the supply water as it enters, pipe b the return
water as it leaves); section N/2-1 is the turning end (cells 31 and 32, where the flow turns back). The supply and
return ends of the pipe are both in section 0, so these two sections are the pair that shows the whole circuit.

Writes into the git-ignored results/11/private/site-fig/ (Annex 71 data, CC BY-SA 4.0):
  floor-day.npz   nodes (n,2) m, tris (m,3), layer (m,) per triangle, T_manifold / T_turning (144, n) degC at each
                  interval end, Tw_C1 (144, 64) water temperature per cell at each interval end, and the scalar series
  floor-day.json  the day rule and the on-fractions, the chosen day, geometry, field descriptions, the scalar series
    .venv/bin/python scripts/site_floor_day.py
"""
import datetime as dt
import json
import math
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import floor_compare as fcmp  # noqa: E402
import floor_core as fc  # noqa: E402
import floor_data as fd  # noqa: E402

D = fcmp.D
T0 = dt.datetime(2018, 12, 7)
OUT = os.path.join(fd.PRIV, "site-fig")
LAYERS = ["concrete", "levelling fill", "PUR board", "PUR panel", "screed"]


def choose_day(inp):
    t = inp["t_min"]
    f = inp["o5_UFH_livingC1_VFR"]
    rows = []
    for x in range(*fcmp.PERIODS["comp"]["days"]):
        i = [fcmp.idx_of(t, x * D + o) for o in range(10, D + 1, 10)]
        rows.append((float(np.mean(f[i] > 0.0)), x))
    order = sorted(rows)
    return order[6][1], rows


def march(model, t_min, T_air, T_cell, T_sup, flows, i_start, i_stop, snap):
    """floor_core.run_circuits (check_energy=False, init_T=None, nsub=None), repeated with snapshots of circuit C1 at the
    end of every interval whose end stamp is in `snap`."""
    P = model.P
    sec = model.sec
    N = model.N
    h = N // 2
    ncirc = flows.shape[0]
    nsub = int(round(600.0 / model.dt))
    cols = ncirc * h
    off = -1 if P["shift"] else 0
    Ta = T_air + P["dT_room"]
    Tc = T_cell + P["dT_cell"]
    T = model.init_state(Ta[i_start], Tc[i_start], cols)
    nout = i_stop - i_start
    Tret = np.zeros((ncirc, nout))
    Q = np.zeros((ncirc, nout))
    Tw_all = np.zeros((ncirc, N))
    mdc_per = fc.RHO_C_WATER / 3.6e6
    Vpipe = math.pi * (0.5 * (P["d_o"] - 2 * P["wall"])) ** 2 * P["L"]
    M = sec.M
    shots = []
    for n in range(nout):
        idx = i_start + 1 + n + off
        ta, tc = Ta[idx], Tc[idx]
        f = flows[:, idx]
        tsup = np.full(ncirc, T_sup[idx])
        if P["delay"]:
            for c in range(ncirc):
                if f[c] > 5.0:
                    tau = min(1800.0, Vpipe / (f[c] / 3.6e6))
                    tt = t_min[idx] - tau / 60.0
                    tsup[c] = np.interp(tt, t_min, T_sup)
        qcirc = np.zeros(ncirc)
        tr = np.zeros(ncirc)
        for sub in range(nsub):
            rhs = (M @ T) / model.dt
            rhs += model.a_top * ta * sec.b[0][:, None] + model.a_bot * tc * sec.b[1][:, None]
            T0_ = model.lu.solve(np.asfortranarray(rhs))
            ca = model.a_p * (sec.b[2] @ T0_)
            cb = model.a_p * (sec.b[3] @ T0_)
            Tnew = np.empty_like(T0_)
            for c in range(ncirc):
                cc = np.concatenate([ca[c * h:(c + 1) * h], cb[c * h:(c + 1) * h][::-1]])
                mdc = f[c] * mdc_per
                Amat = model.C + mdc * model.Dm
                rhs_w = -2 * model.dL * cc
                rhs_w[0] -= mdc * tsup[c]
                Tw = np.linalg.solve(Amat, rhs_w)
                Tw_all[c] = Tw
                Twa = Tw[:h]
                Twb = Tw[h:][::-1]
                Tnew[:, c * h:(c + 1) * h] = T0_[:, c * h:(c + 1) * h] + np.outer(model.ga, Twa) + np.outer(model.gb, Twb)
                qcirc[c] += mdc * (tsup[c] - Tw[-1]) / nsub
                tr[c] += Tw[-1] / nsub
            T = Tnew
        Q[:, n] = qcirc
        Tret[:, n] = tr
        stamp = int(t_min[i_start + 1 + n])
        if stamp in snap:
            shots.append(dict(stamp=stamp, T_manifold=T[:, 0].copy(), T_turning=T[:, h - 1].copy(), Tw=Tw_all[0].copy(),
                              Tret_mean=float(tr[0]), Q_mean=float(qcirc[0])))
    return dict(Tret=Tret, Q=Q, t=t_min[i_start + 1:i_stop + 1], shots=shots)


def main():
    assert fd.PRIV and os.path.isdir(fd.PRIV)
    P = dict(fc.DEFAULTS)
    assert P["pipes"] and not P["delay"] and not P["shift"] and P["dT_room"] == 0.0 and P["dT_cell"] == 0.0
    level = 3
    inp = fd.load_inputs()
    day, fracs = choose_day(inp)
    print("C1 flow on-fraction per comparison day:", ", ".join("%s %.3f" % ((T0 + dt.timedelta(days=x)).strftime("%m-%d"), f)
                                                                for f, x in fracs))
    print("chosen day (7th of 14 by on-fraction, ties by date):", (T0 + dt.timedelta(days=day)).date())
    t = inp["t_min"]
    i0 = fcmp.idx_of(t, fcmp.RUN_START)
    i1 = fcmp.idx_of(t, (day + 1) * D)
    snap = set(range(day * D + 10, (day + 1) * D + 1, 10))
    flows = np.stack([inp["o5_UFH_livingC%d_VFR" % c] for c in (1, 2, 3)])
    Tair = inp["o5_aroom_living_110_AT"]
    Tcell = 0.5 * (inp["o5_cellar_285_AT"] + inp["o5_cellar_285_AT2"])
    Tsup = inp["o5_UFH_GF_Tsup"]
    fc.init_warp()
    sec = fc.Section(P, level)
    model = fc.Model(sec, P["dt_min"] * 60.0)
    t0 = time.time()
    r = march(model, t, Tair, Tcell, Tsup, flows, i0, i1, snap)
    wall = time.time() - t0
    # refuse unless the march reproduces the stored primary run over its whole length
    z = np.load(os.path.join(fcmp.PRUNS, "pred-cmp-primary.npz"))
    pos = {int(s): k for k, s in enumerate(z["t"])}
    k = np.array([pos[int(s)] for s in r["t"]])
    dmax = float(np.max(np.abs(r["Tret"] - z["Tret"][:, k])))
    qmax = float(np.max(np.abs(r["Q"] - z["Q"][:, k])))
    assert dmax < 1e-8 and qmax < 1e-6, (dmax, qmax)
    print("march %d intervals in %.0f s; Tret differs from the stored primary run by at most %.1e K, Q by %.1e W"
          % (len(r["t"]), wall, dmax, qmax))
    shots = r["shots"]
    assert len(shots) == 144 and [s["stamp"] for s in shots] == sorted(snap)
    # mesh as the Section built it
    pts, tris, _ = fc.build_mesh(P, level)
    assert np.allclose(pts, sec.nodes)
    _, _, _, zl = fc.layer_stack(P)
    zc = pts[tris, 1].mean(axis=1)
    layer = np.clip(np.searchsorted(zl, zc) - 1, 0, 4).astype(np.int8)
    # scalar series on the day's stamps
    stamps = np.array([s["stamp"] for s in shots])
    it = np.array([fcmp.idx_of(t, int(s)) for s in stamps])
    meas = fcmp.measured_series("comp")
    im = np.array([fcmp.idx_of(meas["t"], int(s)) for s in stamps])
    sc = dict(
        supply_measured_C=Tsup[it], C1_flow_lph=flows[0][it], room_air_110cm_C=Tair[it], cellar_air_C=Tcell[it],
        setpoint_living_C=inp["Tset_living"][it], C1_return_model_C=np.array([s["Tret_mean"] for s in shots]),
        C1_return_measured_C=meas["Tret"][0][im], C1_power_model_W=np.array([s["Q_mean"] for s in shots]),
        C1_power_measured_W=meas["Q"][0][im])
    Tw = np.array([s["Tw"] for s in shots])
    h = model.N // 2
    os.makedirs(OUT, exist_ok=True)
    np.savez_compressed(os.path.join(OUT, "floor-day.npz"), nodes=pts, tris=tris, layer=layer, stamps=stamps,
                        T_manifold=np.array([s["T_manifold"] for s in shots]), T_turning=np.array([s["T_turning"] for s in shots]),
                        Tw_C1=Tw, **{k: np.asarray(v, dtype=float) for k, v in sc.items()})
    zaxis = float(zl[4] + P["zc_rel"])
    meta = dict(
        note="Campaign 11, post-hoc export for the site clip; not a verdict. Primary setting, level %d, %d nodes, dt %.1f min." % (level, sec.n, P["dt_min"]),
        source="scripts/site_floor_day.py; model floor_core/floor_compare (hashed, imported unedited); data IEA EBC Annex 71 "
               "(Kersken and Strachan 2020, doi:10.24406/fordatis/76.2, CC BY-SA 4.0)",
        day_rule="C1 flow on-fraction (share of the 144 intervals with measured C1 flow > 0) per comparison day; sorted by "
                 "on-fraction, ties by date; the 7th of 14 (lower median). Input channel only.",
        on_fraction={(T0 + dt.timedelta(days=x)).strftime("%Y-%m-%d"): f for f, x in fracs},
        day=(T0 + dt.timedelta(days=day)).strftime("%Y-%m-%d"),
        stamps="end of each 10-min interval of the day, minutes after 2018-12-07 00:00: %d..%d" % (stamps[0], stamps[-1]),
        interval_end=[(T0 + dt.timedelta(minutes=int(s))).strftime("%Y-%m-%d %H:%M") for s in stamps],
        check="the march from %s reproduces the stored primary run: |dTret| <= %.1e K, |dQ| <= %.1e W over %d intervals"
              % ((T0 + dt.timedelta(minutes=int(fcmp.RUN_START))).date(), dmax, qmax, len(r["t"])),
        geometry=dict(units="m; z = 0 at the cellar ceiling, x = 0 at pipe a's axis, x = p at pipe b's axis",
                      pitch_p=P["p"], pipe_outer_diameter=P["d_o"], pipe_axis_z=zaxis, pipe_centres=[[0.0, zaxis], [P["p"], zaxis]],
                      layer_tops_z=[float(v) for v in zl[1:]], layer_names=LAYERS, circuit_length=P["L"], water_cells=model.N),
        fields=dict(
            T_manifold="slab temperature (degC) per node at each interval end, section 0 of C1: pipe a = cell 0 (supply water entering), pipe b = cell 63 (return water leaving)",
            T_turning="the same for section %d (cells %d and %d, where the flow turns back)" % (h - 1, h - 1, h),
            Tw_C1="water temperature per cell 0..63 in flow order at each interval end (instantaneous, last sub-step)",
            pipe_water_C={"manifold": "Tw_C1[:, 0] (pipe a), Tw_C1[:, 63] (pipe b)", "turning": "Tw_C1[:, %d] (pipe a), Tw_C1[:, %d] (pipe b)" % (h - 1, h)},
            scalars="interval means as the data file gives them (measured) or as the model averages them over the interval (model); "
                    "cellar air = mean of the two cellar sensors, as the model uses it; C1 flow in l/h"),
        scalars={k: [None if not np.isfinite(v) else round(float(v), 4) for v in vals] for k, vals in sc.items()},
    )
    json.dump(meta, open(os.path.join(OUT, "floor-day.json"), "w"), indent=1)
    print("wrote", os.path.join(OUT, "floor-day.npz"), "and floor-day.json;", "nodes", sec.n, "triangles", len(tris))


if __name__ == "__main__":
    main()
