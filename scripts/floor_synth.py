"""Campaign 11 rehearsal helper: build a SYNTHETIC outcome file from the model itself (never from Annex 71 outcomes).
usage: floor_synth.py <out.npz>   -> model run on the check period with R_top = 0.12 (not the primary 0.10), return
temperature + 0.2 K, flux x 1.1; arrays on the full input time axis, NaN outside the check window, named like the real
outcome channels so that evaluate and the calibration read them through the same code."""
import os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import floor_core as fc, floor_data as fd, floor_compare as cmp

if __name__ == "__main__":
    fc.init_warp()
    inp = fd.load_inputs()
    P = dict(fc.DEFAULTS)
    P["Rtop"] = 0.12
    r = cmp.run_model(inp, P, 3, "check")
    t = inp["t_min"]
    out = {"t_min": t}
    ii = np.array([cmp.idx_of(t, int(s)) for s in r["t"]])
    for c in range(3):
        q = np.full(len(t), np.nan); q[ii] = r["Q"][c]; out["o5_UFH_livingC%d_calc_thP" % c if False else "o5_UFH_livingC%d_calc_thP" % (c + 1)] = q
        tr = np.full(len(t), np.nan); tr[ii] = r["Tret"][c] + 0.2; out["o5_UFH_livingC%d_Tret" % (c + 1)] = tr
    h = np.full(len(t), np.nan); h[ii] = r["qdown"] * 1.1; out["o5_UFH_living_HF"] = h
    np.savez(sys.argv[1], **out)
    print("done synth", sys.argv[1], "heat_total_kWh", float(r["Q"].sum() * 600 / 3.6e6))
