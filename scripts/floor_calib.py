"""Campaign 11 calibration, named in advance: the room-side surface resistance R_top, one value, fitted on the CHECK
period so that the modelled living heat equals the released living heat (sum of the three circuits' calculated power)
over the check period; then the comparison period is predicted with that value ("calibrated", reported separately).
R_top is searched in its stated range [0.08, 0.17] m2K/W (brentq); if the heat does not cross, the nearer end is used and
the fit is flagged "at bound". Reads outcome channels: refuses before the protocol hash (floor_data.load_outcomes)."""
import json, os, sys
import numpy as np
from scipy.optimize import brentq
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import floor_core as fc, floor_data as fd, floor_compare as cmp

LO, HI = 0.08, 0.17

if __name__ == "__main__":
    fc.init_warp()
    inp = fd.load_inputs()
    ms = cmp.measured_series("check")
    # measured living heat over the check period
    days = cmp.PERIODS["check"]["days"]
    t = ms["t"]
    m = (t > days[0] * cmp.D) & (t <= days[1] * cmp.D)
    meas = float(ms["Q"][:, m].sum() * 600.0 / 3.6e6)
    calls = []

    def f(R):
        P = dict(fc.DEFAULTS)
        P["Rtop"] = float(R)
        r = cmp.run_model(inp, P, 3, "check")
        mm = (r["t"] > days[0] * cmp.D) & (r["t"] <= days[1] * cmp.D)
        mod = float(r["Q"][:, mm].sum() * 600.0 / 3.6e6)
        calls.append((float(R), mod))
        print("Rtop %.4f model %.3f kWh measured %.3f kWh ratio %.4f" % (R, mod, meas, mod / meas), flush=True)
        return mod / meas - 1.0
    flo, fhi = f(LO), f(HI)
    fp = f(fc.DEFAULTS["Rtop"])
    if flo * fhi < 0:
        R = brentq(f, LO, HI, xtol=1e-5)
        flag = "interior"
    else:
        R = LO if abs(flo) < abs(fhi) else HI
        flag = "at bound"
    out = dict(fitted_Rtop=R, flag=flag, physical_range=[0.085, 0.12], inside_physical_range=bool(0.085 - 1e-3 <= R <= 0.12 + 1e-3), measured_check_kWh=meas, calls=calls, primary_Rtop=fc.DEFAULTS["Rtop"],
               ratio_primary=fp + 1.0, ratio_fitted=f(R) + 1.0)
    json.dump(out, open(os.path.join(cmp.RUNS, "calibration.json"), "w"), indent=1)
    print("done calibration Rtop=%.4f flag=%s physical=%s check ratio primary %.4f fitted %.4f" % (R, flag, out["inside_physical_range"], fp + 1, out["ratio_fitted"]))
