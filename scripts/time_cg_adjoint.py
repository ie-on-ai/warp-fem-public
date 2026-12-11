"""Warm timing of the warp-only path (Jacobi-CG forward + CG adjoint) at level 1, three runs in one process."""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
import sys; sys.path.insert(0, str(_REPO / "scripts"))
import warp as wp
wp.config.log_level = wp.LOG_WARNING
wp.init()
import bilayer_gradients as bg, bilayer_timoshenko as bt
for i in range(3):
    r = bg.run(bt.SI, bt.EMC, bt.DT, 25, 1, grad=True, solver="cg")
    t = r["timings"]
    print(f"run {i}: fwd {t['solve_fwd']:.3f} s ({t['cg_iters_fwd']} it), adj {t['solve_adj']:.3f} s ({t['cg_iters_adj']} it), backward kernels {t['backward_kernels']:.4f} s, kappa {r['kappa']:+.12e}")
