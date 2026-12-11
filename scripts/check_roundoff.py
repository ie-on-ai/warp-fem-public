"""Round-off check: iterative refinement of the direct solve and a condition-number estimate (fp64)."""
import sys
_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "scripts"))
import numpy as np, scipy.sparse.linalg as spla, warp as wp, warp.fem as fem
import bilayer_timoshenko as bt
wp.config.quiet = True
wp.init()
for scale, nx, k in ((0.1, 250, 1), (0.1, 500, 2), (1.0, 400, 16)):
    b = bt.Layer(bt.SI.t * scale, bt.SI.E, bt.SI.nu, bt.SI.alpha); t = bt.Layer(bt.EMC.t * scale, bt.EMC.E, bt.EMC.nu, bt.EMC.alpha)
    geo = bt.build_geometry(nx, k, k, b.t, t.t, bt.LENGTH)
    sp_ = fem.make_polynomial_space(geo, degree=2, dtype=wp.vec2d); dom = fem.Cells(geometry=geo)
    u_, v_ = fem.make_trial(space=sp_, domain=dom), fem.make_test(space=sp_, domain=dom)
    vals = dict(y_int=wp.float64(b.t), p_lo=wp.vec3d(b.E, b.nu, b.alpha), p_hi=wp.vec3d(t.E, t.nu, t.alpha), model=0)
    K = bt.bsr_to_scipy(fem.integrate(bt.stiffness_form, fields={"u": u_, "v": v_}, values=vals))
    f = fem.integrate(bt.thermal_form, fields={"v": v_}, values={**vals, "dT": wp.float64(bt.DT)}, output_dtype=wp.vec2d).numpy().reshape(-1)
    nodes = sp_.node_positions().numpy()
    a = int(np.argmin(np.abs(nodes[:, 0]) + np.abs(nodes[:, 1]))); c = int(np.argmin(np.abs(nodes[:, 0] - bt.LENGTH) + np.abs(nodes[:, 1])))
    free = np.setdiff1d(np.arange(K.shape[0]), [2*a, 2*a+1, 2*c+1])
    Kf = K[free][:, free].tocsc(); lu = spla.splu(Kf)
    ref = bt.timoshenko_curvature(b, t, bt.DT, "plane_stress")
    sel = np.abs(nodes[:, 1]) < 1e-12; o = np.argsort(nodes[sel, 0]); xs = nodes[sel, 0][o]
    x = lu.solve(f[free])
    for it in range(3):
        u = np.zeros(K.shape[0]); u[free] = x
        kap = bt.fit_parabola(xs, u.reshape(-1, 2)[sel, 1][o], bt.LENGTH)[0]
        print(f"scale {scale} {k}+{k}x{nx}: refinement step {it}: rel residual {np.linalg.norm(Kf@x - f[free])/np.linalg.norm(f[free]):.1e}  kappa rel err {(kap-ref)/ref:+.2e}")
        x = x + lu.solve(f[free] - Kf @ x)
    d = np.abs(Kf.diagonal()); print(f"   diag(K) max/min {d.max()/d.min():.1e}, condest(Kf) {spla.onenormest(Kf) * spla.onenormest(spla.LinearOperator(Kf.shape, matvec=lu.solve, rmatvec=lambda y: lu.solve(y, trans='T'))):.1e}")
