"""Sketch: two-layer plane-stress material + thermal-strain load in warp.fem (assembly only)."""
import numpy as np, warp as wp, warp.fem as fem

@wp.func
def layer_props(y: float, y_int: float, p_lo: wp.vec3, p_hi: wp.vec3):
    return wp.where(y < y_int, p_lo, p_hi)          # (E, nu, alpha) per region, evaluated at the quadrature point

@wp.func
def hooke(E: float, nu: float, eps: wp.mat22):      # plane stress, tensor in/out
    lam = E * nu / (1.0 - nu * nu); mu = E / (2.0 * (1.0 + nu))
    return 2.0 * mu * eps + lam * (eps[0, 0] + eps[1, 1]) * wp.identity(2, dtype=float)

@fem.integrand
def stiffness(s: fem.Sample, domain: fem.Domain, u: fem.Field, v: fem.Field, y_int: float, p_lo: wp.vec3, p_hi: wp.vec3):
    p = layer_props(fem.position(domain, s)[1], y_int, p_lo, p_hi)
    return wp.ddot(hooke(p[0], p[1], fem.D(u, s)), fem.D(v, s))

@fem.integrand
def thermal_load(s: fem.Sample, domain: fem.Domain, v: fem.Field, y_int: float, p_lo: wp.vec3, p_hi: wp.vec3, dT: float):
    p = layer_props(fem.position(domain, s)[1], y_int, p_lo, p_hi)
    eps_th = p[2] * dT * wp.identity(2, dtype=float)  # alpha*dT*I
    return wp.ddot(hooke(p[0], p[1], eps_th), fem.D(v, s))  # RHS = int (C:eps_th):D(v)

geo = fem.Grid2D(res=wp.vec2i(40, 8), bounds_lo=wp.vec2(0., 0.), bounds_hi=wp.vec2(10., 1.))
space = fem.make_polynomial_space(geo, degree=2, dtype=wp.vec2)
dom = fem.Cells(geo)
u, v = fem.make_trial(space=space, domain=dom), fem.make_test(space=space, domain=dom)
vals = dict(y_int=0.5, p_lo=wp.vec3(200., 0.3, 1.2e-5), p_hi=wp.vec3(70., 0.33, 2.3e-5))
K = fem.integrate(stiffness, fields={"u": u, "v": v}, values=vals)
f = fem.integrate(thermal_load, fields={"v": v}, values={**vals, "dT": 100.0}, output_dtype=wp.vec2)
print("K", K.shape, "nnz blocks", K.nnz, "| f norm", float(np.linalg.norm(f.numpy())))
