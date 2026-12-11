"""Check: the backward of a linear-form fem.integrate gives the gradient with respect to the dof values of
the discrete fields used inside the integrand (here: rhs = K ub - K u, so ub.grad = K^T lam and u.grad = -K^T lam).
Coarse package mesh, random fields and moduli. Usage: python scripts/check_field_grad.py"""
# does the backward of a linear-form fem.integrate give gradients w.r.t. a discrete field's dof values?
import sys
_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "scripts"))
import numpy as np, warp as wp, warp.fem as fem
import cheng_warp as cw
cw.init_warp()
m = cw.build_package(cw.TV["TV1"], n=2, mode="compat")
st = cw.Staged(m)
nc = st.ncell
rng = np.random.default_rng(0)
cE = wp.array(rng.uniform(1e3, 2e3, (nc, 2)), dtype=wp.float64)
cnu = st.cnu
ub = fem.make_discrete_field(space=st.space)
ub.dof_values.assign(wp.array(rng.normal(size=(st.nn, 3)), dtype=wp.vec3d))
ub.dof_values.requires_grad = True
u = fem.make_discrete_field(space=st.space)
u.dof_values.assign(wp.array(rng.normal(size=(st.nn, 3)), dtype=wp.vec3d)); u.dof_values.requires_grad = True
cb = wp.array(np.ones((nc, 2), np.int32), dtype=int)
zeros = wp.zeros((nc, 2), dtype=wp.float64)
rhs = wp.zeros(st.nn, dtype=wp.vec3d, requires_grad=True)
tape = wp.Tape()
with tape:
    fem.integrate(cw.r_form, quadrature=st.quad, fields={"u": u, "ub1": ub, "ub2": st.zero_field, "v": st.test},
                  values=dict(cEk=cE, cEf=cE, cnu=cnu, ceps=zeros, cb=cb), output=rhs)
lam = rng.normal(size=(st.nn, 3))
rhs.grad.assign(wp.array(lam, dtype=wp.vec3d))
tape.backward()
g = ub.dof_values.grad.numpy().reshape(-1)
K = fem.integrate(cw.k_form, quadrature=st.quad, fields={"u": st.trial, "v": st.test}, values=dict(cEk=cE, cnu=cnu))
Ks = cw.bsr_to_scipy(K)
ref = Ks.T @ lam.reshape(-1)
print("|grad|     :", np.abs(g).max(), " |K^T lam|:", np.abs(ref).max())
print("rel err    :", np.abs(g - ref).max() / np.abs(ref).max())
gu = u.dof_values.grad.numpy().reshape(-1)
print("u grad rel err vs -K^T lam:", np.abs(gu + ref).max() / np.abs(ref).max())
