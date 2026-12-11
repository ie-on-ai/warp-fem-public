"""Profile warp CG on CPU: matvec vs dot-product cost, 3417-node Q2 strip (4+4 rows x 100 columns)."""
import sys, time
_REPO = __import__("pathlib").Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "scripts"))
import numpy as np, warp as wp, warp.fem as fem, warp.sparse as wps
from warp.optim.linear import preconditioner
import bilayer_timoshenko as bt
wp.config.quiet = True
wp.init()
geo = bt.build_geometry(100, 4, 4, 0.5, 0.3, 20.0)
space = fem.make_polynomial_space(geo, degree=2, dtype=wp.vec2d)
dom = fem.Cells(geometry=geo)
u, v = fem.make_trial(space=space, domain=dom), fem.make_test(space=space, domain=dom)
vals = dict(y_int=wp.float64(0.5), p_lo=wp.vec3d(130e3, .28, 2.6e-6), p_hi=wp.vec3d(20e3, .3, 1e-5), model=0)
K = fem.integrate(bt.stiffness_form, fields={"u": u, "v": v}, values=vals)
x = wp.zeros(K.nrow, dtype=wp.vec2d); y = wp.zeros_like(x)
print("nrow", K.nrow, "nnz blocks", K.nnz_sync())
wps.bsr_mv(K, x, y); wp.synchronize()
t0 = time.perf_counter()
for _ in range(100): wps.bsr_mv(K, x, y)
wp.synchronize(); print(f"bsr_mv: {(time.perf_counter()-t0)/100*1e3:.2f} ms")
M = preconditioner(K, "diag")
from warp._src.utils import array_inner
array_inner(x, y); wp.synchronize()
t0 = time.perf_counter()
for _ in range(100): array_inner(x, y)
wp.synchronize(); print(f"array_inner: {(time.perf_counter()-t0)/100*1e3:.2f} ms")
Ks = bt.bsr_to_scipy(K); xs = np.ones(Ks.shape[0])
t0 = time.perf_counter()
for _ in range(100): Ks @ xs
print(f"scipy csr matvec: {(time.perf_counter()-t0)/100*1e3:.3f} ms")
from warp.optim.linear import cg
b = wp.array(np.random.default_rng(0).standard_normal((K.nrow, 2)), dtype=wp.vec2d)
for ce in (0, 10, 100):
    x = wp.zeros_like(b)
    cg(A=K, b=b, x=x, maxiter=10, tol=0.0, check_every=ce, M=M); wp.synchronize()
    x = wp.zeros_like(b)
    t0 = time.perf_counter()
    r = cg(A=K, b=b, x=x, maxiter=400, tol=0.0, check_every=ce, M=M); wp.synchronize()
    print(f"cg check_every={ce}: {(time.perf_counter()-t0)/400*1e3:.2f} ms/iter, ret iters {r[0] if not hasattr(r[0],'numpy') else r[0].numpy()}")
import cProfile, pstats
x = wp.zeros_like(b)
pr = cProfile.Profile(); pr.enable()
cg(A=K, b=b, x=x, maxiter=200, tol=0.0, check_every=100, M=M); wp.synchronize()
pr.disable(); pstats.Stats(pr).sort_stats("cumulative").print_stats(14)
