"""Geometrically nonlinear (von Karman) laminated-plate model of the Hu et al. 2026 RDL-first panel.

Paper: C.-P. Hu, M.-H. Shih, C.-C. Hung, S.-J. Hwang, Sci. Rep. 16:27324 (2026), doi:10.1038/s41598-026-47275-2
(CC BY 4.0). Public paper only; no company data. Layers, properties, regions, coverage and stress-free
temperatures are those of protocol model P (scripts/hu_foplp.py, results/04-protocol.md), imported, not copied.

Model (numpy/scipy, own Newton solver; warp.fem has no C1 element, which a Kirchhoff plate needs):
- Classical lamination theory. Reference plane z = 0 at the bottom of the glass (so w is the bottom
  deflection, as in results/04). Generalised strain e = (eps0_xx, eps0_yy, gamma0_xy, kxx, kyy, kxy) with
  von Karman kinematics eps0 = sym grad u + 1/2 grad w (x) grad w, k = (-w_xx, -w_yy, -2 w_xy).
  Each layer: plane-stress Q of its material, times the Voigt fraction of its part (Cu f, fill 1 - f
  inside the Fig. 5 regions; fill only outside). Per birth group g: C_g = [[A B][B D]] and the thermal
  resultant per kelvin Theta_g = [Q alpha t; Q alpha I1] (m = (1, 1, 0)).
- Element birth on the deformed shape (as model P): group g is stress-free in the configuration of its
  birth stage, s = sum_g [C_g (e - e_g) - Theta_g (T - T_g)], e_g the von Karman strain at the birth
  stage. The glass is stress-free flat at 25 C (e_g = 0). Unborn groups are absent (zero stiffness).
- Bogner-Fox-Schmit (bicubic Hermite, C1) rectangles for u, v and w (12 dofs per node: f, f_x, f_y,
  f_xy), 4 x 4 Gauss points, mesh lines on the Fig. 5 region edges. Newton with the consistent tangent
  (material + geometric stiffness), load stepping in temperature, stability by the inertia of the
  tangent (number of negative pivots of a symmetric LDL^T, SuperLU with diagonal pivots) and by the
  lowest eigenvalue of K phi = lambda M phi (M: L2 mass of u, v, w).
- Gravity (Table 3 densities) as a uniform load; supports: unilateral flat-plate contact (penalty,
  Winkler at the Gauss points) or point supports (bilateral, on nodal w).
Units: mm, N, MPa, degC.
"""
from __future__ import annotations

import time

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

import hu_foplp as hu

G_MM = 9810.0                       # mm/s^2
RHO = dict(cu=8.92, diel=1.39, rel=0.9, wal=3.2, glass=2.4,  # g/cm^3, Table 3
           eq=(3.2 * 0.91 + 0.9 * 1.56) / 2.47, rm1=3.694, rm2=2.543, rm3=2.184)
GCM3 = 1e-9                         # g/cm^3 -> t/mm^3

# ------------------------------------------------------------------ 1-D cubic Hermite on [0, 1]


def herm(xi, h):
    """values, d/dx, d2/dx2 of [value@0, slope@0, value@1, slope@1] at xi (array), element length h."""
    x, h = np.broadcast_arrays(np.asarray(xi, float), np.asarray(h, float))
    v = np.stack([1 - 3 * x**2 + 2 * x**3, h * (x - 2 * x**2 + x**3), 3 * x**2 - 2 * x**3, h * (-x**2 + x**3)], -1)
    d = np.stack([(-6 * x + 6 * x**2) / h, 1 - 4 * x + 3 * x**2, (6 * x - 6 * x**2) / h, -2 * x + 3 * x**2], -1)
    dd = np.stack([(-6 + 12 * x) / h**2, (-4 + 6 * x) / h, (6 - 12 * x) / h**2, (-2 + 6 * x) / h], -1)
    return v, d, dd


# local node a (x) b (y) in [(0,0),(1,0),(0,1),(1,1)], dof k: val, dx, dy, dxy -> 1-D indices
LOCAL = []
for (a, b) in ((0, 0), (1, 0), (0, 1), (1, 1)):
    for k in range(4):
        ix = 2 * a + (1 if k in (1, 3) else 0)
        iy = 2 * b + (1 if k in (2, 3) else 0)
        LOCAL.append((ix, iy))
LOCAL = np.array(LOCAL)


def graded(breaks, h):
    pts = [np.array([breaks[0]])]
    for a, b in zip(breaks[:-1], breaks[1:]):
        m = max(1, int(round((b - a) / h)))
        pts.append(np.linspace(a, b, m + 1)[1:])
    return np.concatenate(pts)


# ------------------------------------------------------------------ laminate data from scenario P


def laminate(sc, theta=None, alpha_scale=1.0, nu_override=None):
    """Per group and per element type (0 outside the Cu regions, 1 inside): C_g (6x6), Theta_g (6),
    areal mass (t/mm^2). Uses the layout, parts, coverage and materials of hu_foplp's scenario."""
    th = sc.theta if theta is None else theta
    groups = sc.groups
    zb = np.concatenate([[0.0], np.cumsum([t for _, t in hu.SLABS])])
    C = np.zeros((len(groups), 2, 6, 6))
    TH = np.zeros((len(groups), 2, 6))
    MS = np.zeros((len(groups), 2))
    m3 = np.array([1.0, 1.0, 0.0])
    for si, (sname, _) in enumerate(hu.SLABS):
        z0, z1 = zb[si], zb[si + 1]
        t, I1, I2 = z1 - z0, (z1**2 - z0**2) / 2, (z1**3 - z0**3) / 3
        for typ, lst in ((1, sc.layout[sname][0]), (0, sc.layout[sname][1])):
            for (p, fc) in lst:
                g, m = sc.parts[p]
                gi = groups.index(g)
                a_name, e_name, nu = hu.MATS[m]
                if nu_override is not None or sc.nu_override is not None:
                    nu = nu_override if nu_override is not None else sc.nu_override
                E = th[hu.PI[e_name]] * 1000.0
                al = th[hu.PI[a_name]] * 1e-6 * alpha_scale
                cov = th[hu.PI["cov"]]
                fac = 1.0 if fc == 0 else (cov * hu.COVF[fc] if fc <= 3 else 1.0 - cov * hu.COVF[fc - 3])
                Q = E * fac / (1 - nu**2) * np.array([[1, nu, 0], [nu, 1, 0], [0, 0, (1 - nu) / 2]])
                C[gi, typ, :3, :3] += Q * t
                C[gi, typ, :3, 3:] += Q * I1
                C[gi, typ, 3:, :3] += Q * I1
                C[gi, typ, 3:, 3:] += Q * I2
                TH[gi, typ, :3] += Q @ m3 * al * t
                TH[gi, typ, 3:] += Q @ m3 * al * I1
                MS[gi, typ] += RHO[m] * GCM3 * fac * t
    return groups, C, TH, MS


# ------------------------------------------------------------------ plate model


class Plate:
    def __init__(self, h=10.0, full=True, ngauss=4, square=None, xb=None, yb=None):
        """full: whole panel x in [-300, 300], y in [-350, 350]; else quarter x, y >= 0 with symmetry.
        square: (Lhalf_x, Lhalf_y) plain rectangle without region lines (verification cases)."""
        if square is None:
            xbq, ybq = list(hu.XB), list(hu.YB)
        else:
            xbq, ybq = [0.0, square[0]], [0.0, square[1]]
        if xb is not None:
            xbq, ybq = xb, yb
        xq, yq = graded(xbq, h), graded(ybq, h)
        self.full = full
        self.xs = np.concatenate([-xq[:0:-1], xq]) if full else xq
        self.ys = np.concatenate([-yq[:0:-1], yq]) if full else yq
        xs, ys = self.xs, self.ys
        nx, ny = len(xs) - 1, len(ys) - 1
        self.nx, self.ny = nx, ny
        self.nn = (nx + 1) * (ny + 1)
        self.ndof = 12 * self.nn
        self.nid = lambda i, j: i * (ny + 1) + j
        IX, IY = np.meshgrid(np.arange(nx), np.arange(ny), indexing="ij")
        IX, IY = IX.ravel(), IY.ravel()
        self.nel = nel = nx * ny
        hx, hy = np.diff(xs)[IX], np.diff(ys)[IY]
        self.hx, self.hy = hx, hy
        self.cx, self.cy = xs[IX] + hx / 2, ys[IY] + hy / 2
        incu = np.zeros(nel, bool)
        if square is None:
            ax, ay = np.abs(self.cx), np.abs(self.cy)
            for (x0, x1), (y0, y1) in hu.REGIONS:
                incu |= (ax > x0) & (ax < x1) & (ay > y0) & (ay < y1)
        self.typ = incu.astype(int)
        # element dofs (48): u-block 16, v-block 16, w-block 16
        nodes = np.stack([self.nid(IX + a, IY + b) for (a, b) in ((0, 0), (1, 0), (0, 1), (1, 1))], 1)  # (nel, 4)
        ed = np.zeros((nel, 48), np.int64)
        for f in range(3):
            for ln in range(4):
                for k in range(4):
                    ed[:, 16 * f + 4 * ln + k] = 12 * nodes[:, ln] + 4 * f + k
        self.edofs = ed
        # Gauss points
        gp, gw = np.polynomial.legendre.leggauss(ngauss)
        gp, gw = (gp + 1) / 2, gw / 2
        GX, GY = np.meshgrid(gp, gp, indexing="ij")
        WX = np.outer(gw, gw).ravel()
        gx, gy = GX.ravel(), GY.ravel()
        self.ngp = ng = gx.size
        self.wdet = WX[None, :] * (hx * hy)[:, None]                       # (nel, ng)
        self.gpx = xs[IX][:, None] + gx[None, :] * hx[:, None]
        self.gpy = ys[IY][:, None] + gy[None, :] * hy[:, None]
        # basis (nel, ng, 16) for val, x, y, xx, yy, xy
        vx, dx, ddx = herm(gx[None, :], hx[:, None])     # (nel, ng, 4)
        vy, dy, ddy = herm(gy[None, :], hy[:, None])
        ix, iy = LOCAL[:, 0], LOCAL[:, 1]
        self.N = vx[:, :, ix] * vy[:, :, iy]
        self.Nx = dx[:, :, ix] * vy[:, :, iy]
        self.Ny = vx[:, :, ix] * dy[:, :, iy]
        self.Nxx = ddx[:, :, ix] * vy[:, :, iy]
        self.Nyy = vx[:, :, ix] * ddy[:, :, iy]
        self.Nxy = dx[:, :, ix] * dy[:, :, iy]
        # sparse pattern and scatter map
        rows = np.repeat(ed, 48, axis=1).ravel()
        cols = np.tile(ed, (1, 48)).ravel()
        keys = rows * self.ndof + cols
        uk, inv = np.unique(keys, return_inverse=True)
        self.nnz = uk.size
        self.scatter = inv
        self.K_indices = (uk % self.ndof).astype(np.int32)
        r = uk // self.ndof
        self.K_indptr = np.concatenate([[0], np.cumsum(np.bincount(r, minlength=self.ndof))]).astype(np.int64)
        self.K_rows = r
        # mass matrix (u, v, w each with the L2 Hermite mass) for eigenvalues
        Me = np.einsum("eg,ega,egb->eab", self.wdet, self.N, self.N)
        Mfull = np.zeros((nel, 48, 48))
        for f in range(3):
            Mfull[:, 16 * f:16 * f + 16, 16 * f:16 * f + 16] = Me
        self.M = self._assemble_matrix(Mfull)
        self.fixed = np.zeros(0, np.int64)
        self.meta = dict(h=h, full=full, nx=nx, ny=ny, nel=nel, ndof=self.ndof, ngauss=ngauss,
                         xs_max_cell=float(max(np.diff(xs).max(), np.diff(ys).max())))

    # -------------------------------------------------------------- helpers
    def dof(self, x, y, field, k=0):
        i = int(np.argmin(np.abs(self.xs - x)))
        j = int(np.argmin(np.abs(self.ys - y)))
        assert abs(self.xs[i] - x) < 1e-9 and abs(self.ys[j] - y) < 1e-9, (x, y)
        return 12 * self.nid(i, j) + 4 * field + k

    def node_values(self, q, field, k=0):
        return q[4 * field + k::12].reshape(self.nx + 1, self.ny + 1)

    def _assemble_matrix(self, Ke):
        data = np.bincount(self.scatter, weights=Ke.reshape(-1), minlength=self.nnz)
        return sp.csr_matrix((data, self.K_indices, self.K_indptr), shape=(self.ndof, self.ndof))

    def set_fixed(self, fixed):
        self.fixed = np.unique(np.asarray(fixed, np.int64))
        isf = np.zeros(self.ndof, bool)
        isf[self.fixed] = True
        self.isfixed = isf
        self.fix_mask = isf[self.K_rows] | isf[self.K_indices]
        self.fix_diag = isf[self.K_rows] & (self.K_rows == self.K_indices)

    def apply_bc(self, K):
        K.data[self.fix_mask] = 0.0
        K.data[self.fix_diag] = 1.0
        return K

    def bc_free_centre(self):
        """full panel, free: w, w_x, w_y, u, v, u_y at the centre (rigid modes)."""
        return [self.dof(0, 0, 2, 0), self.dof(0, 0, 2, 1), self.dof(0, 0, 2, 2),
                self.dof(0, 0, 0, 0), self.dof(0, 0, 1, 0), self.dof(0, 0, 0, 2)]

    def bc_symmetry(self, fix_centre_w=True):
        """quarter: x = 0 (u odd, v, w even), y = 0 (v odd, u, w even)."""
        fx, fy = [], []
        for j in range(self.ny + 1):
            n = self.nid(0, j)
            fx += [12 * n + 0, 12 * n + 2, 12 * n + 4 + 1, 12 * n + 4 + 3, 12 * n + 8 + 1, 12 * n + 8 + 3]
        for i in range(self.nx + 1):
            n = self.nid(i, 0)
            fy += [12 * n + 4 + 0, 12 * n + 4 + 1, 12 * n + 0 + 2, 12 * n + 0 + 3, 12 * n + 8 + 2, 12 * n + 8 + 3]
        out = fx + fy
        if fix_centre_w:
            out.append(self.dof(0, 0, 2, 0))
        return out

    def hermite_field(self, f, fx, fy, fxy):
        """nodal Hermite dofs of a smooth function given its value and derivatives (callables of x, y)."""
        X, Y = np.meshgrid(self.xs, self.ys, indexing="ij")
        X, Y = X.ravel(), Y.ravel()
        q = np.zeros(self.ndof)
        q[8::12], q[9::12], q[10::12], q[11::12] = f(X, Y), fx(X, Y), fy(X, Y), fxy(X, Y)
        return q

    # -------------------------------------------------------------- kinematics
    def strains(self, q, w0=None, linear=False):
        qe = q[self.edofs]
        ue, ve, we = qe[:, :16], qe[:, 16:32], qe[:, 32:]
        d = {}
        for nm, Nm in (("x", self.Nx), ("y", self.Ny)):
            d["u" + nm] = np.einsum("egk,ek->eg", Nm, ue)
            d["v" + nm] = np.einsum("egk,ek->eg", Nm, ve)
            d["w" + nm] = np.einsum("egk,ek->eg", Nm, we)
        for nm, Nm in (("xx", self.Nxx), ("yy", self.Nyy), ("xy", self.Nxy)):
            d["w" + nm] = np.einsum("egk,ek->eg", Nm, we)
        d["w"] = np.einsum("egk,ek->eg", self.N, we)
        if w0 is not None:
            w0e = w0[self.edofs][:, 32:]
            z = {nm: np.einsum("egk,ek->eg", Nm, w0e) for nm, Nm in
                 (("x", self.Nx), ("y", self.Ny), ("xx", self.Nxx), ("yy", self.Nyy), ("xy", self.Nxy))}
        else:
            z = {nm: 0.0 for nm in ("x", "y", "xx", "yy", "xy")}
        e = np.empty((self.nel, self.ngp, 6))
        nl = 0.0 if linear else 1.0
        e[..., 0] = d["ux"] + nl * 0.5 * (d["wx"]**2 - z["x"]**2)
        e[..., 1] = d["vy"] + nl * 0.5 * (d["wy"]**2 - z["y"]**2)
        e[..., 2] = d["uy"] + d["vx"] + nl * (d["wx"] * d["wy"] - z["x"] * z["y"])
        e[..., 3] = -(d["wxx"] - z["xx"])
        e[..., 4] = -(d["wyy"] - z["yy"])
        e[..., 5] = -2 * (d["wxy"] - z["xy"])
        return e, d

    def Bmat(self, d, linear=False):
        ne, ng = self.nel, self.ngp
        B = np.zeros((ne, ng, 6, 48))
        Nx, Ny = self.Nx, self.Ny
        B[:, :, 0, :16] = Nx
        B[:, :, 1, 16:32] = Ny
        B[:, :, 2, :16] = Ny
        B[:, :, 2, 16:32] = Nx
        if not linear:
            wx, wy = d["wx"][..., None], d["wy"][..., None]
            B[:, :, 0, 32:] = wx * Nx
            B[:, :, 1, 32:] = wy * Ny
            B[:, :, 2, 32:] = wx * Ny + wy * Nx
        B[:, :, 3, 32:] = -self.Nxx
        B[:, :, 4, 32:] = -self.Nyy
        B[:, :, 5, 32:] = -2 * self.Nxy
        return B


class Model:
    """Staged loading of scenario P on a Plate: material state per stage, Newton, stepping, gravity/contact."""

    def __init__(self, plate: Plate, sc=None, linear=False, alpha_scale=1.0, nu_override=None, w0=None,
                 single_film=None, verbose=True):
        self.p = plate
        self.sc = sc if sc is not None else hu.scenario_process("P")
        self.linear = linear
        self.alpha_scale = alpha_scale
        self.w0 = w0
        self.verbose = verbose
        if single_film is None:
            self.groups, self.Cg, self.THg, self.MSg = laminate(self.sc, alpha_scale=alpha_scale, nu_override=nu_override)
        else:
            self.groups, self.Cg, self.THg, self.MSg = single_film
        G = len(self.groups)
        self.active = np.zeros(G, bool)
        self.active[self.groups.index("glass")] = True
        self.eb = np.zeros((G, plate.nel, plate.ngp, 6))   # birth strains
        self.Tb = np.full(G, hu.T_ROOM)
        self.gravity = 0.0          # multiplier of g; sign: + = toward -z (table below the glass)
        self.gsign = 1.0
        self.contact = None         # dict(k=..., z=..., side=+1 table below / -1 table above)
        self.Pext = None            # extra nodal force vector
        self.stats = dict(assemble=0.0, factor=0.0, newton_its=0, solves=0)

    # -------------------------------------------------------------- per-state material
    def mat(self, T):
        p = self.p
        Ce = np.zeros((p.nel, 6, 6))
        s0 = np.zeros((p.nel, p.ngp, 6))
        q = np.zeros(p.nel)
        for gi in np.flatnonzero(self.active):
            Cg = self.Cg[gi][p.typ]                      # (nel, 6, 6)
            Ce += Cg
            s0 += np.einsum("eij,egj->egi", Cg, self.eb[gi]) + self.THg[gi][p.typ][:, None, :] * (T - self.Tb[gi])
            q += self.MSg[gi][p.typ] * G_MM
        return Ce, s0, q

    def birth(self, groups, q, T):
        e, _ = self.p.strains(q, self.w0, self.linear)
        for g in groups:
            gi = self.groups.index(g)
            self.eb[gi] = e
            self.Tb[gi] = T
            self.active[gi] = True

    # -------------------------------------------------------------- residual, tangent, energy
    def assemble(self, q, T, want_K=True):
        p = self.p
        t0 = time.perf_counter()
        Ce, s0, qa = self.mat(T)
        e, d = p.strains(q, self.w0, self.linear)
        s = np.einsum("eij,egj->egi", Ce, e) - s0
        B = p.Bmat(d, self.linear)
        Bw = B * p.wdet[..., None, None]
        re = np.einsum("egia,egi->ea", Bw, s)
        energy = float(np.sum(p.wdet * (0.5 * np.einsum("egi,eij,egj->eg", e, Ce, e) - np.einsum("egi,egi->eg", e, s0))))
        # gravity: potential + gsign * gravity * q * w
        if self.gravity != 0.0:
            fg = self.gsign * self.gravity * qa[:, None] * p.wdet       # (nel, ng)
            re[:, 32:] += np.einsum("eg,egk->ek", fg, p.N)
            energy += float(np.sum(fg * d["w"]))
        if self.contact is not None:
            c = self.contact
            gap = c["side"] * (d["w"] - c["z"])                          # > 0 separated
            pen = np.minimum(gap, 0.0)
            act = gap < 0
            fc = c["k"] * pen * c["side"] * p.wdet
            re[:, 32:] += np.einsum("eg,egk->ek", fc, p.N)
            energy += float(np.sum(0.5 * c["k"] * pen**2 * p.wdet))
            self.contact_area = float(np.sum(p.wdet * act))
        r = np.bincount(p.edofs.ravel(), weights=re.ravel(), minlength=p.ndof)
        if self.Pext is not None:
            r -= self.Pext
            energy -= float(self.Pext @ q)
        K = None
        if want_K:
            CB = np.einsum("eij,egjb->egib", Ce, B)
            Ke = np.matmul(Bw.reshape(p.nel, -1, 48).transpose(0, 2, 1), CB.reshape(p.nel, -1, 48))
            if not self.linear:
                Gx = np.stack([p.Nx, p.Ny], 2) * np.sqrt(p.wdet)[..., None, None]     # (nel, ng, 2, 16)
                S = np.empty((p.nel, p.ngp, 2, 2))
                S[..., 0, 0], S[..., 1, 1] = s[..., 0], s[..., 1]
                S[..., 0, 1] = S[..., 1, 0] = s[..., 2]
                SG = np.einsum("egij,egjb->egib", S, Gx)
                Ke[:, 32:, 32:] += np.matmul(Gx.reshape(p.nel, -1, 16).transpose(0, 2, 1), SG.reshape(p.nel, -1, 16))
            if self.contact is not None:
                kc = self.contact["k"] * act * p.wdet
                Ke[:, 32:, 32:] += np.einsum("eg,ega,egb->eab", kc, p.N, p.N)
            K = p._assemble_matrix(Ke)
        self.stats["assemble"] += time.perf_counter() - t0
        return r, K, energy, s

    # -------------------------------------------------------------- linear algebra
    def factor(self, K):
        t0 = time.perf_counter()
        Kb = self.p.apply_bc(K.copy())
        lu = spla.splu(Kb.tocsc(), permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.0,
                       options=dict(SymmetricMode=True))
        self.stats["factor"] += time.perf_counter() - t0
        return lu, Kb

    @staticmethod
    def inertia(lu):
        """number of negative pivots; valid as the inertia when rows and columns were permuted alike."""
        same = bool(np.array_equal(lu.perm_r, lu.perm_c))
        return int(np.sum(lu.U.diagonal() < 0)), same

    def lowest_eig(self, K, k=3, sigma=None):
        Kb = self.p.apply_bc(K.copy())
        M = self.p.M.copy()
        M.data[self.p.fix_mask] = 0.0
        M.data[self.p.fix_diag] = 1e-12            # constrained dofs: eigenvalue 1e12, out of the way
        if sigma is None:
            sigma = -1e-9
        vals, vecs = spla.eigsh(Kb.tocsc(), k=k, M=M.tocsc(), sigma=sigma, which="LM")
        o = np.argsort(vals)
        return vals[o], vecs[:, o]

    # -------------------------------------------------------------- Newton at fixed T
    def newton(self, q, T, tol=1e-9, maxit=30, lu0=None):
        p = self.p
        q = q.copy()
        rn0 = None
        for it in range(maxit):
            r, K, en, s = self.assemble(q, T)
            r[p.fixed] = 0.0
            rn = np.linalg.norm(r)
            if rn0 is None:
                ref = self.ref_norm(T)
                rn0 = max(rn, 1e-30)
            lu, Kb = self.factor(K)
            dq = -lu.solve(r)
            dq[p.fixed] = 0.0
            self.stats["solves"] += 1
            # backtracking on the residual norm (rarely active)
            lam = 1.0
            if it > 0:
                for _ in range(6):
                    rt, _, _, _ = self.assemble(q + lam * dq, T, want_K=False)
                    rt[p.fixed] = 0.0
                    if np.linalg.norm(rt) < max(rn, 1e-14 * ref) * 1.2 or lam < 0.05:
                        break
                    lam *= 0.5
            q += lam * dq
            self.stats["newton_its"] += 1
            wscale = max(np.abs(q[8::12]).max(), 1e-3)
            if rn < tol * ref and np.abs(dq[8::12]).max() < 1e-9 * wscale:
                return q, it + 1, True, (lu, K)
            if not np.all(np.isfinite(q)) or (it > 4 and rn > 1e3 * rn0):
                return q, it + 1, False, None
        r, K, en, s = self.assemble(q, T)
        r[p.fixed] = 0.0
        ok = np.linalg.norm(r) < 1e2 * tol * self.ref_norm(T)
        return q, maxit, ok, None

    def ref_norm(self, T):
        """norm of the thermal + gravity load vector on the flat panel (scale for the residual test)."""
        key = round(T, 6), tuple(self.active), self.gravity
        if getattr(self, "_refk", None) != key:
            p = self.p
            Ce, s0, qa = self.mat(T)
            q0 = np.zeros(p.ndof)
            e, d = p.strains(q0, self.w0, self.linear)
            B = p.Bmat(d, self.linear) * p.wdet[..., None, None]
            re = np.einsum("egia,egi->ea", B, s0)
            r = np.bincount(p.edofs.ravel(), weights=re.ravel(), minlength=p.ndof)
            if self.gravity != 0.0:
                fg = self.gravity * qa[:, None] * p.wdet
                rg = np.bincount(p.edofs[:, 32:].ravel(), weights=np.einsum("eg,egk->ek", fg, p.N).ravel(), minlength=p.ndof)
                r = np.abs(r) + np.abs(rg)
            r[p.fixed] = 0.0
            self._refk, self._ref = key, max(np.linalg.norm(r), 1e-12)
        return self._ref

    # -------------------------------------------------------------- outputs
    def measures(self, q):
        """L, S, D (um) as results/04: w at edge midpoints / corners minus w at the centre, bottom surface.
        Full panel: mean over the 2 (L, S) or 4 (D) points, with their spread. Central curvatures 1/m,
        K1 = w_xx, K2 = w_yy, K12 = w_xy at the centre (positive K: bending with the corners up, like D > 0)."""
        p = self.p
        W = p.node_values(q, 2, 0)
        X, Y = p.xs[-1], p.ys[-1]

        def w(x, y):
            return q[p.dof(x, y, 2, 0)]
        wc = w(0, 0)
        if p.full:
            Ls = [w(X, 0) - wc, w(-X, 0) - wc]
            Ss = [w(0, Y) - wc, w(0, -Y) - wc]
            Ds = [w(X, Y) - wc, w(-X, Y) - wc, w(X, -Y) - wc, w(-X, -Y) - wc]
        else:
            Ls, Ss, Ds = [w(X, 0) - wc], [w(0, Y) - wc], [w(X, Y) - wc]
        e, d = p.strains(q, self.w0, self.linear)
        # curvature at the centre: average of -w_xx, -w_yy at the Gauss points nearest the centre
        r2 = p.gpx**2 + p.gpy**2
        i = np.unravel_index(np.argsort(r2, axis=None)[:4], r2.shape)
        out = dict(L=1e3 * float(np.mean(Ls)), S=1e3 * float(np.mean(Ss)), D=1e3 * float(np.mean(Ds)),
                   L_all=[1e3 * v for v in Ls], S_all=[1e3 * v for v in Ss], D_all=[1e3 * v for v in Ds],
                   K1=1e3 * float(np.mean(d["wxx"][i])), K2=1e3 * float(np.mean(d["wyy"][i])),
                   K12=1e3 * float(np.mean(d["wxy"][i])),
                   wmin=1e3 * float(W.min()), wmax=1e3 * float(W.max()),
                   maxabs=1e3 * float(np.abs(W - wc).max()), wc=1e3 * float(wc))
        out["w_over_h"] = out["maxabs"] / 1e3 / hu.T_TOTAL
        # least-squares quadratic over the central region |x| <= 150, |y| <= 175 (as the 04 kappa fit):
        # w = c + (Kx x^2 + Ky y^2)/2 + Kxy x y (+ linear terms on the full panel); curvatures 1/m
        X, Y = np.meshgrid(p.xs, p.ys, indexing="ij")
        sel = (np.abs(X) <= 150 + 1e-9) & (np.abs(Y) <= 175 + 1e-9)
        x, y, z = X[sel], Y[sel], W[sel]
        A = np.stack([np.ones_like(x), x**2 / 2, y**2 / 2, x * y, x, y], 1)
        cf = np.linalg.lstsq(A, z, rcond=None)[0]
        out.update(Kx_fit=1e3 * cf[1], Ky_fit=1e3 * cf[2], Kxy_fit=1e3 * cf[3])
        return out


# ------------------------------------------------------------------ the staged temperature path of P


def segments(sc):
    """[(name, T_start, T_end, groups born at the end state)] from the scenario's stage list."""
    th = sc.theta
    Ts = [th[hu.PI[s["T"]]] if s["T"] else hu.T_ROOM for s in sc.stages]
    out = []
    for i in range(1, len(sc.stages)):
        out.append((sc.stages[i]["name"], Ts[i - 1], Ts[i]))
    born = {}
    for g, b in sc.birth.items():
        born.setdefault(b, []).append(g)
    return Ts, out, born


def run_path(model: Model, dT0=10.0, dTmax=25.0, dTmin=0.02, log=print, record=None, check_stab=True,
             eig_at_stages=True, save_states=True, stop_after=None, on_stage=None, switch=True,
             record_w=False, eig_every_step=False):
    """Follow scenario P from the g360 state through all stages with temperature stepping.
    switch: if a converged state has a negative pivot (unstable), perturb it along the eigenvector of the
    lowest eigenvalue (both signs), re-solve at the same temperature and keep the state with fewer
    negative pivots (then lower energy); every switch is logged.
    Returns dict: stages -> measures, path list, states (q at each stage end), switches."""
    p, sc = model.p, model.sc
    Ts, segs, born = segments(sc)
    th = sc.theta
    # g360: glass alone, free thermal expansion (analytic): u = a dT x, v = a dT y, w = 0
    T = Ts[0]
    ag = th[hu.PI["glass_cte"]] * 1e-6 * model.alpha_scale
    q = model.p.hermite_field(lambda x, y: 0 * x, lambda x, y: 0 * x, lambda x, y: 0 * x, lambda x, y: 0 * x)
    q[0::12] = (ag * (T - hu.T_ROOM) * np.repeat(p.xs, p.ny + 1))
    q[1::12] = ag * (T - hu.T_ROOM)        # u_x
    q[4::12] = (ag * (T - hu.T_ROOM) * np.tile(p.ys, p.nx + 1))
    q[6::12] = ag * (T - hu.T_ROOM)        # v_y
    if model.linear:
        q[8::12] = 0.0
    if model.w0 is not None:
        for k in range(8, 12):
            q[k::12] += model.w0[k::12]
    model.birth(born.get(sc.stages[0]["name"], []), q, T)
    stages, path, states = {}, [], {}
    stages[sc.stages[0]["name"]] = dict(T=T, **model.measures(q))
    states[sc.stages[0]["name"]] = q.copy()
    switches = []
    wpath = []
    q_prev, T_prev = None, None
    for (name, Ta, Tb) in segs:
        t_seg = time.perf_counter()
        sgn = np.sign(Tb - Ta)
        dT = dT0
        T = Ta
        nfail = 0
        while abs(Tb - T) > 1e-9:
            step = min(dT, abs(Tb - T))
            Tn = T + sgn * step
            # secant predictor within the segment
            if q_prev is not None and T_prev is not None and abs(T - T_prev) > 1e-12 and np.sign(T - T_prev) == sgn:
                qp = q + (q - q_prev) * (step / abs(T - T_prev))
            else:
                qp = q
            qn, its, ok, fac = model.newton(qp, Tn)
            if not ok and qp is not q:
                qn, its, ok, fac = model.newton(q, Tn)
            if not ok:
                nfail += 1
                dT = step / 2
                if dT < dTmin:
                    raise RuntimeError(f"no convergence at T = {Tn} in {name}")
                continue
            q_prev, T_prev = q, T
            q, T = qn, Tn
            meas = model.measures(q)
            rec = dict(seg=name, T=T, its=its, **{k: meas[k] for k in ("L", "S", "D", "K1", "K2", "K12", "maxabs")})
            if check_stab:
                r, K, en, s = model.assemble(q, T)
                lu, _ = model.factor(K)
                neg, same = model.inertia(lu)
                rec["neg"], rec["perm_sym"] = neg, same
                if eig_every_step:
                    try:
                        rec["lam_min"] = float(model.lowest_eig(K, k=1)[0][0])
                    except Exception:  # noqa: BLE001
                        rec["lam_min"] = None
                if switch and neg > 0:
                    vals, vecs = model.lowest_eig(K, k=1)
                    phi = vecs[:, 0]
                    amp = max(0.05 * meas["maxabs"] / 1e3, 0.05) / max(np.abs(phi[8::12]).max(), 1e-30)
                    best = None
                    for sg in (1.0, -1.0):
                        qt, its2, ok2, _ = model.newton(q + sg * amp * phi, T, maxit=80)
                        if ok2:
                            r2, K2, en2, _ = model.assemble(qt, T)
                            n2 = model.inertia(model.factor(K2)[0])[0]
                            if best is None or (n2, en2) < (best[1], best[2]):
                                best = (qt, n2, en2, sg)
                    msg = f"    unstable state at T = {T:.2f} ({name}): {neg} negative pivot(s), lambda_min {vals[0]:+.3e}"
                    if best is not None and best[1] < neg:
                        q = best[0]
                        q_prev = None
                        meas = model.measures(q)
                        rec.update({k: meas[k] for k in ("L", "S", "D", "K1", "K2", "K12", "maxabs")})
                        rec.update(neg=best[1], switched=True, energy_drop=float(en - best[2]))
                        msg += f" -> switched along {'+' if best[3] > 0 else '-'}phi: neg {best[1]}, D {meas['D']:+.1f} um, energy -{en - best[2]:.3e}"
                        switches.append(dict(seg=name, T=T, neg_before=neg, neg_after=best[1], D=meas["D"], L=meas["L"], S=meas["S"]))
                    else:
                        msg += " -> no stable neighbour found; kept (flagged)"
                        switches.append(dict(seg=name, T=T, neg_before=neg, neg_after=neg, failed=True))
                    log(msg)
                    dT = max(dT / 2, dTmin)
            path.append(rec)
            if record_w:
                wpath.append((name, T, p.node_values(q, 2, 0).copy()))
            if record is not None:
                record(rec)
            if its <= 3:
                dT = min(dT * 1.5, dTmax)
            elif its > 7:
                dT = max(dT / 2, dTmin)
        # births at the end state of this segment
        stage = dict(T=T, **model.measures(q))
        if eig_at_stages:
            r, K, en, s = model.assemble(q, T)
            try:
                vals, _ = model.lowest_eig(K, k=3)
                stage["eig"] = vals.tolist()
            except Exception as ex:  # noqa: BLE001
                stage["eig_error"] = str(ex)
            lu, _ = model.factor(K)
            stage["neg"] = model.inertia(lu)[0]
        stage["seg_time_s"] = time.perf_counter() - t_seg
        stages[name] = stage
        if save_states:
            states[name] = q.copy()
        log(f"  {name:7s} T={T:6.1f}  L {stage['L']:+10.1f}  S {stage['S']:+10.1f}  D {stage['D']:+10.1f} um  "
            f"K1 {stage['K1']:+.5f} K2 {stage['K2']:+.5f} 1/m  w/h {stage['w_over_h']:.2f}  neg {stage.get('neg')}  "
            f"eig {['%.3e' % v for v in stage.get('eig', [])]}  ({stage['seg_time_s']:.0f} s)")
        if on_stage is not None:
            on_stage(name, q, T)
        model.birth(born.get(name, []), q, T)
        if stop_after is not None and name == stop_after:
            break
    return dict(stages=stages, path=path, states=states, switches=switches, wpath=wpath)
