"""Geometrically nonlinear (von Karman) staged laminated-plate model of the Chen et al. 2022 FOWLP wafer.

Paper: C. Chen et al., Materials 15(5):1683 (2022), doi:10.3390/ma15051683, CC BY 4.0. Public paper only; no
company data. Stack, materials, package map, stress-free temperatures, thermal history and viscoelastic data
are those of protocol model P of results/05 (scripts/chen_fowlp.py), imported, not copied.

Reused from the Hu agent's verified plate code, imported and NOT edited (scripts/hu_nl_plate.py):
  Plate (Bogner-Fox-Schmit C1 rectangles, Gauss points, von Karman strains and B matrices, sparse
  assembly, boundary handling, Hermite fields), herm, G_MM.
Changed here (copied logic, adapted), and why:
  - Wafer(Plate): a circular domain R = 150 mm on the square grid [-R, R]^2 by cut-cell integration: each
    Gauss point is inside (r <= R) or outside; outside points carry 1e-6 of the EMC-rim stiffness and no
    load or mass (fictitious material); nodes of cells with no inside Gauss point are fixed. Gauss points
    are typed by the Fig. 7 package map (populated / EMC rim), so the homogenised mould laminate varies
    per Gauss point (05 used the area fraction per element).
  - Model: per-Gauss-point laminate (Hu's is per element and per Cu-region type); several materials per
    birth group with their own thermal strain (EMC CTE switches at Tg); grinding by removal; the staged
    event list of 05 (history_P); the viscoelastic recursive update of 05 carried into the plate
    (through-thickness resultants of the Prony history per Gauss point, below); three assumed supports
    (flat chuck, three pins, both with gravity); circular-wafer measures (W = max - min over the disc, as
    05; principal curvatures by a quadratic fit over r <= 75 mm).
Viscoelastic plate update: for a VE material m of group g (EMC in the mould, PI in the films) the in-plane
strain at height z is eps0 + z kappa, and the relaxation of 05 acts on the plane-stress tensor at constant
nu, so the Prony history stress of term i is linear in z within the material's layers; its resultant
H_i = [int q_i dz; int q_i z dz] (6 per term) obeys H_i <- exp(-dxi/tau_i) H_i + (E_i/E0) g_i C_m de~, with
C_m = [[A B][B D]] of that material's layers at E0 and e~ = e - e_birth - [eps_th m; 0]. Resultant of m:
S = r C_m e~ + S_hist, S_hist = sum_i exp(-dxi/tau_i) H_i - (r - E_inf/E0) C_m e~_n (05's recursion, integrated
through the thickness). Exact for the same assumptions as 05.
Coordinates: z = 0 the outer face of carrier 1 (w is its deflection, as 05); films and mould at z > 0.
Units: mm, N, MPa, degC, s, t (tonne) for mass.
"""
from __future__ import annotations

import copy
import math
import time

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

import chen_fowlp as cf
import hu_nl_plate as hnl
from hu_nl_plate import G_MM, herm

GROUPS = ["c1", "ox", "cu", "pi", "mlow", "mhigh"]
# Densities: NOT given in the paper. Typical handbook values, ASSUMED (g/cm^3): Si 2.33, Cu 8.96, SiO2 2.20,
# polyimide 1.42, silica-filled EMC 1.97, bump/underfill equivalent layers 1.70.
RHO = dict(si=2.33, cu=8.96, sio2=2.20, pi=1.42, emc=1.97, uf1=1.70, uf2=1.70, uf3=1.70, glass=2.50)
GCM3 = 1e-9
FICT = 1e-6
M6 = np.array([1.0, 1.0, 0.0, 0.0, 0.0, 0.0])


def qmat(E, nu):
    return E / (1 - nu**2) * np.array([[1, nu, 0], [nu, 1, 0], [0, 0, (1 - nu) / 2]])


def laminate(p: cf.Params, ve: bool, nu_override=None, rows=None):
    """Per (group, material): C (types 0 EMC rim, 1 populated, 2 outside part of a cut cell, 3 cell outside) 6x6 about z = 0, and areal
    mass. Plane-stress Q of each material (E0 for viscoelastic materials when ve), iso-strain fractions
    of 05 (comp_arrays with phi = 0 / 1)."""
    M = cf.materials(p)
    vm = cf.ve_materials(p, M) if ve else {}
    rows = rows if rows is not None else cf.build_stack(p)
    acc = {}
    for r in rows:
        for (z0, z1, kind, payload) in r.subs:
            t, I1, I2 = z1 - z0, (z1**2 - z0**2) / 2, (z1**3 - z0**3) / 3
            for typ in (0, 1):
                if kind == "film":
                    lst = list(payload)
                else:
                    mats, fr = cf.comp_arrays(payload, phi=np.array([float(typ)]))
                    lst = [(cf.MATS[mats[0, k]], fr[0, k], payload["group"]) for k in range(cf.KC)
                           if mats[0, k] >= 0 and fr[0, k] > 0]
                for (m, f, g) in lst:
                    E = vm[m].E0 if m in vm else M[m]["E"]
                    nu = M[m]["nu"] if nu_override is None else nu_override
                    Q = qmat(E, nu) * f
                    d = acc.setdefault((g, m), dict(g=g, m=m, C=np.zeros((4, 6, 6)), mass=np.zeros(4)))
                    d["C"][typ] += np.block([[Q * t, Q * I1], [Q * I1, Q * I2]])
                    d["mass"][typ] += RHO[m] * GCM3 * f * t
    out = []
    for d in acc.values():
        d["C"][2] = FICT * d["C"][0]      # outside part of a cut cell: fictitious, no load, no mass
        d["C"][3] = 0.0                   # cell entirely outside the wafer: nothing (its nodes are fixed)
        d["mass"][2:] = 0.0
        out.append(d)
    return out


# ------------------------------------------------------------------ geometry


class Wafer(hnl.Plate):
    def __init__(self, h=10.0, ngauss=6, R=cf.R_WAFER, r_inc=cf.R_INC, nrim=720):
        super().__init__(h=h, full=True, ngauss=ngauss, square=(R, R))
        self.R = R
        r = np.hypot(self.gpx, self.gpy)
        self.inside = r <= R
        i = np.floor(np.abs(self.gpx) / cf.PKG)
        j = np.floor(np.abs(self.gpy) / cf.PKG)
        pop = np.hypot(cf.PKG * (i + 1), cf.PKG * (j + 1)) <= r_inc
        self.gtype = np.where(self.inside, np.where(pop, 1, 0), 2).astype(np.int64)
        self.inmask = self.inside.astype(float)
        cell_in = self.inside.any(1)
        # cells with no inside Gauss point carry nothing (a fictitious material there would tie the free
        # rim nodes to the fixed outside nodes)
        self.gtype[~cell_in] = 3
        used = np.zeros(self.nn, bool)
        IX, IY = np.meshgrid(np.arange(self.nx), np.arange(self.ny), indexing="ij")
        IX, IY = IX.ravel(), IY.ravel()
        for (a, b) in ((0, 0), (1, 0), (0, 1), (1, 1)):
            used[self.nid(IX + a, IY + b)[cell_in]] = True
        dead = np.flatnonzero(~used)
        self.dead_dofs = (12 * dead[:, None] + np.arange(12)[None, :]).ravel()
        # mass for eigenvalues: inside points (+ 1e-6 outside), u, v, w
        wgt = self.wdet * np.where(self.inside, 1.0, np.where(cell_in[:, None], FICT, 0.0))
        Me = np.einsum("eg,ega,egb->eab", wgt, self.N, self.N)
        Mfull = np.zeros((self.nel, 48, 48))
        for f in range(3):
            Mfull[:, 16 * f:16 * f + 16, 16 * f:16 * f + 16] = Me
        self.M = self._assemble_matrix(Mfull)
        # rim samples (r = R) for the measures
        th = np.linspace(0, 2 * np.pi, nrim, endpoint=False)
        self.rim_xy = np.stack([R * np.cos(th), R * np.sin(th)], 1)
        self.rim_e, self.rim_N = self.point_basis(self.rim_xy)
        self.meta.update(R=R, ngauss=ngauss, cells_used=int(cell_in.sum()), dead_nodes=int(dead.size),
                         inside_gp=int(self.inside.sum()), free_dofs=int(self.ndof - self.dead_dofs.size))

    def point_basis(self, xy):
        """element index and the 16 w-basis values at arbitrary points (inside the square)."""
        xs, ys = self.xs, self.ys
        ix = np.clip(np.searchsorted(xs, xy[:, 0], side="right") - 1, 0, self.nx - 1)
        iy = np.clip(np.searchsorted(ys, xy[:, 1], side="right") - 1, 0, self.ny - 1)
        hx, hy = xs[ix + 1] - xs[ix], ys[iy + 1] - ys[iy]
        vx, _, _ = herm((xy[:, 0] - xs[ix]) / hx, hx)
        vy, _, _ = herm((xy[:, 1] - ys[iy]) / hy, hy)
        L = hnl.LOCAL
        N = vx[:, L[:, 0]] * vy[:, L[:, 1]]
        return ix * self.ny + iy, N

    def w_at(self, q, e_idx, N):
        return np.einsum("pk,pk->p", N, q[self.edofs[e_idx, 32:]])

    def imperfection(self, A):
        """stress-free initial shape breaking every symmetry, amplitude ~A at the rim."""
        R = self.R
        c = A / 5.0
        f = lambda x, y: c * ((x / R)**2 - (y / R)**2 + 2 * x * y / R**2 + (x / R)**3 + (y / R)**3)
        fx = lambda x, y: c * (2 * x / R**2 + 2 * y / R**2 + 3 * x**2 / R**3)
        fy = lambda x, y: c * (-2 * y / R**2 + 2 * x / R**2 + 3 * y**2 / R**3)
        fxy = lambda x, y: c * 2 / R**2 + 0 * x
        return self.hermite_field(f, fx, fy, fxy)

    def bc_free(self):
        return list(self.dead_dofs) + [self.dof(0, 0, 2, 0), self.dof(0, 0, 2, 1), self.dof(0, 0, 2, 2),
                                       self.dof(0, 0, 0, 0), self.dof(0, 0, 1, 0), self.dof(0, 0, 0, 2)]

    def bc_inplane(self):
        return list(self.dead_dofs) + [self.dof(0, 0, 0, 0), self.dof(0, 0, 1, 0), self.dof(0, 0, 0, 2)]


# ------------------------------------------------------------------ model


class Model:
    def __init__(self, wafer: Wafer, p: cf.Params, ve=False, linear=False, alpha_scale=1.0, w0=None,
                 nu_override=None, combos=None):
        self.p, self.P = wafer, p
        self.ve, self.linear, self.alpha_scale, self.w0 = ve, linear, alpha_scale, w0
        self.Mat = cf.materials(p)
        if nu_override is not None:
            for v in self.Mat.values():
                v["nu"] = nu_override
        self.vm = cf.ve_materials(p, self.Mat) if ve else {}
        self.combos = combos if combos is not None else laminate(p, ve, nu_override)
        G = len(GROUPS)
        self.active = np.zeros(G, bool)
        self.Tb = np.full(G, cf.T_ROOM)
        self.eb = np.zeros((G, wafer.nel, wafer.ngp, 6))
        self.T, self.t = cf.T_ROOM, 0.0
        self.r = {m: 1.0 for m in self.vm}
        self.hist = {}       # combo index -> dict(H, en)
        for k, cb in enumerate(self.combos):
            if cb["m"] in self.vm:
                self.hist[k] = dict(H=np.zeros((wafer.nel, wafer.ngp, len(self.vm[cb["m"]].Ei), 6)),
                                    en=np.zeros((wafer.nel, wafer.ngp, 6)))
        self.Shist = {k: np.zeros((wafer.nel, wafer.ngp, 6)) for k in self.hist}
        self.gravity, self.gsign = 0.0, 1.0
        self.contact = None   # dict(k, z, side)
        self.pins = None      # dict(k, e, N, z)
        self.reg = None       # weak springs on rigid modes (supports)
        self.stats = dict(assemble=0.0, factor=0.0, newton_its=0, solves=0)

    def gi(self, g):
        return GROUPS.index(g)

    def eth(self, m, Tb, T):
        return self.alpha_scale * cf.eps_th(m, self.Mat, T, Tb)

    # -------------------------------------------------------------- material state
    def mat(self, T):
        p = self.p
        Ce = np.zeros((p.nel, p.ngp, 6, 6))
        s0 = np.zeros((p.nel, p.ngp, 6))
        qa = np.zeros((p.nel, p.ngp))
        for k, cb in enumerate(self.combos):
            g = self.gi(cb["g"])
            if not self.active[g]:
                continue
            Cg = cb["C"][p.gtype]
            r = self.r.get(cb["m"], 1.0)
            th = self.eth(cb["m"], self.Tb[g], T) * p.inmask
            ld = self.eb[g] + th[..., None] * M6
            Ce += r * Cg
            s0 += r * np.einsum("egij,egj->egi", Cg, ld)
            if k in self.Shist:
                s0 -= self.Shist[k]
            qa += cb["mass"][p.gtype] * G_MM
        return Ce, s0, qa

    def mech_strain(self, k, e, T):
        cb = self.combos[k]
        g = self.gi(cb["g"])
        th = self.eth(cb["m"], self.Tb[g], T) * self.p.inmask
        return e - self.eb[g] - th[..., None] * M6

    def birth(self, groups, q, T):
        e, _ = self.p.strains(q, self.w0, self.linear)
        for g in groups:
            gi = self.gi(g)
            self.eb[gi] = e
            self.Tb[gi] = T
            self.active[gi] = True
            for k, cb in enumerate(self.combos):
                if cb["g"] == g and k in self.hist:
                    self.hist[k]["H"][:] = 0.0
                    self.hist[k]["en"][:] = 0.0

    def remove(self, groups):
        for g in groups:
            self.active[self.gi(g)] = False

    # -------------------------------------------------------------- viscoelastic step
    def ve_begin(self, t0, t1, T0, T1):
        coeffs = {}
        for m, vm in self.vm.items():
            dxi = vm.dxi(t0, t1, T0, T1)
            dec, g, r = vm.step_coeffs(dxi)
            coeffs[m] = (dec, g, r)
            self.r[m] = r
        for k, st in self.hist.items():
            cb = self.combos[k]
            vm = self.vm[cb["m"]]
            dec, g, r = coeffs[cb["m"]]
            Cg = cb["C"][self.p.gtype]
            self.Shist[k] = np.einsum("i,egic->egc", dec, st["H"]) - (r - vm.Einf / vm.E0) * np.einsum("egij,egj->egi", Cg, st["en"])
        self._coeffs = coeffs

    def ve_end(self, q, T):
        e, _ = self.p.strains(q, self.w0, self.linear)
        for k, st in self.hist.items():
            cb = self.combos[k]
            if not self.active[self.gi(cb["g"])]:
                continue
            vm = self.vm[cb["m"]]
            dec, g, r = self._coeffs[cb["m"]]
            en1 = self.mech_strain(k, e, T)
            Cg = cb["C"][self.p.gtype]
            dS = np.einsum("egij,egj->egi", Cg, en1 - st["en"])
            st["H"] = dec[None, None, :, None] * st["H"] + (vm.Ei / vm.E0 * g)[None, None, :, None] * dS[:, :, None, :]
            st["en"] = en1

    def ve_glassy(self):
        """instantaneous (dt = 0) response about the current state: r = 1, history as is."""
        self.ve_begin(self.t, self.t, self.T, self.T)

    # -------------------------------------------------------------- residual and tangent
    def assemble(self, q, T, want_K=True):
        p = self.p
        t0 = time.perf_counter()
        Ce, s0, qa = self.mat(T)
        e, d = p.strains(q, self.w0, self.linear)
        s = np.einsum("egij,egj->egi", Ce, e) - s0
        B = p.Bmat(d, self.linear)
        Bw = B * p.wdet[..., None, None]
        re = np.einsum("egia,egi->ea", Bw, s)
        energy = float(np.sum(p.wdet * (0.5 * np.einsum("egi,egij,egj->eg", e, Ce, e) - np.einsum("egi,egi->eg", e, s0))))
        if self.gravity != 0.0:
            fg = self.gsign * self.gravity * qa * p.wdet
            re[:, 32:] += np.einsum("eg,egk->ek", fg, p.N)
            energy += float(np.sum(fg * d["w"]))
        act = None
        if self.contact is not None:
            c = self.contact
            gap = c["side"] * (d["w"] - c["z"])
            act = (gap < 0) & p.inside
            pen = np.where(act, gap, 0.0)
            fc = c["k"] * pen * c["side"] * p.wdet
            re[:, 32:] += np.einsum("eg,egk->ek", fc, p.N)
            energy += float(np.sum(0.5 * c["k"] * pen**2 * p.wdet))
            self.contact_area = float(np.sum(p.wdet * act))
        if self.pins is not None:
            pn = self.pins
            wp_ = p.w_at(q, pn["e"], pn["N"])
            fpin = pn["k"] * (wp_ - pn["z"])
            for i in range(len(fpin)):
                re[pn["e"][i], 32:] += fpin[i] * pn["N"][i]
            energy += float(0.5 * pn["k"] * np.sum((wp_ - pn["z"])**2))
            self.pin_forces = fpin.copy()
        r = np.bincount(p.edofs.ravel(), weights=re.ravel(), minlength=p.ndof)
        reg = getattr(self, "reg", None)
        if reg is not None:      # weak springs on the rigid w modes (contact supports only)
            r[reg["dofs"]] += reg["k"] * (q[reg["dofs"]] - reg["q0"])
            energy += float(0.5 * reg["k"] * np.sum((q[reg["dofs"]] - reg["q0"]) ** 2))
        K = None
        if want_K:
            CB = np.einsum("egij,egjb->egib", Ce, B)
            Ke = np.matmul(Bw.reshape(p.nel, -1, 48).transpose(0, 2, 1), CB.reshape(p.nel, -1, 48))
            if not self.linear:
                Gx = np.stack([p.Nx, p.Ny], 2) * np.sqrt(p.wdet)[..., None, None]
                S = np.empty((p.nel, p.ngp, 2, 2))
                S[..., 0, 0], S[..., 1, 1] = s[..., 0], s[..., 1]
                S[..., 0, 1] = S[..., 1, 0] = s[..., 2]
                SG = np.einsum("egij,egjb->egib", S, Gx)
                Ke[:, 32:, 32:] += np.matmul(Gx.reshape(p.nel, -1, 16).transpose(0, 2, 1), SG.reshape(p.nel, -1, 16))
            if act is not None:
                kc = self.contact["k"] * act * p.wdet
                Ke[:, 32:, 32:] += np.einsum("eg,ega,egb->eab", kc, p.N, p.N)
            if self.pins is not None:
                pn = self.pins
                for i in range(len(pn["e"])):
                    Ke[pn["e"][i], 32:, 32:] += pn["k"] * np.outer(pn["N"][i], pn["N"][i])
            K = p._assemble_matrix(Ke)
            if reg is not None:
                if not hasattr(p, "diag_pos"):
                    dp = np.flatnonzero(p.K_rows == p.K_indices)
                    p.diag_pos = dp[np.argsort(p.K_rows[dp])]
                K.data[p.diag_pos[reg["dofs"]]] += reg["k"]
        self.stats["assemble"] += time.perf_counter() - t0
        return r, K, energy, s

    def _to_base_pattern(self, K):
        p = self.p
        base = sp.csr_matrix((np.zeros(p.nnz), p.K_indices, p.K_indptr), shape=(p.ndof, p.ndof))
        base = base + K
        base.sort_indices()
        # the pin dofs lie in element w-blocks, so the union pattern equals the base pattern
        assert base.nnz == p.nnz, (base.nnz, p.nnz)
        return base

    # -------------------------------------------------------------- linear algebra (as hnl.Model)
    def factor(self, K):
        t0 = time.perf_counter()
        Kb = self.p.apply_bc(K.copy())
        lu = spla.splu(Kb.tocsc(), permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.0, options=dict(SymmetricMode=True))
        self.stats["factor"] += time.perf_counter() - t0
        return lu, Kb

    inertia = staticmethod(hnl.Model.inertia)

    def lowest_eig(self, K, k=3, sigma=-1e-9):
        Kb = self.p.apply_bc(K.copy())
        M = self.p.M.copy()
        M.data[self.p.fix_mask] = 0.0
        M.data[self.p.fix_diag] = 1e-12
        vals, vecs = spla.eigsh(Kb.tocsc(), k=k, M=M.tocsc(), sigma=sigma, which="LM")
        o = np.argsort(vals)
        return vals[o], vecs[:, o]

    def ref_norm(self, T):
        key = (round(T, 6), tuple(self.active), self.gravity, self.contact is not None, self.pins is not None)
        if getattr(self, "_refk", None) != key:
            p = self.p
            Ce, s0, qa = self.mat(T)
            e, d = p.strains(np.zeros(p.ndof), self.w0, self.linear)
            B = p.Bmat(d, self.linear) * p.wdet[..., None, None]
            re = np.einsum("egia,egi->ea", B, s0)
            r = np.abs(np.bincount(p.edofs.ravel(), weights=re.ravel(), minlength=p.ndof))
            if self.gravity != 0.0:
                fg = self.gravity * qa * p.wdet
                r += np.abs(np.bincount(p.edofs[:, 32:].ravel(), weights=np.einsum("eg,egk->ek", fg, p.N).ravel(), minlength=p.ndof))
            r[p.fixed] = 0.0
            self._refk, self._ref = key, max(np.linalg.norm(r), 1e-12)
        return self._ref

    def newton(self, q, T, tol=1e-9, maxit=30):
        p = self.p
        q = q.copy()
        rn0 = None
        ref = self.ref_norm(T)
        for it in range(maxit):
            r, K, en, s = self.assemble(q, T)
            r[p.fixed] = 0.0
            rn = np.linalg.norm(r)
            if rn0 is None:
                rn0 = max(rn, 1e-30)
            lu, Kb = self.factor(K)
            dq = -lu.solve(r)
            dq[p.fixed] = 0.0
            self.stats["solves"] += 1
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
                return q, it + 1, True, lu
            if not np.all(np.isfinite(q)) or (it > 4 and rn > 1e3 * rn0):
                return q, it + 1, False, None
        r, K, en, s = self.assemble(q, T)
        r[p.fixed] = 0.0
        return q, maxit, bool(np.linalg.norm(r) < 1e2 * tol * ref), None

    # -------------------------------------------------------------- outputs
    def measures(self, q):
        p = self.p
        e, d = p.strains(q, None, True)
        w_gp = d["w"][p.inside]
        w_rim = p.w_at(q, p.rim_e, p.rim_N)
        wc = q[p.dof(0, 0, 2, 0)]
        allw = np.concatenate([w_gp, w_rim, [wc]])
        ptp = float(allw.max() - allw.min())
        W_edge = float(np.mean(w_rim) - wc)
        x, y = p.gpx[p.inside], p.gpy[p.inside]
        sel = np.hypot(x, y) <= 0.5 * p.R
        A = np.stack([np.ones(sel.sum()), x[sel], y[sel], x[sel]**2 / 2, y[sel]**2 / 2, x[sel] * y[sel]], 1)
        cf_ = np.linalg.lstsq(A, w_gp[sel], rcond=None)[0]
        Kxx, Kyy, Kxy = cf_[3], cf_[4], cf_[5]
        ev, evec = np.linalg.eigh(np.array([[Kxx, Kxy], [Kxy, Kyy]]))
        K1, K2 = ev[np.argmax(np.abs(ev))], ev[np.argmin(np.abs(ev))]
        ang = float(np.degrees(np.arctan2(evec[1, np.argmax(np.abs(ev))], evec[0, np.argmax(np.abs(ev))])))
        rim_rel = w_rim - wc
        return dict(W=math.copysign(ptp, W_edge if W_edge != 0 else 1.0), ptp=ptp, W_edge=W_edge,
                    W_edge_min=float(rim_rel.min()), W_edge_max=float(rim_rel.max()),
                    K1=float(K1) * 1e3, K2=float(K2) * 1e3, K_ratio=float(K2 / K1) if K1 != 0 else None,
                    K1_dir_deg=ang, Kxx=float(Kxx) * 1e3, Kyy=float(Kyy) * 1e3, Kxy=float(Kxy) * 1e3,
                    wc=float(wc))


# ------------------------------------------------------------------ the staged path (05's event list)


def run_events(model: Model, events, log=print, dTmax=5.0, dTmin=0.01, stab_every=1, switch=True,
               on_record=None, eig_at_records=True):
    """Elastic: each ramp is followed in temperature substeps <= dTmax (adaptive). Viscoelastic: each ramp
    in its n time steps of 05 (halved on non-convergence). Stability: inertia of the tangent at every
    stab_every-th converged step; on a negative pivot, Hu's switch (perturb along the lowest eigenvector,
    keep the stable neighbour of lower energy)."""
    p = model.p
    q = np.zeros(p.ndof) if model.w0 is None else model.w0.copy()
    records, path, switches = {}, [], []
    nstep = [0]

    def stability(q, T, name):
        r, K, en, s = model.assemble(q, T)
        lu, _ = model.factor(K)
        neg, same = model.inertia(lu)
        if neg > 0 and switch:
            vals, vecs = model.lowest_eig(K, k=1)
            phi = vecs[:, 0]
            meas = model.measures(q)
            amp = max(0.05 * meas["ptp"], 0.05) / max(np.abs(phi[8::12]).max(), 1e-30)
            best = None
            for sg in (1.0, -1.0):
                qt, its2, ok2, _ = model.newton(q + sg * amp * phi, T, maxit=80)
                if ok2:
                    _, K2, en2, _ = model.assemble(qt, T)
                    n2 = model.inertia(model.factor(K2)[0])[0]
                    if best is None or (n2, en2) < (best[1], best[2]):
                        best = (qt, n2, en2, sg)
            msg = f"    unstable at T = {T:.2f} ({name}): {neg} negative pivot(s), lambda_min {vals[0]:+.3e}"
            if best is not None and best[1] < neg:
                switches.append(dict(T=T, name=name, neg_before=neg, neg_after=best[1], energy_drop=float(en - best[2])))
                log(msg + f" -> switched, neg {best[1]}")
                return best[0], best[1], True
            switches.append(dict(T=T, name=name, neg_before=neg, failed=True))
            log(msg + " -> no stable neighbour; kept (flagged)")
        return q, neg, False

    last_neg = 0
    for ev in events:
        if ev.kind == "birth":
            if ev.groups == ("c1",):
                model.T = ev.T
                gi = model.gi("c1")
                model.active[gi] = True
                model.Tb[gi] = cf.T_ROOM if ev.T == cf.T_ROOM else ev.T
                model.eb[gi] = p.strains(q, model.w0, model.linear)[0]
                continue
            model.birth(ev.groups, q, model.T)
        elif ev.kind == "remove":
            model.remove(ev.groups)
        elif ev.kind == "ramp":
            T0, t0 = model.T, model.t
            if model.ve:
                n = max(ev.n, 1)
                targets = [(t0 + ev.dt * (i + 1) / n, T0 + (ev.T - T0) * (i + 1) / n) for i in range(n)]
            else:
                nsub = max(1, int(math.ceil(abs(ev.T - T0) / dTmax)))
                targets = [(t0, T0 + (ev.T - T0) * (i + 1) / nsub) for i in range(nsub)]
                if abs(ev.T - T0) < 1e-12:
                    targets = [(t0, ev.T)]
            for (tn, Tn) in targets:
                stack = [(tn, Tn)]
                while stack:
                    ta, Ta = stack[0]
                    if model.ve:
                        model.ve_begin(model.t, ta, model.T, Ta)
                    qn, its, ok, lu = model.newton(q, Ta)
                    if not ok:
                        tm, Tm = 0.5 * (model.t + ta), 0.5 * (model.T + Ta)
                        if abs(Ta - model.T) < dTmin and abs(ta - model.t) < 1e-3:
                            raise RuntimeError(f"no convergence at T = {Ta}")
                        stack.insert(0, (tm, Tm))
                        continue
                    stack.pop(0)
                    q = qn
                    if model.ve:
                        model.ve_end(q, Ta)
                    model.t, model.T = ta, Ta
                    nstep[0] += 1
                    rec = dict(t=ta, T=Ta, its=its)
                    if stab_every and nstep[0] % stab_every == 0:
                        q, neg, sw = stability(q, Ta, f"step {nstep[0]}")
                        rec["neg"] = neg
                        last_neg = neg
                        if sw and model.ve:
                            model.ve_end(q, Ta)   # history from the switched state
                    mm = model.measures(q)
                    rec.update(W=mm["W"], K1=mm["K1"], K2=mm["K2"])
                    path.append(rec)
        elif ev.kind == "record":
            mm = model.measures(q)
            r, K, en, s = model.assemble(q, model.T)
            lu, _ = model.factor(K)
            mm["neg"] = model.inertia(lu)[0]
            if eig_at_records:
                try:
                    vals, _ = model.lowest_eig(K, k=3)
                    mm["eig"] = vals.tolist()
                except Exception as ex:  # noqa: BLE001
                    mm["eig_error"] = str(ex)
            mm.update(T=model.T, t=model.t, energy=en)
            records[ev.name] = mm
            log(f"  {ev.name:9s} T={model.T:6.1f}  W {mm['W']:+.4f} mm (edge {mm['W_edge']:+.4f}, rim {mm['W_edge_min']:+.4f}.."
                f"{mm['W_edge_max']:+.4f})  K1 {mm['K1']:+.5f} K2 {mm['K2']:+.5f} 1/m  ratio {mm['K_ratio']:.3f}  neg {mm['neg']}"
                f"  eig {['%.2e' % v for v in mm.get('eig', [])]}")
            if on_record is not None:
                on_record(ev.name, q, model)
    return dict(records=records, path=path, switches=switches, q=q)


# ------------------------------------------------------------------ gravity on assumed supports


G_RAMP = [0.001, 0.003, 0.01, 0.03, 0.06, 0.1, 0.15, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0]


def supported(model: Model, q_free, case, kc=10.0, kpin=1e5, r_pin=0.95 * cf.R_WAFER, log=print):
    """Gravity with an assumed support at the current (25 C) state; births frozen; viscoelastic materials
    respond with their instantaneous (glassy) modulus about the current state. Carrier 1 on top (the
    paper, step 1: "The top side was carrier 1"): lab up = -z, gravity towards +z (gsign = -1).
    case: 'chuck'  flat rigid table under the wafer (mould side), unilateral penalty kc N/mm^3;
          'pins'   three pins at r_pin, 90/210/330 deg, under the mould side, bilateral springs kpin N/mm;
          'chuck_flip' table under carrier 1 (wafer turned over, carrier 1 down): bound."""
    p = model.p
    m2 = copy.copy(model)
    m2.contact, m2.pins = None, None
    m2.stats = model.stats
    m2.r = dict(model.r)                                   # do not touch the free model's VE state
    m2.Shist = {k: v.copy() for k, v in model.Shist.items()}
    fixed_save = p.fixed.copy()
    if model.ve:
        m2.ve_glassy()
    flip = case.endswith("flip")
    m2.gsign = 1.0 if flip else -1.0
    q = q_free.copy()
    e, d = p.strains(q, None, True)
    win = d["w"][p.inside]
    m2.reg = None
    if case.startswith("chuck"):
        # weak springs (1e-4 N/mm, N mm/rad) on w, w_x, w_y at the centre: they hold the rigid modes while
        # the contact is a single point; their force at the end is reported (it must be negligible)
        dofs = np.array([p.dof(0, 0, 2, 0), p.dof(0, 0, 2, 1), p.dof(0, 0, 2, 2)])
        m2.reg = dict(k=1e-4, dofs=dofs, q0=q_free[dofs].copy())
        if not flip:   # table at large z, gap = z_t - w >= 0. The wafer rests on its rim, which the 1-um
            # imperfection makes uneven: start with the whole rim band in contact (table at the lowest rim
            # point's height, 1e-6 mm deeper); Newton then lifts it to equilibrium
            w_rim = p.w_at(q, p.rim_e, p.rim_N)
            m2.contact = dict(k=kc, z=float(min(win.max(), w_rim.min())) - 1e-6, side=-1.0)
        else:          # table at small z (carrier 1 down), gap = w - z_t >= 0; touching the lowest point
            m2.contact = dict(k=kc, z=float(win.min()) + 1e-6, side=1.0)
        p.set_fixed(p.bc_inplane())
    else:
        ang = np.radians([90.0, 210.0, 330.0])
        xy = np.stack([r_pin * np.cos(ang), r_pin * np.sin(ang)], 1)
        e_idx, N = p.point_basis(xy)
        z = p.w_at(q, e_idx, N)
        m2.pins = dict(k=kpin, e=e_idx, N=N, z=z, xy=xy)
        p.set_fixed(p.bc_inplane())
    t0 = time.perf_counter()
    gl, gdone, its_tot, nfail = list(G_RAMP), 0.0, 0, 0
    while gl:
        g = gl[0]
        m2.gravity = g
        qn, its, ok, _ = m2.newton(q, cf.T_ROOM if model.T is None else model.T, maxit=40)
        if not ok:
            nfail += 1
            if g - gdone < 1e-4 or nfail > 40:
                p.set_fixed(fixed_save)
                raise RuntimeError(f"gravity ramp failed at g = {g} ({case})")
            gl.insert(0, 0.5 * (gdone + g))
            continue
        q, gdone = qn, g
        its_tot += its
        gl.pop(0)
    r, K, en, s = m2.assemble(q, model.T)
    lu, _ = m2.factor(K)
    neg = m2.inertia(lu)[0]
    meas = m2.measures(q)
    if m2.reg is not None:
        meas["reg_force_N"] = float(np.abs(m2.reg["k"] * (q[m2.reg["dofs"]] - m2.reg["q0"])).max())
    meas.update(case=case, neg=neg, newton_its=its_tot, time_s=time.perf_counter() - t0,
                contact_area_mm2=getattr(m2, "contact_area", None) if m2.contact else None,
                pin_forces_N=m2.pin_forces.tolist() if m2.pins is not None else None)
    p.set_fixed(fixed_save)
    log(f"    support {case:10s}: W {meas['W']:+.4f} mm (edge {meas['W_edge']:+.4f})  K1 {meas['K1']:+.5f} K2 "
        f"{meas['K2']:+.5f}  neg {neg}  its {its_tot}  ({meas['time_s']:.1f} s)")
    return meas, q
