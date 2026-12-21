#!/usr/bin/env python3
"""Global Fourier-diagonalized ADMM-Frank-Wolfe / coordinate-ascent optimization
on P_d(vartheta) and P_d(3.30) for d=4,5 (full space) and d=6,7 (structured
symmetric subspaces S_d x Z_2, cyclic independent subgroup H, plus d=6
full-space pilot), extending commit 380d7f28.

Key algorithmic idea (Fourier-diagonalized ADMM linear oracle + FW):
  Every constraint of P_d(rho) except entrywise x >= 0 and clique sums Kx <= 1
  is diagonalized by the d-dimensional DFT on Z_7^d. Hence each ADMM step
  solves (I + r * K^T K) x = rhs EXACTLY in Fourier space in O(d * 7^d) time,
  with NO matrix assembly and NO ill-conditioning in the K^T K solve.
  - At rho = vartheta, the affine face Q_d(vartheta) is folded directly into
    the Fourier x-update (exact zero on B_0 \\ {0} at every step).
  - At rho < vartheta, a consensus variable z in Q_d(rho) uses the exact 1D
    Lagrange-multiplier Fourier projection onto the mass-scaled Lovasz slice.
  - Every winning iterate is projected onto P_d(rho) by a pure-feasibility
    ADMM pass, then blended by the minimal exact weight t with the uniform
    interior point u = (rho/7)^d * 1 to guarantee strict feasibility.

Dual-solver & dual-implementation verification (zero single-solver traps):
  - Path A: np.fft.fftn + separable rolling-sum clique incidence.
  - Path B: explicit 1D DFT matrix F7 and explicit 1D Lovasz matrix K_Lov
            mode-by-mode tensor contractions + FFT circular convolution +
            exact Fourier Plancherel check for E_edge(x).
  - Independent HiGHS LP Frank-Wolfe cross-check at d=4, rho=vartheta on
    Phi_4 and Psi_4 starting from the ADMM-FW winners.

All reported Phi_d, Psi_d, B1_mass, Phi_bohr, Phi_cos, and E_edge(max) values
are feasible-point LOWER bounds on max_{P_d(rho)}. All E_edge(min) values are
feasible-point UPPER bounds on min_{P_d(rho)}. No upper bound on Phi_d/Psi_d
or lower bound on min E_edge is claimed.

Run with:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  python3 -B -W error script.py
"""
from __future__ import annotations

import itertools
import json
import math
import platform
import sys
import time
from pathlib import Path
from typing import Any, Callable

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_matrix

REPO_ROOT = Path(__file__).resolve().parents[6]
OUT_DIR = Path(__file__).resolve().parent

COS_PI_7 = math.cos(math.pi / 7.0)
THETA_C7 = 7.0 * COS_PI_7 / (1.0 + COS_PI_7)
U1_C7 = 1.0 / (2.0 * COS_PI_7)
RHO_SLICE = 3.30

# Exact 1D Fourier kernel eigenvalues for C_7 Lovasz kernel K_Lov
FHAT1_EXACT = np.array([1.0 + math.cos(2.0 * math.pi * k / 7.0) / COS_PI_7 for k in range(7)], dtype=float)
FHAT1_SNAP = FHAT1_EXACT.copy()
FHAT1_SNAP[3] = 0.0
FHAT1_SNAP[4] = 0.0

# Exact 1D clique weights |1 + exp(-2*pi*i*k/7)|^2 = 4 cos^2(pi*k/7)
W1_EXACT = np.array([4.0 * (math.cos(math.pi * k / 7.0) ** 2) for k in range(7)], dtype=float)

# Explicit 1D DFT matrix and 1D K_Lov matrix for independent Path B verification
_IDX7 = np.arange(7)
F7 = np.exp(-2j * np.pi * np.outer(_IDX7, _IDX7) / 7.0)
K_LOV_1D = np.zeros((7, 7), dtype=float)
for _i in range(7):
    K_LOV_1D[_i, _i] = 1.0
    K_LOV_1D[_i, (_i + 1) % 7] = U1_C7
    K_LOV_1D[_i, (_i - 1) % 7] = U1_C7


def mode_contract_tensor(x: np.ndarray, mat: np.ndarray) -> np.ndarray:
    """Apply 1D matrix `mat` along every axis of tensor `x`."""
    out = x
    for ax in range(x.ndim):
        out = np.tensordot(mat, out, axes=([1], [ax]))
        out = np.moveaxis(out, 0, ax)
    return out


def clique_sum_roll(x: np.ndarray) -> np.ndarray:
    """Compute y_v = sum_{e in {0,1}^d} x_{v+e} mod 7 via d separable rolls."""
    y = x.copy()
    for ax in range(x.ndim):
        y = y + np.roll(y, -1, axis=ax)
    return y


def clique_adj_roll(z: np.ndarray) -> np.ndarray:
    """Adjoint K^T z = sum_{e in {0,1}^d} z_{v-e} mod 7."""
    g = z.copy()
    for ax in range(z.ndim):
        g = g + np.roll(g, 1, axis=ax)
    return g


def build_sd_orbits(d: int, include_inv: bool = True) -> tuple[np.ndarray, np.ndarray]:
    """Return (inv_idx, counts) for S_d (and optionally v -> -v) orbits on Z_7^d."""
    shape = (7,) * d
    coords = np.indices(shape, dtype=np.int8).reshape(d, -1).T  # (N, d)
    canon = np.sort(coords, axis=1)
    if include_inv:
        neg = np.sort((7 - coords) % 7, axis=1)
        use_neg = np.zeros(coords.shape[0], dtype=bool)
        decided = np.zeros(coords.shape[0], dtype=bool)
        for j in range(d):
            lt = neg[:, j] < canon[:, j]
            gt = neg[:, j] > canon[:, j]
            use_neg |= (~decided) & lt
            decided |= lt | gt
        canon = np.where(use_neg[:, None], neg, canon)
    pows = 7 ** np.arange(d, dtype=np.int64)
    keys = canon.astype(np.int64) @ pows
    _, inv_idx, counts = np.unique(keys, return_inverse=True, return_counts=True)
    return inv_idx.astype(np.int32), counts.astype(float)


def avg_subgroup_1d(x: np.ndarray, gen: tuple[int, ...]) -> np.ndarray:
    """Average tensor x over the cyclic subgroup <gen> of order 7 in Z_7^d."""
    acc = np.zeros_like(x)
    d = x.ndim
    axes = tuple(range(d))
    for t in range(7):
        shifts = tuple((-(t * g)) % 7 for g in gen)
        acc += np.roll(x, shift=shifts, axis=axes)
    return acc / 7.0


def verify_subgroup_independent(gen: tuple[int, ...]) -> bool:
    """Check all nonzero multiples t*gen mod 7 avoid {-1,0,1}^d (no edges in coset)."""
    for t in range(1, 7):
        v = [((t * g) % 7) for g in gen]
        if all(c in (0, 1, 6) for c in v):
            return False
    return True


def load_record_code_indicator(d: int) -> np.ndarray | None:
    """Load the staged record independent set indicator of shape (7,)*d."""
    paths = {
        4: REPO_ROOT / "research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json",
        5: REPO_ROOT / "research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json",
        6: REPO_ROOT / "research/02_discovery_stages/stage22/cycle1/witness_wa_d6_func_1109.txt",
        7: REPO_ROOT / "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_from3686.txt",
    }
    p = paths.get(d)
    if p is None or not p.is_file():
        return None
    ind = np.zeros((7,) * d, dtype=float)
    if p.suffix == ".json":
        data = json.loads(p.read_text(encoding="utf-8"))
        for v in data["vertices"]:
            ind[tuple(int(c) % 7 for c in v)] = 1.0
    else:
        for line in p.read_text(encoding="utf-8").splitlines():
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            if len(parts) == d:
                ind[tuple(int(c) % 7 for c in parts)] = 1.0
    return ind


def check_independent_set(ind: np.ndarray) -> dict[str, Any]:
    """Verify a binary tensor is a genuine independent set of C_7^{boxtimes d}."""
    y = clique_sum_roll(ind)
    s = float(ind.sum())
    e_sum = float(np.sum(y * y)) - (2 ** ind.ndim) * s
    return {"size": int(round(s)), "edge_overlap_sum": e_sum, "clique_max": float(y.max())}


def tensor_prod(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    return np.multiply.outer(a, b)


class FaceProblem:
    """Exact representation of P_d(rho) on Z_7^d for C_7^{boxtimes d}."""

    def __init__(self, d: int, rho: float):
        self.d = int(d)
        self.rho = float(rho)
        self.is_theta = abs(self.rho - THETA_C7) < 1e-12
        self.N = 7 ** self.d
        self.shape = (7,) * self.d
        self.sigma = self.rho ** self.d
        self.lam0 = (7.0 / THETA_C7) ** self.d
        self.rhs_b0 = 0.0 if self.is_theta else self.lam0 * self.sigma * (THETA_C7 ** self.d - self.sigma)
        self.u_val = self.sigma / self.N
        self.u_cmax = (2.0 * self.rho / 7.0) ** self.d
        self.uniform = np.full(self.shape, self.u_val, dtype=float)
        self.two_rho_d = (2.0 * self.rho) ** self.d

        # Separable Fourier arrays
        fmodes = np.ones(self.shape, dtype=float)
        wmodes = np.ones(self.shape, dtype=float)
        b_counts = np.zeros(self.shape, dtype=np.int8)
        for ax in range(self.d):
            sl = [1] * self.d
            sl[ax] = 7
            fmodes = fmodes * FHAT1_SNAP.reshape(sl)
            wmodes = wmodes * W1_EXACT.reshape(sl)
            b1d = np.array([1 if k in (3, 4) else 0 for k in range(7)], dtype=np.int8)
            b_counts = b_counts + b1d.reshape(sl)
        self.fmodes = fmodes
        self.wmodes = wmodes
        self.b_counts = b_counts
        self.b0_mask = (b_counts == 0)
        self.b0_nonzero_mask = self.b0_mask.copy()
        self.b0_nonzero_mask[(0,) * self.d] = False
        self.active_mask = ~self.b0_mask  # B_{>= 1}
        self.b1_mask = (b_counts == 1)
        self.f_b0nz = self.fmodes[self.b0_nonzero_mask]

        # Precompute FFT conjugate of 1_{0,1}^d for Path B circular correlation
        k_ind = np.zeros(self.shape, dtype=float)
        k_ind[tuple(slice(0, 2) for _ in range(self.d))] = 1.0
        self.k_ind_conj_fft = np.conj(np.fft.fftn(k_ind))

        # Fixed Bohr mode chi* = (3, 0, ..., 0)
        cos_grid = np.indices(self.shape, dtype=float)[0]
        self.cos_e1 = np.cos(2.0 * math.pi * 3.0 * cos_grid / 7.0)

        # Fourier Plancherel coefficient for E_edge(x) = sum_chi w_edge_coeff * |xhat(chi)|^2
        self.w_edge_coeff = (self.wmodes - float(2 ** self.d)) / (self.two_rho_d * self.N)

    def proj_Q_from_fft(self, xh: np.ndarray) -> np.ndarray:
        """Exact Euclidean projection onto Q_d(rho) given FFT array xh."""
        zh = xh.copy()
        zh[(0,) * self.d] = self.sigma
        if self.is_theta:
            zh[self.b0_nonzero_mask] = 0.0
        else:
            v = zh[self.b0_nonzero_mask]
            v2 = v.real * v.real + v.imag * v.imag
            f = self.f_b0nz
            q0 = float(np.dot(f, v2))
            if q0 > self.rhs_b0:
                if self.rhs_b0 <= 0.0:
                    zh[self.b0_nonzero_mask] = 0.0
                else:
                    # Safeguarded Newton on strictly decreasing g(mu) = sum f*v2 / (1 + 2*mu*f)^2 - rhs_b0
                    f2_v2 = f * f * v2
                    fv2 = f * v2
                    lo = 0.0
                    hi = 1.0
                    while float(np.sum(fv2 / ((1.0 + 2.0 * hi * f) ** 2))) > self.rhs_b0:
                        hi *= 4.0
                        if hi > 1e18:
                            break
                    mu = 0.5 * (lo + hi)
                    target = self.rhs_b0
                    tol_q = 1e-12 * max(1.0, target)
                    for _ in range(18):
                        denom_mu = 1.0 + 2.0 * mu * f
                        inv_d = 1.0 / denom_mu
                        inv_d2 = inv_d * inv_d
                        g = float(np.dot(fv2, inv_d2)) - target
                        if abs(g) <= tol_q:
                            break
                        if g > 0.0:
                            lo = mu
                        else:
                            hi = mu
                        gp = -4.0 * float(np.dot(f2_v2, inv_d2 * inv_d))
                        if gp < -1e-30:
                            cand = mu - g / gp
                            if lo < cand < hi:
                                mu = cand
                            else:
                                mu = 0.5 * (lo + hi)
                        else:
                            mu = 0.5 * (lo + hi)
                    zh[self.b0_nonzero_mask] = v / (1.0 + 2.0 * mu * f)
        return np.fft.ifftn(zh).real

    def proj_Q(self, x: np.ndarray) -> np.ndarray:
        return self.proj_Q_from_fft(np.fft.fftn(x))

    def admm_solve(
        self,
        c: np.ndarray,
        is_projection: bool = False,
        x_warm: np.ndarray | None = None,
        iters: int = 350,
        r: float = 1.0,
        beta: float = 2.0,
        relax: float = 1.7,
        tol: float = 1e-9,
        sym_proj: Callable[[np.ndarray], np.ndarray] | None = None,
    ) -> tuple[np.ndarray, float, float, int]:
        """Fourier-diagonalized ADMM solver.

        If is_projection=False: solves max <c, x> s.t. x in P_d(rho).
        If is_projection=True:  solves min 0.5 ||x - c||^2 s.t. x in P_d(rho).
        Returns (x_raw, xmin, cmax, iters_used).
        """
        shape = self.shape
        sigma = self.sigma
        if is_projection:
            v_target = sym_proj(c) if sym_proj is not None else c
            base_c = v_target
        else:
            cs = sym_proj(c) if sym_proj is not None else c
            cmax_abs = float(np.max(np.abs(cs)))
            if cmax_abs < 1e-15:
                return self.uniform.copy(), self.u_val, self.u_cmax, 0
            base_c = (cs / cmax_abs) / beta

        if x_warm is None:
            x = self.uniform.copy()
        else:
            x = sym_proj(x_warm) if sym_proj is not None else x_warm.copy()

        p = np.maximum(0.0, x)
        y = np.minimum(1.0, clique_sum_roll(x))
        up = np.zeros(shape, dtype=float)
        uy = np.zeros(shape, dtype=float)

        if self.is_theta:
            # Exact affine face folded directly into Fourier x-update
            w_shift = 2.0 if is_projection else 1.0
            denom = w_shift + r * self.wmodes
            active = self.active_mask
            it_used = 0
            for it in range(iters):
                it_used = it + 1
                rhs = base_c + (p - up) + r * clique_adj_roll(y - uy)
                rh = np.fft.fftn(rhs)
                xh = np.zeros_like(rh)
                xh[(0,) * self.d] = sigma
                xh[active] = rh[active] / denom[active]
                x = np.fft.ifftn(xh).real
                kx = clique_sum_roll(x)
                xr = relax * x + (1.0 - relax) * p
                kr = relax * kx + (1.0 - relax) * y
                p = np.maximum(0.0, xr + up)
                y = np.minimum(1.0, kr + uy)
                up += xr - p
                uy += kr - y
                if (it + 1) % 40 == 0:
                    viol = max(float(np.max(-x)), float(np.max(kx - 1.0)))
                    if viol < tol:
                        break
        else:
            # Consensus variable z in Q_d(rho) for the quadratic Lovasz slice
            w_shift = 3.0 if is_projection else 2.0
            denom = w_shift + r * self.wmodes
            z = self.proj_Q(x)
            uz = np.zeros(shape, dtype=float)
            it_used = 0
            for it in range(iters):
                it_used = it + 1
                rhs = base_c + (p - up) + (z - uz) + r * clique_adj_roll(y - uy)
                rh = np.fft.fftn(rhs)
                xh = rh / denom
                x = np.fft.ifftn(xh).real
                kx = clique_sum_roll(x)
                xr = relax * x + (1.0 - relax) * p
                zr = relax * x + (1.0 - relax) * z
                kr = relax * kx + (1.0 - relax) * y
                p = np.maximum(0.0, xr + up)
                z = self.proj_Q(zr + uz)
                y = np.minimum(1.0, kr + uy)
                up += xr - p
                uz += zr - z
                uy += kr - y
                if (it + 1) % 40 == 0:
                    viol = max(float(np.max(-x)), float(np.max(kx - 1.0)), float(np.max(np.abs(x - z))))
                    if viol < tol:
                        break
            x = z

        if sym_proj is not None:
            x = sym_proj(x)
        xmin = float(x.min())
        cmax = float(clique_sum_roll(x).max())
        return x, xmin, cmax, it_used

    def certify_feasible(
        self,
        x_raw: np.ndarray,
        polish_admm_iters: int = 120,
        sym_proj: Callable[[np.ndarray], np.ndarray] | None = None,
        safety: float = 1e-13,
    ) -> tuple[np.ndarray, float]:
        """Project onto P_d(rho) with ADMM polish + minimal exact uniform blend."""
        x = sym_proj(x_raw) if sym_proj is not None else x_raw.copy()
        if polish_admm_iters > 0:
            xmin0 = float(x.min())
            cmax0 = float(clique_sum_roll(x).max())
            if xmin0 < -1e-11 or cmax0 > 1.0 + 1e-11 or (not self.is_theta):
                x, _, _, _ = self.admm_solve(
                    x, is_projection=True, x_warm=x,
                    iters=polish_admm_iters, r=1.0, beta=1.0, relax=1.6, tol=1e-11,
                    sym_proj=sym_proj,
                )
        # Exact projection onto Q_d(rho)
        x = self.proj_Q(x)
        if sym_proj is not None:
            x = sym_proj(x)
            x = self.proj_Q(x)

        u = self.uniform
        u_val = self.u_val
        u_cmax = self.u_cmax

        t = 0.0
        xmin = float(x.min())
        if xmin < 0.0:
            t = max(t, (-xmin + safety) / (u_val - xmin + safety))
        ymax = float(clique_sum_roll(x).max())
        if ymax > 1.0:
            t = max(t, (ymax - 1.0 + safety) / (ymax - u_cmax + safety))
        if t > 0.0:
            t = min(1.0, t * (1.0 + 1e-6) + safety)
            x = (1.0 - t) * x + t * u

        if not self.is_theta:
            xh = np.fft.fftn(x)
            v = xh[self.b0_nonzero_mask]
            q0 = float(np.dot(self.f_b0nz, v.real * v.real + v.imag * v.imag))
            if q0 > self.rhs_b0:
                t2 = max(0.0, 1.0 - math.sqrt(max(0.0, self.rhs_b0 / q0))) + 1e-12
                t2 = min(1.0, t2)
                x = (1.0 - t2) * x + t2 * u
                t = 1.0 - (1.0 - t) * (1.0 - t2)
        return x, float(t)

    def make_objective(self, name: str) -> tuple[Callable[[np.ndarray], float], Callable[[np.ndarray], np.ndarray]]:
        """Return (value, grad) for maximization of the named objective."""
        sig = self.sigma
        two_rho_d = self.two_rho_d
        N = self.N
        b1_mask = self.b1_mask
        cos_e1 = self.cos_e1

        if name == "Phi":
            def val(x: np.ndarray) -> float:
                return float(np.sum(x * x)) / sig
            def grad(x: np.ndarray) -> np.ndarray:
                return (2.0 / sig) * x
            return val, grad

        if name == "Psi":
            def val(x: np.ndarray) -> float:
                y = clique_sum_roll(x)
                return float(np.sum(y * y)) / two_rho_d
            def grad(x: np.ndarray) -> np.ndarray:
                y = clique_sum_roll(x)
                return (2.0 / two_rho_d) * clique_adj_roll(y)
            return val, grad

        if name == "neg_E_edge":
            def val(x: np.ndarray) -> float:
                y = clique_sum_roll(x)
                return float(np.sum(x * x)) / sig - float(np.sum(y * y)) / two_rho_d
            def grad(x: np.ndarray) -> np.ndarray:
                y = clique_sum_roll(x)
                return (2.0 / sig) * x - (2.0 / two_rho_d) * clique_adj_roll(y)
            return val, grad

        if name == "E_edge":
            def val(x: np.ndarray) -> float:
                y = clique_sum_roll(x)
                return float(np.sum(y * y)) / two_rho_d - float(np.sum(x * x)) / sig
            def grad(x: np.ndarray) -> np.ndarray:
                y = clique_sum_roll(x)
                return (2.0 / two_rho_d) * clique_adj_roll(y) - (2.0 / sig) * x
            return val, grad

        if name == "B1_mass":
            def val(x: np.ndarray) -> float:
                xh = np.fft.fftn(x)
                v = xh[b1_mask]
                return float(np.sum(v.real * v.real + v.imag * v.imag)) / (N * sig)
            def grad(x: np.ndarray) -> np.ndarray:
                xh = np.fft.fftn(x)
                gh = np.zeros_like(xh)
                gh[b1_mask] = xh[b1_mask]
                return (2.0 / sig) * np.fft.ifftn(gh).real
            return val, grad

        if name == "Phi_bohr":
            def val(x: np.ndarray) -> float:
                xh = np.fft.fftn(x)
                v = xh[b1_mask]
                b1 = float(np.sum(v.real * v.real + v.imag * v.imag)) / (N * sig)
                return float(np.sum(x * x)) / sig + b1
            def grad(x: np.ndarray) -> np.ndarray:
                xh = np.fft.fftn(x)
                gh = np.zeros_like(xh)
                gh[b1_mask] = xh[b1_mask]
                return (2.0 / sig) * (x + np.fft.ifftn(gh).real)
            return val, grad

        if name == "Phi_cos":
            alpha = 0.5
            def val(x: np.ndarray) -> float:
                return (float(np.sum(x * x)) + alpha * float(np.sum(cos_e1 * x))) / sig
            def grad(x: np.ndarray) -> np.ndarray:
                return (2.0 * x + alpha * cos_e1) / sig
            return val, grad

        raise ValueError(f"Unknown objective: {name}")

    def verify_dual(self, x: np.ndarray, do_path_b: bool = True) -> dict[str, Any]:
        """Independent dual-implementation feasibility & objective verification."""
        sum_a = float(x.sum())
        sum_err_a = abs(sum_a - self.sigma)
        min_x = float(x.min())
        max_x = float(x.max())
        y_a = clique_sum_roll(x)
        clique_max_a = float(y_a.max())
        clique_viol_a = max(0.0, clique_max_a - 1.0)
        xh_a = np.fft.fftn(x)
        b0_max_a = float(np.max(np.abs(xh_a[self.b0_nonzero_mask])))
        p2_a = xh_a.real * xh_a.real + xh_a.imag * xh_a.imag
        q_b0_a = float(np.sum(self.fmodes[self.b0_nonzero_mask] * p2_a[self.b0_nonzero_mask]))
        q_val_a = (self.lam0 * (sum_a ** 2) + q_b0_a) / self.N
        q_excess_a = q_val_a - self.sigma
        rhs_excess_a = q_b0_a - self.rhs_b0

        phi_a = float(np.sum(x * x)) / self.sigma
        psi_a = float(np.sum(y_a * y_a)) / self.two_rho_d
        e_edge_a = psi_a - phi_a

        dc_e = float(p2_a[(0,) * self.d])
        non_dc_e = float(np.sum(p2_a)) - dc_e
        b_fracs: dict[str, float] = {}
        b1_mass = 0.0
        max_b1_amp = 0.0
        for b in range(1, self.d + 1):
            mask = (self.b_counts == b)
            be = float(np.sum(p2_a[mask]))
            b_fracs[f"b{b}"] = be / non_dc_e if non_dc_e > 0 else 0.0
            if b == 1:
                b1_mass = be / (self.N * self.sigma)
                max_b1_amp = float(np.max(np.sqrt(p2_a[mask]))) / self.sigma
        p2_nondc = p2_a.copy()
        p2_nondc[(0,) * self.d] = 0.0
        max_any_amp = float(np.sqrt(np.max(p2_nondc))) / self.sigma
        re_e1 = float(np.sum(self.cos_e1 * x)) / self.sigma

        res: dict[str, Any] = {
            "sum_err": sum_err_a,
            "min_x": min_x,
            "max_x": max_x,
            "clique_max": clique_max_a,
            "clique_viol": clique_viol_a,
            "b0_max_abs_xhat": b0_max_a,
            "Q_val": q_val_a,
            "Q_excess": q_excess_a,
            "Q_b0_excess": rhs_excess_a,
            "Phi": phi_a,
            "Psi": psi_a,
            "E_edge": e_edge_a,
            "B1_mass": b1_mass,
            "Phi_bohr": phi_a + b1_mass,
            "Phi_cos": phi_a + 0.5 * re_e1,
            "Re_xhat_3e1_norm": re_e1,
            "b_energy_fracs": b_fracs,
            "max_b1_amp_norm": max_b1_amp,
            "max_any_amp_norm": max_any_amp,
            "nnz_1e8": int(np.sum(x > 1e-8)),
            "n_gt_half": int(np.sum(x > 0.5)),
            "n_gt_099": int(np.sum(x > 0.99)),
        }

        if do_path_b:
            y_b = np.fft.ifftn(xh_a * self.k_ind_conj_fft).real
            clique_diff = float(np.max(np.abs(y_a - y_b)))
            psi_b = float(np.sum(y_b * y_b)) / self.two_rho_d
            e_edge_fourier = float(np.sum(self.w_edge_coeff * p2_a))
            e_edge_diff = abs(e_edge_a - e_edge_fourier)

            kx = mode_contract_tensor(x, K_LOV_1D)
            q_spatial_b = float(np.sum(x * kx))
            q_diff = abs(q_val_a - q_spatial_b)
            xh_b = mode_contract_tensor(x.astype(np.complex128), F7)
            b0_max_b = float(np.max(np.abs(xh_b[self.b0_nonzero_mask])))
            dft_diff = float(np.max(np.abs(xh_a - xh_b)))

            res["path_b"] = {
                "clique_max_b": float(y_b.max()),
                "clique_diff_AB": clique_diff,
                "Psi_b": psi_b,
                "E_edge_fourier_b": e_edge_fourier,
                "E_edge_diff_AB": e_edge_diff,
                "Q_spatial_b": q_spatial_b,
                "Q_diff_AB": q_diff,
                "b0_max_abs_xhat_b": b0_max_b,
                "dft_diff_AB": dft_diff,
            }
        return res


def fw_admm_chain(
    prob: FaceProblem,
    obj_name: str,
    seed_vec: np.ndarray,
    sym_proj: Callable[[np.ndarray], np.ndarray] | None,
    fw_iters: int,
    admm_iters: int,
    polish_iters: int,
    r: float = 1.0,
    beta: float = 2.0,
) -> tuple[np.ndarray, float, float, int]:
    """Run Frank-Wolfe ascent using the Fourier-diagonalized ADMM linear oracle."""
    val_fn, grad_fn = prob.make_objective(obj_name)
    # Initial vertex from linear direction seed_vec (if non-constant)
    g0 = seed_vec
    if obj_name == "neg_E_edge":
        # Start near the gradient at seed_vec
        g0 = grad_fn(seed_vec)
    elif obj_name == "E_edge":
        g0 = grad_fn(seed_vec)

    x_raw, _, _, _ = prob.admm_solve(
        g0, is_projection=False, iters=admm_iters, r=r, beta=beta, relax=1.7,
        tol=1e-6, sym_proj=sym_proj,
    )
    x, blend_t = prob.certify_feasible(x_raw, polish_admm_iters=min(polish_iters, 50), sym_proj=sym_proj)
    v_cur = val_fn(x)
    steps = 0

    for _ in range(fw_iters):
        g = grad_fn(x)
        y_raw, _, _, _ = prob.admm_solve(
            g, is_projection=False, x_warm=x, iters=admm_iters, r=r, beta=beta,
            relax=1.7, tol=1e-6, sym_proj=sym_proj,
        )
        y, bt_y = prob.certify_feasible(y_raw, polish_admm_iters=min(polish_iters, 50), sym_proj=sym_proj)
        # Exact line search along (1-gam)*x + gam*y (handles both convex and non-convex)
        best_gam = 0.0
        best_v = v_cur
        best_bt = blend_t
        for gam in (1.0, 0.5, 0.25, 0.1):
            cand = y if gam == 1.0 else (1.0 - gam) * x + gam * y
            vc = val_fn(cand)
            if vc > best_v + 1e-7:
                best_v = vc
                best_gam = gam
                best_bt = bt_y if gam == 1.0 else max(blend_t, bt_y)
        if best_gam == 0.0:
            break
        x = y if best_gam == 1.0 else (1.0 - best_gam) * x + best_gam * y
        v_cur = best_v
        blend_t = best_bt
        steps += 1
    return x, v_cur, blend_t, steps


def coordinate_tangent_polish(
    prob: FaceProblem,
    obj_name: str,
    x_init: np.ndarray,
    rng: np.random.Generator,
    n_iters: int = 20,
    sym_proj: Callable[[np.ndarray], np.ndarray] | None = None,
) -> np.ndarray:
    """Feasible-direction tangent ascent polish inside P_d(rho)."""
    val_fn, grad_fn = prob.make_objective(obj_name)
    x = x_init.copy()
    v_best = val_fn(x)
    for it in range(n_iters):
        g = grad_fn(x)
        if it % 3 == 2:
            noise = rng.standard_normal(prob.shape)
            if sym_proj is not None:
                noise = sym_proj(noise)
            g = g + 0.15 * (float(np.linalg.norm(g)) / max(float(np.linalg.norm(noise)), 1e-12)) * noise
        if sym_proj is not None:
            g = sym_proj(g)
        gh = np.fft.fftn(g)
        gh[(0,) * prob.d] = 0.0
        if prob.is_theta:
            gh[prob.b0_nonzero_mask] = 0.0
        dvec = np.fft.ifftn(gh).real
        if sym_proj is not None:
            dvec = sym_proj(dvec)
        dnorm = float(np.linalg.norm(dvec))
        if dnorm < 1e-14:
            continue
        dvec = dvec / dnorm
        kd = clique_sum_roll(dvec)
        kx = clique_sum_roll(x)
        s_max = 10.0
        neg_mask = dvec < -1e-14
        if np.any(neg_mask):
            s_max = min(s_max, float(np.min(-x[neg_mask] / dvec[neg_mask])))
        pos_k = kd > 1e-14
        if np.any(pos_k):
            s_max = min(s_max, float(np.min((1.0 - kx[pos_k]) / kd[pos_k])))
        if s_max <= 1e-12:
            continue
        for frac in (0.99, 0.5, 0.25):
            cand = x + (frac * s_max) * dvec
            cand_c, _ = prob.certify_feasible(cand, polish_admm_iters=0, sym_proj=sym_proj)
            vc = val_fn(cand_c)
            if vc > v_best + 1e-12:
                x = cand_c
                v_best = vc
                break
    return x


def build_d4_lp_oracle(prob: FaceProblem) -> tuple[csr_matrix, np.ndarray, csr_matrix, np.ndarray]:
    """Build exact HiGHS LP formulation of P_d(vartheta) for d<=4 dual-solver cross-check."""
    assert prob.is_theta and prob.d <= 4
    d = prob.d
    N = prob.N
    shape = prob.shape
    idx = np.indices(shape).reshape(d, -1).T.astype(np.int64)
    seen = set()
    eq_rows = [np.ones(N, dtype=float)]
    eq_rhs = [prob.sigma]
    b0_vals = (0, 1, 2, 5, 6)
    for m in itertools.product(b0_vals, repeat=d):
        if all(c == 0 for c in m):
            continue
        neg_m = tuple((-c) % 7 for c in m)
        if m in seen or neg_m in seen:
            continue
        seen.add(m)
        seen.add(neg_m)
        ang = (2.0 * math.pi / 7.0) * (idx @ np.asarray(m, dtype=float))
        eq_rows.append(np.cos(ang))
        eq_rhs.append(0.0)
        eq_rows.append(np.sin(ang))
        eq_rhs.append(0.0)
    A_eq = csr_matrix(np.vstack(eq_rows))
    b_eq = np.asarray(eq_rhs, dtype=float)
    rows, cols, vals = [], [], []
    shifts = list(itertools.product((0, 1), repeat=d))
    for a in range(N):
        av = idx[a]
        for eps in shifts:
            v = tuple(((av + np.asarray(eps)) % 7).tolist())
            rows.append(a)
            cols.append(int(np.ravel_multi_index(v, shape)))
            vals.append(1.0)
    A_ub = csr_matrix((vals, (rows, cols)), shape=(N, N))
    b_ub = np.ones(N, dtype=float)
    return A_eq, b_eq, A_ub, b_ub


def fw_highs_cross_check(
    prob: FaceProblem,
    obj_name: str,
    x_start: np.ndarray,
    A_eq: csr_matrix,
    b_eq: np.ndarray,
    A_ub: csr_matrix,
    b_ub: np.ndarray,
    n_iters: int = 3,
) -> tuple[np.ndarray, dict[str, Any]]:
    """Independent HiGHS LP Frank-Wolfe cross-check starting from ADMM-FW winner."""
    t0 = time.monotonic()
    val_fn, grad_fn = prob.make_objective(obj_name)
    x = x_start.copy()
    v_cur = val_fn(x)
    hist = [v_cur]
    for _ in range(n_iters):
        g = grad_fn(x).ravel()
        res = linprog(
            -g, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq,
            bounds=(0.0, 1.0), method="highs-ipm",
            options={"presolve": False},
        )
        if not res.success or res.x is None:
            break
        y, _ = prob.certify_feasible(res.x.reshape(prob.shape), polish_admm_iters=0)
        best_gam = 0.0
        best_v = v_cur
        for gam in (1.0, 0.5, 0.25, 0.1):
            cand = y if gam == 1.0 else (1.0 - gam) * x + gam * y
            vc = val_fn(cand)
            if vc > best_v + 1e-11:
                best_v = vc
                best_gam = gam
        if best_gam == 0.0:
            hist.append(v_cur)
            break
        x = y if best_gam == 1.0 else (1.0 - best_gam) * x + best_gam * y
        v_cur = best_v
        hist.append(v_cur)
    ver = prob.verify_dual(x, do_path_b=True)
    return x, {
        "objective": obj_name,
        "start_val": hist[0],
        "final_val": hist[-1],
        "history": hist,
        "elapsed_s": round(time.monotonic() - t0, 3),
        "verification": ver,
    }


def make_seeds(
    prob: FaceProblem,
    rng: np.random.Generator,
    n_rand: int,
    extra_seeds: dict[str, np.ndarray] | None = None,
    sym_proj: Callable[[np.ndarray], np.ndarray] | None = None,
    include_record: bool = True,
) -> list[tuple[str, np.ndarray]]:
    """Build diverse LP objective directions for ADMM-FW."""
    seeds: list[tuple[str, np.ndarray]] = []
    if extra_seeds:
        for k, v in extra_seeds.items():
            seeds.append((k, sym_proj(v) if sym_proj is not None else v.copy()))
    if include_record and sym_proj is None:
        rec = load_record_code_indicator(prob.d)
        if rec is not None:
            seeds.append((f"record_code_d{prob.d}", rec * (prob.sigma / rec.sum())))
    coords = np.indices(prob.shape, dtype=float)
    w_prod = np.ones(prob.shape, dtype=float)
    for j in range(prob.d):
        w_prod *= (1.0 + np.cos(2.0 * math.pi * 3.0 * coords[j] / 7.0))
    seeds.append(("face_cos_b3_prod", sym_proj(w_prod) if sym_proj is not None else w_prod))
    for i in range(n_rand):
        c = rng.standard_normal(prob.shape)
        if sym_proj is not None:
            c = sym_proj(c)
        seeds.append((f"gauss_{i}", c))
    return seeds


def run_suite_for(
    prob: FaceProblem,
    objectives: list[str],
    seeds: list[tuple[str, np.ndarray]],
    sym_proj: Callable[[np.ndarray], np.ndarray] | None,
    rng: np.random.Generator,
    fw_iters: int,
    admm_iters: int,
    polish_iters: int,
    tangent_iters: int,
    label: str,
    r: float = 1.0,
    beta: float = 2.0,
) -> tuple[dict[str, Any], dict[str, np.ndarray]]:
    t0 = time.monotonic()
    results: dict[str, Any] = {
        "label": label,
        "d": prob.d,
        "rho": prob.rho,
        "is_theta": prob.is_theta,
        "n_seeds": len(seeds),
        "objectives": {},
    }
    best_vecs: dict[str, np.ndarray] = {}

    for obj_name in objectives:
        val_fn, _ = prob.make_objective(obj_name)
        best_v = -1e30
        best_x = None
        best_seed = ""
        best_bt = 0.0
        seed_vals = []
        for s_name, s_vec in seeds:
            x_opt, v_opt, bt, steps = fw_admm_chain(
                prob, obj_name, s_vec, sym_proj=sym_proj,
                fw_iters=fw_iters, admm_iters=admm_iters, polish_iters=polish_iters,
                r=r, beta=beta,
            )
            seed_vals.append({"seed": s_name, "val": v_opt, "blend_t": bt, "fw_steps": steps})
            if v_opt > best_v:
                best_v = v_opt
                best_x = x_opt
                best_seed = s_name
                best_bt = bt
        assert best_x is not None
        # Final tight ADMM feasibility polish + tangent polish
        x_pol, bt_pol = prob.certify_feasible(best_x, polish_admm_iters=max(polish_iters * 2, 200), sym_proj=sym_proj)
        v_pol = val_fn(x_pol)
        if v_pol > best_v:
            best_x, best_v, best_bt = x_pol, v_pol, bt_pol
        if tangent_iters > 0:
            x_tan = coordinate_tangent_polish(prob, obj_name, best_x, rng, n_iters=tangent_iters, sym_proj=sym_proj)
            v_tan = val_fn(x_tan)
            if v_tan > best_v:
                best_x, best_v = x_tan, v_tan

        ver = prob.verify_dual(best_x, do_path_b=True)
        best_vecs[obj_name] = best_x
        entry: dict[str, Any] = {
            "best_seed": best_seed,
            "best_val": best_v,
            "best_blend_t": best_bt,
            "all_seed_vals": seed_vals,
            "verification": ver,
        }
        if obj_name == "neg_E_edge":
            entry["E_edge_min_upper_bound"] = -best_v
        results["objectives"][obj_name] = entry

    results["elapsed_s"] = round(time.monotonic() - t0, 3)
    return results, best_vecs


def main() -> int:
    t_start = time.monotonic()
    rng = np.random.default_rng(20261220)
    report: dict[str, Any] = {
        "meta": {
            "agent": "p3_w20",
            "pod": "pod3_globald",
            "theta_C7": THETA_C7,
            "rho_slice": RHO_SLICE,
            "algorithm": "Fourier-diagonalized ADMM-Frank-Wolfe + exact ADMM feasibility polish + tangent ascent + HiGHS LP FW cross-check (d=4)",
            "python": sys.version.split()[0],
            "numpy": np.__version__,
            "platform": platform.platform(),
            "note": (
                "All Phi_d, Psi_d, B1_mass, Phi_bohr, Phi_cos, and E_edge(max) values are "
                "feasible-point LOWER bounds on max_{P_d(rho)}. All E_edge(min) values are "
                "feasible-point UPPER bounds on min_{P_d(rho)}. NO upper bound on Phi_d/Psi_d "
                "or lower bound on min E_edge is claimed."
            ),
        },
        "record_codes_check": {},
        "subgroup_checks": {},
        "calibration": {},
        "runs": {},
        "cross_checks": {},
        "sign_flip_analysis": {},
    }

    # Check staged record codes and cyclic subgroups
    for d in (4, 5, 6, 7):
        ind = load_record_code_indicator(d)
        if ind is not None:
            report["record_codes_check"][f"d{d}"] = check_independent_set(ind)
    g6 = (1, 2, 3, 1, 2, 3)
    g7 = (1, 2, 3, 1, 2, 3, 1)
    assert verify_subgroup_independent(g6) and verify_subgroup_independent(g7)
    report["subgroup_checks"] = {"d6_H": list(g6), "d6_H_indep": True, "d7_H": list(g7), "d7_H_indep": True}

    # 1. Calibration: C5^2 exact code + C7^{1,2,3} at vartheta
    print("1. Calibration (C5^2, C7 d=1,2,3)...", flush=True)
    c5 = np.zeros((5, 5), dtype=float)
    for t in range(5):
        c5[t, (2 * t) % 5] = 1.0
    y5 = clique_sum_roll(c5)
    report["calibration"]["C5_sq_exact_code"] = {
        "Phi": float(np.sum(c5 * c5)) / 5.0,
        "Psi": float(np.sum(y5 * y5)) / 20.0,
        "E_edge": float(np.sum(y5 * y5)) / 20.0 - float(np.sum(c5 * c5)) / 5.0,
        "clique_max": float(y5.max()),
    }
    best_small: dict[int, np.ndarray] = {}
    for d in (1, 2, 3):
        p = FaceProblem(d, THETA_C7)
        s = make_seeds(p, rng, n_rand=3 if d <= 2 else 4, include_record=False)
        res, bv = run_suite_for(
            p, ["Phi", "Psi", "neg_E_edge"], s, None, rng,
            fw_iters=7, admm_iters=260, polish_iters=180, tangent_iters=12,
            label=f"cal_C7_d{d}_theta", r=1.0, beta=2.0,
        )
        best_small[d] = bv["Phi"]
        vp = res["objectives"]["Phi"]["verification"]
        vs = res["objectives"]["Psi"]["verification"]
        ve = res["objectives"]["neg_E_edge"]["verification"]
        report["calibration"][f"C7_d{d}_theta"] = {
            "Phi_lb": vp["Phi"],
            "Psi_lb": vs["Psi"],
            "E_edge_min_ub": ve["E_edge"],
            "Phi_blend_t": res["objectives"]["Phi"]["best_blend_t"],
            "Phi_clique_viol": vp["clique_viol"],
            "Phi_b0_max": vp["b0_max_abs_xhat"],
            "Phi_E_edge_diff_AB": vp["path_b"]["E_edge_diff_AB"],
            "elapsed_s": res["elapsed_s"],
        }
        print(
            f"  CAL d={d}: Phi>={vp['Phi']:.10f} Psi>={vs['Psi']:.10f} "
            f"minE<={ve['E_edge']:.10f} bt={res['objectives']['Phi']['best_blend_t']:.2e} ({res['elapsed_s']}s)",
            flush=True,
        )

    objectives_full = ["Phi", "Psi", "neg_E_edge", "E_edge", "B1_mass", "Phi_bohr", "Phi_cos"]
    objectives_d67 = ["Phi", "Psi", "neg_E_edge", "B1_mass", "Phi_bohr"]

    # 2. d=4 full space at vartheta and rho=3.30
    best_d4_theta: dict[str, np.ndarray] = {}
    for rho, tag in [(THETA_C7, "theta"), (RHO_SLICE, "rho3.30")]:
        print(f"2. d=4 full space ({tag})...", flush=True)
        prob4 = FaceProblem(4, rho)
        scale4 = (rho / THETA_C7) ** 4
        extra4 = {
            "tensor_u1_pow4": tensor_prod(tensor_prod(best_small[1], best_small[1]), tensor_prod(best_small[1], best_small[1])) * scale4,
            "tensor_x3_x_u1": tensor_prod(best_small[3], best_small[1]) * scale4,
        }
        seeds4 = make_seeds(prob4, rng, n_rand=2, extra_seeds=extra4)
        res4, bv4 = run_suite_for(
            prob4, objectives_full, seeds4, None, rng,
            fw_iters=6, admm_iters=220, polish_iters=180, tangent_iters=12,
            label=f"d4_full_{tag}", r=1.0, beta=2.0,
        )
        report["runs"][f"d4_full_{tag}"] = res4
        if tag == "theta":
            best_d4_theta = bv4
        print(
            f"  d4 {tag}: Phi>={res4['objectives']['Phi']['verification']['Phi']:.10f} "
            f"Psi>={res4['objectives']['Psi']['verification']['Psi']:.10f} "
            f"minE<={res4['objectives']['neg_E_edge']['verification']['E_edge']:.10f} "
            f"maxE>={res4['objectives']['E_edge']['verification']['E_edge']:.10f} "
            f"B1>={res4['objectives']['B1_mass']['verification']['B1_mass']:.10f} "
            f"PhiBohr>={res4['objectives']['Phi_bohr']['verification']['Phi_bohr']:.10f} "
            f"PhiCos>={res4['objectives']['Phi_cos']['verification']['Phi_cos']:.10f} "
            f"({res4['elapsed_s']}s)",
            flush=True,
        )

    # 3. Independent HiGHS LP Frank-Wolfe cross-check at d=4, vartheta
    print("3. HiGHS LP Frank-Wolfe cross-check at d=4 vartheta...", flush=True)
    prob4t = FaceProblem(4, THETA_C7)
    A_eq, b_eq, A_ub, b_ub = build_d4_lp_oracle(prob4t)
    x_phi_fw, cc_phi = fw_highs_cross_check(prob4t, "Phi", best_d4_theta["Phi"], A_eq, b_eq, A_ub, b_ub, n_iters=6)
    x_psi_fw, cc_psi = fw_highs_cross_check(prob4t, "Psi", best_d4_theta["Psi"], A_eq, b_eq, A_ub, b_ub, n_iters=3)
    x_nege_fw, cc_nege = fw_highs_cross_check(prob4t, "neg_E_edge", best_d4_theta["neg_E_edge"], A_eq, b_eq, A_ub, b_ub, n_iters=2)
    report["cross_checks"]["d4_theta_FW_Phi"] = cc_phi
    report["cross_checks"]["d4_theta_FW_Psi"] = cc_psi
    report["cross_checks"]["d4_theta_FW_neg_E_edge"] = cc_nege
    best_d4_theta["Phi"] = x_phi_fw  # use strongest d=4 Phi for tensor lift into d=5
    print(f"  d4 HiGHS FW Phi:      {cc_phi['start_val']:.10f} -> {cc_phi['final_val']:.10f} ({cc_phi['elapsed_s']}s)", flush=True)
    print(f"  d4 HiGHS FW Psi:      {cc_psi['start_val']:.10f} -> {cc_psi['final_val']:.10f} ({cc_psi['elapsed_s']}s)", flush=True)
    print(f"  d4 HiGHS FW minE_ub:  {-cc_nege['start_val']:.10f} -> {-cc_nege['final_val']:.10f} ({cc_nege['elapsed_s']}s)", flush=True)

    # 4. d=5 full space at vartheta and rho=3.30
    best_d5_theta: dict[str, np.ndarray] = {}
    for rho, tag in [(THETA_C7, "theta"), (RHO_SLICE, "rho3.30")]:
        print(f"4. d=5 full space ({tag})...", flush=True)
        prob5 = FaceProblem(5, rho)
        scale5 = (rho / THETA_C7) ** 5
        extra5 = {
            "tensor_x4_x_u1": tensor_prod(best_d4_theta["Phi"], best_small[1]) * scale5,
        }
        seeds5 = make_seeds(prob5, rng, n_rand=1, extra_seeds=extra5)
        res5, bv5 = run_suite_for(
            prob5, objectives_full, seeds5, None, rng,
            fw_iters=4, admm_iters=160 if tag == "theta" else 130,
            polish_iters=120, tangent_iters=6,
            label=f"d5_full_{tag}", r=1.0, beta=2.0,
        )
        report["runs"][f"d5_full_{tag}"] = res5
        if tag == "theta":
            best_d5_theta = bv5
        print(
            f"  d5 {tag}: Phi>={res5['objectives']['Phi']['verification']['Phi']:.10f} "
            f"Psi>={res5['objectives']['Psi']['verification']['Psi']:.10f} "
            f"minE<={res5['objectives']['neg_E_edge']['verification']['E_edge']:.10f} "
            f"maxE>={res5['objectives']['E_edge']['verification']['E_edge']:.10f} "
            f"B1>={res5['objectives']['B1_mass']['verification']['B1_mass']:.10f} "
            f"PhiBohr>={res5['objectives']['Phi_bohr']['verification']['Phi_bohr']:.10f} "
            f"({res5['elapsed_s']}s)",
            flush=True,
        )

    # 5. d=6 structured subspaces (S_6 x Z_2, cyclic-H) + full-space pilot
    inv6, cnt6 = build_sd_orbits(6, include_inv=True)
    def proj_sd6(x: np.ndarray) -> np.ndarray:
        vals = np.bincount(inv6, weights=x.ravel()) / cnt6
        return vals[inv6].reshape((7,) * 6)
    def proj_h6(x: np.ndarray) -> np.ndarray:
        return avg_subgroup_1d(x, g6)

    for rho, tag in [(THETA_C7, "theta"), (RHO_SLICE, "rho3.30")]:
        prob6 = FaceProblem(6, rho)
        scale6 = (rho / THETA_C7) ** 6
        print(f"5. d=6 S_6xZ_2 subspace ({tag})...", flush=True)
        seeds6_sd = make_seeds(prob6, rng, n_rand=1, sym_proj=proj_sd6, include_record=False)
        res6_sd, _ = run_suite_for(
            prob6, objectives_d67, seeds6_sd, proj_sd6, rng,
            fw_iters=3, admm_iters=110, polish_iters=90, tangent_iters=0,
            label=f"d6_SdZ2_{tag}", r=1.0, beta=2.0,
        )
        report["runs"][f"d6_SdZ2_{tag}"] = res6_sd
        print(
            f"  d6 SdZ2 {tag}: Phi>={res6_sd['objectives']['Phi']['verification']['Phi']:.10f} "
            f"Psi>={res6_sd['objectives']['Psi']['verification']['Psi']:.10f} "
            f"minE<={res6_sd['objectives']['neg_E_edge']['verification']['E_edge']:.10f} "
            f"({res6_sd['elapsed_s']}s)",
            flush=True,
        )

        print(f"5. d=6 cyclic-H subspace ({tag})...", flush=True)
        seeds6_h = make_seeds(prob6, rng, n_rand=1, sym_proj=proj_h6, include_record=False)
        res6_h, _ = run_suite_for(
            prob6, objectives_d67, seeds6_h, proj_h6, rng,
            fw_iters=3, admm_iters=110, polish_iters=90, tangent_iters=0,
            label=f"d6_cyclicH_{tag}", r=1.0, beta=2.0,
        )
        report["runs"][f"d6_cyclicH_{tag}"] = res6_h
        print(
            f"  d6 cyclicH {tag}: Phi>={res6_h['objectives']['Phi']['verification']['Phi']:.10f} "
            f"Psi>={res6_h['objectives']['Psi']['verification']['Psi']:.10f} "
            f"minE<={res6_h['objectives']['neg_E_edge']['verification']['E_edge']:.10f} "
            f"({res6_h['elapsed_s']}s)",
            flush=True,
        )

        print(f"5. d=6 full-space pilot ({tag})...", flush=True)
        extra6 = {
            "tensor_x5_x_u1": tensor_prod(best_d5_theta["Phi"], best_small[1]) * scale6,
        }
        seeds6_full = make_seeds(prob6, rng, n_rand=0, extra_seeds=extra6, include_record=True)
        res6_full, _ = run_suite_for(
            prob6, ["Phi", "Psi", "neg_E_edge", "B1_mass"], seeds6_full, None, rng,
            fw_iters=2, admm_iters=90, polish_iters=80, tangent_iters=0,
            label=f"d6_full_pilot_{tag}", r=1.0, beta=2.0,
        )
        report["runs"][f"d6_full_pilot_{tag}"] = res6_full
        print(
            f"  d6 full_pilot {tag}: Phi>={res6_full['objectives']['Phi']['verification']['Phi']:.10f} "
            f"Psi>={res6_full['objectives']['Psi']['verification']['Psi']:.10f} "
            f"minE<={res6_full['objectives']['neg_E_edge']['verification']['E_edge']:.10f} "
            f"({res6_full['elapsed_s']}s)",
            flush=True,
        )

    # 6. d=7 structured subspaces (S_7 x Z_2, cyclic-H)
    inv7, cnt7 = build_sd_orbits(7, include_inv=True)
    def proj_sd7(x: np.ndarray) -> np.ndarray:
        vals = np.bincount(inv7, weights=x.ravel()) / cnt7
        return vals[inv7].reshape((7,) * 7)
    def proj_h7(x: np.ndarray) -> np.ndarray:
        return avg_subgroup_1d(x, g7)

    for rho, tag in [(THETA_C7, "theta"), (RHO_SLICE, "rho3.30")]:
        prob7 = FaceProblem(7, rho)
        print(f"6. d=7 S_7xZ_2 subspace ({tag})...", flush=True)
        seeds7_sd = make_seeds(prob7, rng, n_rand=0, sym_proj=proj_sd7, include_record=False)
        res7_sd, _ = run_suite_for(
            prob7, ["Phi", "Psi", "neg_E_edge", "B1_mass"], seeds7_sd, proj_sd7, rng,
            fw_iters=2, admm_iters=80, polish_iters=60, tangent_iters=0,
            label=f"d7_SdZ2_{tag}", r=1.0, beta=2.0,
        )
        report["runs"][f"d7_SdZ2_{tag}"] = res7_sd
        print(
            f"  d7 SdZ2 {tag}: Phi>={res7_sd['objectives']['Phi']['verification']['Phi']:.10f} "
            f"Psi>={res7_sd['objectives']['Psi']['verification']['Psi']:.10f} "
            f"minE<={res7_sd['objectives']['neg_E_edge']['verification']['E_edge']:.10f} "
            f"({res7_sd['elapsed_s']}s)",
            flush=True,
        )

        print(f"6. d=7 cyclic-H subspace ({tag})...", flush=True)
        seeds7_h = make_seeds(prob7, rng, n_rand=0, sym_proj=proj_h7, include_record=False)
        res7_h, _ = run_suite_for(
            prob7, ["Phi", "Psi", "neg_E_edge", "B1_mass"], seeds7_h, proj_h7, rng,
            fw_iters=2, admm_iters=80, polish_iters=60, tangent_iters=0,
            label=f"d7_cyclicH_{tag}", r=1.0, beta=2.0,
        )
        report["runs"][f"d7_cyclicH_{tag}"] = res7_h
        print(
            f"  d7 cyclicH {tag}: Phi>={res7_h['objectives']['Phi']['verification']['Phi']:.10f} "
            f"Psi>={res7_h['objectives']['Psi']['verification']['Psi']:.10f} "
            f"minE<={res7_h['objectives']['neg_E_edge']['verification']['E_edge']:.10f} "
            f"({res7_h['elapsed_s']}s)",
            flush=True,
        )

    # Exact w(chi) - 2^d sign-flip analysis on b=1 mode (3,0,...,0)
    for d in (1, 2, 3, 4, 5, 6, 7):
        w_b1 = (4.0 ** (d - 1)) * (4.0 * math.cos(3.0 * math.pi / 7.0) ** 2)
        two_d = 2.0 ** d
        report["sign_flip_analysis"][f"d{d}"] = {
            "w_b1_single": w_b1,
            "two_pow_d": two_d,
            "diff_w_minus_2d": w_b1 - two_d,
            "ratio_w_over_2d": w_b1 / two_d,
        }

    # Global residual summary across ALL reported best points
    max_sum_err = 0.0
    max_clq_viol = 0.0
    max_b0_err_theta = 0.0
    max_q_excess_slice = -1e9
    max_e_edge_diff_AB = 0.0
    max_q_diff_AB = 0.0
    max_dft_diff_AB = 0.0
    for rname, rdata in report["runs"].items():
        is_th = rdata["is_theta"]
        for _oname, odata in rdata["objectives"].items():
            v = odata["verification"]
            max_sum_err = max(max_sum_err, v["sum_err"])
            max_clq_viol = max(max_clq_viol, v["clique_viol"])
            if is_th:
                max_b0_err_theta = max(max_b0_err_theta, v["b0_max_abs_xhat"])
            else:
                max_q_excess_slice = max(max_q_excess_slice, v["Q_excess"])
            pb = v.get("path_b", {})
            max_e_edge_diff_AB = max(max_e_edge_diff_AB, pb.get("E_edge_diff_AB", 0.0))
            max_q_diff_AB = max(max_q_diff_AB, pb.get("Q_diff_AB", 0.0))
            max_dft_diff_AB = max(max_dft_diff_AB, pb.get("dft_diff_AB", 0.0))
    for _cname, cdata in report["cross_checks"].items():
        v = cdata["verification"]
        max_sum_err = max(max_sum_err, v["sum_err"])
        max_clq_viol = max(max_clq_viol, v["clique_viol"])
        max_b0_err_theta = max(max_b0_err_theta, v["b0_max_abs_xhat"])
        pb = v.get("path_b", {})
        max_e_edge_diff_AB = max(max_e_edge_diff_AB, pb.get("E_edge_diff_AB", 0.0))
        max_q_diff_AB = max(max_q_diff_AB, pb.get("Q_diff_AB", 0.0))
        max_dft_diff_AB = max(max_dft_diff_AB, pb.get("dft_diff_AB", 0.0))

    report["global_residual_summary"] = {
        "max_sum_err": max_sum_err,
        "max_clique_viol": max_clq_viol,
        "max_b0_abs_xhat_theta": max_b0_err_theta,
        "max_Q_excess_slice": max_q_excess_slice,
        "max_E_edge_diff_AB": max_e_edge_diff_AB,
        "max_Q_diff_AB": max_q_diff_AB,
        "max_dft_diff_AB": max_dft_diff_AB,
    }
    report["meta"]["total_elapsed_s"] = round(time.monotonic() - t_start, 3)

    out_path = OUT_DIR / "output.json"
    out_path.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(f"DONE in {report['meta']['total_elapsed_s']}s -> {out_path}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
