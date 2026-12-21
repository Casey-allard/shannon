#!/usr/bin/env python3
"""Global projected-gradient / Frank-Wolfe / coordinate-ascent optimization on
P_d(vartheta) and P_d(3.30) for d=4,5 (full space) and d=6,7 (structured
symmetric subspaces + full-space d=6 pilot), extending commit 380d7f28.

All reported objective values are feasible-point bounds certified on ALL 7^d
coordinates via two independent verification paths:
  - Path A: np.fft.fftn + separable rolling-sum clique incidence
  - Path B: explicit 1D DFT/K_Lov matrix mode-by-mode contraction + FFT
            circular convolution + Fourier Plancherel check for E_edge.

Objectives evaluated over P_d(rho):
  - Phi_d(x)       = sum(x^2) / rho^d                 [maximize -> lower bound]
  - Psi_d(x)       = sum(y^2) / (2*rho)^d             [maximize -> lower bound]
  - E_edge(x)      = Psi_d(x) - Phi_d(x) >= 0         [minimize -> upper bound on min;
                                                       maximize -> lower bound on max]
  - B1_mass(x)     = (1/7^d) sum_{b=1} |xhat|^2/rho^d [maximize -> lower bound]
  - Phi_bohr(x)    = Phi_d(x) + B1_mass(x)            [maximize -> lower bound]
  - Phi_cos(x)     = Phi_d(x) + 0.5*Re(xhat(3e_1))/rho^d [maximize -> lower bound]

Run with:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  python3 -B -W error script.py
"""
from __future__ import annotations

import json
import math
import os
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
    d = x.ndim
    for ax in range(d):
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


def build_sd_orbits(d: int, include_inv: bool = False) -> tuple[np.ndarray, np.ndarray]:
    """Return (inv_idx, counts) for S_d (and optionally v -> -v) orbits on Z_7^d.

    For any tensor x of shape (7,)*d, orbit-averaging is:
      vals = np.bincount(inv_idx, weights=x.ravel()) / counts
      x_avg = vals[inv_idx].reshape((7,)*d)
    """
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
    # Encode base-7 integer key (7^7 = 823543 fits comfortably in int64)
    pows = (7 ** np.arange(d, dtype=np.int64))
    keys = canon.astype(np.int64) @ pows
    _, inv_idx, counts = np.unique(keys, return_inverse=True, return_counts=True)
    return inv_idx.astype(np.int32), counts.astype(float)


def avg_subgroup_1d(x: np.ndarray, gen: tuple[int, ...]) -> np.ndarray:
    """Average tensor x over the cyclic subgroup <gen> of order 7 in Z_7^d."""
    acc = np.zeros_like(x)
    d = x.ndim
    for t in range(7):
        shifts = tuple((-(t * g)) % 7 for g in gen)
        acc += np.roll(x, shift=shifts, axis=tuple(range(d)))
    return acc / 7.0


def avg_subgroup_2d(x: np.ndarray, g1: tuple[int, ...], g2: tuple[int, ...]) -> np.ndarray:
    """Average tensor x over rank-2 subgroup <g1, g2> of order 49 in Z_7^d."""
    return avg_subgroup_1d(avg_subgroup_1d(x, g1), g2)


def make_coset_seed(d: int, rho: float, a: tuple[int, ...], shift: int = 0) -> np.ndarray:
    """Indicator of hyperplane {v : a.v = shift mod 7} scaled to sum rho^d."""
    shape = (7,) * d
    coords = np.indices(shape, dtype=np.int64)
    dot = np.zeros(shape, dtype=np.int64)
    for j in range(d):
        dot += a[j] * coords[j]
    ind = ((dot % 7) == (shift % 7)).astype(float)
    return ind * (rho ** d / ind.sum())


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
        verts = data["vertices"]
        for v in verts:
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
    """Quickly verify a binary array is an independent set of C_7^{boxtimes d}."""
    y = clique_sum_roll(ind)
    # Two distinct vertices are adjacent iff they share a 2^d clique
    # Equivalently, sum_v y_v^2 == 2^d * sum_v ind_v for binary ind
    s = float(ind.sum())
    e_sum = float(np.sum(y * y)) - (2 ** ind.ndim) * s
    return {"size": int(round(s)), "edge_overlap_sum": e_sum, "clique_max": float(y.max())}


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
        self.b1_mask = (b_counts == 1)
        self.f_b0nz = self.fmodes[self.b0_nonzero_mask]

        # Precompute FFT of 1_{0,1}^d for independent Path B clique convolution
        k_ind = np.zeros(self.shape, dtype=float)
        sl01 = tuple(slice(0, 2) for _ in range(self.d))
        k_ind[sl01] = 1.0
        # For y_v = sum_{e in {0,1}^d} x_{v+e}, correlation is xhat * conj(khat)
        self.k_ind_conj_fft = np.conj(np.fft.fftn(k_ind))

        # Fixed Bohr mode chi* = (3, 0, ..., 0)
        cos_grid = np.indices(self.shape, dtype=float)[0]
        self.cos_e1 = np.cos(2.0 * math.pi * 3.0 * cos_grid / 7.0)
        # Note: Re(xhat(3,0,...,0)) = sum_v x_v cos(2*pi*3*v_0/7)

        # Scaled w_diff = (w - 2^d) / ((2*rho)^d * N) for E_edge Fourier form
        self.w_edge_coeff = (self.wmodes - float(2 ** self.d)) / (self.two_rho_d * self.N)
        self.w_psi_coeff = self.wmodes / (self.two_rho_d * self.N)

    def proj_Q(self, x: np.ndarray) -> np.ndarray:
        """Exact Euclidean orthogonal projection onto Q_d(rho)."""
        xh = np.fft.fftn(x)
        xh[(0,) * self.d] = self.sigma
        if self.is_theta:
            xh[self.b0_nonzero_mask] = 0.0
        else:
            v = xh[self.b0_nonzero_mask]
            v2 = (v.real * v.real + v.imag * v.imag)
            f = self.f_b0nz
            q0 = float(np.dot(f, v2))
            if q0 > self.rhs_b0:
                if self.rhs_b0 <= 0.0:
                    xh[self.b0_nonzero_mask] = 0.0
                else:
                    # Find unique mu > 0 such that sum f*v2 / (1 + 2*mu*f)^2 = rhs_b0
                    lo = 0.0
                    hi = 1.0
                    while float(np.dot(f, v2 / ((1.0 + 2.0 * hi * f) ** 2))) > self.rhs_b0:
                        hi *= 2.0
                        if hi > 1e18:
                            break
                    for _ in range(70):
                        mid = 0.5 * (lo + hi)
                        val = float(np.dot(f, v2 / ((1.0 + 2.0 * mid * f) ** 2)))
                        if val > self.rhs_b0:
                            lo = mid
                        else:
                            hi = mid
                        if abs(val - self.rhs_b0) <= 1e-13 * max(1.0, self.rhs_b0):
                            break
                    mu = 0.5 * (lo + hi)
                    xh[self.b0_nonzero_mask] = v / (1.0 + 2.0 * mu * f)
        return np.fft.ifftn(xh).real

    def proj_Q_and_nonneg(self, x: np.ndarray, n_iters: int = 8,
                          sym_proj: Callable[[np.ndarray], np.ndarray] | None = None) -> np.ndarray:
        """Dykstra projection onto R_+^N cap Q_d(rho) (cap optional symmetry subspace)."""
        z = x.copy()
        if sym_proj is not None:
            z = sym_proj(z)
        p = np.zeros_like(z)
        q = np.zeros_like(z)
        for _ in range(n_iters):
            y = np.maximum(0.0, z + p)
            p = z + p - y
            z = self.proj_Q(y + q)
            if sym_proj is not None:
                z = sym_proj(z)
            q = y + q - z
            if float(np.min(z)) >= -1e-12:
                break
        return z

    def certify_feasible(self, x_raw: np.ndarray,
                         sym_proj: Callable[[np.ndarray], np.ndarray] | None = None,
                         safety: float = 1e-13) -> tuple[np.ndarray, float]:
        """Strictly feasible point in P_d(rho) via proj_Q + minimal blend with uniform."""
        x = x_raw.copy()
        if sym_proj is not None:
            x = sym_proj(x)
        x = self.proj_Q(x)
        if sym_proj is not None:
            x = sym_proj(x)
        # Re-verify Q after sym_proj (commutes, only removes roundoff)
        x = self.proj_Q(x)

        u = self.uniform
        u_val = self.u_val
        u_cmax = (2.0 * self.rho / 7.0) ** self.d

        t = 0.0
        xmin = float(x.min())
        if xmin < 0.0:
            t_neg = (-xmin + safety) / (u_val - xmin + safety)
            t = max(t, t_neg)
        y = clique_sum_roll(x)
        ymax = float(y.max())
        if ymax > 1.0:
            t_clq = (ymax - 1.0 + safety) / (ymax - u_cmax + safety)
            t = max(t, t_clq)
        if t > 0.0:
            t = min(1.0, t * (1.0 + 1e-6) + safety)
            x = (1.0 - t) * x + t * u
        # One tiny check if Q drifted slightly
        if not self.is_theta:
            xh = np.fft.fftn(x)
            v = xh[self.b0_nonzero_mask]
            q0 = float(np.dot(self.f_b0nz, v.real * v.real + v.imag * v.imag))
            if q0 > self.rhs_b0:
                # Blend further toward u (where q0=0)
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
            # Maximize -E_edge(x) = Phi(x) - Psi(x)
            def val(x: np.ndarray) -> float:
                y = clique_sum_roll(x)
                return float(np.sum(x * x)) / sig - float(np.sum(y * y)) / two_rho_d
            def grad(x: np.ndarray) -> np.ndarray:
                y = clique_sum_roll(x)
                return (2.0 / sig) * x - (2.0 / two_rho_d) * clique_adj_roll(y)
            return val, grad

        if name == "E_edge":
            # Maximize E_edge(x) = Psi(x) - Phi(x)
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
            # Coupled Booleanity + b=1 Bohr energy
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
            # Booleanity coupled with single b=1 Bohr cosine amplitude Re(xhat(3e_1))/rho^d
            alpha = 0.5
            def val(x: np.ndarray) -> float:
                return (float(np.sum(x * x)) + alpha * float(np.sum(cos_e1 * x))) / sig
            def grad(x: np.ndarray) -> np.ndarray:
                return (2.0 * x + alpha * cos_e1) / sig
            return val, grad

        raise ValueError(f"Unknown objective: {name}")

    def verify_dual(self, x: np.ndarray, do_path_b: bool = True) -> dict[str, Any]:
        """Dual-implementation verification (Path A: FFT+roll, Path B: matrix+conv)."""
        # Path A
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

        # Bohr diagnostics from FFT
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
            # Independent Path B: explicit 1D DFT matrix contraction, explicit K_Lov contraction, FFT clique conv
            y_b = np.fft.ifftn(xh_a * self.k_ind_conj_fft).real
            clique_diff = float(np.max(np.abs(y_a - y_b)))
            psi_b = float(np.sum(y_b * y_b)) / self.two_rho_d
            e_edge_fourier = float(np.sum(self.w_edge_coeff * p2_a))
            e_edge_diff = abs(e_edge_a - e_edge_fourier)

            # For d<=6, explicit K_Lov mode contraction and explicit DFT matrix contraction are fast
            if self.d <= 6:
                kx = mode_contract_tensor(x, K_LOV_1D)
                q_spatial_b = float(np.sum(x * kx))
                q_diff = abs(q_val_a - q_spatial_b)
                xh_b = mode_contract_tensor(x.astype(np.complex128), F7)
                b0_max_b = float(np.max(np.abs(xh_b[self.b0_nonzero_mask])))
                dft_diff = float(np.max(np.abs(xh_a - xh_b)))
            else:
                # At d=7 (N=823,543), explicit 1D matrix contraction is still fast (~0.2s)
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


def optimize_al_pg(
    prob: FaceProblem,
    obj_name: str,
    x0: np.ndarray,
    sym_proj: Callable[[np.ndarray], np.ndarray] | None = None,
    outer_iters: int = 8,
    inner_iters: int = 40,
    mu0: float = 20.0,
    mu_growth: float = 3.0,
    mu_max: float = 5e4,
    dykstra_iters: int = 6,
) -> tuple[np.ndarray, dict[str, Any]]:
    """Augmented-Lagrangian Spectral Projected Gradient (BB step) on P_d(rho)."""
    val_fn, grad_fn = prob.make_objective(obj_name)
    x = prob.proj_Q_and_nonneg(x0, n_iters=max(6, dykstra_iters), sym_proj=sym_proj)
    lam = np.zeros(prob.shape, dtype=float)
    mu = float(mu0)
    # Initial step size scale based on objective norm
    g0 = grad_fn(x)
    g0_norm = float(np.linalg.norm(g0))
    alpha_bb = min(1.0, 0.2 * prob.sigma / max(g0_norm, 1e-12)) if g0_norm > 0 else 1e-2

    history = []
    for k in range(outer_iters):
        def L_val_and_grad(z: np.ndarray) -> tuple[float, np.ndarray]:
            c = clique_sum_roll(z) - 1.0
            t = np.maximum(0.0, lam + mu * c)
            pen = 0.5 / mu * (float(np.sum(t * t)) - float(np.sum(lam * lam)))
            lv = val_fn(z) - pen
            lg = grad_fn(z) - clique_adj_roll(t)
            if sym_proj is not None:
                lg = sym_proj(lg)
            return lv, lg

        lv, lg = L_val_and_grad(x)
        prev_x = None
        prev_g = None
        for it in range(inner_iters):
            if prev_x is not None and prev_g is not None:
                dx = x - prev_x
                dg = lg - prev_g  # maximizing, so Hessian ~ -dg/dx
                denom = float(np.sum(dx * (-dg)))
                if denom > 1e-16:
                    alpha_bb = float(np.sum(dx * dx)) / denom
                else:
                    alpha_bb = min(alpha_bb * 1.5, 10.0)
                alpha_bb = float(np.clip(alpha_bb, 1e-7, 10.0))

            # Nonmonotone / Armijo-like backtracking on the feasible projection arc
            step = alpha_bb
            accepted = False
            x_new = x
            lv_new = lv
            lg_new = lg
            for _bt in range(8):
                cand = prob.proj_Q_and_nonneg(x + step * lg, n_iters=dykstra_iters, sym_proj=sym_proj)
                dvec = cand - x
                dnorm = float(np.linalg.norm(dvec))
                if dnorm < 1e-12:
                    accepted = True
                    x_new = cand
                    lv_new, lg_new = L_val_and_grad(cand)
                    break
                lv_c, lg_c = L_val_and_grad(cand)
                if lv_c >= lv - 1e-12 * (1.0 + abs(lv)):
                    accepted = True
                    x_new = cand
                    lv_new = lv_c
                    lg_new = lg_c
                    break
                step *= 0.4
            if not accepted:
                break
            prev_x = x
            prev_g = lg
            x = x_new
            lv = lv_new
            lg = lg_new
            if float(np.linalg.norm(x - prev_x)) < 1e-9 * max(1.0, float(np.linalg.norm(x))):
                break

        c = clique_sum_roll(x) - 1.0
        cmax = float(c.max())
        lam = np.maximum(0.0, lam + mu * c)
        history.append({"outer": k, "mu": mu, "val_raw": val_fn(x), "clique_viol": max(0.0, cmax)})
        if cmax <= 1e-9 and k >= 3:
            break
        mu = min(mu_max, mu * mu_growth)

    # Final feasible projection polish: tighten clique feasibility without destroying objective
    x_cert, blend_t = prob.certify_feasible(x, sym_proj=sym_proj)
    return x_cert, {"blend_t": blend_t, "outer_steps": len(history), "final_raw_viol": history[-1]["clique_viol"]}


def coordinate_tangent_polish(
    prob: FaceProblem,
    obj_name: str,
    x_init: np.ndarray,
    rng: np.random.Generator,
    n_iters: int = 25,
    sym_proj: Callable[[np.ndarray], np.ndarray] | None = None,
) -> np.ndarray:
    """Feasible-direction tangent polish (gradient + random perturbed directions + exact line search)."""
    val_fn, grad_fn = prob.make_objective(obj_name)
    x = x_init.copy()
    v_best = val_fn(x)
    for it in range(n_iters):
        g = grad_fn(x)
        if it % 3 == 2:
            # Small random perturbation to escape flat saddle/ridge directions
            noise = rng.standard_normal(prob.shape)
            if sym_proj is not None:
                noise = sym_proj(noise)
            g = g + 0.15 * (float(np.linalg.norm(g)) / max(float(np.linalg.norm(noise)), 1e-12)) * noise
        if sym_proj is not None:
            g = sym_proj(g)
        # Project direction onto Q_d(rho) tangent (for theta: exact B0=0, sum=0)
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
        # Compute exact max step keeping x + s*d >= 0 and K(x + s*d) <= 1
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
            # Try projecting x + eps * grad directly and blending with uniform
            continue
        for frac in (0.99, 0.5, 0.25):
            cand = x + (frac * s_max) * dvec
            cand_cert, _t = prob.certify_feasible(cand, sym_proj=sym_proj)
            vc = val_fn(cand_cert)
            if vc > v_best + 1e-13:
                x = cand_cert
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

    # Equality rows: sum = sigma, and cos/sin for conjugate pairs of B0\{0}
    seen = set()
    eq_rows = [np.ones(N, dtype=float)]
    eq_rhs = [prob.sigma]
    b0_vals = (0, 1, 2, 5, 6)
    import itertools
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

    # Clique inequality rows: sum_{e in {0,1}^d} x_{v+e} <= 1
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


def fw_highs_cross_check(prob: FaceProblem, obj_name: str, x_start: np.ndarray, n_iters: int = 3) -> dict[str, Any]:
    """Independent Frank-Wolfe HiGHS LP cross-check starting from AL-PG winner."""
    t0 = time.monotonic()
    val_fn, grad_fn = prob.make_objective(obj_name)
    A_eq, b_eq, A_ub, b_ub = build_d4_lp_oracle(prob)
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
        y = res.x.reshape(prob.shape)
        y_cert, _t = prob.certify_feasible(y)
        vy = val_fn(y_cert)
        # Check exact line search along (1-gam)*x + gam*y_cert (handles non-convex e.g. -E_edge too!)
        best_gam = 0.0
        best_v = v_cur
        for gam in (1.0, 0.5, 0.25, 0.1, 0.05):
            cand = (1.0 - gam) * x + gam * y_cert
            vc = val_fn(cand)
            if vc > best_v + 1e-12:
                best_v = vc
                best_gam = gam
        if best_gam == 0.0:
            hist.append(v_cur)
            break
        x = (1.0 - best_gam) * x + best_gam * y_cert
        v_cur = best_v
        hist.append(v_cur)
    ver = prob.verify_dual(x, do_path_b=True)
    return {
        "objective": obj_name,
        "start_val": hist[0],
        "final_val": hist[-1],
        "history": hist,
        "elapsed_s": round(time.monotonic() - t0, 3),
        "verification": ver,
    }


def make_seeds(prob: FaceProblem, rng: np.random.Generator, n_rand: int,
               extra_seeds: dict[str, np.ndarray] | None = None,
               sym_proj: Callable[[np.ndarray], np.ndarray] | None = None) -> list[tuple[str, np.ndarray]]:
    """Build diverse initial points in (or near) P_d(rho)."""
    seeds: list[tuple[str, np.ndarray]] = []
    if extra_seeds:
        for k, v in extra_seeds.items():
            seeds.append((k, v.copy()))
    # Record code indicator seed (if available)
    rec = load_record_code_indicator(prob.d)
    if rec is not None and sym_proj is None:
        seeds.append((f"record_code_d{prob.d}", rec * (prob.sigma / rec.sum())))
    # Dual-face cosine product wave at frequency b=3 (genuinely outside B0)
    coords = np.indices(prob.shape, dtype=float)
    w_prod = np.ones(prob.shape, dtype=float)
    for j in range(prob.d):
        w_prod *= (1.0 + np.cos(2.0 * math.pi * 3.0 * coords[j] / 7.0))
    seeds.append(("face_cos_b3_prod", w_prod * (prob.sigma / w_prod.sum())))
    # Dual-face plane wave at b=3
    w_plane = 1.0 + np.cos(2.0 * math.pi * 3.0 * np.sum(coords, axis=0) / 7.0)
    seeds.append(("face_cos_b3_plane", w_plane * (prob.sigma / w_plane.sum())))
    # Random positive seeds (including sparse exponential)
    for i in range(n_rand):
        if i % 2 == 0:
            r = rng.exponential(scale=1.0, size=prob.shape) ** 2
        else:
            r = rng.uniform(0.0, 1.0, size=prob.shape) ** 3
        if sym_proj is not None:
            r = sym_proj(r)
        r = r * (prob.sigma / r.sum())
        seeds.append((f"rand_{i}", r))
    return seeds


def run_suite_for(
    prob: FaceProblem,
    objectives: list[str],
    seeds: list[tuple[str, np.ndarray]],
    sym_proj: Callable[[np.ndarray], np.ndarray] | None,
    rng: np.random.Generator,
    outer_iters: int,
    inner_iters: int,
    dykstra_iters: int,
    polish_iters: int,
    label: str,
) -> tuple[dict[str, Any], dict[str, np.ndarray]]:
    """Run AL-PG + tangent polish across all objectives and seeds, returning summaries and best vectors."""
    t0 = time.monotonic()
    results: dict[str, Any] = {"label": label, "d": prob.d, "rho": prob.rho, "is_theta": prob.is_theta, "objectives": {}}
    best_vecs: dict[str, np.ndarray] = {}

    for obj_name in objectives:
        val_fn, _ = prob.make_objective(obj_name)
        best_v = -1e30
        best_x = None
        best_seed = ""
        best_meta: dict[str, Any] = {}
        seed_vals = []
        for s_name, s_vec in seeds:
            x_opt, meta = optimize_al_pg(
                prob, obj_name, s_vec, sym_proj=sym_proj,
                outer_iters=outer_iters, inner_iters=inner_iters,
                dykstra_iters=dykstra_iters,
            )
            v = val_fn(x_opt)
            seed_vals.append({"seed": s_name, "val": v, "blend_t": meta["blend_t"]})
            if v > best_v:
                best_v = v
                best_x = x_opt
                best_seed = s_name
                best_meta = meta
        assert best_x is not None
        if polish_iters > 0:
            x_pol = coordinate_tangent_polish(prob, obj_name, best_x, rng, n_iters=polish_iters, sym_proj=sym_proj)
            v_pol = val_fn(x_pol)
            if v_pol > best_v:
                best_x = x_pol
                best_v = v_pol
        ver = prob.verify_dual(best_x, do_path_b=True)
        # Re-read exact reported value from verified vector
        best_vecs[obj_name] = best_x
        out_entry: dict[str, Any] = {
            "best_seed": best_seed,
            "best_val": best_v,
            "al_pg_meta": best_meta,
            "all_seed_vals": seed_vals,
            "verification": ver,
        }
        if obj_name == "neg_E_edge":
            out_entry["E_edge_min_upper_bound"] = -best_v
        results["objectives"][obj_name] = out_entry

    results["elapsed_s"] = round(time.monotonic() - t0, 3)
    return results, best_vecs


def calibration_check(rng: np.random.Generator) -> dict[str, Any]:
    """Quick calibration on C_7^1, C_7^2, C_7^3 at vartheta and C_5^2 exact code."""
    cal: dict[str, Any] = {}
    # C_5^2 exact 5-point code {(t, 2t mod 5)} check
    c5 = np.zeros((5, 5), dtype=float)
    for t in range(5):
        c5[t, (2 * t) % 5] = 1.0
    y5 = clique_sum_roll(c5)
    phi5 = float(np.sum(c5 * c5)) / 5.0
    psi5 = float(np.sum(y5 * y5)) / (4.0 * 5.0)
    cal["C5_sq_exact_code"] = {"Phi": phi5, "Psi": psi5, "E_edge": psi5 - phi5, "clique_max": float(y5.max())}

    # C_7^{1,2,3} quick verification against MASTER_OBSTRUCTION_MAP baselines
    for d in (1, 2, 3):
        prob = FaceProblem(d, THETA_C7)
        seeds = make_seeds(prob, rng, n_rand=6 if d <= 2 else 8)
        res, _ = run_suite_for(
            prob, ["Phi", "Psi", "neg_E_edge"], seeds,
            sym_proj=None, rng=rng,
            outer_iters=9, inner_iters=45, dykstra_iters=8, polish_iters=20,
            label=f"cal_C7_d{d}_theta",
        )
        cal[f"C7_d{d}_theta"] = {
            "Phi_lb": res["objectives"]["Phi"]["verification"]["Phi"],
            "Psi_lb": res["objectives"]["Psi"]["verification"]["Psi"],
            "E_edge_min_ub": res["objectives"]["neg_E_edge"]["verification"]["E_edge"],
            "Phi_clique_viol": res["objectives"]["Phi"]["verification"]["clique_viol"],
            "Phi_b0_max": res["objectives"]["Phi"]["verification"]["b0_max_abs_xhat"],
            "Phi_E_edge_diff_AB": res["objectives"]["Phi"]["verification"]["path_b"]["E_edge_diff_AB"],
        }
    return cal


def tensor_prod(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Kronecker/tensor product of two arrays preserving shape."""
    return np.multiply.outer(a, b)


def main() -> int:
    t_start = time.monotonic()
    rng = np.random.default_rng(20261220)
    report: dict[str, Any] = {
        "meta": {
            "agent": "p3_w20",
            "pod": "pod3_globald",
            "theta_C7": THETA_C7,
            "rho_slice": RHO_SLICE,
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
        "calibration": {},
        "runs": {},
        "cross_checks": {},
    }

    # Verify staged record codes (independent set sanity)
    for d in (4, 5, 6, 7):
        ind = load_record_code_indicator(d)
        if ind is not None:
            report["record_codes_check"][f"d{d}"] = check_independent_set(ind)

    # 1. Calibration C5^2, C7^1, C7^2, C7^3
    print("Running calibration checks (C5^2, C7 d=1,2,3)...", flush=True)
    report["calibration"] = calibration_check(rng)
    for k, v in report["calibration"].items():
        print(f"  CAL {k}: {v}", flush=True)

    # Keep best d=1,2,3 vectors for tensor lifting into d=4,5,6,7
    best_small: dict[int, np.ndarray] = {}
    for d in (1, 2, 3):
        p = FaceProblem(d, THETA_C7)
        s = make_seeds(p, rng, n_rand=5)
        _, bv = run_suite_for(p, ["Phi"], s, None, rng, 8, 40, 8, 15, f"lift_d{d}")
        best_small[d] = bv["Phi"]

    objectives_full = ["Phi", "Psi", "neg_E_edge", "E_edge", "B1_mass", "Phi_bohr", "Phi_cos"]
    objectives_sub = ["Phi", "Psi", "neg_E_edge", "B1_mass", "Phi_bohr", "Phi_cos"]

    # 2. d=4 full space: P_4(vartheta) and P_4(3.30)
    best_d4_theta: dict[str, np.ndarray] = {}
    best_d4_slice: dict[str, np.ndarray] = {}
    for rho, tag in [(THETA_C7, "theta"), (RHO_SLICE, "rho3.30")]:
        print(f"Running d=4 full space at {tag}...", flush=True)
        prob4 = FaceProblem(4, rho)
        scale4 = (rho / THETA_C7) ** 4
        extra4 = {
            "tensor_u1_pow4": tensor_prod(tensor_prod(best_small[1], best_small[1]), tensor_prod(best_small[1], best_small[1])) * scale4,
            "tensor_x2_pow2": tensor_prod(best_small[2], best_small[2]) * scale4,
            "tensor_x3_x_u1": tensor_prod(best_small[3], best_small[1]) * scale4,
        }
        seeds4 = make_seeds(prob4, rng, n_rand=6, extra_seeds=extra4)
        res4, bv4 = run_suite_for(
            prob4, objectives_full, seeds4, None, rng,
            outer_iters=9, inner_iters=45, dykstra_iters=8, polish_iters=25,
            label=f"d4_full_{tag}",
        )
        report["runs"][f"d4_full_{tag}"] = res4
        if tag == "theta":
            best_d4_theta = bv4
        else:
            best_d4_slice = bv4
        print(
            f"  d4 {tag}: Phi>={res4['objectives']['Phi']['verification']['Phi']:.10f} "
            f"Psi>={res4['objectives']['Psi']['verification']['Psi']:.10f} "
            f"minE<={res4['objectives']['neg_E_edge']['verification']['E_edge']:.10f} "
            f"maxE>={res4['objectives']['E_edge']['verification']['E_edge']:.10f} "
            f"B1>={res4['objectives']['B1_mass']['verification']['B1_mass']:.10f} "
            f"({res4['elapsed_s']}s)",
            flush=True,
        )

    # Dual-solver cross-check at d=4, rho=vartheta using independent HiGHS Frank-Wolfe LP
    print("Running independent HiGHS Frank-Wolfe cross-check at d=4 vartheta...", flush=True)
    prob4t = FaceProblem(4, THETA_C7)
    # Run 3 FW steps on Phi and 2 on Psi to verify AL-PG and check if LP oracle can improve further!
    report["cross_checks"]["d4_theta_FW_Phi"] = fw_highs_cross_check(prob4t, "Phi", best_d4_theta["Phi"], n_iters=3)
    report["cross_checks"]["d4_theta_FW_Psi"] = fw_highs_cross_check(prob4t, "Psi", best_d4_theta["Psi"], n_iters=2)
    print(
        f"  d4 FW cross-check Phi: {report['cross_checks']['d4_theta_FW_Phi']['start_val']:.10f} "
        f"-> {report['cross_checks']['d4_theta_FW_Phi']['final_val']:.10f} "
        f"({report['cross_checks']['d4_theta_FW_Phi']['elapsed_s']}s)",
        flush=True,
    )
    print(
        f"  d4 FW cross-check Psi: {report['cross_checks']['d4_theta_FW_Psi']['start_val']:.10f} "
        f"-> {report['cross_checks']['d4_theta_FW_Psi']['final_val']:.10f} "
        f"({report['cross_checks']['d4_theta_FW_Psi']['elapsed_s']}s)",
        flush=True,
    )

    # 3. d=5 full space: P_5(vartheta) and P_5(3.30)
    best_d5_theta: dict[str, np.ndarray] = {}
    for rho, tag in [(THETA_C7, "theta"), (RHO_SLICE, "rho3.30")]:
        print(f"Running d=5 full space at {tag}...", flush=True)
        prob5 = FaceProblem(5, rho)
        scale5 = (rho / THETA_C7) ** 5
        extra5 = {
            "tensor_x4_x_u1": tensor_prod(best_d4_theta["Phi"], best_small[1]) * scale5,
            "tensor_x3_x_x2": tensor_prod(best_small[3], best_small[2]) * scale5,
            "tensor_u1_pow5": tensor_prod(tensor_prod(best_small[2], best_small[2]), best_small[1]) * scale5,
        }
        seeds5 = make_seeds(prob5, rng, n_rand=3, extra_seeds=extra5)
        res5, bv5 = run_suite_for(
            prob5, objectives_full, seeds5, None, rng,
            outer_iters=7, inner_iters=32, dykstra_iters=6, polish_iters=15,
            label=f"d5_full_{tag}",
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
            f"({res5['elapsed_s']}s)",
            flush=True,
        )

    # 4. d=6: (a) S_d-symmetric subspace, (b) cyclic independent subgroup H=<(1,2,3,1,2,3)>, (c) full-space pilot
    inv6, cnt6 = build_sd_orbits(6, include_inv=True)
    def proj_sd6(x: np.ndarray) -> np.ndarray:
        vals = np.bincount(inv6, weights=x.ravel()) / cnt6
        return vals[inv6].reshape((7,) * 6)
    def proj_h6(x: np.ndarray) -> np.ndarray:
        return avg_subgroup_1d(x, (1, 2, 3, 1, 2, 3))

    for rho, tag in [(THETA_C7, "theta"), (RHO_SLICE, "rho3.30")]:
        prob6 = FaceProblem(6, rho)
        scale6 = (rho / THETA_C7) ** 6
        # (a) S_6 x Z_2 symmetric subspace
        print(f"Running d=6 S_6xZ_2 subspace at {tag}...", flush=True)
        seeds6_sd = make_seeds(prob6, rng, n_rand=3, sym_proj=proj_sd6)
        res6_sd, _ = run_suite_for(
            prob6, ["Phi", "Psi", "neg_E_edge", "B1_mass", "Phi_bohr"], seeds6_sd, proj_sd6, rng,
            outer_iters=7, inner_iters=30, dykstra_iters=6, polish_iters=10,
            label=f"d6_SdZ2_{tag}",
        )
        report["runs"][f"d6_SdZ2_{tag}"] = res6_sd
        print(
            f"  d6 SdZ2 {tag}: Phi>={res6_sd['objectives']['Phi']['verification']['Phi']:.10f} "
            f"Psi>={res6_sd['objectives']['Psi']['verification']['Psi']:.10f} "
            f"minE<={res6_sd['objectives']['neg_E_edge']['verification']['E_edge']:.10f} "
            f"({res6_sd['elapsed_s']}s)",
            flush=True,
        )

        # (b) Cyclic subgroup H=<(1,2,3,1,2,3)> (order 7, avoids {-1,0,1}^6 for all nonzero multiples!)
        print(f"Running d=6 cyclic-H subspace at {tag}...", flush=True)
        seeds6_h = make_seeds(prob6, rng, n_rand=2, sym_proj=proj_h6)
        res6_h, _ = run_suite_for(
            prob6, ["Phi", "Psi", "neg_E_edge", "B1_mass", "Phi_bohr"], seeds6_h, proj_h6, rng,
            outer_iters=6, inner_iters=25, dykstra_iters=5, polish_iters=8,
            label=f"d6_cyclicH_{tag}",
        )
        report["runs"][f"d6_cyclicH_{tag}"] = res6_h
        print(
            f"  d6 cyclicH {tag}: Phi>={res6_h['objectives']['Phi']['verification']['Phi']:.10f} "
            f"Psi>={res6_h['objectives']['Psi']['verification']['Psi']:.10f} "
            f"minE<={res6_h['objectives']['neg_E_edge']['verification']['E_edge']:.10f} "
            f"({res6_h['elapsed_s']}s)",
            flush=True,
        )

        # (c) Full-space d=6 pilot seeded from tensor lift + record code + b=3 face wave
        print(f"Running d=6 full-space pilot at {tag}...", flush=True)
        extra6 = {
            "tensor_x5_x_u1": tensor_prod(best_d5_theta["Phi"], best_small[1]) * scale6,
            "tensor_x3_x_x3": tensor_prod(best_small[3], best_small[3]) * scale6,
        }
        seeds6_full = make_seeds(prob6, rng, n_rand=1, extra_seeds=extra6)
        res6_full, _ = run_suite_for(
            prob6, ["Phi", "Psi", "neg_E_edge", "B1_mass", "Phi_bohr"], seeds6_full, None, rng,
            outer_iters=6, inner_iters=22, dykstra_iters=5, polish_iters=6,
            label=f"d6_full_pilot_{tag}",
        )
        report["runs"][f"d6_full_pilot_{tag}"] = res6_full
        print(
            f"  d6 full_pilot {tag}: Phi>={res6_full['objectives']['Phi']['verification']['Phi']:.10f} "
            f"Psi>={res6_full['objectives']['Psi']['verification']['Psi']:.10f} "
            f"minE<={res6_full['objectives']['neg_E_edge']['verification']['E_edge']:.10f} "
            f"({res6_full['elapsed_s']}s)",
            flush=True,
        )

    # 5. d=7 structured symmetric subspaces: (a) S_7 x Z_2, (b) cyclic H=<(1,2,3,1,2,3,1)>
    inv7, cnt7 = build_sd_orbits(7, include_inv=True)
    def proj_sd7(x: np.ndarray) -> np.ndarray:
        vals = np.bincount(inv7, weights=x.ravel()) / cnt7
        return vals[inv7].reshape((7,) * 7)
    def proj_h7(x: np.ndarray) -> np.ndarray:
        return avg_subgroup_1d(x, (1, 2, 3, 1, 2, 3, 1))

    for rho, tag in [(THETA_C7, "theta"), (RHO_SLICE, "rho3.30")]:
        prob7 = FaceProblem(7, rho)
        # (a) S_7 x Z_2
        print(f"Running d=7 S_7xZ_2 subspace at {tag}...", flush=True)
        seeds7_sd = make_seeds(prob7, rng, n_rand=2, sym_proj=proj_sd7)
        res7_sd, _ = run_suite_for(
            prob7, ["Phi", "Psi", "neg_E_edge", "B1_mass"], seeds7_sd, proj_sd7, rng,
            outer_iters=5, inner_iters=18, dykstra_iters=4, polish_iters=0,
            label=f"d7_SdZ2_{tag}",
        )
        report["runs"][f"d7_SdZ2_{tag}"] = res7_sd
        print(
            f"  d7 SdZ2 {tag}: Phi>={res7_sd['objectives']['Phi']['verification']['Phi']:.10f} "
            f"Psi>={res7_sd['objectives']['Psi']['verification']['Psi']:.10f} "
            f"minE<={res7_sd['objectives']['neg_E_edge']['verification']['E_edge']:.10f} "
            f"({res7_sd['elapsed_s']}s)",
            flush=True,
        )

        # (b) Cyclic subgroup H=<(1,2,3,1,2,3,1)> (order 7, avoids {-1,0,1}^7)
        print(f"Running d=7 cyclic-H subspace at {tag}...", flush=True)
        # Include coset-friendly b=3 face wave + 1 random
        seeds7_h = make_seeds(prob7, rng, n_rand=1, sym_proj=proj_h7)
        res7_h, _ = run_suite_for(
            prob7, ["Phi", "Psi", "neg_E_edge", "B1_mass"], seeds7_h, proj_h7, rng,
            outer_iters=5, inner_iters=16, dykstra_iters=4, polish_iters=0,
            label=f"d7_cyclicH_{tag}",
        )
        report["runs"][f"d7_cyclicH_{tag}"] = res7_h
        print(
            f"  d7 cyclicH {tag}: Phi>={res7_h['objectives']['Phi']['verification']['Phi']:.10f} "
            f"Psi>={res7_h['objectives']['Psi']['verification']['Psi']:.10f} "
            f"minE<={res7_h['objectives']['neg_E_edge']['verification']['E_edge']:.10f} "
            f"({res7_h['elapsed_s']}s)",
            flush=True,
        )

    # Record-code diagnostic summary for comparison: note tensor product baseline vs direct optimization
    # Also compute exact d=4..5 w(chi) - 2^d sign-flip check on b=1 mode (3,0,...,0)
    sign_flip_table = {}
    for d in (1, 2, 3, 4, 5, 6, 7):
        w_b1 = (4.0 ** (d - 1)) * (4.0 * math.cos(3.0 * math.pi / 7.0) ** 2)
        two_d = 2.0 ** d
        sign_flip_table[f"d{d}"] = {
            "w_b1_single": w_b1,
            "two_pow_d": two_d,
            "diff_w_minus_2d": w_b1 - two_d,
            "ratio_w_over_2d": w_b1 / two_d,
        }
    report["sign_flip_analysis"] = sign_flip_table

    report["meta"]["total_elapsed_s"] = round(time.monotonic() - t_start, 3)

    # Write output.json
    out_path = OUT_DIR / "output.json"
    out_path.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(f"DONE in {report['meta']['total_elapsed_s']}s -> {out_path}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
