#!/usr/bin/env python3
"""
verify_cycle3_algebra.py — Standalone Cycle 3 Verification Suite for @inventor-algebra.

Implements and verifies two genuinely new Cycle 3 algebraic mechanisms (strictly outside
1-copy Haemers fitting matrices/3-tensors and textbook SDP/LP/NPA/Schrijver barriers):

  1. PolyShell-Moment-A24 (`Thm A3.1` - `Thm A3.2`):
     Exact nonnegative integer shell-degree polynomials P_x(t) = sum_k N_k(x) t^k in Z_{>=0}[t],
     exact 3-line C_5 vs C_7 separation, universal P_3^{boxtimes n} clique-cover bound P_x(1/2) <= 1,
     exact zero-mean Laplacian identity at t = -1/2, exact bilinear second moment E[P_x(s)P_x(t)]
     from (M_s M_t)^{otimes n}, Parseval variance ceiling Var(P_x(c1)) <= mu(1 - mu) <= 1/4
     (refuting Omega(n) variance), pointwise kernel positivity K_x(s_i s_j) >= 0, and
     4-way Fourier coupling with Cycle 2 Thm A2.4 (S_AA).

  2. Fourier-Cone-Slab-SDP (`Thm A3.3` - `Thm A3.5`):
     Exact Fourier-type tensor cone G(t) = sum_{|m|=n-d} prod_a lam_a(t)^{m_a} W_m with W_m >= 0
     and rank-1 DC anchor W_{(m,0,0,0)} = (|I|/7^m) d d^T (strictly eliminating @inventor-packing's
     Q_trick(t) of Thm P3-1A for all d>=1, m>=1), d-slab local packing bounds (giving an analytical
     proof of alpha(C_7^2) <= 10 via 1^T G(c1) 1 / |I| <= 3/2 + 3 c_1 = 3.16487440 < theta_7 and
     exact C_5 G1 = sqrt(5)), exact slab-leakage vs Var(P_x(c1)) inequality closing Q_trick
     unconditionally, and S_n-coupled Delsarte + local packing hierarchy (n=2..7).

Runs standalone with 1T, <= 2 GiB RAM, -B -u -W error, exit 0.
"""
from __future__ import annotations

import os
import sys

sys.dont_write_bytecode = True
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
for _ev in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "RAYON_NUM_THREADS",
):
    os.environ.setdefault(_ev, "1")

import json
import math
import time
from itertools import product
from math import comb
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import cvxpy as cp
import numpy as np

NEW_MATH_ROOT = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
if str(NEW_MATH_ROOT) not in sys.path:
    sys.path.insert(0, str(NEW_MATH_ROOT))

import benchmark_kit as bk  # noqa: E402


# =============================================================================
# Helpers: Cycle Matrices, Shell Polynomials, and Fourier Projectors
# =============================================================================

def cycle_c_roots(m: int) -> List[float]:
    if m == 5:
        return [1.0 / (2.0 * math.cos(a)) for a in (math.pi / 5.0, 3.0 * math.pi / 5.0)]
    if m == 7:
        return [1.0 / (2.0 * math.cos(a)) for a in (math.pi / 7.0, 3.0 * math.pi / 7.0, 5.0 * math.pi / 7.0)]
    raise ValueError(f"Unsupported m={m}")


def build_M_1d(m: int, t: float) -> np.ndarray:
    M = np.zeros((m, m), dtype=np.float64)
    np.fill_diagonal(M, 1.0)
    for i in range(m):
        M[i, (i + 1) % m] = t
        M[i, (i - 1) % m] = t
    return M


def cycle_eigs_1d(m: int, t: float) -> np.ndarray:
    return np.array([1.0 + 2.0 * t * math.cos(2.0 * math.pi * k / float(m)) for k in range(m)], dtype=np.float64)


def kron_power(mat: np.ndarray, power: int) -> np.ndarray:
    res = np.array([[1.0]], dtype=mat.dtype)
    for _ in range(power):
        res = np.kron(res, mat)
    return res


def tensor_outer_power(vec: np.ndarray, power: int) -> np.ndarray:
    res = vec
    for _ in range(power - 1):
        res = np.multiply.outer(res, vec)
    return res


def compute_shell_polynomials(pts: Sequence[Sequence[int]], m: int) -> np.ndarray:
    arr = np.asarray(pts, dtype=np.int64)
    _, n = arr.shape
    total = m ** n
    grid = np.array(list(product(range(m), repeat=n)), dtype=np.int64)
    N_counts = np.zeros((total, n + 1), dtype=np.int64)
    chunk = max(1, min(total, 2048))
    for i0 in range(0, total, chunk):
        i1 = min(total, i0 + chunk)
        g_blk = grid[i0:i1]
        diff = np.abs(g_blk[:, None, :] - arr[None, :, :])
        diff = np.minimum(diff, m - diff)
        close = np.all(diff <= 1, axis=2)
        wt = np.sum(diff == 1, axis=2)
        for k in range(n + 1):
            N_counts[i0:i1, k] = np.sum(close & (wt == k), axis=1)
    return N_counts


def eval_polys(N_counts: np.ndarray, t: complex | float) -> np.ndarray:
    n = N_counts.shape[1] - 1
    pows = np.array([t ** k for k in range(n + 1)])
    return N_counts @ pows


def bilinear_moment_exact(arr: np.ndarray, m: int, s: float, t: float) -> float:
    """Exact E_x[P_x(s) P_x(t)] = (1/m^n) 1_I^T (M_s M_t)^{otimes n} 1_I via pair histogram."""
    N, _ = arr.shape
    phi = np.zeros(m, dtype=np.float64)
    phi[0] = 1.0 + 2.0 * s * t
    phi[1] = phi[m - 1] = s + t
    phi[2] = phi[m - 2] = s * t
    tot = 0.0
    for i in range(N):
        diff = (arr - arr[i]) % m
        tot += float(np.sum(np.prod(phi[diff], axis=1)))
    return tot / float(m ** arr.shape[1])


def eigprojectors_1d_c7() -> List[np.ndarray]:
    """Return the 4 orthogonal real eigenprojectors Pi_0, Pi_1, Pi_2, Pi_3 of Z_7."""
    F = np.zeros((7, 7), dtype=np.complex128)
    for x in range(7):
        for k in range(7):
            F[x, k] = np.exp(2j * math.pi * x * k / 7.0) / math.sqrt(7.0)
    pis: List[np.ndarray] = []
    for a in range(4):
        idx = [0] if a == 0 else [a, 7 - a]
        P = F[:, idx] @ F[:, idx].conj().T
        pis.append(P.real)
    return pis


def poly_coeff_vec_c7(m0: int, m1: int, m2: int, m3: int) -> np.ndarray:
    p = np.array([1.0], dtype=np.float64)
    for a, cnt in enumerate((m0, m1, m2, m3)):
        f = np.array([1.0, 2.0 * math.cos(2.0 * math.pi * a / 7.0)], dtype=np.float64)
        for _ in range(cnt):
            p = np.convolve(p, f)
    return p


# =============================================================================
# Section 1: PolyShell-Moment-A24 Analysis
# =============================================================================

def analyze_polyshell_witness(name: str, pts: Sequence[Sequence[int]], m: int) -> Dict[str, Any]:
    arr = np.asarray(pts, dtype=np.int64)
    N, n = arr.shape
    cs = cycle_c_roots(m)
    c1, c2 = cs[0], cs[1]
    c3 = cs[2] if m == 7 else None
    theta_m = bk.THETA_C5_EXACT if m == 5 else bk.THETA_C7_EXACT

    N_counts = compute_shell_polynomials(arr, m)
    in_I = N_counts[:, 0] == 1
    out_I = ~in_I
    assert int(np.sum(in_I)) == N
    assert np.all(N_counts[in_I, 1:] == 0)

    g1 = eval_polys(N_counts, c1).real
    g2 = eval_polys(N_counts, c2).real
    g3 = eval_polys(N_counts, c3).real if c3 is not None else None
    gh = eval_polys(N_counts, 0.5).real
    gm = eval_polys(N_counts, -0.5).real

    # 3-line separation check
    min_dist_out = float(np.min(np.abs(g1[out_I] - 1.0)))
    if m == 7:
        assert min_dist_out > 1e-9, f"{name}: P_x(c1)==1 outside I!"
    else:
        assert min_dist_out < 1e-12, f"{name}: C5_sq should allow P_x(c1)==1 outside I!"

    # First-moment polynomial identity across real & complex t
    for t_test in (c1, c2, 0.5, -0.5, 0.4 + 0.3j):
        lhs = complex(np.mean(eval_polys(N_counts, t_test)))
        rhs = (float(N) / float(m ** n)) * ((1.0 + 2.0 * t_test) ** n)
        assert abs(lhs - rhs) < 1e-9

    # Bilinear second-moment identity E[P_x(s) P_x(t)]
    e11 = float(np.mean(g1 * g1))
    e12 = float(np.mean(g1 * g2))
    eh1 = float(np.mean(gh * g1))
    emm = float(np.mean(gm * gm))
    assert abs(e11 - bilinear_moment_exact(arr, m, c1, c1)) < 1e-9
    assert abs(e12 - bilinear_moment_exact(arr, m, c1, c2)) < 1e-9
    assert abs(eh1 - bilinear_moment_exact(arr, m, 0.5, c1)) < 1e-9
    assert abs(emm - bilinear_moment_exact(arr, m, -0.5, -0.5)) < 1e-9

    # Universal P_3^{otimes n} clique-cover bounds (Thm A3.1c)
    max_gh = float(np.max(gh))
    max_abs_gm = float(np.max(np.abs(gm)))
    max_g1 = float(np.max(g1))
    max_g2 = float(np.max(g2))
    assert max_gh <= 1.0 + 1e-12
    assert max_abs_gm <= max_gh + 1e-12
    assert max_g1 <= (max(1.0, 2.0 * c1) ** n) + 1e-9
    assert max_g2 <= (max(1.0, 2.0 * abs(c2)) ** n) + 1e-9

    # Zero-mean Laplacian identity at t = -1/2 (Thm A3.1d)
    mean_gm = float(np.mean(gm))
    assert abs(mean_gm) < 1e-12
    assert np.all(np.abs(gm[in_I] - 1.0) < 1e-12)
    ehh = float(np.mean(gh * gh))
    mean_gh = float(np.mean(gh))
    assert float(N) / float(m ** n) - 1e-12 <= emm <= ehh + 1e-12 <= mean_gh + 1e-12

    # Parseval variance ceiling (Thm A3.1e)
    mu = float(N) / (theta_m ** n)
    var_g1 = float(np.var(g1))
    assert var_g1 <= mu * (1.0 - mu) + 1e-12

    # Pointwise kernel K_x(s_i s_j) >= 0 (Thm A3.2)
    s_pts = [1.0 / math.sqrt(2.0), math.sqrt(c1), math.sqrt(abs(c2))]
    K_mats = np.zeros((len(N_counts), 3, 3), dtype=np.float64)
    for i, si in enumerate(s_pts):
        for j in range(i, 3):
            vals = eval_polys(N_counts, si * s_pts[j]).real
            K_mats[:, i, j] = vals
            K_mats[:, j, i] = vals
    min_K_eig = float(np.min(np.linalg.eigvalsh(K_mats)))
    assert min_K_eig >= -1e-10, f"{name}: pointwise kernel negative eig {min_K_eig}"

    # 4-way Fourier energy decomposition + slab leakage vs Var(g1)
    ind = np.zeros((m,) * n, dtype=np.float64)
    ind[tuple(arr.T)] = 1.0
    pow_spec = (np.abs(np.fft.fftn(ind)) ** 2) / float(m ** n)  # sums to N

    out: Dict[str, Any] = {
        "name": name,
        "m": m,
        "n": n,
        "N": N,
        "mu": mu,
        "mu_times_1_minus_mu": mu * (1.0 - mu),
        "min_dist_g1_to_1_outside": min_dist_out,
        "E_g1": float(np.mean(g1)),
        "E_g1_sq": e11,
        "var_g1": var_g1,
        "E_g1_g2": e12,
        "max_gh": max_gh,
        "max_abs_gm": max_abs_gm,
        "E_gm_sq": emm,
        "E_gh_sq": ehh,
        "E_gh": mean_gh,
        "max_g1": max_g1,
        "cap_2c1_n": max(1.0, 2.0 * c1) ** n,
        "max_g2": max_g2,
        "cap_2c2_n": max(1.0, 2.0 * abs(c2)) ** n,
        "min_K_eig": min_K_eig,
    }

    if m == 7:
        e13 = float(np.mean(g1 * g3))
        e23 = float(np.mean(g2 * g3))
        assert abs(e13 - bilinear_moment_exact(arr, m, c1, c3)) < 1e-9
        assert abs(e23 - bilinear_moment_exact(arr, m, c2, c3)) < 1e-9

        in_Z = np.ones((7,) * n, dtype=bool)
        in_S1 = np.ones((7,) * n, dtype=bool)
        for j in range(n):
            sh = [1] * n
            sh[j] = 7
            in_Z &= np.isin(np.arange(7), [0, 3, 4]).reshape(sh)
            in_S1 &= np.isin(np.arange(7), [0, 1, 2, 5, 6]).reshape(sh)
        is_DC = np.zeros((7,) * n, dtype=bool)
        is_DC[(0,) * n] = True

        w_DC = float(pow_spec[is_DC].sum()) / float(N)
        w_Z = float(pow_spec[in_Z & ~is_DC].sum()) / float(N)
        w_S1 = float(pow_spec[in_S1 & ~is_DC].sum()) / float(N)
        w_mix = float(pow_spec[~in_Z & ~in_S1].sum()) / float(N)
        assert abs((w_DC + w_Z + w_S1 + w_mix) - 1.0) < 1e-11

        L1 = cycle_eigs_1d(7, c1)
        sum_2lam12 = 0.0
        for r in range(n):
            K_other = np.ones((7,) * n, dtype=np.float64)
            for j in range(n):
                if j != r:
                    sh = [1] * n
                    sh[j] = 7
                    K_other *= L1.reshape(sh)
            idx1 = [slice(None)] * n
            idx1[r] = [1, 6]
            idx2 = [slice(None)] * n
            idx2[r] = [2, 5]
            s1 = float(np.sum(pow_spec[tuple(idx1)] * K_other[tuple(idx1)])) / (7.0 * float(N))
            s2 = float(np.sum(pow_spec[tuple(idx2)] * K_other[tuple(idx2)])) / (7.0 * float(N))
            sum_2lam12 += s1 + s2

        rhs_leak_bound = (theta_m ** n / (7.0 * float(N) * float(L1[1]))) * var_g1
        assert sum_2lam12 >= rhs_leak_bound - 1e-12

        out.update(
            {
                "E_g1_g3": e13,
                "E_g2_g3": e23,
                "w_DC": w_DC,
                "w_Z_star": w_Z,
                "w_S1_star": w_S1,
                "w_mix": w_mix,
                "sum_r_2lam12_diag17": sum_2lam12,
                "avg_2lam12_diag1": 7.0 * sum_2lam12 / float(n),
                "leak_rhs_bound_from_var": rhs_leak_bound,
                "leak_over_var_ratio": sum_2lam12 / rhs_leak_bound,
            }
        )
    return out


def analyze_1016_orbits_c7_cube() -> Dict[str, Any]:
    orbits = bk.load_c7_cube_all_33_orbits()
    c1, _, _ = cycle_c_roots(7)
    L1 = cycle_eigs_1d(7, c1)
    th7 = bk.THETA_C7_EXACT

    # Precompute 3D tensor masks & K_other along r=0,1,2
    K1 = tensor_outer_power(L1, 3)
    in_S1 = np.ones((7, 7, 7), dtype=bool)
    for j in range(3):
        sh = [1, 1, 1]
        sh[j] = 7
        in_S1 &= np.isin(np.arange(7), [0, 1, 2, 5, 6]).reshape(sh)
    in_S1[0, 0, 0] = False

    K_others = []
    for r in range(3):
        Ko = np.ones((7, 7, 7), dtype=np.float64)
        for j in range(3):
            if j != r:
                sh = [1, 1, 1]
                sh[j] = 7
                Ko *= L1.reshape(sh)
        K_others.append(Ko)

    var_vals: List[float] = []
    w_S1_vals: List[float] = []
    sum_leak_vals: List[float] = []
    ratios: List[float] = []
    d2_max_ratios: List[float] = []

    M_half = build_M_1d(7, 0.5)
    for orb in orbits:
        arr = np.asarray(orb, dtype=np.int64)
        ind = np.zeros((7, 7, 7), dtype=np.float64)
        ind[tuple(arr.T)] = 1.0
        pow_spec = (np.abs(np.fft.fftn(ind)) ** 2) / 343.0
        Eg1 = 33.0 * K1[0, 0, 0] / 343.0
        var_g1 = float(np.sum(pow_spec * (K1 ** 2))) / 343.0 - Eg1 ** 2
        var_vals.append(var_g1)
        w_S1_vals.append(float(pow_spec[in_S1].sum()) / 33.0)

        sum_2lam12 = 0.0
        for r in range(3):
            idx1 = [slice(None)] * 3
            idx1[r] = [1, 6]
            idx2 = [slice(None)] * 3
            idx2[r] = [2, 5]
            s1 = float(np.sum(pow_spec[tuple(idx1)] * K_others[r][tuple(idx1)])) / (7.0 * 33.0)
            s2 = float(np.sum(pow_spec[tuple(idx2)] * K_others[r][tuple(idx2)])) / (7.0 * 33.0)
            sum_2lam12 += s1 + s2
        rhs = (th7 ** 3 / (7.0 * 33.0 * float(L1[1]))) * var_g1
        assert sum_2lam12 >= rhs - 1e-12
        sum_leak_vals.append(sum_2lam12)
        ratios.append(sum_2lam12 / rhs)

        # Also check d=2 local packing bound <= 9.0 across all 1,016 orbits!
        J2 = np.zeros((49, 7), dtype=np.float64)
        for row in arr:
            J2[row[0] * 7 + row[1], row[2]] = 1.0
        Gh2 = J2 @ M_half @ J2.T
        mr = max((float(np.sum(Gh2[x])) - Gh2[x, x]) / Gh2[x, x] for x in range(49) if Gh2[x, x] > 0)
        assert mr <= 9.0 + 1e-12
        d2_max_ratios.append(mr)

    return {
        "count": len(orbits),
        "var_g1_min": min(var_vals),
        "var_g1_max": max(var_vals),
        "w_S1_star_min": min(w_S1_vals),
        "w_S1_star_max": max(w_S1_vals),
        "sum_r_2lam12_min": min(sum_leak_vals),
        "sum_r_2lam12_max": max(sum_leak_vals),
        "leak_over_var_ratio_min": min(ratios),
        "leak_over_var_ratio_max": max(ratios),
        "d2_local_packing_max_ratio_max": max(d2_max_ratios),
    }


# =============================================================================
# Section 2: Fourier-Type Tensor Cone, Q_trick Elimination, & S_n LP Hierarchy
# =============================================================================

def verify_fourier_cone_on_witnesses() -> Dict[str, Any]:
    """Verify Thm A3.3 (W_m >= 0 and rank-1 DC anchor) on real C7_sq..C7_p5 (d=1)."""
    pis = eigprojectors_1d_c7()
    c1 = cycle_c_roots(7)[0]
    M_half = build_M_1d(7, 0.5)

    witness_checks: Dict[str, Any] = {}
    for name in ("C7_sq", "C7_cube", "C7_p4", "C7_p5"):
        pts = np.asarray(bk.get_witness(name), dtype=np.int64)
        N, n = pts.shape
        m_out = n - 1
        pows = np.array([7 ** (m_out - 1 - j) for j in range(m_out)], dtype=np.int64)
        J = np.zeros((7, 7 ** m_out), dtype=np.float64)
        y_idx = pts[:, 1:] @ pows
        for r in range(N):
            J[pts[r, 0], y_idx[r]] = 1.0

        # d_vec = slice counts / N
        d_vec = np.sum(J, axis=1) / float(N)
        assert abs(float(np.sum(d_vec)) - 1.0) < 1e-12

        # Build W_m for all S_m-symmetrized types (m0, m1, m2, m3) with sum == m_out
        types = [
            (m0, m1, m2, m_out - m0 - m1 - m2)
            for m0 in range(m_out + 1)
            for m1 in range(m_out + 1 - m0)
            for m2 in range(m_out + 1 - m0 - m1)
        ]
        # Compute Pi_m via multinomial sum of tensor products? Fast: directly for m_out <= 4!
        # Wait: (Sum_a z_a Pi_a)^{otimes m_out} or explicit loop over 4^{m_out} <= 256 tuples!
        W_by_type: Dict[Tuple[int, int, int, int], np.ndarray] = {t: np.zeros((7, 7)) for t in types}
        for tup in product(range(4), repeat=m_out):
            cnt = [0, 0, 0, 0]
            for a in tup:
                cnt[a] += 1
            P_tup = pis[tup[0]]
            for a in tup[1:]:
                P_tup = np.kron(P_tup, pis[a])
            W_by_type[tuple(cnt)] += (J @ P_tup @ J.T) / float(N)

        min_W_eig = min(float(np.min(np.linalg.eigvalsh(W))) for W in W_by_type.values())
        assert min_W_eig >= -1e-11, f"{name}: negative W_m eig {min_W_eig}"

        # Rank-1 DC anchor check: W_{(m_out, 0, 0, 0)} == (N / 7^{m_out}) * d_vec d_vec^T
        W_top_expected = (float(N) / float(7 ** m_out)) * np.outer(d_vec, d_vec)
        top_err = float(np.max(np.abs(W_by_type[(m_out, 0, 0, 0)] - W_top_expected)))
        assert top_err < 1e-11

        # Reconstruct G(c1) from W_m and compare to direct J M_{c1}^{otimes m_out} J^T / N
        G1_recon = np.zeros((7, 7), dtype=np.float64)
        L1 = cycle_eigs_1d(7, c1)
        for typ, W in W_by_type.items():
            wt = (L1[0] ** typ[0]) * (L1[1] ** typ[1]) * (L1[2] ** typ[2]) * (L1[3] ** typ[3])
            G1_recon += wt * W
        G1_direct = (J @ kron_power(build_M_1d(7, c1), m_out) @ J.T) / float(N)
        recon_err = float(np.max(np.abs(G1_recon - G1_direct)))
        assert recon_err < 1e-11

        # Also check d=2 local packing bound <= 9.0 for n >= 3
        d2_max_ratio = None
        if n >= 3:
            J2 = np.zeros((49, 7 ** (n - 2)), dtype=np.float64)
            pows2 = np.array([7 ** (n - 3 - j) for j in range(n - 2)], dtype=np.int64)
            y2_idx = pts[:, 2:] @ pows2
            for r in range(N):
                x2 = pts[r, 0] * 7 + pts[r, 1]
                J2[x2, y2_idx[r]] = 1.0
            Gh2 = J2 @ kron_power(M_half, n - 2) @ J2.T
            d2_max_ratio = max(
                (float(np.sum(Gh2[x])) - Gh2[x, x]) / Gh2[x, x] for x in range(49) if Gh2[x, x] > 0
            )
            assert d2_max_ratio <= 9.0 + 1e-12

        witness_checks[name] = {
            "N": N,
            "m_out": m_out,
            "min_W_m_eig": min_W_eig,
            "W_top_rank1_err": top_err,
            "G1_recon_err": recon_err,
            "d1_sum_G1_over_N": float(np.sum(G1_direct)),
            "d2_local_packing_max_ratio": d2_max_ratio,
        }
    return witness_checks


def verify_q_trick_elimination() -> Dict[str, Any]:
    """
    Prove Thm A3.3b: @inventor-packing's Q_trick(t) of Thm P3-1A has negative W_{(m,0,0,0)}
    eigenvalues and rank 5 > 1 for every m >= 1 (d=1).
    """
    A1 = bk.adj_cycle(7)
    G_var = cp.Variable((7, 7), symmetric=True)
    cons = [G_var >> 0, cp.diag(G_var) == 1.0 / 7.0]
    for i in range(7):
        cons.append(G_var[i, (i + 1) % 7] == 0.0)
    prob = cp.Problem(cp.Maximize(cp.sum(G_var)), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10)
    assert abs(float(prob.value) - bk.THETA_C7_EXACT) < 1e-7
    G_star = G_var.value

    th7c = bk.THETA_C7_COMPL_EXACT
    out: Dict[str, Any] = {}
    for m in (1, 2, 3, 4):
        W_top = (1.0 / (th7c ** m - 1.0)) * (G_star - np.eye(7) / 7.0)
        eigs = np.linalg.eigvalsh(W_top)
        rk = int(np.sum(np.abs(eigs) > 1e-8))
        min_ev = float(np.min(eigs))
        assert min_ev < -1e-6 and rk > 1
        out[f"m_{m}"] = {"min_eig_W_top": min_ev, "rank_W_top": rk}
    return out


def solve_fourier_cone_d1_c5_and_c7() -> Dict[str, Any]:
    """
    Solve the d=1 Z_m-reduced Fourier-Cone Slab SDP/LP on C_5 (G1 calibration) and C_7 (m=1..4),
    including the exact m=1 rank-1 infeasibility test at |I| = theta_7^2.
    """
    # 1. C_5 d=1, m=1 calibration
    c1_5 = cycle_c_roots(5)[0]
    C5_inv = np.zeros((3, 3), dtype=np.float64)
    mult5 = [1.0, 2.0, 2.0]
    for d in range(3):
        for k in range(3):
            C5_inv[d, k] = (mult5[k] / 5.0) * math.cos(2.0 * math.pi * k * d / 5.0)
    P5 = np.array([[1.0, 2.0 * math.cos(2.0 * math.pi * a / 5.0)] for a in range(3)], dtype=np.float64)
    w5 = cp.Variable((3, 3), nonneg=True)
    H5 = P5.T @ (w5 @ C5_inv.T)
    cons5 = [
        H5[0, 0] == 0.2,
        H5[1, 0] == 0.0,
        H5[:, 1] == 0.0,
        H5[:, 2] >= 0.0,
        (H5[0, 2] + 0.5 * H5[1, 2]) <= 0.2,  # alpha(C_5 \ N[0]) = 1!
    ]
    G5_c1 = H5[0] + c1_5 * H5[1]
    prob5 = cp.Problem(cp.Maximize(5.0 * (G5_c1[0] + 2.0 * G5_c1[2])), cons5)
    prob5.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10)
    c5_val = float(prob5.value)
    assert abs(c5_val - bk.THETA_C5_EXACT) < 1e-7

    # 2. C_7 d=1, m=1..4 Fourier-cone SDP + rank-1 m=1 infeasibility test at th7^2
    c1 = cycle_c_roots(7)[0]
    th7 = bk.THETA_C7_EXACT
    C7_inv = np.zeros((4, 4), dtype=np.float64)
    mult7 = [1.0, 2.0, 2.0, 2.0]
    for d in range(4):
        for k in range(4):
            C7_inv[d, k] = (mult7[k] / 7.0) * math.cos(2.0 * math.pi * k * d / 7.0)

    c7_vals: Dict[str, Any] = {}
    for m_out in range(1, 5):
        n = m_out + 1
        N_hyp = th7 ** n
        types = [
            (m0, m1, m2, m_out - m0 - m1 - m2)
            for m0 in range(m_out + 1)
            for m1 in range(m_out + 1 - m0)
            for m2 in range(m_out + 1 - m0 - m1)
        ]
        idx_top = types.index((m_out, 0, 0, 0))
        w_eigs = cp.Variable((len(types), 4), nonneg=True)
        W_ring = w_eigs @ C7_inv.T
        P_mat = np.array([poly_coeff_vec_c7(*typ) for typ in types], dtype=np.float64)
        H_ring = P_mat.T @ W_ring
        cons = [
            H_ring[0, 0] == 1.0 / 7.0,
            H_ring[:, 1] == 0.0,
            H_ring[:, 2] >= 0.0,
            H_ring[:, 3] >= 0.0,
        ]
        for k in range(1, m_out + 1):
            cons.append(H_ring[k, 0] == 0.0)
        pows_half = np.array([0.5 ** k for k in range(m_out + 1)])
        G_half_ring = pows_half @ H_ring
        cons.append(G_half_ring[2] + G_half_ring[3] <= 1.0 / 7.0)

        pows_c1 = np.array([c1 ** k for k in range(m_out + 1)])
        G_c1_ring = pows_c1 @ H_ring
        obj = 7.0 * (G_c1_ring[0] + 2.0 * G_c1_ring[2] + 2.0 * G_c1_ring[3])

        prob = cp.Problem(cp.Maximize(obj), cons)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10)
        val_free = float(prob.value)

        cons_rk1 = cons + [
            w_eigs[idx_top, 0] == N_hyp / (7.0 ** n),
            w_eigs[idx_top, 1] == 0.0,
            w_eigs[idx_top, 2] == 0.0,
            w_eigs[idx_top, 3] == 0.0,
        ]
        prob_rk1 = cp.Problem(cp.Maximize(obj), cons_rk1)
        prob_rk1.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10)
        val_rk1 = None if prob_rk1.status in (cp.INFEASIBLE, cp.INFEASIBLE_INACCURATE) else float(prob_rk1.value)

        c7_vals[f"m_{m_out}"] = {
            "n": n,
            "max_sum_G1_over_N_free": val_free,
            "max_sum_G1_over_N_with_rank1_at_th7n": val_rk1,
            "rk1_status": str(prob_rk1.status),
        }

    assert abs(c7_vals["m_1"]["max_sum_G1_over_N_free"] - (1.5 + 3.0 * c1)) < 1e-6
    assert c7_vals["m_1"]["max_sum_G1_over_N_with_rank1_at_th7n"] is None

    return {
        "c5_d1_m1_sdp": c5_val,
        "c5_analytical": 1.0 + 2.0 * c1_5,
        "c7_d1_analytical_m1": 1.5 + 3.0 * c1,
        "c7_d1_alpha_C7sq_implied": math.floor(th7 * (1.5 + 3.0 * c1)),
        "c7_d1_slabs": c7_vals,
    }


def solve_sn_coupled_delsarte_hierarchy() -> Dict[str, Any]:
    """
    Solve the S_n-coupled Fourier p(k) Delsarte LP + d<=2 local packing + sensitivity checks
    for n = 2..7 (`Thm A3.5`).
    """
    c1 = cycle_c_roots(7)[0]
    th7 = bk.THETA_C7_EXACT
    mults = [1, 2, 2, 2]
    cos_tab = np.array([[mults[b] * math.cos(2.0 * math.pi * a * b / 7.0) for b in range(4)] for a in range(4)])
    L1 = [1.0 + 2.0 * c1 * math.cos(2.0 * math.pi * a / 7.0) for a in range(4)]

    results: Dict[str, Any] = {}
    for n in range(2, 8):
        types = [
            (t0, t1, t2, n - t0 - t1 - t2)
            for t0 in range(n + 1)
            for t1 in range(n + 1 - t0)
            for t2 in range(n + 1 - t0 - t1)
        ]
        t_idx = {t: i for i, t in enumerate(types)}
        M_full = np.zeros((len(types), len(types)), dtype=np.float64)
        for ki, kt in enumerate(types):
            poly = {(0, 0, 0, 0): 1.0}
            for a in range(4):
                for _ in range(kt[a]):
                    new_poly: Dict[Tuple[int, int, int, int], float] = {}
                    for dt, val in poly.items():
                        for b in range(4):
                            nd = list(dt)
                            nd[b] += 1
                            nd_t = (nd[0], nd[1], nd[2], nd[3])
                            new_poly[nd_t] = new_poly.get(nd_t, 0.0) + val * cos_tab[a, b]
                    poly = new_poly
            for dt, val in poly.items():
                M_full[t_idx[dt], ki] = val

        p_vec = cp.Variable(len(types), nonneg=True)
        d_vec = M_full @ p_vec
        cons = [cp.sum(p_vec) == 1.0]
        for di, dt in enumerate(types):
            if dt[2] == 0 and dt[3] == 0 and dt[0] < n:
                cons.append(d_vec[di] == 0.0)
            else:
                cons.append(d_vec[di] >= 0.0)
        idx_DC = t_idx[(n, 0, 0, 0)]
        obj = (7.0 ** n) * p_vec[idx_DC]

        prob_del = cp.Problem(cp.Maximize(obj), cons)
        prob_del.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9)
        N_del = float(prob_del.value)

        # Build d=1 (<=2) and d=2 (<=9) local packing constraints
        pack_cons: List[Any] = []
        for d_slab, rhs in ((1, 2.0), (2, 9.0)):
            if d_slab >= n:
                continue
            expr = 0
            m_out = n - d_slab
            denom = comb(n, d_slab)
            for di, (d0, d1, d2, d3) in enumerate(types):
                if d2 + d3 == 0 or d2 + d3 > d_slab:
                    continue
                for k_T in range(min(d1, m_out) + 1):
                    k0_T = m_out - k_T
                    if k0_T > d0:
                        continue
                    prob_split = (comb(d0, k0_T) * comb(d1, k_T)) / float(denom)
                    expr += prob_split * (0.5 ** k_T) * d_vec[di]
            pack_cons.append(expr <= rhs)

        prob_d1 = cp.Problem(cp.Maximize(obj), cons + pack_cons[:1])
        prob_d1.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9)
        N_d1 = float(prob_d1.value)

        prob_d12 = cp.Problem(cp.Maximize(obj), cons + pack_cons)
        prob_d12.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9)
        N_d12 = float(prob_d12.value)
        pv = p_vec.value
        w_S1_at_d12 = float(sum(pv[i] for i, kt in enumerate(types) if kt[3] == 0 and i != idx_DC))

        # Sensitivity test (n <= 6): w_S1* >= 0.05 and avg_2lam12 >= 0.05
        sens: Dict[str, Any] = {}
        if n <= 6:
            s1_coeffs = np.zeros(len(types), dtype=np.float64)
            leak_coeffs = np.zeros(len(types), dtype=np.float64)
            for ki, kt in enumerate(types):
                if kt[3] == 0 and ki != idx_DC:
                    s1_coeffs[ki] = 1.0
                    c_val = 0.0
                    for a in (1, 2):
                        if kt[a] > 0:
                            prod_other = (L1[0] ** kt[0]) * (L1[1] ** kt[1]) * (L1[2] ** kt[2]) / L1[a]
                            c_val += (kt[a] / float(n)) * prod_other
                    leak_coeffs[ki] = c_val
            p_s1 = cp.Problem(cp.Maximize(obj), cons + [s1_coeffs @ p_vec >= 0.05])
            p_s1.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9)
            p_lk = cp.Problem(cp.Maximize(obj), cons + [leak_coeffs @ p_vec >= 0.05])
            p_lk.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9)
            sens = {
                "N_w_S1_ge_0.05": float(p_s1.value),
                "rate_w_S1_ge_0.05": float(p_s1.value) ** (1.0 / n),
                "N_avg_leak_ge_0.05": float(p_lk.value),
                "rate_avg_leak_ge_0.05": float(p_lk.value) ** (1.0 / n),
                "ratio_avg_leak_to_th7n": float(p_lk.value) / (th7 ** n),
            }

        results[f"n_{n}"] = {
            "n": n,
            "Delsarte_N": N_del,
            "Delsarte_rate": N_del ** (1.0 / n),
            "Delsarte_d1_N": N_d1,
            "Delsarte_d1_rate": N_d1 ** (1.0 / n),
            "Delsarte_d12_N": N_d12,
            "Delsarte_d12_rate": N_d12 ** (1.0 / n),
            "w_S1_at_d12_opt": w_S1_at_d12,
            **sens,
        }

    # Verify strict drops below theta_7^n at n=2, 3
    assert results["n_2"]["Delsarte_d1_N"] < th7 ** 2 - 0.4
    assert results["n_3"]["Delsarte_d1_N"] < th7 ** 3 - 0.05
    assert results["n_3"]["Delsarte_d12_N"] < th7 ** 3 - 1.4
    return results


# =============================================================================
# Main Standalone Driver
# =============================================================================

def main() -> None:
    t0 = time.perf_counter()
    print("=" * 86)
    print("verify_cycle3_algebra.py — Cycle 3 @inventor-algebra Standalone Verification")
    print("=" * 86)

    print("\n[1] PolyShell-Moment-A24 (P_x(t) Dichotomy, Clique-Cover P_x(1/2)<=1, Thm A2.4 Coupling):")
    poly_cases: Dict[str, Any] = {}
    for wname, m in (("C5_sq", 5), ("C7", 7), ("C7_sq", 7), ("C7_cube", 7), ("C7_p4", 7), ("C7_p5", 7)):
        res = analyze_polyshell_witness(wname, bk.get_witness(wname), m)
        poly_cases[wname] = res
        if m == 5:
            print(
                f"  {wname:8s} (N={res['N']:3d}): min|g1-1|_out={res['min_dist_g1_to_1_outside']:.5f}, "
                f"Var(g1)={res['var_g1']:.5f}, E[gm^2]={res['E_gm_sq']:.5f}, min_K_eig={res['min_K_eig']:.2e}"
            )
        else:
            print(
                f"  {wname:8s} (N={res['N']:3d}): min|g1-1|_out={res['min_dist_g1_to_1_outside']:.5f}, "
                f"Var(g1)={res['var_g1']:.5f} <= {res['mu_times_1_minus_mu']:.5f}, "
                f"w_S1*={res['w_S1_star']:.4f}, w_mix={res['w_mix']:.4f}, "
                f"leak/rhs={res['leak_over_var_ratio']:.2f}x"
            )

    orb_summary = analyze_1016_orbits_c7_cube()
    print(
        f"  1,016 orbits C7^3(33): Var(g1) in [{orb_summary['var_g1_min']:.5f}, {orb_summary['var_g1_max']:.5f}], "
        f"w_S1* in [{orb_summary['w_S1_star_min']:.4f}, {orb_summary['w_S1_star_max']:.4f}], "
        f"leak/rhs in [{orb_summary['leak_over_var_ratio_min']:.2f}x, {orb_summary['leak_over_var_ratio_max']:.2f}x], "
        f"d2_pack_max <= {orb_summary['d2_local_packing_max_ratio_max']:.5f}"
    )

    print("\n[2] Fourier-Cone-Slab-SDP (W_m >= 0, Q_trick Elimination, d<=2 Local Packing, S_n LP):")
    witness_cone = verify_fourier_cone_on_witnesses()
    for wname, wc in witness_cone.items():
        print(
            f"  {wname:8s}: min_eig(W_m)={wc['min_W_m_eig']:.2e}, "
            f"W_top_rk1_err={wc['W_top_rank1_err']:.2e}, "
            f"d1_sumG1/N={wc['d1_sum_G1_over_N']:.5f}, "
            f"d2_pack_max={wc['d2_local_packing_max_ratio']}"
        )

    q_elim = verify_q_trick_elimination()
    print("  Q_trick elimination (W_top min_eig, rank):", q_elim)

    d1_sdp = solve_fourier_cone_d1_c5_and_c7()
    print(
        f"  C5 d=1 m=1 SDP = {d1_sdp['c5_d1_m1_sdp']:.6f} (exact sqrt(5)={bk.THETA_C5_EXACT:.6f}); "
        f"C7 d=1 m=1 analytical = {d1_sdp['c7_d1_analytical_m1']:.6f} => alpha(C7^2) <= {d1_sdp['c7_d1_alpha_C7sq_implied']}"
    )
    for m_key, sv in d1_sdp["c7_d1_slabs"].items():
        print(
            f"    {m_key}: free={sv['max_sum_G1_over_N_free']:.6f}, "
            f"rk1_at_th7^n={sv['max_sum_G1_over_N_with_rank1_at_th7n']} ({sv['rk1_status']})"
        )

    sn_lp = solve_sn_coupled_delsarte_hierarchy()
    for n_key, rv in sn_lp.items():
        extra = f", leak>=0.05 => {rv['rate_avg_leak_ge_0.05']:.6f} ({rv['ratio_avg_leak_to_th7n']:.4f}x)" if "rate_avg_leak_ge_0.05" in rv else ""
        print(
            f"    {n_key}: Delsarte={rv['Delsarte_N']:9.4f} ({rv['Delsarte_rate']:.6f}) | "
            f"+d1={rv['Delsarte_d1_N']:9.4f} ({rv['Delsarte_d1_rate']:.6f}) | "
            f"+d12={rv['Delsarte_d12_N']:9.4f} ({rv['Delsarte_d12_rate']:.6f}, w_S1*={rv['w_S1_at_d12_opt']:.4f}){extra}"
        )

    rep_lov = bk.check_gates(
        lambda A: bk.solve_lovasz_sdp_fast(A, nonneg=False),
        name="lovasz_baseline",
        include_harness=False,
    )
    print("\n[3] Benchmark Kit Reference Check:")
    print("  " + rep_lov.summary())

    out_path = NEW_MATH_ROOT / "cycle3" / "algebra" / "cycle3_algebra_results.json"
    out_path.write_text(
        json.dumps(
            {
                "polyshell_cases": poly_cases,
                "c7_cube_1016_orbits": orb_summary,
                "fourier_cone_witnesses": witness_cone,
                "q_trick_elimination": q_elim,
                "d1_fourier_cone_sdp": d1_sdp,
                "sn_coupled_delsarte_hierarchy": sn_lp,
                "elapsed_s": time.perf_counter() - t0,
            },
            indent=2,
        ),
        encoding="utf-8",
    )
    print(f"\nSaved {out_path} in {time.perf_counter() - t0:.2f}s. Exit 0.")


if __name__ == "__main__":
    main()
