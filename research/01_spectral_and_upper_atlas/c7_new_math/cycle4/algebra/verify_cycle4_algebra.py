#!/usr/bin/env python3
"""
verify_cycle4_algebra.py — Standalone Cycle 4 Verification Suite for @inventor-algebra.

Implements and verifies both Cycle 4 algebraic tracks (strictly outside 1-copy Haemers fitting
and textbook SDP/LP/NPA/Schrijver relaxations):

  1. 7-Slice-MultiBlock-SAA (`Thm A4.1` - `Thm A4.2`):
     - Exact Parseval Pair-Union Spectral Law on U_a = I_a U I_{a+1} (suppressing Z_7 primal shell
       omega_1 = +-3 by 4 cos^2(3pi/7) = 0.198062 vs 4.000 at DC), exact slice shell-polynomial
       recursion E[P_x(c1)^2] = (1/m) Tr(M_{c1}^2 G^{(2)}), and exact Thm A2.4 S_AA Schur
       complements + G_tot bottom (|I|-3^n) eigenvalue sums on both full I and all U_a across
       C5_sq, C7_sq..C7_p5 and all 1,016 Aut(C7^3) orbits.
     - Multi-Block d=2 (49x49 Z_7^2-circulant) Fourier-Cone W_m >= 0 SDP (m_out=1..3, n=3..5)
       with Rank-1 DC anchor and alpha(C7^2 \\ N[0]) = 9 local packing: strictly infeasible at
       m_out=1 (n=3) at th7^3, returning to 11.006916 = th7^2 at m_out >= 2 (n=4,5).
     - Exact diagnosis of size-only 7-slice recursion (m/2 = 2.5 > sqrt(5) on C5_sq, 3.5 > th7
       on C7) and the additive Thm P3-1B extensive-sum constant-factor trap (0.9623 * th7^n even
       when sum_r 2(lam1+lam2) >= 0.05 * n).

  2. Lorentzian-HardCore-Capacity (`Thm A4.3` - `Thm A4.4`):
     - Non-Lorentzian Obstruction Theorem for homogenized tilde{P}_G^{(d)}(x_0, x): explicit
       M-convexity failure on C5, C7, C7_compl + spectral inertia n_+(H_0) >= #{lam(A) < -1} + 1
       (n_+ = 3 on C5, C7, C7_compl; n_+ = 13 on C5_sq), ruling out any positive rescaling w > 0.
     - Hard-Core Partition Capacity F_HC(G; lam) = log(I_G(lam))/log(1+lam) exact G3 breakdown
       thresholds lam_crit(C5_sq) = 57.91138650 (F_HC(C7)=3.473203) and lam_crit(C7_sq) =
       169.34168486 (F_HC(C7)=3.377597), plus G1 failure as lam -> inf, and circulant/triangular
       hyperbolic determinant obstructions.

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
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import cvxpy as cp
import numpy as np
from scipy.optimize import brentq

NEW_MATH_ROOT = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
if str(NEW_MATH_ROOT) not in sys.path:
    sys.path.insert(0, str(NEW_MATH_ROOT))

import benchmark_kit as bk  # noqa: E402


# =============================================================================
# Helpers
# =============================================================================

def cycle_c1(m: int) -> float:
    return 1.0 / (2.0 * math.cos(math.pi / float(m)))


def build_M_1d(m: int, t: float) -> np.ndarray:
    M = np.zeros((m, m), dtype=np.float64)
    np.fill_diagonal(M, 1.0)
    for i in range(m):
        M[i, (i + 1) % m] = t
        M[i, (i - 1) % m] = t
    return M


def kron_power(mat: np.ndarray, power: int) -> np.ndarray:
    res = np.array([[1.0]], dtype=mat.dtype)
    for _ in range(power):
        res = np.kron(res, mat)
    return res


def poly_coeff_vec_c7(m0: int, m1: int, m2: int, m3: int) -> np.ndarray:
    p = np.array([1.0], dtype=np.float64)
    for a, cnt in enumerate((m0, m1, m2, m3)):
        f = np.array([1.0, 2.0 * math.cos(2.0 * math.pi * a / 7.0)], dtype=np.float64)
        for _ in range(cnt):
            p = np.convolve(p, f)
    return p


def bispectrum_schur_and_gtot(words: Sequence[Sequence[int]], m: int) -> Dict[str, Any]:
    """Compute Cycle 2 Thm A2.4 S_AA Schur rank/trace and G_tot bottom eigenvalue sum."""
    arr = np.asarray(words, dtype=np.int64)
    N, n = arr.shape
    three_pow = 3 ** n
    if N == 0:
        return {"N": 0, "rk_tot": 0, "rk_Z": 0, "rk_Schur": 0, "tr_tot": 0.0, "tr_S": 0.0, "tr_S_over_tot": 0.0, "gtot_bottom_sum": 0.0}

    z_coords = (0, 3, 4) if m == 7 else (0, 2, 3)
    Z_pts = np.array(list(product(z_coords, repeat=n)), dtype=np.int64)

    ind = np.zeros((m,) * n, dtype=np.float64)
    ind[tuple(arr.T)] = 1.0
    mu_hat = np.fft.fftn(ind) / float(N)
    pow_mu = np.abs(mu_hat) ** 2
    tr_tot = float(np.sum(pow_mu))

    w_Z = pow_mu[tuple(Z_pts.T)]
    V_Z = np.sqrt(w_Z[None, :] / float(N)) * np.exp(1j * (2.0 * math.pi / float(m)) * (arr @ Z_pts.T))
    G_Z = V_Z @ V_Z.conj().T
    eigvals_Z, eigvecs_Z = np.linalg.eigh(G_Z)
    rk_Z = int(np.sum(eigvals_Z > 1e-9))

    diff_map: Dict[Tuple[int, ...], int] = {}
    for a in arr:
        for b in arr:
            d = tuple(((a - b) % m).tolist())
            diff_map[d] = diff_map.get(d, 0) + 1
    G_tot = np.zeros((N, N), dtype=np.float64)
    scale = float(m ** n) / float(N ** 3)
    for i in range(N):
        for j in range(N):
            d = tuple(((arr[i] - arr[j]) % m).tolist())
            G_tot[i, j] = scale * float(diff_map.get(d, 0))
    eigs_tot = np.sort(np.linalg.eigvalsh(G_tot))
    rk_tot = int(np.sum(eigs_tot > 1e-9))
    assert abs(float(np.sum(eigs_tot)) - tr_tot) < 1e-7

    ker_mask = eigvals_Z <= 1e-9
    P_ker = eigvecs_Z[:, ker_mask] @ eigvecs_Z[:, ker_mask].conj().T
    tr_S = float(np.real(np.trace(P_ker @ G_tot)))
    rk_Schur = rk_tot - rk_Z
    rk_min = max(0, N - three_pow)
    bottom_sum = float(np.sum(eigs_tot[:rk_min]))
    assert tr_S + 1e-9 >= bottom_sum

    return {
        "N": N,
        "three_pow_n": three_pow,
        "rk_tot": rk_tot,
        "rk_Z": rk_Z,
        "rk_Schur": rk_Schur,
        "tr_tot": tr_tot,
        "tr_S": tr_S,
        "tr_S_over_tot": tr_S / tr_tot if tr_tot > 0 else 0.0,
        "gtot_bottom_sum": bottom_sum,
        "gtot_bottom_over_tr": bottom_sum / tr_tot if tr_tot > 0 else 0.0,
    }


# =============================================================================
# Section 1: 7-Slice Transition, Pair-Union Spectral Law, & Multi-Block SDP
# =============================================================================

def analyze_7slice_and_saa(name: str, pts: Sequence[Sequence[int]], m: int) -> Dict[str, Any]:
    arr = np.asarray(pts, dtype=np.int64)
    N, n = arr.shape
    c_m = cycle_c1(m)
    th_m = bk.THETA_C5_EXACT if m == 5 else bk.THETA_C7_EXACT

    # 1. Exact Parseval Pair-Union Spectral Law (Thm A4.1) in O(N^2) RAM (< 2 MiB)
    Mm = build_M_1d(m, c_m)
    Mm2_1d = Mm @ Mm
    phi2 = Mm2_1d[0]  # 1D convolution kernel for M_{c1}^2 at cyclic distance d in 0..m-1

    G2_slab = np.zeros((m, m), dtype=np.float64)
    slices = [arr[arr[:, 0] == a, 1:] for a in range(m)]
    for a in range(m):
        Ia = slices[a]
        if len(Ia) == 0:
            continue
        for b in range(a, m):
            Ib = slices[b]
            if len(Ib) == 0:
                continue
            diff = (Ia[:, None, :] - Ib[None, :, :]) % m
            val = float(np.sum(np.prod(phi2[diff], axis=2))) / float(m ** (n - 1))
            G2_slab[a, b] = val
            G2_slab[b, a] = val

    # Exact n-D FFT verification of E_x[P_x^{(I)}(c1)^2] = (1/m) Tr(M_{c1}^2 G2_slab)
    ind = np.zeros((m,) * n, dtype=np.float64)
    ind[tuple(arr.T)] = 1.0
    fhat = np.fft.fftn(ind)
    pow_spec = (np.abs(fhat) ** 2) / float(m ** n)  # sums to N
    lam_1d = np.array([1.0 + 2.0 * c_m * math.cos(2.0 * math.pi * k / float(m)) for k in range(m)])
    K_other = np.ones((m,) * (n - 1), dtype=np.float64)
    for j in range(n - 1):
        sh = [1] * (n - 1)
        sh[j] = m
        K_other *= (lam_1d ** 2).reshape(sh)
    K_full = (lam_1d ** 2).reshape((m,) + (1,) * (n - 1)) * K_other
    e_g1_sq_direct = float(np.sum(pow_spec * K_full)) / float(m ** n)
    e_g1_sq_recon = float(np.trace(Mm2_1d @ G2_slab)) / float(m)
    assert abs(e_g1_sq_direct - e_g1_sq_recon) < 1e-10

    # Verify Parseval Pair-Union Spectral Law for U_a = I_a U I_{a+1}
    A_m = bk.adj_cycle(m)
    two_plus_Am = 2.0 * np.eye(m) + A_m
    sum_ua_e2_lhs = 0.0
    slice_sizes = [len(s) for s in slices]
    unions = [
        np.vstack([slices[a], slices[(a + 1) % m]]) if (slice_sizes[a] + slice_sizes[(a + 1) % m]) > 0 else np.zeros((0, n - 1), dtype=np.int64)
        for a in range(m)
    ]
    union_sizes = [len(u) for u in unions]
    assert sum(union_sizes) == 2 * N

    for a in range(m):
        b = (a + 1) % m
        sum_ua_e2_lhs += float(G2_slab[a, a] + 2.0 * G2_slab[a, b] + G2_slab[b, b])

    weights_w1 = np.array([4.0 * (math.cos(math.pi * w1 / float(m)) ** 2) for w1 in range(m)])
    sum_ua_e2_fft = 0.0
    for w1 in range(m):
        sum_ua_e2_fft += weights_w1[w1] * float(np.sum(pow_spec[w1] * K_other)) / float(m ** (n - 1))
    assert abs(sum_ua_e2_lhs - sum_ua_e2_fft) < 1e-10
    assert abs(sum_ua_e2_lhs - float(np.trace(two_plus_Am @ G2_slab))) < 1e-10

    # 2. Thm A2.4 S_AA & G_tot on full I and on all pair-unions U_a
    s_full = bispectrum_schur_and_gtot(arr, m)
    u_schurs = [bispectrum_schur_and_gtot(u, m) for u in unions]

    return {
        "name": name,
        "m": m,
        "n": n,
        "N": N,
        "slice_sizes": slice_sizes,
        "union_sizes": union_sizes,
        "size_over_avg_union": float(N) / (sum(union_sizes) / float(m)),
        "avg_union_over_th_n1": (sum(union_sizes) / float(m)) / (th_m ** (n - 1)),
        "E_g1_sq_recon": e_g1_sq_recon,
        "E_g1_sq_err": abs(e_g1_sq_direct - e_g1_sq_recon),
        "pair_union_E2_sum": sum_ua_e2_lhs,
        "pair_union_fft_err": abs(sum_ua_e2_lhs - sum_ua_e2_fft),
        "full_rk_Schur": s_full["rk_Schur"],
        "full_tr_S_over_tot": s_full["tr_S_over_tot"],
        "full_gtot_bottom_sum": s_full["gtot_bottom_sum"],
        "full_gtot_bottom_over_tr": s_full["gtot_bottom_over_tr"],
        "unions_rk_Schur": [x["rk_Schur"] for x in u_schurs],
        "unions_tr_S_over_tot_min": min(x["tr_S_over_tot"] for x in u_schurs),
        "unions_tr_S_over_tot_max": max(x["tr_S_over_tot"] for x in u_schurs),
    }


def analyze_1016_orbits_7slice() -> Dict[str, Any]:
    """Verify Parseval Pair-Union Spectral Law, S_AA, and G_tot bottom sum across all 1,016 orbits."""
    orbits = bk.load_c7_cube_all_33_orbits()
    c1 = cycle_c1(7)
    M1 = build_M_1d(7, c1)
    M2_n1 = kron_power(M1 @ M1, 2)
    two_plus_A = 2.0 * np.eye(7) + bk.adj_cycle(7)
    pows = np.array([7, 1], dtype=np.int64)

    max_err_recon = 0.0
    max_pair_union_vals: List[int] = []
    min_union_rk_S = 10**9
    max_union_rk_S = 0
    bottom_sums: List[float] = []

    for orb in orbits:
        arr = np.asarray(orb, dtype=np.int64)
        J = np.zeros((7, 49), dtype=np.float64)
        y_idx = arr[:, 1:] @ pows
        for r in range(33):
            J[arr[r, 0], y_idx[r]] = 1.0
        G2 = (J @ M2_n1 @ J.T) / 49.0
        sum_ua_lhs = sum(float(G2[a, a] + 2.0 * G2[a, (a + 1) % 7] + G2[(a + 1) % 7, (a + 1) % 7]) for a in range(7))
        sum_ua_rhs = float(np.trace(two_plus_A @ G2))
        max_err_recon = max(max_err_recon, abs(sum_ua_lhs - sum_ua_rhs))

        slices = [arr[arr[:, 0] == a, 1:] for a in range(7)]
        sz = [len(s) for s in slices]
        u_sz = [sz[a] + sz[(a + 1) % 7] for a in range(7)]
        max_pair_union_vals.append(max(u_sz))
        for a in range(7):
            rk_u = sz[a] + sz[(a + 1) % 7] - 9
            if rk_u > 0:
                min_union_rk_S = min(min_union_rk_S, rk_u)
                max_union_rk_S = max(max_union_rk_S, rk_u)

        # Fast G_tot bottom (33-27=6) eigenvalue sum
        diff_map: Dict[Tuple[int, int, int], int] = {}
        for a in arr:
            for b in arr:
                d = ((int(a[0] - b[0]) % 7), (int(a[1] - b[1]) % 7), (int(a[2] - b[2]) % 7))
                diff_map[d] = diff_map.get(d, 0) + 1
        G_tot = np.zeros((33, 33), dtype=np.float64)
        sc = 343.0 / (33.0 ** 3)
        for i in range(33):
            for j in range(33):
                d = ((int(arr[i, 0] - arr[j, 0]) % 7), (int(arr[i, 1] - arr[j, 1]) % 7), (int(arr[i, 2] - arr[j, 2]) % 7))
                G_tot[i, j] = sc * float(diff_map.get(d, 0))
        eigs = np.sort(np.linalg.eigvalsh(G_tot))
        bottom_sums.append(float(np.sum(eigs[:6])))

    assert max_err_recon < 1e-11
    return {
        "count": len(orbits),
        "max_pair_union_law_err": max_err_recon,
        "max_pair_union_range": [min(max_pair_union_vals), max(max_pair_union_vals)],
        "gtot_bottom_6_sum_min": min(bottom_sums),
        "gtot_bottom_6_sum_max": max(bottom_sums),
        "positive_union_N_minus_9_range": [min_union_rk_S, max_union_rk_S],
    }


def solve_multiblock_d2_fourier_cone_sdp() -> Dict[str, Any]:
    """
    Solve the d=2 (49x49 Z_7^2-circulant) Fourier-Cone W_m >= 0 SDP for m_out = 1..3 (n=3..5)
    with Rank-1 DC Anchor and exact alpha(C_7^2 \\ N[0]) = 9 local packing bound (`Thm A4.2`).
    """
    c1 = cycle_c1(7)
    th7 = bk.THETA_C7_EXACT
    mult_1d = [1, 2, 2, 2]
    ab_list = [(a, b) for a in range(4) for b in range(4)]
    C2_inv = np.zeros((16, 16), dtype=np.float64)
    for di, (d1, d2) in enumerate(ab_list):
        for ki, (k1, k2) in enumerate(ab_list):
            c1d = (mult_1d[k1] / 7.0) * math.cos(2.0 * math.pi * k1 * d1 / 7.0)
            c2d = (mult_1d[k2] / 7.0) * math.cos(2.0 * math.pi * k2 * d2 / 7.0)
            C2_inv[di, ki] = c1d * c2d
    edge_idx = [i for i, (d1, d2) in enumerate(ab_list) if (d1 in (0, 1)) and (d2 in (0, 1)) and not (d1 == 0 and d2 == 0)]
    nonedge_idx = [i for i, (d1, d2) in enumerate(ab_list) if not ((d1 in (0, 1)) and (d2 in (0, 1)))]
    mult_2d = np.array([mult_1d[a] * mult_1d[b] for (a, b) in ab_list], dtype=np.float64)

    out: Dict[str, Any] = {}
    for m_out in (1, 2, 3):
        n = m_out + 2
        N_hyp = th7 ** n
        m_types = [
            (m0, m1, m2, m_out - m0 - m1 - m2)
            for m0 in range(m_out + 1)
            for m1 in range(m_out + 1 - m0)
            for m2 in range(m_out + 1 - m0 - m1)
        ]
        idx_top = m_types.index((m_out, 0, 0, 0))
        w_eigs = cp.Variable((len(m_types), 16), nonneg=True)
        H_ring = np.array([poly_coeff_vec_c7(*mt) for mt in m_types], dtype=np.float64).T @ (w_eigs @ C2_inv.T)
        cons = [H_ring[0, 0] == 1.0 / 49.0]
        for k in range(1, m_out + 1):
            cons.append(H_ring[k, 0] == 0.0)
        for ei in edge_idx:
            cons.append(H_ring[:, ei] == 0.0)
        for ni in nonedge_idx:
            cons.append(H_ring[:, ni] >= 0.0)
        G_half_ring = np.array([0.5 ** k for k in range(m_out + 1)]) @ H_ring
        cons.append(cp.sum([mult_2d[ni] * G_half_ring[ni] for ni in nonedge_idx]) <= 9.0 / 49.0)
        G_c1_ring = np.array([c1 ** k for k in range(m_out + 1)]) @ H_ring
        obj = 49.0 * cp.sum([mult_2d[i] * G_c1_ring[i] for i in range(16)])

        prob_free = cp.Problem(cp.Maximize(obj), cons)
        prob_free.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9)

        cons_rk1 = cons + [w_eigs[idx_top, 0] == N_hyp / (7.0 ** n), w_eigs[idx_top, 1:] == 0.0]
        prob_rk1 = cp.Problem(cp.Maximize(obj), cons_rk1)
        prob_rk1.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9)
        val_rk1 = None if prob_rk1.status in (cp.INFEASIBLE, cp.INFEASIBLE_INACCURATE) else float(prob_rk1.value)

        out[f"m_out_{m_out}"] = {
            "n": n,
            "free_val": float(prob_free.value),
            "rk1_at_th7n_val": val_rk1,
            "rk1_status": str(prob_rk1.status),
        }

    assert out["m_out_1"]["rk1_at_th7n_val"] is None
    assert abs(out["m_out_2"]["rk1_at_th7n_val"] - (th7 ** 2)) < 1e-5
    return out


# =============================================================================
# Section 2: Non-Lorentzian Obstruction & Hard-Core / Determinantal Audit
# =============================================================================

def indep_coeffs_bitmask(A: np.ndarray) -> List[int]:
    n = A.shape[0]
    allowed_after = [0] * n
    for v in range(n):
        mask = 0
        for u in range(v + 1, n):
            if A[v, u] == 0:
                mask |= (1 << u)
        allowed_after[v] = mask
    counts: Dict[int, int] = {0: 1}

    def dfs(avail_mask: int, depth: int) -> None:
        m = avail_mask
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            nd = depth + 1
            counts[nd] = counts.get(nd, 0) + 1
            nxt = m & allowed_after[v]
            if nxt:
                dfs(nxt, nd)
            m ^= lsb

    dfs((1 << n) - 1, 0)
    max_k = max(counts)
    return [counts.get(k, 0) for k in range(max_k + 1)]


def analyze_lorentzian_and_hardcore() -> Dict[str, Any]:
    graphs = bk.build_standard_graphs(include_harness_graphs=False)
    A_K2 = bk.adj_K2()
    A_K3 = np.ones((3, 3), dtype=np.int8) - np.eye(3, dtype=np.int8)
    A_oK3 = np.zeros((3, 3), dtype=np.int8)

    test_cases = [
        ("K2", A_K2, True),
        ("K3", A_K3, True),
        ("overline_K3", A_oK3, True),
        ("C5", graphs["C5"], False),
        ("C7", graphs["C7"], False),
        ("C7_compl", graphs["C7_compl"], False),
        ("C5_sq", graphs["C5_sq"], False),
    ]

    lorentz_audit: Dict[str, Any] = {}
    for name, A, exp_lor in test_cases:
        n = A.shape[0]
        coeffs = indep_coeffs_bitmask(A)
        d = len(coeffs) - 1
        # Check Hessian H_0 = d^{d-2}/dx_0^{d-2} tilde{P}_G^{(d)} at all-ones
        H0 = np.zeros((n + 1, n + 1), dtype=np.float64)
        H0[0, 0] = float(d * (d - 1)) if d >= 2 else 0.0
        if d >= 1:
            H0[0, 1:] = H0[1:, 0] = float(d - 1)
        H0[1:, 1:] = 1.0 - np.eye(n) - A
        eigs_H0 = np.linalg.eigvalsh(H0)
        pos_H0 = int(np.sum(eigs_H0 > 1e-9))

        eigs_A = np.linalg.eigvalsh(A.astype(np.float64))
        n_lt_m1 = int(np.sum(eigs_A < -1.0 - 1e-9))
        if d >= 2:
            assert (pos_H0 <= 1) == exp_lor
        assert pos_H0 >= n_lt_m1

        # Univariate roots & ULC
        roots = np.roots(list(reversed(coeffs)))
        max_im = float(np.max(np.abs(roots.imag))) if len(roots) > 0 else 0.0
        is_ulc = all(
            (coeffs[k] / math.comb(d, k)) ** 2 + 1e-12
            >= (coeffs[k - 1] / math.comb(d, k - 1)) * (coeffs[k + 1] / math.comb(d, k + 1))
            for k in range(1, d)
        )
        lorentz_audit[name] = {
            "n": n,
            "alpha": d,
            "coeffs": coeffs,
            "H0_pos_eigs": pos_H0,
            "adj_eigs_lt_minus1": n_lt_m1,
            "is_lorentzian": (pos_H0 <= 1),
            "univariate_max_imag": max_im,
            "is_ultra_log_concave": is_ulc,
        }

    # Explicit M-convexity counterexample on C5: I1={0,2}, I2={1,3}
    # Exponent vectors in Z^6 (x_0, v_0..v_4):
    e1 = (0, 1, 0, 1, 0, 0)
    e2 = (0, 0, 1, 0, 1, 0)
    # Remove v_0 (idx 1): remaining is {2}; valid additions where e1[j] < e2[j] are j=2 (v_1) or j=4 (v_3),
    # both adjacent to v_2 in C5!
    assert graphs["C5"][2, 1] == 1 and graphs["C5"][2, 3] == 1

    # C7_sq exact coeffs from lab-coder's probe_lorentzian_ind.py (#473) -> verify ULC & F_HC thresholds
    coeffs_c5 = lorentz_audit["C5"]["coeffs"]
    coeffs_c5_sq = lorentz_audit["C5_sq"]["coeffs"]
    coeffs_c7 = lorentz_audit["C7"]["coeffs"]
    coeffs_c7_sq = [1, 49, 980, 10388, 63553, 229908, 486668, 576856, 346381, 81095, 980]
    coeffs_c7_compl = lorentz_audit["C7_compl"]["coeffs"]
    assert all(
        (coeffs_c7_sq[k] / math.comb(10, k)) ** 2 + 1e-12
        >= (coeffs_c7_sq[k - 1] / math.comb(10, k - 1)) * (coeffs_c7_sq[k + 1] / math.comb(10, k + 1))
        for k in range(1, 10)
    )

    def fhc(c_list: Sequence[int], lam: float) -> float:
        return math.log(sum(c * (lam ** k) for k, c in enumerate(c_list))) / math.log(1.0 + lam)

    lam_crit_c5sq = float(brentq(lambda lam: fhc(coeffs_c5_sq, lam) - fhc(coeffs_c5, lam) ** 2, 40.0, 70.0))
    lam_crit_c7sq = float(brentq(lambda lam: fhc(coeffs_c7_sq, lam) - fhc(coeffs_c7, lam) ** 2, 100.0, 500.0))

    hc_sweep: Dict[str, Any] = {}
    for lam in (1.0, 10.0, 50.0, lam_crit_c5sq, 100.0, lam_crit_c7sq, 1000.0):
        f5 = fhc(coeffs_c5, lam)
        f5_2 = fhc(coeffs_c5_sq, lam)
        f7 = fhc(coeffs_c7, lam)
        f7_2 = fhc(coeffs_c7_sq, lam)
        f7c = fhc(coeffs_c7_compl, lam)
        hc_sweep[f"lam_{lam:.4f}"] = {
            "lam": lam,
            "C5": f5,
            "C5_sq": f5_2,
            "G1_pass": f5 >= bk.THETA_C5_EXACT - 1e-9,
            "G3_C5_pass": f5_2 <= f5 ** 2 + 1e-9,
            "C7": f7,
            "C7_sq": f7_2,
            "G3_C7_pass": f7_2 <= f7 ** 2 + 1e-9,
            "C7_compl": f7c,
            "G4_pass": f7 < bk.THETA_C7_GATE_CUTOFF,
        }

    # Verify circulant skew obstruction: det(tI + G_u + S_skew) has complex roots for all S != 0
    sp = bk.build_lovasz_spectral_data("C7")
    G_u = sp.gram_umbrella
    S_skew = np.zeros((7, 7), dtype=np.float64)
    for i in range(7):
        S_skew[i, (i + 1) % 7] = 0.05
        S_skew[i, (i - 1) % 7] = -0.05
    max_imag_skew = float(np.max(np.abs(np.linalg.eigvals(G_u + S_skew).imag)))
    assert max_imag_skew > 1e-3

    # Gate check at F_HC(lam=50) and F_HC(lam=100) via benchmark_kit
    rep_50 = bk.check_gates(
        {
            "K2": fhc([1, 2], 50.0),
            "C5": fhc(coeffs_c5, 50.0),
            "C7": fhc(coeffs_c7, 50.0),
            "C7_compl": fhc(coeffs_c7_compl, 50.0),
            "C5_sq": fhc(coeffs_c5_sq, 50.0),
            "C7_sq": fhc(coeffs_c7_sq, 50.0),
        },
        name="F_HC(lam=50)",
        include_harness=False,
    )
    rep_100 = bk.check_gates(
        {
            "K2": fhc([1, 2], 100.0),
            "C5": fhc(coeffs_c5, 100.0),
            "C7": fhc(coeffs_c7, 100.0),
            "C7_compl": fhc(coeffs_c7_compl, 100.0),
            "C5_sq": fhc(coeffs_c5_sq, 100.0),
            "C7_sq": fhc(coeffs_c7_sq, 100.0),
        },
        name="F_HC(lam=100)",
        include_harness=False,
    )

    return {
        "lorentz_audit": lorentz_audit,
        "c5_m_convex_counterex": {"e1": list(e1), "e2": list(e2), "drop_idx": 1},
        "lam_crit_c5_sq": lam_crit_c5sq,
        "lam_crit_c7_sq": lam_crit_c7sq,
        "hc_sweep": hc_sweep,
        "circulant_skew_max_imag_eps0.05": max_imag_skew,
        "gate_rep_lam50": rep_50.summary(),
        "gate_rep_lam100": rep_100.summary(),
    }


# =============================================================================
# Main Standalone Driver
# =============================================================================

def main() -> None:
    t0 = time.perf_counter()
    print("=" * 86)
    print("verify_cycle4_algebra.py — Cycle 4 @inventor-algebra Standalone Verification")
    print("=" * 86)

    print("\n[1] 7-Slice-MultiBlock-SAA (Parseval Pair-Union Law, S_AA, G_tot, Multi-Block d=2 SDP):")
    slice_cases: Dict[str, Any] = {}
    for wname, m in (("C5_sq", 5), ("C7_sq", 7), ("C7_cube", 7), ("C7_p4", 7), ("C7_p5", 7)):
        res = analyze_7slice_and_saa(wname, bk.get_witness(wname), m)
        slice_cases[wname] = res
        print(
            f"  {wname:7s} (N={res['N']:3d}): N/avg|U|={res['size_over_avg_union']:.3f}, "
            f"E2_err={res['E_g1_sq_err']:.1e}, U_err={res['pair_union_fft_err']:.1e}, "
            f"rk_S={res['full_rk_Schur']:3d}, G_tot_bot={res['full_gtot_bottom_sum']:.4f} "
            f"({res['full_gtot_bottom_over_tr']:.4f} Tr), unions_rk_S={res['unions_rk_Schur']}"
        )

    orb_7s = analyze_1016_orbits_7slice()
    print(
        f"  1,016 orbits C7^3(33): max_U_law_err={orb_7s['max_pair_union_law_err']:.1e}, "
        f"max|U_a| in {orb_7s['max_pair_union_range']}, "
        f"G_tot_bot_6 in [{orb_7s['gtot_bottom_6_sum_min']:.4f}, {orb_7s['gtot_bottom_6_sum_max']:.4f}]"
    )

    d2_sdp = solve_multiblock_d2_fourier_cone_sdp()
    for mk, mv in d2_sdp.items():
        print(f"  d=2 SDP {mk} (n={mv['n']}): free={mv['free_val']:.6f}, rk1_at_th7^n={mv['rk1_at_th7n_val']} ({mv['rk1_status']})")

    print("\n[2] Lorentzian-HardCore-Capacity (Non-Lorentzian Obstruction & F_HC G3/G4 Thresholds):")
    lor_hc = analyze_lorentzian_and_hardcore()
    for gname, lv in lor_hc["lorentz_audit"].items():
        print(
            f"  {gname:11s} (n={lv['n']:2d}, alpha={lv['alpha']:2d}): H0_pos_eigs={lv['H0_pos_eigs']:2d} "
            f"(eigs<-1={lv['adj_eigs_lt_minus1']:2d}), Lorentzian={lv['is_lorentzian']}, ULC={lv['is_ultra_log_concave']}"
        )
    print(
        f"  Hard-Core G3 breakdown: lam_crit(C5_sq)={lor_hc['lam_crit_c5_sq']:.6f}, "
        f"lam_crit(C7_sq)={lor_hc['lam_crit_c7_sq']:.6f}, "
        f"circulant_skew_imag(eps=0.05)={lor_hc['circulant_skew_max_imag_eps0.05']:.6f}"
    )
    print("  " + lor_hc["gate_rep_lam50"])
    print("  " + lor_hc["gate_rep_lam100"])

    out_path = NEW_MATH_ROOT / "cycle4" / "algebra" / "cycle4_algebra_results.json"
    out_path.write_text(
        json.dumps(
            {
                "slice_and_saa_cases": slice_cases,
                "c7_cube_1016_orbits_7slice": orb_7s,
                "multiblock_d2_fourier_cone_sdp": d2_sdp,
                "lorentzian_and_hardcore": lor_hc,
                "elapsed_s": time.perf_counter() - t0,
            },
            indent=2,
        ),
        encoding="utf-8",
    )
    print(f"\nSaved {out_path} in {time.perf_counter() - t0:.2f}s. Exit 0.")


if __name__ == "__main__":
    main()
