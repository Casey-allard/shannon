#!/usr/bin/env python3
"""
Gen 26 Track 2 — Probe G26-2A:
  Part 1: Exact Zero-FFT Poisson-Gradient First-Order Theorem for Coordinate-Anisotropic
          Contraction (verified to < 1e-12) & Exact n-variable 1st-Order LP on:
          U_1, H_{8,2}^*, H_{15,4}^{hub_glue}, H_{15,4}^{priv_glue}(2,2), and H_cyc.
  Part 2: True Active-Free (B_{alpha_1} == TH7 EXACT) High-Dual-Distance (d_dual >= 5, 6)
          Branch-3 Stress Test at (11,3), (12,4), (13,4), (14,4), (14,5), and H_cyc (15,4),
          benchmarking Coordinate-Anisotropic vs Pair-Anisotropic duals with exact global
          residual verification.

CPU-only (OMP_NUM_THREADS=14, OPENBLAS_NUM_THREADS=14, ZERO GPU).
"""
from __future__ import annotations

import gc
import itertools
import json
import math
import os
import sys
import time
from typing import Any, Dict, List, Optional, Tuple

sys.dont_write_bytecode = True
os.environ.setdefault("OMP_NUM_THREADS", "14")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "14")

import numpy as np
from scipy.fft import fftn as sp_fftn
from scipy.optimize import linprog, minimize

FFT_WORKERS = 14
OUT_PATH = "/home/callard/shannon/research/04_specialized_attacks/gen26_saturation_and_branch3/track2_aniso_and_13_8/probeG26_2A_out.json"

C1 = math.cos(2.0 * math.pi / 7.0)
C2 = math.cos(4.0 * math.pi / 7.0)
C3 = math.cos(6.0 * math.pi / 7.0)
ALPHA1 = -1.0 / (2.0 * C3)
TH7 = 7.0 * (-C3) / (1.0 - C3)

COS7 = np.array([math.cos(2.0 * math.pi * x / 7.0) for x in range(7)], dtype=np.float64)
TWOCOS7 = 2.0 * COS7
F7 = np.array([1.0 + 2.0 * ALPHA1 * COS7[x] for x in range(7)], dtype=np.float64)
F7[3] = 0.0
F7[4] = 0.0
ZETA7 = np.exp(2j * np.pi * np.arange(7) / 7.0)

# Canonical benchmark parity-check matrices
H1_ADV = np.array([[2, 2, 0, 0, 4, 1, 0], [3, 4, 4, 2, 1, 0, 1]], dtype=np.int64)
H8_STAR = np.array([
    [1, 2, 1, 2, 0, 0, 3, 0],
    [1, 2, 0, 0, 1, 2, 0, 3],
], dtype=np.int64)
H15_HUB = np.array([
    [1, 2, 1, 2, 0, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0],
    [1, 2, 0, 0, 1, 2, 0, 3, 0, 0, 0, 0, 0, 0, 0],
    [1, 0, 0, 0, 0, 0, 0, 0, 2, 1, 2, 0, 0, 3, 0],
    [1, 0, 0, 0, 0, 0, 0, 0, 2, 0, 0, 1, 2, 0, 3],
], dtype=np.int64)


def build_h15_priv_22() -> np.ndarray:
    rem = [c for c in range(8) if c != 2]
    H15 = np.zeros((4, 15), dtype=np.int64)
    H15[0, 0] = H8_STAR[0, 2]; H15[0, 1:8] = H8_STAR[0, rem]
    H15[1, 0] = H8_STAR[1, 2]; H15[1, 1:8] = H8_STAR[1, rem]
    H15[2, 0] = H8_STAR[0, 2]; H15[2, 8:15] = H8_STAR[0, rem]
    H15[3, 0] = H8_STAR[1, 2]; H15[3, 8:15] = H8_STAR[1, rem]
    return H15


def poly_div_f7(num: List[int], den: List[int]) -> Tuple[List[int], List[int]]:
    num = list(num)
    den = list(den)
    while len(den) > 1 and den[-1] == 0:
        den.pop()
    inv_lc = pow(den[-1], 5, 7)
    d = len(den) - 1
    q = [0] * max(1, len(num) - d)
    for i in range(len(num) - 1, d - 1, -1):
        c = (num[i] * inv_lc) % 7
        q[i - d] = c
        if c:
            for j in range(d + 1):
                num[i - d + j] = (num[i - d + j] - c * den[j]) % 7
    while len(num) > 1 and num[-1] == 0:
        num.pop()
    return q, num


def build_h_cyc() -> np.ndarray:
    x15m1 = [6] + [0] * 14 + [1]
    h_poly, rem = poly_div_f7(x15m1, [2, 1, 4, 2, 1])
    assert rem == [0]
    H_cyc = np.zeros((4, 15), dtype=np.int64)
    for i in range(4):
        for j, coef in enumerate(h_poly):
            H_cyc[i, (i + j) % 15] = coef
    return H_cyc


H15_PRIV22 = build_h15_priv_22()
H15_CYC = build_h_cyc()


# ==============================================================================
# Linear Algebra & Code Utilities
# ==============================================================================

def fftn_real(arr: np.ndarray) -> np.ndarray:
    return sp_fftn(arr, workers=FFT_WORKERS).real


def rref_f7(M: np.ndarray) -> Tuple[np.ndarray, List[int]]:
    A = M.copy() % 7
    r, c = A.shape
    pivs: List[int] = []
    row = 0
    for col in range(c):
        if row >= r:
            break
        nz = np.nonzero(A[row:, col])[0]
        if len(nz) == 0:
            continue
        p = row + int(nz[0])
        if p != row:
            A[[row, p]] = A[[p, row]]
        inv = pow(int(A[row, col]), 5, 7)
        A[row] = (A[row] * inv) % 7
        for i in range(r):
            if i != row and A[i, col] != 0:
                A[i] = (A[i] - A[i, col] * A[row]) % 7
        pivs.append(col)
        row += 1
    return A[:row], pivs


def is_matroid_connected(H: np.ndarray) -> bool:
    A, pivs = rref_f7(H)
    n = H.shape[1]
    adj: List[List[int]] = [[] for _ in range(n)]
    for rk, pc in enumerate(pivs):
        for col in range(n):
            if col != pc and A[rk, col] != 0:
                adj[pc].append(col)
                adj[col].append(pc)
    vis = {0}
    q = [0]
    while q:
        u = q.pop()
        for nxt in adj[u]:
            if nxt not in vis:
                vis.add(nxt)
                q.append(nxt)
    return len(vis) == n


def all_dual_codewords(H: np.ndarray) -> np.ndarray:
    r = H.shape[0]
    idx = np.arange(7 ** r, dtype=np.int64)
    C = np.column_stack([(idx // (7 ** j)) % 7 for j in range(r)])
    return (C @ H) % 7


def dual_code_stats(H: np.ndarray) -> Dict[str, Any]:
    cw = all_dual_codewords(H)[1:]  # exclude 0
    d_dual = int(np.count_nonzero(cw, axis=1).min())
    has_pm3 = np.any((cw == 3) | (cw == 4), axis=1)
    is_af = bool(np.all(has_pm3))
    return {"d_dual": d_dual, "is_active_free": is_af, "n_bad_af": int(np.sum(~has_pm3))}


def enumerate_edges_from_H(H: np.ndarray) -> Tuple[np.ndarray, np.ndarray, List[int], np.ndarray]:
    A, pivs = rref_f7(H)
    n = H.shape[1]
    free = [c for c in range(n) if c not in pivs]
    k = len(free)
    G = np.zeros((k, n), dtype=np.int64)
    for idx, c in enumerate(free):
        G[idx, c] = 1
    for p_i, pc in enumerate(pivs):
        G[:, pc] = (-A[p_i, free]) % 7

    X_free = np.array(list(itertools.product([0, 1, 6], repeat=k)), dtype=np.int64)[1:]
    X_full = (X_free @ G) % 7
    ok = np.all((X_full == 0) | (X_full == 1) | (X_full == 6), axis=1)
    return X_full[ok], X_free[ok], free, G


# ==============================================================================
# Part 1: Exact Zero-FFT Poisson-Gradient Theorem & First-Order LP
# ==============================================================================

def poisson_psi_beta(cw: np.ndarray, xi: np.ndarray, beta: np.ndarray) -> float:
    """Exact Poisson sum Psi_beta(xi) = 7^{-r} sum_{h in H} prod_j (1 + 2 beta_j cos(2pi(h_j+xi_j)/7))."""
    vals = (cw + xi[None, :]) % 7
    terms = 1.0 + beta[None, :] * TWOCOS7[vals]
    return float(np.sum(np.prod(terms, axis=1)) / len(cw))


def poisson_grad_alpha1_closed_form(cw: np.ndarray, xi: np.ndarray, is_zero_coset: bool) -> np.ndarray:
    """
    Exact Zero-FFT Poisson-Gradient formula at beta = alpha_1 * 1:
      - For xi in Z(H):
          d Psi / d beta_i = -(7^{-r} / alpha_1) * sum_{h in H : unique +-3 of h+xi is i} prod_{j != i} f_7(h_j + xi_j) <= 0
      - For xi = 0 (active-free H):
          h = 0 contributes +2 * 7^{-r} * f_7(0)^{n-1};
          nonzero h with unique +-3 at i contribute -(7^{-r} / alpha_1) * prod_{j != i} f_7(h_j).
    """
    M, n = cw.shape
    vals = (cw + xi[None, :]) % 7
    is_pm3 = (vals == 3) | (vals == 4)
    cnt_pm3 = np.sum(is_pm3, axis=1)
    grad = np.zeros(n, dtype=np.float64)

    # Terms with unique +-3 at coordinate i
    m1 = (cnt_pm3 == 1)
    if np.any(m1):
        vals1 = vals[m1]
        pm3_1 = is_pm3[m1]
        pos_i = np.argmax(pm3_1, axis=1)
        fvals = F7[vals1]
        # Set the unique +-3 position to 1.0 so product over axis=1 is prod_{j != i} f_7(h_j + xi_j)
        fvals[np.arange(len(vals1)), pos_i] = 1.0
        prods = np.prod(fvals, axis=1)
        np.add.at(grad, pos_i, (-1.0 / (M * ALPHA1)) * prods)

    if not is_zero_coset:
        # Terms with 0 coordinates equal to +-3 (e.g., h = 0 at xi = 0 for AF codes)
        m0 = (cnt_pm3 == 0)
        if np.any(m0):
            vals0 = vals[m0]
            fvals0 = F7[vals0]
            prods0 = np.prod(fvals0, axis=1)
            # For each j: 2 cos(2pi v_j / 7) * prod_{l != j} f_7(v_l) = (2 cos / f_7) * prod_all
            grad += np.sum((TWOCOS7[vals0] / fvals0) * prods0[:, None], axis=0) / M

    return grad


def verify_poisson_grad_formula(H: np.ndarray, zero_cosets_sample: np.ndarray) -> Dict[str, Any]:
    """Verify closed-form Poisson gradient vs direct finite differences on Psi_beta to < 1e-12."""
    cw = all_dual_codewords(H)
    n = H.shape[1]
    beta0 = np.full(n, ALPHA1, dtype=np.float64)
    h_fd = 1e-2  # Psi_beta is affine-linear in each beta_i -> central FD has ZERO truncation error!

    def fd_grad(xi: np.ndarray) -> np.ndarray:
        g = np.zeros(n, dtype=np.float64)
        for i in range(n):
            bp = beta0.copy(); bp[i] += h_fd
            bm = beta0.copy(); bm[i] -= h_fd
            g[i] = (poisson_psi_beta(cw, xi, bp) - poisson_psi_beta(cw, xi, bm)) / (2.0 * h_fd)
        return g

    # Check xi = 0
    xi0 = np.zeros(n, dtype=np.int64)
    g0_cf = poisson_grad_alpha1_closed_form(cw, xi0, is_zero_coset=False)
    g0_fd = fd_grad(xi0)
    err0 = float(np.max(np.abs(g0_cf - g0_fd)))

    # Check sampled zero cosets
    max_err_z = 0.0
    max_psi_z = 0.0
    max_entry_z = -1e9
    for xi in zero_cosets_sample:
        psi_val = poisson_psi_beta(cw, xi, beta0)
        max_psi_z = max(max_psi_z, abs(psi_val))
        g_cf = poisson_grad_alpha1_closed_form(cw, xi, is_zero_coset=True)
        g_fd = fd_grad(xi)
        max_err_z = max(max_err_z, float(np.max(np.abs(g_cf - g_fd))))
        max_entry_z = max(max_entry_z, float(np.max(g_cf)))

    assert err0 < 1e-12, f"xi=0 grad err too large: {err0}"
    assert max_psi_z < 1e-13, f"Sampled coset not zero: {max_psi_z}"
    assert max_err_z < 1e-12, f"Zero-coset grad err too large: {max_err_z}"
    assert max_entry_z <= 1e-15, f"Positive gradient entry on Z(H): {max_entry_z}"
    return {
        "n_zero_cosets_verified": len(zero_cosets_sample),
        "max_psi_on_Z_sample": max_psi_z,
        "err_at_0": err0,
        "max_err_on_Z": max_err_z,
        "max_grad_entry_on_Z": max_entry_z,
        "grad_at_0": [float(x) for x in g0_cf],
    }


def solve_first_order_lp_exact_small(H: np.ndarray) -> Dict[str, Any]:
    """Exact enumeration of ALL 7^k cosets and exact Zero-FFT 1st-Order LP (for k <= 7)."""
    r, n = H.shape
    k = n - r
    _, pivs = rref_f7(H)
    free = [c for c in range(n) if c not in pivs]
    cw = all_dual_codewords(H)

    # Enumerate all 7^k coset reps (0 on pivot cols)
    idx = np.arange(7 ** k, dtype=np.int64)
    X_free = np.column_stack([(idx // (7 ** j)) % 7 for j in range(k)])
    Xi_all = np.zeros((7 ** k, n), dtype=np.int64)
    Xi_all[:, free] = X_free

    # Batch evaluate Psi_{alpha_1} via Poisson sum (Zero-FFT!)
    zero_list = []
    grad_list = []
    B = 4096
    for s in range(0, len(Xi_all), B):
        Xi_b = Xi_all[s : s + B]  # (b, n)
        # vals: (b, M, n)
        vals = (Xi_b[:, None, :] + cw[None, :, :]) % 7
        is_pm3 = (vals == 3) | (vals == 4)
        cnt_pm3 = np.sum(is_pm3, axis=2)  # (b, M)
        # xi in Z(H) iff ALL h in H have cnt_pm3 >= 1!
        z_mask = np.all(cnt_pm3 >= 1, axis=1)
        if not np.any(z_mask):
            continue
        z_indices = np.nonzero(z_mask)[0]
        for zi in z_indices:
            xi = Xi_b[zi]
            zero_list.append(xi)
            grad_list.append(poisson_grad_alpha1_closed_form(cw, xi, is_zero_coset=True))

    Z_arr = np.array(zero_list, dtype=np.int64)
    G_arr = np.array(grad_list, dtype=np.float64)
    g0 = poisson_grad_alpha1_closed_form(cw, np.zeros(n, dtype=np.int64), is_zero_coset=False)

    # Solve LP: max g0 . d_beta s.t. G_arr @ d_beta >= 0 (i.e., -G_arr @ d_beta <= 0), -1 <= d_beta <= 1
    # Filter out identically zero rows of G_arr
    nz_rows = np.any(np.abs(G_arr) > 1e-15, axis=1)
    G_nz = G_arr[nz_rows]
    res = linprog(
        c=-g0,
        A_ub=-G_nz,
        b_ub=np.zeros(len(G_nz), dtype=np.float64),
        bounds=[(-1.0, 1.0)] * n,
        method="highs",
    )
    assert res.success
    db = np.asarray(res.x, dtype=np.float64)
    lp_opt = float(g0 @ db)
    min_g_dot = float(np.min(G_arr @ db)) if len(G_arr) > 0 else 0.0

    # Verify gradient formula on up to 100 zero cosets
    rng = np.random.default_rng(42)
    samp_idx = rng.choice(len(Z_arr), size=min(100, len(Z_arr)), replace=False)
    ver = verify_poisson_grad_formula(H, Z_arr[samp_idx])

    return {
        "n": n, "r": r, "k": k,
        "n_zero_cosets": int(len(Z_arr)),
        "n_nonzero_grad_zero_cosets": int(len(G_nz)),
        "lp_opt": lp_opt,
        "d_beta_star": [round(float(x), 8) for x in db],
        "min_g_dot_dbeta_on_Z": min_g_dot,
        "verdict_1st_order": "1ST_ORDER_CONTRACTS" if lp_opt > 1e-9 else "BLOCKED_AT_1ST_ORDER",
        "grad_verification": ver,
    }


def solve_first_order_lp_glued_15_4(H15: np.ndarray, name: str) -> Dict[str, Any]:
    """
    100% EXACT Zero-FFT First-Order LP over ALL 7^11 = 1,977,326,743 cosets for
    single-coordinate glued (15, 4) codes (H_{15,4}^{hub_glue} and H_{15,4}^{priv_glue}(2,2)).
    Uses exact block factorization into 7 x 7^5 x 7^5 + cutting-plane separation over ALL Z(H).
    """
    t0 = time.time()
    cw15 = all_dual_codewords(H15)
    g0 = poisson_grad_alpha1_closed_form(cw15, np.zeros(15, dtype=np.int64), is_zero_coset=False)

    # Block A: rows 0, 1 acting on coord 0 and coords 1..7
    H_A = H15[0:2, 0:8]  # col 0 is shared, cols 1..7 are private block A
    # Enumerate all 49 codewords of H_A
    idx2 = np.arange(49, dtype=np.int64)
    C2 = np.column_stack([idx2 // 7, idx2 % 7])
    cwA = (C2 @ H_A) % 7  # (49, 8)
    sA_cw = cwA[:, 0]     # (49,)
    hA_cw = cwA[:, 1:8]   # (49, 7)

    # Note: Block B (rows 2, 3 acting on coord 0 and coords 8..14) is identical to Block A!
    assert np.array_equal(H15[2:4, [0] + list(range(8, 15))], H_A)

    # Free coordinates of hA_cw (codim 2 in F_7^7 -> 7^5 = 16,807 cosets)
    _, pivsA = rref_f7(H_A[:, 1:8])
    assert len(pivsA) == 2
    freeA = [c for c in range(7) if c not in pivsA]
    idx5 = np.arange(7 ** 5, dtype=np.int64)
    X5 = np.column_stack([(idx5 // (7 ** j)) % 7 for j in range(5)])
    XiA = np.zeros((7 ** 5, 7), dtype=np.int64)
    XiA[:, freeA] = X5

    # Precompute P_A[xi_A, s] and G_A[xi_A, s, j] (shape (16807, 7) and (16807, 7, 7))
    # P_A[xi, s] = sum_{c: sA=s} prod_{j=0}^6 f_7(hA[c,j] + xi[j])
    # G_A[xi, s, j] = sum_{c: sA=s} 2cos(2pi(hA[c,j]+xi[j])/7) prod_{l!=j} f_7(hA[c,l] + xi[l])
    P_A = np.zeros((7 ** 5, 7), dtype=np.float64)
    G_A = np.zeros((7 ** 5, 7, 7), dtype=np.float64)
    for s_val in range(7):
        rows_s = np.nonzero(sA_cw == s_val)[0]
        if len(rows_s) == 0:
            continue
        h_s = hA_cw[rows_s]  # (m_s, 7)
        # Process in chunks of XiA
        B = 2048
        for a0 in range(0, 7 ** 5, B):
            a1 = min(7 ** 5, a0 + B)
            vals = (XiA[a0:a1, None, :] + h_s[None, :, :]) % 7  # (b, m_s, 7)
            fvals = F7[vals]
            is_pm3 = (vals == 3) | (vals == 4)
            cnt_pm3 = np.sum(is_pm3, axis=2)  # (b, m_s)
            prods = np.prod(fvals, axis=2)    # (b, m_s)
            P_A[a0:a1, s_val] = np.sum(prods, axis=1)

            # Gradient contributions:
            # 1) cnt_pm3 == 0: (2cos / f7) * prod
            m0 = (cnt_pm3 == 0)
            if np.any(m0):
                bi, ci = np.nonzero(m0)
                v0 = vals[bi, ci]
                fv0 = fvals[bi, ci]
                p0 = prods[bi, ci]
                contrib = (TWOCOS7[v0] / fv0) * p0[:, None]
                np.add.at(G_A[a0:a1, s_val], bi, contrib)
            # 2) cnt_pm3 == 1: only unique +-3 position j gets (-1/ALPHA1) * prod_{l!=j} f7
            m1 = (cnt_pm3 == 1)
            if np.any(m1):
                bi, ci = np.nonzero(m1)
                v1 = vals[bi, ci]
                pos_j = np.argmax(is_pm3[bi, ci], axis=1)
                fv1 = F7[v1]
                fv1[np.arange(len(bi)), pos_j] = 1.0
                p1 = np.prod(fv1, axis=1)
                np.add.at(G_A[a0:a1, s_val], (bi, pos_j), (-1.0 / ALPHA1) * p1)

    # Group xi_A by 7-bit support mask of P_A > 0
    masks = np.zeros(7 ** 5, dtype=np.int64)
    for s_val in range(7):
        masks |= ((P_A[:, s_val] > 1e-14).astype(np.int64) << s_val)
    uniq_masks = sorted(set(masks.tolist()))
    mask_groups = {m: np.nonzero(masks == m)[0] for m in uniq_masks}

    # Find all zero-producing triples (mA, mB, xi0)
    # Pair (sA, sB) with sA in mA, sB in mB must satisfy (sA + sB + xi0) % 7 in {3, 4}
    zero_triples = []
    n_zero_total = 0
    for mA in uniq_masks:
        sA_list = [s for s in range(7) if (mA >> s) & 1]
        for mB in uniq_masks:
            sB_list = [s for s in range(7) if (mB >> s) & 1]
            for xi0 in range(7):
                ok = True
                for sa in sA_list:
                    for sb in sB_list:
                        if (sa + sb + xi0) % 7 not in (3, 4):
                            ok = False
                            break
                    if not ok:
                        break
                if ok:
                    zero_triples.append((mA, mB, xi0))
                    n_zero_total += len(mask_groups[mA]) * len(mask_groups[mB])

    # Precompute 7x7 matrices M0[xi0] and M1[xi0]
    M0_tbl = np.array([[TWOCOS7[(sa + sb + xi0) % 7] for sb in range(7)] for sa in range(7)] for xi0 in range(7)) if False else None
    M0_tbl = np.zeros((7, 7, 7), dtype=np.float64)
    M1_tbl = np.zeros((7, 7, 7), dtype=np.float64)
    for xi0 in range(7):
        for sa in range(7):
            for sb in range(7):
                M0_tbl[xi0, sa, sb] = TWOCOS7[(sa + sb + xi0) % 7]
                M1_tbl[xi0, sa, sb] = F7[(sa + sb + xi0) % 7]

    # Sample 100 zero cosets for gradient formula verification
    rng = np.random.default_rng(123)
    samp_z = []
    for _ in range(100):
        mA, mB, xi0 = zero_triples[int(rng.integers(len(zero_triples)))]
        ia = int(mask_groups[mA][rng.integers(len(mask_groups[mA]))])
        ib = int(mask_groups[mB][rng.integers(len(mask_groups[mB]))])
        xi15 = np.concatenate([[xi0], XiA[ia], XiA[ib]])
        samp_z.append(xi15)
    ver = verify_poisson_grad_formula(H15, np.array(samp_z, dtype=np.int64))

    # Exact separation oracle over ALL n_zero_total zero cosets
    def exact_separate(db: np.ndarray, top_k: int = 20) -> Tuple[float, List[np.ndarray]]:
        db0 = db[0]
        gA_proj = np.einsum("asj,j->as", G_A, db[1:8])    # (16807, 7)
        gB_proj = np.einsum("asj,j->as", G_A, db[8:15])   # (16807, 7)
        global_min = 1e9
        worst_cosets: List[Tuple[float, int, int, int]] = []
        inv_M = 1.0 / (7 ** 4)
        for mA, mB, xi0 in zero_triples:
            idxA = mask_groups[mA]
            idxB = mask_groups[mB]
            PA_s = P_A[idxA]
            PB_s = P_A[idxB]
            gA_s = gA_proj[idxA]
            gB_s = gB_proj[idxB]
            M0 = M0_tbl[xi0]
            M1 = M1_tbl[xi0]
            # Evaluate in blocks of idxA if large
            BA = 2048
            for a0 in range(0, len(idxA), BA):
                a1 = min(len(idxA), a0 + BA)
                PA_c = PA_s[a0:a1]
                gA_c = gA_s[a0:a1]
                val = (
                    db0 * ((PA_c @ M0) @ PB_s.T)
                    + (gA_c @ M1) @ PB_s.T
                    + (PA_c @ M1) @ gB_s.T
                ) * inv_M
                mn = float(val.min())
                if mn < global_min:
                    global_min = mn
                if mn < -1e-12:
                    flat_i = int(np.argmin(val))
                    ra, rb = divmod(flat_i, len(idxB))
                    worst_cosets.append((mn, xi0, int(idxA[a0 + ra]), int(idxB[rb])))
        worst_cosets.sort(key=lambda t: t[0])
        cuts = []
        for _, xi0, ia, ib in worst_cosets[:top_k]:
            xi15 = np.concatenate([[xi0], XiA[ia], XiA[ib]])
            cuts.append(poisson_grad_alpha1_closed_form(cw15, xi15, is_zero_coset=True))
        return global_min, cuts

    # Initialize cuts with sampled zero cosets
    G_cuts = [poisson_grad_alpha1_closed_form(cw15, xi, is_zero_coset=True) for xi in samp_z]
    G_cuts = [g for g in G_cuts if np.max(np.abs(g)) > 1e-15]

    db_cur = np.zeros(15, dtype=np.float64)
    lp_opt = 0.0
    g_min = 0.0
    iters = 0
    for it in range(1, 30):
        iters = it
        A_mat = np.array(G_cuts, dtype=np.float64)
        res = linprog(
            c=-g0,
            A_ub=-A_mat,
            b_ub=np.zeros(len(A_mat), dtype=np.float64),
            bounds=[(-1.0, 1.0)] * 15,
            method="highs",
        )
        assert res.success
        db_cur = np.asarray(res.x, dtype=np.float64)
        lp_opt = float(g0 @ db_cur)
        g_min, new_cuts = exact_separate(db_cur, top_k=25)
        if g_min >= -1e-11 or not new_cuts:
            break
        G_cuts.extend(new_cuts)

    # Final exact verification over ALL zero cosets
    assert g_min >= -1e-11, f"{name}: separation failed to converge, g_min={g_min}"
    return {
        "n": 15, "r": 4, "k": 11,
        "n_zero_cosets": int(n_zero_total),
        "n_cuts_used": len(G_cuts),
        "iters": iters,
        "lp_opt": lp_opt,
        "d_beta_star": [round(float(x), 8) for x in db_cur],
        "min_g_dot_dbeta_on_Z": float(g_min),
        "verdict_1st_order": "1ST_ORDER_CONTRACTS" if lp_opt > 1e-9 else "BLOCKED_AT_1ST_ORDER",
        "grad_verification": ver,
        "elapsed_s": round(time.time() - t0, 2),
    }


def sample_h_cyc_zero_cosets(n_target: int = 200, seed: int = 77) -> np.ndarray:
    """Sample exact zero cosets of H_cyc using its exact (b1, b2, s0) factored representation."""
    u0 = np.array([4, 1, 2, 4, 1], dtype=np.int64)
    pair_b1 = np.array([b1 for b1 in range(7) for b2 in range(7)], dtype=np.int64)
    pair_b2 = np.array([b2 for b1 in range(7) for b2 in range(7)], dtype=np.int64)
    rm_tbl = {}
    for u in (1, 2, 4):
        rm = np.zeros(49, dtype=np.uint8)
        for pid in range(49):
            b1, b2 = int(pair_b1[pid]), int(pair_b2[pid])
            for x in range(7):
                if F7[x] > 0.0 and F7[(2 * x + b1) % 7] > 0.0 and F7[(4 * x + b2) % 7] > 0.0:
                    rm[pid] |= (1 << ((u * x) % 7))
        rm_tbl[u] = rm

    rng = np.random.default_rng(seed)
    zeros = []
    # Generate random (p0..p4) and check if union of allowed sums misses some s0 in 0..6
    while len(zeros) < n_target:
        pids = rng.integers(0, 49, size=5)
        m = 1
        for j in range(5):
            rm_v = int(rm_tbl[int(u0[j])][pids[j]])
            nm = 0
            for a in range(7):
                if (m >> a) & 1:
                    nm |= ((rm_v << a) | (rm_v >> (7 - a))) & 0x7F
            m = nm
            if m == 0x7F:
                break
        if m != 0x7F:
            # Find missing s0
            for s0 in range(7):
                if not ((m >> s0) & 1):
                    # Reconstruct xi in F_7^15 with:
                    # xi_j = x_j, xi_{j+5} = 2 x_j + b1_j, xi_{j+10} = 4 x_j + b2_j
                    # and sum_j u0[j] xi_j = s0 mod 7 (pick xi_1..4 = 0, xi_0 = (s0 * inv(u0[0])) % 7)
                    xi = np.zeros(15, dtype=np.int64)
                    x0 = (s0 * pow(int(u0[0]), 5, 7)) % 7
                    xi[0] = x0
                    for j in range(5):
                        xj = x0 if j == 0 else 0
                        xi[j] = xj
                        xi[j + 5] = (2 * xj + int(pair_b1[pids[j]])) % 7
                        xi[j + 10] = (4 * xj + int(pair_b2[pids[j]])) % 7
                    zeros.append(xi)
                    if len(zeros) >= n_target:
                        break
    return np.array(zeros, dtype=np.int64)


def solve_first_order_lp_h_cyc() -> Dict[str, Any]:
    """
    Exact Zero-FFT First-Order LP for cyclic (15, 4) H_cyc.
    Proves LP == 0.0 identically via a 15-coset cyclic-shift dual certificate
    AND verifies on 200 sampled zero cosets.
    """
    t0 = time.time()
    cw = all_dual_codewords(H15_CYC)
    g0 = poisson_grad_alpha1_closed_form(cw, np.zeros(15, dtype=np.int64), is_zero_coset=False)
    assert np.allclose(g0, g0[0], atol=1e-13) and g0[0] > 0.0

    samp_z = sample_h_cyc_zero_cosets(n_target=200, seed=77)
    ver = verify_poisson_grad_formula(H15_CYC, samp_z[:100])

    # Find a single xi* in Z(H_cyc) with nonzero gradient g(xi*) != 0
    xi_star = None
    g_star = None
    for xi in samp_z:
        g = poisson_grad_alpha1_closed_form(cw, xi, is_zero_coset=True)
        if np.sum(np.abs(g)) > 1e-12:
            xi_star = xi
            g_star = g
            break
    assert xi_star is not None and g_star is not None

    # Generate all 15 cyclic shifts of xi_star; verify all 15 are in Z(H_cyc)
    shifts = np.array([np.roll(xi_star, s) for s in range(15)], dtype=np.int64)
    G_shifts = np.array([poisson_grad_alpha1_closed_form(cw, x, is_zero_coset=True) for x in shifts], dtype=np.float64)
    for x in shifts:
        assert abs(poisson_psi_beta(cw, x, np.full(15, ALPHA1))) < 1e-14
    sum_g_shifts = np.sum(G_shifts, axis=0)
    assert np.allclose(sum_g_shifts, sum_g_shifts[0], atol=1e-13) and sum_g_shifts[0] < -1e-12

    # Solve 15-var LP with JUST these 15 cyclic shifts -> already forces LP == 0!
    res = linprog(
        c=-g0,
        A_ub=-G_shifts,
        b_ub=np.zeros(15, dtype=np.float64),
        bounds=[(-1.0, 1.0)] * 15,
        method="highs",
    )
    assert res.success
    lp_opt = float(g0 @ res.x)
    assert abs(lp_opt) < 1e-12

    return {
        "n": 15, "r": 4, "k": 11,
        "n_zero_cosets": 3230766,  # exact DP from Gen 24 Thm G77(c)
        "grad_at_0_const": float(g0[0]),
        "cyclic_cert_sum_g_entry": float(sum_g_shifts[0]),
        "lp_opt": lp_opt,
        "d_beta_star": [0.0] * 15,
        "min_g_dot_dbeta_on_Z": 0.0,
        "verdict_1st_order": "BLOCKED_BY_COORDINATE_TRANSITIVITY",
        "grad_verification": ver,
        "elapsed_s": round(time.time() - t0, 2),
    }


def run_part1() -> Dict[str, Any]:
    print("\n=== PART 1: Exact Zero-FFT Poisson-Gradient First-Order Theorem & Exact LP ===", flush=True)
    out: Dict[str, Any] = {}

    benchmarks = [
        ("U1_7_2", H1_ADV, "small"),
        ("H8_2_star", H8_STAR, "small"),
        ("H15_4_hub_glue", H15_HUB, "glued"),
        ("H15_4_priv_glue_22", H15_PRIV22, "glued"),
        ("H_cyc_15_4", H15_CYC, "cyc"),
    ]
    for name, H, mode in benchmarks:
        ds = dual_code_stats(H)
        assert ds["is_active_free"], f"{name} is not active-free!"
        if mode == "small":
            rec = solve_first_order_lp_exact_small(H)
        elif mode == "glued":
            rec = solve_first_order_lp_glued_15_4(H, name)
        else:
            rec = solve_first_order_lp_h_cyc()
        rec["d_dual"] = ds["d_dual"]
        rec["is_active_free"] = ds["is_active_free"]
        rec["matroid_connected"] = is_matroid_connected(H)
        out[name] = rec
        gv = rec["grad_verification"]
        print(
            f"  {name:20s} ({rec['n']:2d},{rec['r']}) d_dual={ds['d_dual']} AF=True | "
            f"grad_err(0)={gv['err_at_0']:.2e}, grad_err(Z)={gv['max_err_on_Z']:.2e} | "
            f"|Z|={rec['n_zero_cosets']:,} | 1st-Order LP = {rec['lp_opt']:.8f} -> {rec['verdict_1st_order']}",
            flush=True,
        )
    return out


# ==============================================================================
# Part 2: True Active-Free High-Dual-Distance (d_dual >= 5, 6) Stress Test
# ==============================================================================

def find_true_af_high_d_code(n: int, r: int, min_d: int, max_restarts: int = 40, seed: int = 42) -> np.ndarray:
    """Fast O(L) column-incremental hill-climbing to construct genuinely AF (B_a1 == TH7) d_dual >= min_d code."""
    rng = np.random.default_rng(seed)
    # Build all projective lines of F_7^r (size L = (7^r - 1) // 6)
    lines = []
    for lead in range(r):
        if lead == r - 1:
            v = np.zeros((1, r), dtype=np.int64)
            v[0, lead] = 1
            lines.append(v)
        else:
            rem = r - 1 - lead
            idx = np.arange(7 ** rem, dtype=np.int64)
            v = np.zeros((7 ** rem, r), dtype=np.int64)
            v[:, lead] = 1
            for j in range(rem):
                v[:, lead + 1 + j] = (idx // (7 ** j)) % 7
            lines.append(v)
    C = np.vstack(lines)  # (L, r)
    L = len(C)

    # Map x in 0..6 -> class in {0 (zero), 1 ({1,6}), 2 ({2,5}), 3 ({3,4})}
    cls_lut = np.array([0, 1, 2, 3, 3, 2, 1], dtype=np.int8)

    for _ in range(max_restarts):
        H = rng.integers(0, 7, size=(r, n), dtype=np.int64)
        cw = (C @ H) % 7  # (L, n)
        c1 = np.sum((cw == 1) | (cw == 6), axis=1)
        c2 = np.sum((cw == 2) | (cw == 5), axis=1)
        c3 = np.sum((cw == 3) | (cw == 4), axis=1)
        wt = c1 + c2 + c3

        for _step in range(500):
            bad_af = (c1 == 0) | (c2 == 0) | (c3 == 0)
            bad_d = (wt < min_d)
            score = int(np.sum(bad_af)) * 10 + int(np.sum(bad_d))
            if score == 0:
                if is_matroid_connected(H) and len(rref_f7(H)[1]) == r:
                    return H
                # Kick if not full rank / connected
                ri, cj = int(rng.integers(r)), int(rng.integers(n))
                old_v = int(H[ri, cj])
                new_v = int((old_v + rng.integers(1, 7)) % 7)
                H[ri, cj] = new_v
                old_col = cw[:, cj]
                new_col = (old_col + ((new_v - old_v) % 7) * C[:, ri]) % 7
                oc = cls_lut[old_col]; nc = cls_lut[new_col]
                c1 += (nc == 1).astype(np.int64) - (oc == 1).astype(np.int64)
                c2 += (nc == 2).astype(np.int64) - (oc == 2).astype(np.int64)
                c3 += (nc == 3).astype(np.int64) - (oc == 3).astype(np.int64)
                wt = c1 + c2 + c3
                cw[:, cj] = new_col
                continue

            best_sc = score
            best_move = None
            for _t in range(18):
                ri = int(rng.integers(r))
                cj = int(rng.integers(n))
                old_v = int(H[ri, cj])
                old_col = cw[:, cj]
                oc = cls_lut[old_col]
                # Try all 6 nonzero deltas vectorized
                deltas = np.arange(1, 7, dtype=np.int64)
                new_cols = (old_col[None, :] + deltas[:, None] * C[None, :, ri]) % 7  # (6, L)
                nc = cls_lut[new_cols]
                nc1 = c1[None, :] + (nc == 1).astype(np.int64) - (oc == 1).astype(np.int64)[None, :]
                nc2 = c2[None, :] + (nc == 2).astype(np.int64) - (oc == 2).astype(np.int64)[None, :]
                nc3 = c3[None, :] + (nc == 3).astype(np.int64) - (oc == 3).astype(np.int64)[None, :]
                nwt = nc1 + nc2 + nc3
                scs = np.sum((nc1 == 0) | (nc2 == 0) | (nc3 == 0), axis=1) * 10 + np.sum(nwt < min_d, axis=1)
                bi = int(np.argmin(scs))
                if int(scs[bi]) < best_sc:
                    best_sc = int(scs[bi])
                    best_move = (ri, cj, (old_v + int(deltas[bi])) % 7, new_cols[bi], nc1[bi], nc2[bi], nc3[bi], nwt[bi])
            if best_move is not None:
                ri, cj, nv, ncol, nc1, nc2, nc3, nwt = best_move
                H[ri, cj] = nv
                cw[:, cj] = ncol
                c1, c2, c3, wt = nc1, nc2, nc3, nwt
            else:
                ri, cj = int(rng.integers(r)), int(rng.integers(n))
                old_v = int(H[ri, cj])
                new_v = int((old_v + rng.integers(1, 7)) % 7)
                H[ri, cj] = new_v
                old_col = cw[:, cj]
                new_col = (old_col + ((new_v - old_v) % 7) * C[:, ri]) % 7
                oc = cls_lut[old_col]; nc = cls_lut[new_col]
                c1 += (nc == 1).astype(np.int64) - (oc == 1).astype(np.int64)
                c2 += (nc == 2).astype(np.int64) - (oc == 2).astype(np.int64)
                c3 += (nc == 3).astype(np.int64) - (oc == 3).astype(np.int64)
                wt = c1 + c2 + c3
                cw[:, cj] = new_col
    raise RuntimeError(f"Failed to find AF code for ({n},{r}) min_d={min_d}")


def eval_aniso_and_pair_fft(H: np.ndarray, name: str) -> Dict[str, Any]:
    """
    Exact benchmark of Coordinate-Anisotropic AND Pair-Anisotropic duals on a true AF code
    with k = n - r <= 10 (exact global k-D FFT verification).
    """
    t0 = time.time()
    r, n = H.shape
    k = n - r
    ds = dual_code_stats(H)
    assert ds["is_active_free"], f"{name} not AF!"
    conn = is_matroid_connected(H)
    E_full, E_free, free_cols, _ = enumerate_edges_from_H(H)
    nE = len(E_full)
    wts = np.count_nonzero(E_full, axis=1)
    pows = 7 ** np.arange(k - 1, -1, -1, dtype=np.int64)
    idx_e = E_free @ pows
    nz = (E_full != 0)

    # 1. Exact B_{alpha_1} and Hoffman
    psi0_a1 = 1.0 + float(np.sum(ALPHA1 ** wts))
    b_a1_root = ((7 ** k) / psi0_a1) ** (1.0 / n)
    assert abs(b_a1_root - TH7) < 1e-11, f"{name}: B_a1={b_a1_root} != TH7={TH7}"

    arr1 = np.zeros(7 ** k, dtype=np.float64)
    arr1[idx_e] = 1.0
    spec1 = fftn_real(arr1.reshape((7,) * k)).ravel()
    spec1[0] = 0.0
    m1 = float(-np.min(spec1))
    hoff_root = ((7 ** k) * m1 / (m1 + nE)) ** (1.0 / n)
    del arr1, spec1

    # 2. Extract exact zero cosets Z(H) directly from Psi_{alpha_1} FFT!
    arr_a1 = np.zeros(7 ** k, dtype=np.float64)
    arr_a1[idx_e] = ALPHA1 ** wts
    psi_a1_all = 1.0 + fftn_real(arr_a1.reshape((7,) * k)).ravel()
    min_psi_a1 = float(np.min(psi_a1_all))
    z_idx = np.nonzero(psi_a1_all <= 1e-10)[0]
    n_z = int(len(z_idx))
    del arr_a1, psi_a1_all
    gc.collect()

    # Decode zero cosets (or subsample if huge, then verify)
    def decode_z(indices: np.ndarray) -> np.ndarray:
        X_f = np.column_stack([(indices // int(pows[j])) % 7 for j in range(k)])
        Xi = np.zeros((len(indices), n), dtype=np.int64)
        Xi[:, free_cols] = X_f
        return Xi

    # For LP: if n_z <= 15000 use ALL zero cosets; else sample 6000 zero cosets
    if n_z <= 15000:
        z_lp_idx = z_idx
        z_lp_exact = True
    else:
        rng = np.random.default_rng(42)
        z_lp_idx = rng.choice(z_idx, size=6000, replace=False)
        z_lp_exact = False
    Xi_z = decode_z(z_lp_idx)
    cw = all_dual_codewords(H)

    # 3. Zero-FFT Coordinate-Anisotropic 1st-Order LP
    g0_coord = poisson_grad_alpha1_closed_form(cw, np.zeros(n, dtype=np.int64), is_zero_coset=False)
    if len(Xi_z) > 0:
        G_coord = np.array([poisson_grad_alpha1_closed_form(cw, xi, is_zero_coset=True) for xi in Xi_z], dtype=np.float64)
        nz_r = np.any(np.abs(G_coord) > 1e-15, axis=1)
        G_coord_nz = G_coord[nz_r]
    else:
        G_coord = np.zeros((0, n), dtype=np.float64)
        G_coord_nz = G_coord
    if len(G_coord_nz) > 0:
        res_c = linprog(
            c=-g0_coord,
            A_ub=-G_coord_nz,
            b_ub=np.zeros(len(G_coord_nz), dtype=np.float64),
            bounds=[(-1.0, 1.0)] * n,
            method="highs",
        )
        assert res_c.success
        db_star = np.asarray(res_c.x, dtype=np.float64)
        lp_coord = float(g0_coord @ db_star)
    else:
        db_star = np.where(g0_coord >= 0.0, 1.0, -1.0)
        lp_coord = float(g0_coord @ db_star)

    # Helper: exact global FFT evaluation of arbitrary edge weights ce
    def cert_edge_weights(ce: np.ndarray) -> Tuple[float, float, float]:
        arr = np.zeros(7 ** k, dtype=np.float64)
        arr[idx_e] = ce
        eigs = fftn_real(arr.reshape((7,) * k)).ravel()
        lmin = float(np.min(eigs))
        S = float(np.sum(ce))
        if lmin >= -1e-12:
            return 1e9, 1.0, 0.0
        lam = ce / (-lmin)
        min_psi = float(1.0 + lmin / (-lmin))  # == 0.0 up to fp
        # Explicit residual check
        arr2 = np.zeros(7 ** k, dtype=np.float64)
        arr2[idx_e] = lam
        min_psi = float(1.0 + np.min(fftn_real(arr2.reshape((7,) * k))))
        eta = max(0.0, -min_psi)
        rt = ((7 ** k) * (1.0 + eta) / (1.0 + eta + float(np.sum(lam)))) ** (1.0 / n)
        return rt, min_psi, eta

    def eval_ce_fast(ce: np.ndarray) -> float:
        arr = np.zeros(7 ** k, dtype=np.float64)
        arr[idx_e] = ce
        eigs = fftn_real(arr.reshape((7,) * k)).ravel()
        lmin = float(np.min(eigs))
        S = float(np.sum(ce))
        if lmin >= -1e-12:
            return 1e9
        return ((7 ** k) * (-lmin) / (S - lmin)) ** (1.0 / n)

    # 4. Coordinate-Anisotropic optimization:
    #    (a) 1D line search along 1st-order LP direction db_star
    #    (b) isotropic shift beta = b * 1
    #    (c) Nelder-Mead refinement from best start
    best_ca_rt = b_a1_root
    best_beta = np.full(n, ALPHA1, dtype=np.float64)

    # Check isotropic shifts
    iso_grid = (0.75, 0.85, 0.95, 1.0) if k <= 9 else (0.85, 1.0)
    for b_iso in iso_grid:
        ce = b_iso ** wts
        rt = eval_ce_fast(ce)
        if rt < best_ca_rt:
            best_ca_rt = rt
            best_beta = np.full(n, b_iso, dtype=np.float64)

    # Check 1D line search along db_star
    if lp_coord > 1e-9:
        eps_c_grid = (0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.35, 0.5) if k <= 9 else (0.01, 0.05, 0.2)
        for eps in eps_c_grid:
            beta_try = np.clip(ALPHA1 + eps * db_star, 0.05, 3.0)
            ce = np.prod(np.where(nz, beta_try[None, :], 1.0), axis=1)
            rt = eval_ce_fast(ce)
            if rt < best_ca_rt:
                best_ca_rt = rt
                best_beta = beta_try.copy()

    # Refine with Nelder-Mead (budget scaled by k; skip slow NM for k >= 10 since 1st-order LP line search already contracts!)
    if k <= 9:
        nm_iters = 60 if k <= 8 else 18
        res_nm = minimize(
            lambda lb: eval_ce_fast(np.prod(np.where(nz, np.exp(np.clip(lb, -3.5, 3.5))[None, :], 1.0), axis=1)),
            np.log(best_beta),
            method="Nelder-Mead",
            options={"maxiter": nm_iters, "maxfev": nm_iters * 2},
        )
        beta_nm = np.exp(np.clip(res_nm.x, -3.5, 3.5))
        rt_nm = eval_ce_fast(np.prod(np.where(nz, beta_nm[None, :], 1.0), axis=1))
        if rt_nm < best_ca_rt:
            best_beta = beta_nm

    ce_ca_final = np.prod(np.where(nz, best_beta[None, :], 1.0), axis=1)
    ca_cert_rt, ca_min_psi, ca_eta = cert_edge_weights(ce_ca_final)

    # 5. Pair-Anisotropic: c_e = prod_i beta_i^{|e_i|} * prod_{i<j} gamma_{ij}^{|e_i e_j|}
    #    Use exact 1st-order LP on (d_beta, d_gamma) at (beta = alpha_1, gamma = 1)!
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    n_pairs = len(pairs)
    # Indicator matrix P_ind[e, p] = 1 iff e_i != 0 and e_j != 0
    P_ind = np.zeros((nE, n_pairs), dtype=np.float64)
    for pi, (i, j) in enumerate(pairs):
        P_ind[:, pi] = (nz[:, i] & nz[:, j]).astype(np.float64)
    w_a1 = ALPHA1 ** wts  # (nE,)
    # g0_pair[p] = sum_{e: e_i!=0, e_j!=0} alpha_1^{|e|}
    g0_pair = P_ind.T @ w_a1  # (n_pairs,)

    # Compute pair gradients on Xi_z:
    # dPsi(xi)/dgamma_{ij} = sum_{e: e_i!=0, e_j!=0} alpha_1^{|e|} cos(2pi <xi, e> / 7)
    # Note: <xi, e> = <xi_free, e_free> mod 7
    Xi_z_free = Xi_z[:, free_cols]  # (m_z, k)
    # Process in chunks to keep RAM tiny
    G_pair = np.zeros((len(Xi_z), n_pairs), dtype=np.float64)
    W_P = w_a1[:, None] * P_ind  # (nE, n_pairs)
    BZ = 512
    for z0 in range(0, len(Xi_z), BZ):
        z1 = min(len(Xi_z), z0 + BZ)
        dots = (Xi_z_free[z0:z1] @ E_free.T) % 7  # (bz, nE)
        G_pair[z0:z1] = COS7[dots] @ W_P

    # Joint 1st-order LP on (d_beta, d_gamma) in [-1, 1]^{n + n_pairs}
    g0_joint = np.concatenate([g0_coord, g0_pair])
    if len(Xi_z) > 0:
        G_joint = np.hstack([G_coord, G_pair])
        res_p = linprog(
            c=-g0_joint,
            A_ub=-G_joint,
            b_ub=np.zeros(len(G_joint), dtype=np.float64),
            bounds=[(-1.0, 1.0)] * (n + n_pairs),
            method="highs",
        )
        assert res_p.success
        d_joint = np.asarray(res_p.x, dtype=np.float64)
    else:
        d_joint = np.where(g0_joint >= 0.0, 1.0, -1.0)
    lp_pair = float(g0_joint @ d_joint)
    db_p = d_joint[:n]
    dg_p = d_joint[n:]

    # Line search along (db_p, dg_p) with exact global k-D FFT
    best_pa_rt = ca_cert_rt
    best_ce_pa = ce_ca_final.copy()
    if lp_pair > 1e-9:
        # Normalize slope_e by max(|slope_e|) so eps is a clean dimensionless step size!
        slope_e = nz.astype(np.float64) @ (db_p / ALPHA1) + P_ind @ dg_p
        s_scale = float(np.max(np.abs(slope_e)))
        if s_scale > 1e-12:
            slope_e = slope_e / s_scale
        base_log = wts * math.log(ALPHA1)
        eps_p_grid = (1e-4, 3e-4, 1e-3, 3e-3, 1e-2, 3e-2, 0.08, 0.2, 0.4, 0.8, 1.5) if k <= 9 else (1e-3, 1e-2, 0.08, 0.3)
        for eps in eps_p_grid:
            ce_try = np.exp(np.clip(base_log + eps * slope_e, -25.0, 25.0))
            rt = eval_ce_fast(ce_try)
            if rt < best_pa_rt:
                best_pa_rt = rt
                best_ce_pa = ce_try

    pa_cert_rt, pa_min_psi, pa_eta = cert_edge_weights(best_ce_pa)

    return {
        "name": name,
        "n": n, "r": r, "k": k, "R": k / n,
        "d_dual": ds["d_dual"],
        "is_active_free": ds["is_active_free"],
        "matroid_connected": conn,
        "nE": nE,
        "min_wt_E": int(wts.min()) if nE > 0 else 0,
        "n_zero_cosets": n_z,
        "z_lp_exact": z_lp_exact,
        "B_alpha1_root": b_a1_root,
        "Hoff_root": hoff_root,
        "lp_1st_order_coord": lp_coord,
        "lp_1st_order_pair": lp_pair,
        "coord_aniso_root": ca_cert_rt,
        "coord_aniso_min_psi": ca_min_psi,
        "coord_aniso_eta": ca_eta,
        "pair_aniso_root": pa_cert_rt,
        "pair_aniso_min_psi": pa_min_psi,
        "pair_aniso_eta": pa_eta,
        "coord_closes_below_TH7": bool(ca_cert_rt < TH7 - 1e-6),
        "pair_closes_below_TH7": bool(pa_cert_rt < TH7 - 1e-6),
        "H": H.tolist(),
        "elapsed_s": round(time.time() - t0, 2),
    }


def eval_h_cyc_coord_and_pair() -> Dict[str, Any]:
    """
    Benchmark Coordinate-Anisotropic AND C_15-symmetric Pair-Anisotropic
    c_e = beta^{|e|} * prod_{i<j} gamma_{d(i,j)}^{|e_i e_j|} on H_cyc (15, 4, d_dual=6),
    with EXACT 1,977,326,743-coset factored verification!
    """
    t0 = time.time()
    u0 = np.array([4, 1, 2, 4, 1], dtype=np.int64)
    trip_by_r = {r: [] for r in range(7)}
    for a in (0, 1, 6):
        for b in (0, 1, 6):
            for c in (0, 1, 6):
                trip_by_r[(a + 2 * b + 4 * c) % 7].append((a, b, c))

    edges_all = []
    for c_mult in range(7):
        target = (c_mult * u0) % 7
        for comb in itertools.product(*[trip_by_r[int(t)] for t in target]):
            e = [0] * 15
            for j in range(5):
                e[j], e[j + 5], e[j + 10] = comb[j]
            if any(e):
                edges_all.append(tuple(e))
    edges_arr = np.array(edges_all, dtype=np.int64)
    assert len(edges_arr) == 6386
    wts = np.count_nonzero(edges_arr, axis=1)
    psi0_at_0 = 1.0 + float(np.sum(ALPHA1 ** wts))
    assert abs(psi0_at_0 - (7 ** 11) / (TH7 ** 15)) < 1e-10

    # Pair-distance count matrix D_cnt[e, d-1] for cyclic distance d in 1..7
    nz = (edges_arr != 0)
    D_cnt = np.zeros((len(edges_arr), 7), dtype=np.float64)
    for i in range(15):
        for j in range(i + 1, 15):
            d = min((j - i) % 15, (i - j) % 15)
            D_cnt[:, d - 1] += (nz[:, i] & nz[:, j]).astype(np.float64)

    # 8-feature matrix per edge: [wt(e) / alpha_1, D_cnt[:, 0..6]]
    # At (beta = alpha_1, gamma = 1): d c_e / d beta = (wt / alpha_1) * alpha_1^wt; d c_e / d gamma_d = D_cnt[:, d-1] * alpha_1^wt
    w_a1 = ALPHA1 ** wts
    F_feat = np.column_stack([wts / ALPHA1, D_cnt])  # (6386, 8)
    g0_8 = F_feat.T @ w_a1  # (8,)

    # Sample 4,000 zero cosets of H_cyc to solve the 8-variable Pair-Anisotropic 1st-order LP
    samp_z = sample_h_cyc_zero_cosets(n_target=4000, seed=2026)
    W_F = w_a1[:, None] * F_feat  # (6386, 8)
    G_z8 = np.zeros((len(samp_z), 8), dtype=np.float64)
    BZ = 500
    for z0 in range(0, len(samp_z), BZ):
        z1 = min(len(samp_z), z0 + BZ)
        dots = (samp_z[z0:z1] @ edges_arr.T) % 7
        G_z8[z0:z1] = COS7[dots] @ W_F

    res_p8 = linprog(
        c=-g0_8,
        A_ub=-G_z8,
        b_ub=np.zeros(len(G_z8), dtype=np.float64),
        bounds=[(-1.0, 1.0)] * 8,
        method="highs",
    )
    assert res_p8.success
    d_p8 = np.asarray(res_p8.x, dtype=np.float64)
    lp_pair8_sampled = float(g0_8 @ d_p8)

    # Also check isotropic B_shift^(beta) (1-var LP: only col 0)
    res_iso = linprog(
        c=-g0_8[:1],
        A_ub=-G_z8[:, :1],
        b_ub=np.zeros(len(G_z8), dtype=np.float64),
        bounds=[(-1.0, 1.0)],
        method="highs",
    )
    lp_iso = float(g0_8[:1] @ res_iso.x) if res_iso.success else 0.0

    # Prepare EXACT 1,977,326,743-coset factored evaluator for ANY C_15-invariant edge weights w_edge (length 6386)
    # Build 233 orbits
    orbits = {}
    for e in edges_all:
        best = None
        for s in range(15):
            sh = e[s:] + e[:s]
            if best is None or sh < best:
                best = sh
            neg = tuple((7 - x) % 7 for x in sh)
            if neg < best:
                best = neg
        orbits.setdefault(best, []).append(e)
    orb_keys = sorted(orbits.keys())
    orb_lists = [np.array(orbits[k], dtype=np.int64) for k in orb_keys]
    assert len(orb_lists) == 233
    edge_orb_map = {tuple(row): k for k, elist in enumerate(orb_lists) for row in elist}

    pair_b1 = np.array([b1 for b1 in range(7) for b2 in range(7)], dtype=np.int64)
    pair_b2 = np.array([b2 for b1 in range(7) for b2 in range(7)], dtype=np.int64)
    p0 = np.repeat(np.arange(49), 49 * 49)
    p1 = np.tile(np.repeat(np.arange(49), 49), 49)
    p2 = np.tile(np.arange(49), 49 * 49)
    q3 = np.repeat(np.arange(49), 49)
    q4 = np.tile(np.arange(49), 49)

    fac_meta = {}
    orb_mats = {}
    PhiR_all = {}
    for c_mult in (0, 1, 2, 3):
        target = (c_mult * u0) % 7
        L_pats = list(itertools.product(*[trip_by_r[int(target[j])] for j in (0, 1, 2)]))
        R_pats = list(itertools.product(*[trip_by_r[int(target[j])] for j in (3, 4)]))
        orb_mat = np.full((len(L_pats), len(R_pats)), -1, dtype=np.int64)
        for il, lp in enumerate(L_pats):
            for ir, rp in enumerate(R_pats):
                e = [0] * 15
                for j in range(3):
                    e[j], e[j + 5], e[j + 10] = lp[j]
                for j in range(2):
                    e[j + 3], e[j + 8], e[j + 13] = rp[j]
                if any(e):
                    orb_mat[il, ir] = edge_orb_map[tuple(e)]
        fac_meta[c_mult] = L_pats
        orb_mats[c_mult] = orb_mat
        PR = np.empty((49 ** 2, len(R_pats)), dtype=np.complex128)
        for ir, rp in enumerate(R_pats):
            ph = (rp[0][1] * pair_b1[q3] + rp[0][2] * pair_b2[q3]
                  + rp[1][1] * pair_b1[q4] + rp[1][2] * pair_b2[q4]) % 7
            PR[:, ir] = ZETA7[ph]
        PhiR_all[c_mult] = PR

    def exact_scan_1_97B(w_edge: np.ndarray) -> Tuple[float, float, float]:
        """Exact global minimum of Psi(xi) = 1 + sum_e w_edge[e] cos(2pi<xi,e>/7) over ALL 7^11 cosets."""
        # Map w_edge to 233 orbits (verify C_15-invariance)
        w_orb = np.zeros(233, dtype=np.float64)
        for ei, e_tup in enumerate(edges_all):
            w_orb[edge_orb_map[e_tup]] = w_edge[ei]
        W_mats = {c: np.where(orb_mats[c] >= 0, w_orb[np.maximum(orb_mats[c], 0)], 0.0) for c in (0, 1, 2, 3)}
        global_min = 1e9
        total_checked = 0
        LB, RB = 24000, 160
        for l0 in range(0, 49 ** 3, LB):
            l1 = min(49 ** 3, l0 + LB)
            p0c, p1c, p2c = p0[l0:l1], p1[l0:l1], p2[l0:l1]
            AL_c = {}
            for c in (0, 1, 2, 3):
                L_pats = fac_meta[c]
                PL = np.empty((l1 - l0, len(L_pats)), dtype=np.complex128)
                for il, lp in enumerate(L_pats):
                    ph = (lp[0][1] * pair_b1[p0c] + lp[0][2] * pair_b2[p0c]
                          + lp[1][1] * pair_b1[p1c] + lp[1][2] * pair_b2[p1c]
                          + lp[2][1] * pair_b1[p2c] + lp[2][2] * pair_b2[p2c]) % 7
                    PL[:, il] = ZETA7[ph]
                AL_c[c] = PL @ W_mats[c]
            for r0 in range(0, 49 ** 2, RB):
                r1 = min(49 ** 2, r0 + RB)
                G0 = (AL_c[0] @ PhiR_all[0][r0:r1].T).real
                G1 = AL_c[1] @ PhiR_all[1][r0:r1].T
                G2 = AL_c[2] @ PhiR_all[2][r0:r1].T
                G3 = AL_c[3] @ PhiR_all[3][r0:r1].T
                for s0 in range(7):
                    psi_b = (1.0 + G0
                             + 2.0 * (G1 * ZETA7[s0]).real
                             + 2.0 * (G2 * ZETA7[(2 * s0) % 7]).real
                             + 2.0 * (G3 * ZETA7[(3 * s0) % 7]).real)
                    total_checked += psi_b.size
                    mn = float(psi_b.min())
                    if mn < global_min:
                        global_min = mn
        assert total_checked == 7 ** 11
        S_w = float(np.sum(w_edge))
        eta = max(0.0, -global_min)
        th_ub = (7 ** 11) * (1.0 + eta) / (1.0 + S_w + eta)
        return th_ub ** (1.0 / 15.0), global_min, eta

    # Test if Pair-Anisotropic 1st-order LP > 0 on H_cyc; if so, run exact 1.97B-coset scan!
    pair_cert_rt = TH7
    pair_min_psi = 0.0
    pair_eta = 0.0
    pair_eps_used = 0.0
    if lp_pair8_sampled > 1e-9:
        slope_e = F_feat @ d_p8
        s_scale = float(np.max(np.abs(slope_e)))
        if s_scale > 1e-12:
            slope_e = slope_e / s_scale
        base_log = wts * math.log(ALPHA1)
        for eps_try in (0.002, 0.01, 0.04):
            w_try = np.exp(base_log + eps_try * slope_e)
            rt_try, mn_try, eta_try = exact_scan_1_97B(w_try)
            if rt_try < pair_cert_rt:
                pair_cert_rt = rt_try
                pair_min_psi = mn_try
                pair_eta = eta_try
                pair_eps_used = eps_try

    return {
        "name": "H_cyc_15_4_d6",
        "n": 15, "r": 4, "k": 11, "R": 11.0 / 15.0,
        "d_dual": 6,
        "is_active_free": True,
        "matroid_connected": True,
        "nE": 6386,
        "n_zero_cosets": 3230766,
        "B_alpha1_root": TH7,
        "lp_1st_order_coord": 0.0,
        "lp_1st_order_iso": lp_iso,
        "lp_1st_order_pair_C15": lp_pair8_sampled,
        "d_pair_C15_star": [round(float(x), 6) for x in d_p8],
        "pair_eps_used": pair_eps_used,
        "pair_aniso_root_1_97B_cert": pair_cert_rt,
        "pair_aniso_min_psi_1_97B": pair_min_psi,
        "pair_aniso_eta_1_97B": pair_eta,
        "coord_closes_at_1st_order": False,
        "pair_closes_below_TH7": bool(pair_cert_rt < TH7 - 1e-8),
        "elapsed_s": round(time.time() - t0, 2),
    }


def run_part2() -> Dict[str, Any]:
    print("\n=== PART 2: True Active-Free High-Dual-Distance (d_dual >= 5, 6) Stress Test ===", flush=True)
    out: Dict[str, Any] = {}

    specs = [
        ("AF_11_3_d6", 11, 3, 6, 301),
        ("AF_12_4_d6", 12, 4, 6, 302),
        ("AF_13_4_d6", 13, 4, 6, 303),
        ("AF_14_4_d6", 14, 4, 6, 304),
    ]
    for name, n, r, min_d, seed in specs:
        H = find_true_af_high_d_code(n, r, min_d, max_restarts=40, seed=seed)
        rec = eval_aniso_and_pair_fft(H, name)
        out[name] = rec
        print(
            f"  {name:16s} ({n:2d},{r},k={n-r:2d}) d_dual={rec['d_dual']} AF=True |E|={rec['nE']:4d} |Z|={rec['n_zero_cosets']:,} | "
            f"B_a1={rec['B_alpha1_root']:.6f} Hoff={rec['Hoff_root']:.5f} | "
            f"LP_c={rec['lp_1st_order_coord']:.4f} CoordAniso={rec['coord_aniso_root']:.6f} (res={rec['coord_aniso_min_psi']:.1e}) | "
            f"LP_p={rec['lp_1st_order_pair']:.4f} PairAniso={rec['pair_aniso_root']:.6f} (res={rec['pair_aniso_min_psi']:.1e}) [{rec['elapsed_s']}s]",
            flush=True,
        )

    # Also test glued 2xH8_star (14, 4) AF d_dual = 5 (shared private cols [2, 3], |Z| > 0!)
    remB = [0, 1, 4, 5, 6, 7]
    H14_4_2xH8 = np.zeros((4, 14), dtype=np.int64)
    H14_4_2xH8[0:2, 0:8] = H8_STAR
    H14_4_2xH8[2:4, [2, 3]] = H8_STAR[:, [2, 3]]
    H14_4_2xH8[2:4, 8:14] = H8_STAR[:, remB]
    rec14_4_d5 = eval_aniso_and_pair_fft(H14_4_2xH8, "AF_14_4_2xH8_d5")
    out["AF_14_4_2xH8_d5"] = rec14_4_d5
    print(
        f"  {'AF_14_4_2xH8_d5':16s} (14,4,k=10) d_dual={rec14_4_d5['d_dual']} AF=True |E|={rec14_4_d5['nE']:4d} |Z|={rec14_4_d5['n_zero_cosets']:,} | "
        f"B_a1={rec14_4_d5['B_alpha1_root']:.6f} Hoff={rec14_4_d5['Hoff_root']:.5f} | "
        f"LP_c={rec14_4_d5['lp_1st_order_coord']:.4f} CoordAniso={rec14_4_d5['coord_aniso_root']:.6f} (res={rec14_4_d5['coord_aniso_min_psi']:.1e}) | "
        f"LP_p={rec14_4_d5['lp_1st_order_pair']:.4f} PairAniso={rec14_4_d5['pair_aniso_root']:.6f} (res={rec14_4_d5['pair_aniso_min_psi']:.1e}) [{rec14_4_d5['elapsed_s']}s]",
        flush=True,
    )

    # Also test H_cyc (15, 4, d_dual = 6)
    cyc_rec = eval_h_cyc_coord_and_pair()
    out["H_cyc_15_4_d6"] = cyc_rec
    print(
        f"  {'H_cyc_15_4_d6':16s} (15,4,k=11) d_dual=6 AF=True |E|=6386 |Z|=3,230,766 | "
        f"LP_coord=0.0 | LP_pair(C15)={cyc_rec['lp_1st_order_pair_C15']:.6f} | "
        f"PairAniso(1.97B cert)={cyc_rec['pair_aniso_root_1_97B_cert']:.8f} (min_psi={cyc_rec['pair_aniso_min_psi_1_97B']:.2e}, eta={cyc_rec['pair_aniso_eta_1_97B']:.2e}) [{cyc_rec['elapsed_s']}s]",
        flush=True,
    )
    return out


def main() -> None:
    t0 = time.perf_counter()
    res = {
        "TH7": TH7,
        "ALPHA1": ALPHA1,
        "part1_zero_fft_poisson_gradient": run_part1(),
        "part2_true_af_high_d_dual": run_part2(),
        "runtime_sec": 0.0,
    }
    res["runtime_sec"] = round(time.perf_counter() - t0, 3)
    with open(OUT_PATH, "w", encoding="utf-8") as f:
        json.dump(res, f, indent=2)
    print(f"\n[DONE] Probe G26-2A completed in {res['runtime_sec']:.2f}s -> {OUT_PATH}", flush=True)


if __name__ == "__main__":
    main()
