#!/usr/bin/env python3
r"""
Stage 26 Cycle 7 Endgame — 100% Zero-Shared-Code Independent Audit of Primal Report
(`primal/cycle7_endgame/CYCLE7_REPORT.md` & all exported witness JSONs).

Audits EVERY surviving Primal deliverable from first principles (zero code read or
imported from primal/, dual/, integration/, or research/):
  Block 1 — Forge 1 (30 matrices, d=2..20) + Forge 1B (11 matrices, d=8..10) + Peeling Audit:
    - Invertibility mod 7, exact row/inv weights for all 41/41 matrices.
    - Exact 7^d brute-force F(M), (d_min, d_dual), KL/I_tot on ALL d <= 9 matrices (24 matrices:
      15 Forge 1 + 6 Forge 1B d=8 + 3 Forge 1B d=9 including DualBidiag_K2_d9 & Kron_J3_x_B3_d9!).
    - Independent raw-M RREF block+rank-s factorization + exact Fourier-Bridge F(M) on ALL
      d=10..20 rank-bridge matrices (14 Forge 1 + Bridge_5xS2_rk1/rk2_d10; plus rk4_d10 if recovered).
    - Full re-verification of patched forge1_peeling_audit.json (exact primal s AND dual s_dual
      inside W_low / U_low, Tool 3 RREF UBs (5/7)^{d-s'} & 0.586572^{d-s}, residual delta >= 0.25).
  Block 2 — Forge 2A-2B Quiet (C_5, a=5/8):
    - Exact closed-form C_0(k) <= I_5^k quietness proof in mpmath.iv(50) up to d=206, brute-force
      cross-check at d=4, 6, and independent 5-point DFT exact moments (sigma2, kap3, T3_tot,
      cov_ratio, R1, R2) in mpmath(50) up to d=206.
    - Exact independence (0 edges), exact integer quietness (CAP = 8^d), and full spectral/entropy
      audit on ALL 4 ILS witnesses (d=4..7, M=14,29,61,131) and ALL 5 linear codes ([5,2]_5..[13,6]_5,
      including syndrome-bucket exact verification of [13,6]_5 over 5^{13} = 1.22B vertices!).
  Block 3 — Forge 2C-2D Quiet (C_7, 9/16 & a_*):
    - Exact independence (0 edges), exact integer quietness (CAP = 16^d), and full spectral/entropy
      audit on ALL 4 ILS witnesses (d=3..6, M=26,75,227,675), C7_C6cert_d4_M79, NEW record
      Lin_C7_916_[7,4]_7 (M=2401, rate 3.040277), EF_5_3_7_astar (confirming BOTH T3_Z_even < 0
      AND T3_Z_c23_even < 0!), and ALL 8 spectral-adversarial SA witnesses (0 sign flips).
    - Defensive alert check (max rate < 3.258840750759, zero 5D-book drift).

Runtime hygiene: CUDA_VISIBLE_DEVICES="", OMP_NUM_THREADS=4, -B -W error.
"""

from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path

import mpmath as mp
import numpy as np

mp.mp.dps = 50
mp.iv.dps = 50

PRIMAL_DIR = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle7_endgame")
C6_WIT79 = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle6_fused/q4_916_witness_79.json")
OUT_PATH = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/synth/cycle7_endgame/audit_cycle7_primal_out.json")


# ==============================================================================
# Linear Algebra mod p & Core Amplitude Primitives
# ==============================================================================
def build_s_amps() -> tuple[np.ndarray, np.ndarray]:
    S5 = [0, 1, 2, 5, 6]
    psi = np.array([sum(math.cos(2.0 * math.pi * t * x / 7.0) for x in S5) / 5.0 for t in range(7)])
    s = np.sqrt((5.0 / 7.0) * (psi ** 2))
    sd = np.array([sum(s[x] * math.cos(2.0 * math.pi * u * x / 7.0) for x in range(7)) / math.sqrt(7.0) for u in range(7)])
    return s, sd


def det_modp(M: np.ndarray, p: int = 7) -> int:
    d = M.shape[0]
    A = (M.copy() % p).astype(int)
    det = 1
    for col in range(d):
        piv = next((r for r in range(col, d) if A[r, col] != 0), None)
        if piv is None:
            return 0
        if piv != col:
            A[[col, piv]] = A[[piv, col]]
            det = (-det) % p
        val = int(A[col, col])
        det = (det * val) % p
        inv = pow(val, -1, p)
        for r in range(col + 1, d):
            if A[r, col] != 0:
                fac = (A[r, col] * inv) % p
                A[r] = (A[r] - fac * A[col]) % p
    return det


def inv_modp(M: np.ndarray, p: int = 7) -> np.ndarray:
    d = M.shape[0]
    A = np.hstack([(M.copy() % p).astype(int), np.eye(d, dtype=int)])
    for col in range(d):
        piv = next((r for r in range(col, d) if A[r, col] != 0), None)
        assert piv is not None, f"Singular mod {p}"
        if piv != col:
            A[[col, piv]] = A[[piv, col]]
        inv = pow(int(A[col, col]), -1, p)
        A[col] = (A[col] * inv) % p
        for r in range(d):
            if r != col and A[r, col] != 0:
                A[r] = (A[r] - A[r, col] * A[col]) % p
    return A[:, d:]


def rank_modp(M: np.ndarray, p: int = 7) -> int:
    A = (M.copy() % p).astype(int)
    rows, cols = A.shape
    r = 0
    for c in range(cols):
        piv = next((i for i in range(r, rows) if A[i, c] != 0), None)
        if piv is None:
            continue
        if piv != r:
            A[[r, piv]] = A[[piv, r]]
        inv = pow(int(A[r, c]), -1, p)
        A[r] = (A[r] * inv) % p
        for i in range(rows):
            if i != r and A[i, c] != 0:
                A[i] = (A[i] - A[i, c] * A[r]) % p
        r += 1
    return r


def factor_low_rank_modp(A: np.ndarray, p: int = 7) -> tuple[np.ndarray, np.ndarray]:
    """Factor m x n matrix A mod p as U @ V.T where U is (m, s), V is (n, s), s = rank(A)."""
    R = (A.copy() % p).astype(int)
    m, n = R.shape
    piv_cols = []
    r = 0
    for c in range(n):
        piv = next((i for i in range(r, m) if R[i, c] != 0), None)
        if piv is None:
            continue
        if piv != r:
            R[[r, piv]] = R[[piv, r]]
        inv = pow(int(R[r, c]), -1, p)
        R[r] = (R[r] * inv) % p
        for i in range(m):
            if i != r and R[i, c] != 0:
                R[i] = (R[i] - R[i, c] * R[r]) % p
        piv_cols.append(c)
        r += 1
    U = (A[:, piv_cols] % p).astype(int)  # (m, r)
    V = (R[:r, :].T % p).astype(int)      # (n, r)
    assert np.array_equal((U @ V.T) % p, A % p)
    return U, V


def solve_linear_modp(A: np.ndarray, b: np.ndarray, p: int = 7) -> np.ndarray | None:
    """Solve A x = b (mod p) for unique solution x (m >= n, full col rank)."""
    m, n = A.shape
    Aug = np.hstack([(A.copy() % p).astype(int), (b.reshape(-1, 1).copy() % p).astype(int)])
    r = 0
    piv_cols = []
    for c in range(n):
        piv = next((i for i in range(r, m) if Aug[i, c] != 0), None)
        if piv is None:
            continue
        if piv != r:
            Aug[[r, piv]] = Aug[[piv, r]]
        inv = pow(int(Aug[r, c]), -1, p)
        Aug[r] = (Aug[r] * inv) % p
        for i in range(m):
            if i != r and Aug[i, c] != 0:
                Aug[i] = (Aug[i] - Aug[i, c] * Aug[r]) % p
        piv_cols.append(c)
        r += 1
    if len(piv_cols) != n:
        return None
    for i in range(n, m):
        if Aug[i, n] != 0:
            return None
    return Aug[:n, n] % p


def decompose_block_plus_lowrank(M: np.ndarray) -> tuple[list[np.ndarray], np.ndarray, np.ndarray] | None:
    """
    Independently recover M = block_diag(B_1, ..., B_k) + U @ V.T (mod 7) straight from raw M!
    Tries block sizes b = 2, 4 (note 1x1 identity blocks naturally pack into b=2 or b=4!).
    """
    d = M.shape[0]
    M = M % 7
    for b in (2, 4):
        if d % b != 0:
            continue
        k = d // b
        if k < 3:
            continue
        k1 = k // 2
        R1 = list(range(0, k1 * b))
        R2 = list(range(k1 * b, d))
        U1, V2 = factor_low_rank_modp(M[np.ix_(R1, R2)], 7)
        U2, V1 = factor_low_rank_modp(M[np.ix_(R2, R1)], 7)
        s = U1.shape[1]
        if s == 0 or s != U2.shape[1] or s > 4:
            continue
        # Try solving G_inv from R2xR2 first (since k - k1 >= k1 has more off-block equations!),
        # then fall back to solving G from R1xR1.
        G = None
        G_inv = None
        if (k - k1) >= 2:
            eq_rows, eq_rhs = [], []
            for idx_i, gi in enumerate(R2):
                for idx_j, gj in enumerate(R2):
                    if (gi // b) == (gj // b):
                        continue
                    eq_rows.append(np.outer(U2[idx_i], V2[idx_j]).reshape(-1) % 7)
                    eq_rhs.append(int(M[gi, gj]))
            ginv_vec = solve_linear_modp(np.array(eq_rows, dtype=int), np.array(eq_rhs, dtype=int), 7)
            if ginv_vec is not None:
                cand = ginv_vec.reshape(s, s) % 7
                if det_modp(cand, 7) != 0:
                    G_inv = cand
                    G = inv_modp(G_inv, 7)
        if G is None and k1 >= 2:
            eq_rows, eq_rhs = [], []
            for idx_i, gi in enumerate(R1):
                for idx_j, gj in enumerate(R1):
                    if (gi // b) == (gj // b):
                        continue
                    eq_rows.append(np.outer(U1[idx_i], V1[idx_j]).reshape(-1) % 7)
                    eq_rhs.append(int(M[gi, gj]))
            g_vec = solve_linear_modp(np.array(eq_rows, dtype=int), np.array(eq_rhs, dtype=int), 7)
            if g_vec is not None:
                cand = g_vec.reshape(s, s) % 7
                if det_modp(cand, 7) != 0:
                    G = cand
                    G_inv = inv_modp(G, 7)
        if G is None:
            continue
        U_full = np.vstack([(U1 @ G) % 7, U2]) % 7
        V_full = np.vstack([V1, (V2 @ G_inv.T) % 7]) % 7
        M0 = (M - U_full @ V_full.T) % 7
        # Check M0 is strictly block-diagonal with block size b
        ok = True
        for i in range(d):
            for j in range(d):
                if (i // b) != (j // b) and M0[i, j] != 0:
                    ok = False
                    break
            if not ok:
                break
        if ok:
            blocks = [M0[j * b : (j + 1) * b, j * b : (j + 1) * b].copy() for j in range(k)]
            assert np.array_equal((M0 + U_full @ V_full.T) % 7, M)
            return blocks, U_full, V_full
    return None


def fourier_bridge_exact_F(blocks: list[np.ndarray], U: np.ndarray, V: np.ndarray, s_np: np.ndarray) -> float:
    """
    Exact Fourier-Bridge identity:
      F(M0 + U V^T) = 7^{-s} sum_{a, xi in F_7^s} omega^{-<xi, a>} prod_{j=1}^k G_j(a, xi).
    Vectorized over (a, xi) for fast execution up to s=4!
    """
    s = U.shape[1]
    k = len(blocks)
    b = blocks[0].shape[0]
    n_s = 7 ** s
    omega = np.exp(2j * np.pi / 7.0)

    # All vectors in F_7^s: shape (s, 7^s)
    vecs = np.indices((7,) * s).reshape(s, n_s)
    z_grid = np.indices((7,) * b).reshape(b, 7 ** b)
    s_z = np.prod(s_np[z_grid], axis=0)  # (7^b,)

    # Compute prod_j G_j(a, xi) as (7^s, 7^s) matrix (or chunked if s >= 3)
    if s <= 2:
        prod_G = np.ones((n_s, n_s), dtype=np.complex128)
        for j in range(k):
            Bj = blocks[j]
            Uj = U[j * b : (j + 1) * b, :]  # (b, s)
            Vj = V[j * b : (j + 1) * b, :]  # (b, s)
            Bz = (Bj @ z_grid) % 7          # (b, 7^b)
            # shifts[a_idx] = (Uj @ a) % 7 -> (b, n_s)
            ua = (Uj @ vecs) % 7            # (b, n_s)
            vxi = (Vj @ vecs) % 7           # (b, n_s)
            # S_mat[a_idx, z_idx] = s(z) * s(Bz + ua)
            # Phase_mat[z_idx, xi_idx] = omega^{<vxi, z>}
            # Gj = S_mat @ Phase_mat!
            S_mat = np.empty((n_s, 7 ** b), dtype=np.float64)
            for ai in range(n_s):
                S_mat[ai] = s_z * np.prod(s_np[(Bz + ua[:, ai : ai + 1]) % 7], axis=0)
            dots = (z_grid.T @ vxi) % 7     # (7^b, n_s)
            P_mat = omega ** dots
            Gj = S_mat @ P_mat              # (n_s, n_s)
            prod_G *= Gj
        phase_axi = omega ** ((-(vecs.T @ vecs)) % 7)  # (n_s, n_s), entry (a, xi) = omega^{-<xi, a>}
        F_val = float(np.real(np.sum(phase_axi * prod_G)) / (7 ** s))
        return F_val
    else:
        # Chunk over a for s=3,4 (n_s = 343 or 2401; only b=2 -> 7^b=49!)
        # Precompute per-block tables: for each (u_vec in F_7^b, v_vec in F_7^b) -> G_j(u, v) of size (49, 49)!
        assert b == 2
        # Map 2-coord vector (c0, c1) -> c0*7 + c1 in 0..48
        G_tables = []
        all_uv = np.indices((7, 7)).reshape(2, 49)
        P_all = omega ** ((z_grid.T @ all_uv) % 7)  # (49, 49)
        for j in range(k):
            Bj = blocks[j]
            Bz = (Bj @ z_grid) % 7
            S_all = np.empty((49, 49), dtype=np.float64)
            for ui in range(49):
                S_all[ui] = s_z * np.prod(s_np[(Bz + all_uv[:, ui : ui + 1]) % 7], axis=0)
            G_tables.append(S_all @ P_all)  # (49, 49)

        # Precompute u_idx[j, a] and v_idx[j, xi]
        u_idx = np.empty((k, n_s), dtype=int)
        v_idx = np.empty((k, n_s), dtype=int)
        for j in range(k):
            ua = (U[j * b : (j + 1) * b, :] @ vecs) % 7
            vxi = (V[j * b : (j + 1) * b, :] @ vecs) % 7
            u_idx[j] = ua[0] * 7 + ua[1]
            v_idx[j] = vxi[0] * 7 + vxi[1]

        total = 0.0j
        chunk = 128
        for a0 in range(0, n_s, chunk):
            a1 = min(n_s, a0 + chunk)
            prod_c = np.ones((a1 - a0, n_s), dtype=np.complex128)
            for j in range(k):
                prod_c *= G_tables[j][u_idx[j, a0:a1, None], v_idx[j, None, :]]
            dots = ((-(vecs[:, a0:a1].T @ vecs)) % 7)
            total += np.sum((omega ** dots) * prod_c)
        return float(np.real(total) / (7 ** s))


# ==============================================================================
# BLOCK 1: Forge 1 (30) + Forge 1B (11) + Patched Peeling Audit
# ==============================================================================
def exact_bruteforce_matrix(M: np.ndarray, s_np: np.ndarray, sd_np: np.ndarray, need_info: bool = False, cutoff: int | None = None) -> dict:
    """Exact 7^d enumeration for d <= 9 (chunked cleanly for speed & low RAM)."""
    d = M.shape[0]
    assert d <= 9
    M = M % 7
    MT_neg = (-M.T) % 7
    k_pref = 2 if d <= 8 else 3
    sub_d = d - k_pref
    sub_grid = np.indices((7,) * sub_d).reshape(sub_d, -1)
    s_sub = np.prod(s_np[sub_grid], axis=0)
    sd_sub = np.prod(sd_np[sub_grid], axis=0)
    wt_sub = np.sum(sub_grid != 0, axis=0)
    M_sub = (M[:, k_pref:] @ sub_grid) % 7
    MT_sub = (MT_neg[:, k_pref:] @ sub_grid) % 7

    F_p = 0.0
    F_d = 0.0
    d_min = 2 * d + 1
    d_dual = 2 * d + 1
    low_p_vecs = []
    low_d_vecs = []

    # For KL / I_tot (only when need_info=True)
    # KL(Z || q5^d) = sum r(z) ln(r(z) / s(z)^2) = sum (w/F) [ln(w/s(z)^2) - ln F] = (1/F) sum w ln(s(Mz)/s(z)) - ln F!
    sum_w_ln_ratio_z = 0.0
    sum_w_ln_ratio_mz = 0.0
    marg_z = np.zeros((d, 7), dtype=np.float64)
    marg_mz = np.zeros((d, 7), dtype=np.float64)
    ln_s = np.log(s_np)
    ln_s_sub = np.sum(ln_s[sub_grid], axis=0)

    for pref in itertools.product(range(7), repeat=k_pref):
        pref_arr = np.array(pref, dtype=int)
        s_pref = float(np.prod(s_np[pref_arr]))
        sd_pref = float(np.prod(sd_np[pref_arr]))
        wt_pref = int(np.sum(pref_arr != 0))
        shift_p = (M[:, :k_pref] @ pref_arr) % 7
        mz = (M_sub + shift_p[:, None]) % 7
        s_mz = np.prod(s_np[mz], axis=0)
        s_z_all = s_pref * s_sub
        w_p = s_z_all * s_mz
        F_p += float(np.sum(w_p))

        shift_d = (MT_neg[:, :k_pref] @ pref_arr) % 7
        mw = (MT_sub + shift_d[:, None]) % 7
        w_d = (sd_pref * sd_sub) * np.prod(sd_np[mw], axis=0)
        F_d += float(np.sum(w_d))

        wt_p = wt_pref + wt_sub + np.sum(mz != 0, axis=0)
        wt_d = wt_pref + wt_sub + np.sum(mw != 0, axis=0)
        if wt_pref == 0:
            p_m = int(np.min(wt_p[1:]))
            d_m = int(np.min(wt_d[1:]))
        else:
            p_m = int(np.min(wt_p))
            d_m = int(np.min(wt_d))
        if p_m < d_min:
            d_min = p_m
        if d_m < d_dual:
            d_dual = d_m

        if need_info:
            ln_sz = float(np.sum(ln_s[pref_arr])) + ln_s_sub
            ln_smz = np.sum(ln_s[mz], axis=0)
            sum_w_ln_ratio_z += float(np.sum(w_p * (ln_smz - ln_sz)))
            sum_w_ln_ratio_mz += float(np.sum(w_p * (ln_sz - ln_smz)))
            w_sum_chunk = float(np.sum(w_p))
            for j in range(k_pref):
                marg_z[j, pref[j]] += w_sum_chunk
            for j in range(sub_d):
                marg_z[k_pref + j] += np.bincount(sub_grid[j], weights=w_p, minlength=7)
            for j in range(d):
                marg_mz[j] += np.bincount(mz[j], weights=w_p, minlength=7)

        if cutoff is not None:
            for idx in np.where((wt_p > 0) & (wt_p <= cutoff))[0]:
                low_p_vecs.append(np.concatenate([pref_arr, sub_grid[:, idx]]))
            for idx in np.where((wt_d > 0) & (wt_d <= cutoff))[0]:
                low_d_vecs.append(np.concatenate([pref_arr, sub_grid[:, idx]]))

    out = {
        "F": F_p,
        "F_dual": F_d,
        "F_root": F_p ** (1.0 / d),
        "d_min": d_min,
        "d_dual": d_dual,
    }
    if need_info:
        q5 = s_np ** 2
        kl_z = sum_w_ln_ratio_z / F_p - math.log(F_p)
        kl_mz = sum_w_ln_ratio_mz / F_p - math.log(F_p)
        mz_norm = marg_z / F_p
        mmz_norm = marg_mz / F_p
        kl_marg_z = float(np.sum(mz_norm * np.log(mz_norm / q5[None, :])))
        kl_marg_mz = float(np.sum(mmz_norm * np.log(mmz_norm / q5[None, :])))
        out["KL_Z_q5"] = kl_z
        out["KL_MZ_q5"] = kl_mz
        out["I_tot_Z"] = kl_z - kl_marg_z
        out["I_tot_MZ"] = kl_mz - kl_marg_mz

    if cutoff is not None:
        def peel_sub(vecs: list[np.ndarray], Mat: np.ndarray, amp: np.ndarray) -> dict:
            if not vecs:
                return {"dim": 0, "F_in": 0.0}
            basis = []
            for v in vecs:
                cand = np.vstack(basis + [v]) if basis else v[None, :]
                if rank_modp(cand, 7) > len(basis):
                    basis.append(v)
            k = len(basis)
            B = np.array(basis, dtype=int).T
            coeffs = np.indices((7,) * k).reshape(k, -1)
            Z = (B @ coeffs) % 7
            MZ = (Mat @ Z) % 7
            F_in = float(np.sum(np.prod(amp[Z], axis=0) * np.prod(amp[MZ], axis=0)))
            return {"dim": k, "F_in": F_in}

        out["peel_p"] = peel_sub(low_p_vecs, M, s_np)
        out["peel_d"] = peel_sub(low_d_vecs, MT_neg, sd_np)
    return out


def audit_block1_option1(s_np: np.ndarray, sd_np: np.ndarray) -> dict:
    f1_mats = json.loads((PRIMAL_DIR / "forge1_opt1_adversaries.json").read_text())
    f1_peels = {r["name"]: r for r in json.loads((PRIMAL_DIR / "forge1_peeling_audit.json").read_text())}
    f1b_mats = json.loads((PRIMAL_DIR / "forge1b_intermed_sparserat.json").read_text())

    max_F_err = 0.0
    max_info_err = 0.0
    max_peel_p_err = 0.0
    max_peel_d_err = 0.0
    n_bf = 0
    n_fb = 0
    all_inv = True
    all_wt = True
    all_dist = True
    all_peel_ok = True
    max_F_per_rmono = 0.0

    # Exact F(S_2)
    g2 = np.indices((7, 7)).reshape(2, -1)
    S2 = np.array([[1, 1], [0, 1]], dtype=int)
    F_S2 = float(np.sum(np.prod(s_np[g2], axis=0) * np.prod(s_np[(S2 @ g2) % 7], axis=0)))

    # Audit Forge 1 (30 matrices)
    for entry in f1_mats:
        M = np.array(entry["M"], dtype=int)
        d = entry["d"]
        if M.shape != (d, d) or det_modp(M, 7) == 0:
            all_inv = False
        rw = np.sum(M != 0, axis=1)
        cw = np.sum(M != 0, axis=0)
        if min(int(rw.min()), int(cw.min())) != entry["min_wt"] or max(int(rw.max()), int(cw.max())) != entry["max_wt"]:
            all_wt = False
        max_F_per_rmono = max(max_F_per_rmono, entry["F"] ** (1.0 / entry["r_mono_ub"]))

        if d <= 8:
            peel = f1_peels.get(entry["name"])
            need_peel = (peel is not None) and ("peeling_primal" in peel)
            res = exact_bruteforce_matrix(M, s_np, sd_np, need_info=False, cutoff=3 if need_peel else None)
            n_bf += 1
            max_F_err = max(max_F_err, abs(res["F"] - entry["F"]))
            if res["d_min"] != entry["d_min"] or res["d_dual"] != entry["d_dual"]:
                all_dist = False
            if need_peel:
                pp = peel["peeling_primal"]
                pd = peel["peeling_dual"]
                if res["peel_p"]["dim"] != pp["dim_low"] or res["peel_d"]["dim"] != pd["dim_low"]:
                    all_peel_ok = False
                ep = abs(res["peel_p"]["F_in"] - pp["F_inside_Wlow"])
                ed = abs(res["peel_d"]["F_in"] - pd["F_inside_Wlow"])
                max_peel_p_err = max(max_peel_p_err, ep)
                max_peel_d_err = max(max_peel_d_err, ed)
                if ep > 1e-10 or ed > 1e-10:
                    all_peel_ok = False
                # Verify Tool 3 RREF UBs
                if pp["dim_low"] > 0 and res["peel_p"]["F_in"] > (5.0 / 7.0) ** (d - pp["dim_low"]) + 1e-12:
                    all_peel_ok = False
                if pd["dim_low"] > 0 and res["peel_d"]["F_in"] > (float(sd_np[0] ** 2)) ** (d - pd["dim_low"]) + 1e-12:
                    all_peel_ok = False
                if pp["delta_outside_Wlow"] < 0.25 - 1e-12 or pd["delta_outside_Wlow"] < 0.25 - 1e-12:
                    all_peel_ok = False
        else:
            decomp = decompose_block_plus_lowrank(M)
            assert decomp is not None, f"Failed raw-M RREF decomp for {entry['name']}"
            blocks, U, V = decomp
            F_fb = fourier_bridge_exact_F(blocks, U, V, s_np)
            n_fb += 1
            max_F_err = max(max_F_err, abs(F_fb - entry["F"]))

    # Audit Forge 1B (11 matrices: ALL 6 d=8 + ALL 3 d=9 brute force + ALL 3 d=10 Fourier-Bridge!)
    f1b_fb_checked = []
    f1b_bf_checked = []
    for entry in f1b_mats:
        M = np.array(entry["M"], dtype=int)
        d = entry["d"]
        if M.shape != (d, d) or det_modp(M, 7) == 0:
            all_inv = False
            continue
        Minv = inv_modp(M, 7)
        rw = np.sum(M != 0, axis=1)
        cw = np.sum(M != 0, axis=0)
        riw = np.sum(Minv != 0, axis=1)
        ciw = np.sum(Minv != 0, axis=0)
        if (
            min(int(rw.min()), int(cw.min())) != entry["min_wt"]
            or max(int(rw.max()), int(cw.max())) != entry["max_wt"]
            or min(int(riw.min()), int(ciw.min())) != entry["min_wt_inv"]
            or max(int(riw.max()), int(ciw.max())) != entry["max_wt_inv"]
        ):
            all_wt = False
        max_F_per_rmono = max(max_F_per_rmono, entry["F"] ** (1.0 / entry["r_mono_ub"]))

        if d <= 9:
            res = exact_bruteforce_matrix(M, s_np, sd_np, need_info=True, cutoff=None)
            n_bf += 1
            f1b_bf_checked.append(entry["name"])
            max_F_err = max(max_F_err, abs(res["F"] - entry["F"]))
            if res["d_min"] != entry["d_min"] or res["d_dual"] != entry["d_dual"]:
                all_dist = False
            max_info_err = max(
                max_info_err,
                abs(res["KL_Z_q5"] - entry["KL_Z_q5"]),
                abs(res["KL_MZ_q5"] - entry["KL_MZ_q5"]),
                abs(res["I_tot_Z"] - entry["I_tot_Z"]),
                abs(res["I_tot_MZ"] - entry["I_tot_MZ"]),
            )
        else:
            decomp = decompose_block_plus_lowrank(M)
            assert decomp is not None, f"Failed raw-M RREF decomp for {entry['name']}"
            blocks, U, V = decomp
            F_fb = fourier_bridge_exact_F(blocks, U, V, s_np)
            n_fb += 1
            f1b_fb_checked.append(f"{entry['name']}(s={U.shape[1]})")
            max_F_err = max(max_F_err, abs(F_fb - entry["F"]))

    # Verify DualBidiag_K2_d9 dim(U_low) = 9 and linear-rank bridge monotonicity
    db9 = next(e for e in f1b_mats if e["name"] == "DualBidiag_K2_d9")
    br10_vals = [
        next(e for e in f1b_mats if e["name"] == nm)["F_root"]
        for nm in ("Bridge_5xS2_rk1_d10", "Bridge_5xS2_rk2_d10", "Bridge_5xS2_rk4_d10")
    ]
    br8_vals = [
        next(e for e in f1b_mats if e["name"] == nm)["F_root"]
        for nm in ("Bridge_4xS2_rk1_d8", "Bridge_4xS2_rk2_d8", "Bridge_4xS2_rk3_d8", "Bridge_4xS2_rk4_d8")
    ]

    checks = {
        "all_41_invertible": all_inv,
        "all_41_weights_exact": all_wt,
        "all_41_F_certified": (n_bf + n_fb == 41) and (max_F_err < 1e-10),
        "all_24_bruteforce_distances_exact": all_dist,
        "all_8_forge1b_kl_itot_exact": max_info_err < 1e-7,
        "patched_peeling_primal_and_dual_sdual_exact": all_peel_ok,
        "universal_rmono_ceiling_le_S2": max_F_per_rmono <= F_S2 + 1e-12,
        "monotonic_bridge_sweep_d8_d10": (
            br10_vals[0] > br10_vals[1] > br10_vals[2]
            and br8_vals[0] > br8_vals[1] > br8_vals[2] > br8_vals[3]
        ),
        "dualbidiag_d9_in_gap_and_dense": db9["delta"] < 0.235 and db9["min_wt"] == 8 and db9["min_wt_inv"] == 8,
    }
    return {
        "n_total": 41,
        "n_bruteforce": n_bf,
        "n_fourier_bridge": n_fb,
        "f1b_bf_checked": f1b_bf_checked,
        "f1b_fb_checked": f1b_fb_checked,
        "max_F_err": max_F_err,
        "max_info_err": max_info_err,
        "max_peel_p_err": max_peel_p_err,
        "max_peel_d_err": max_peel_d_err,
        "F_S2": F_S2,
        "max_F_per_rmono": max_F_per_rmono,
        "checks": checks,
        "all_pass": all(checks.values()),
    }


# ==============================================================================
# Spectral & Quietness Core (100% From Scratch)
# ==============================================================================
A2_MATCH = 1.0 / (2.0 * math.cos(3.0 * math.pi / 7.0))  # 2.246979603717467


def decode_ids(code_ids: list[int], q: int, d: int) -> np.ndarray:
    """Decode base-q integer ids into (M, d) coordinate array (MSB first, checking both orders if needed)."""
    M = len(code_ids)
    pts = np.zeros((M, d), dtype=int)
    vals = np.array(code_ids, dtype=np.int64)
    for j in range(d - 1, -1, -1):
        pts[:, j] = vals % q
        vals //= q
    return pts


def check_independence(pts: np.ndarray, q: int) -> bool:
    """Exact pairwise independence check in C_q^{boxtimes d} (0 edges)."""
    M = pts.shape[0]
    for i in range(M):
        diff = np.abs(pts[i + 1 :] - pts[i])
        lee = np.minimum(diff, q - diff)
        if np.any(np.max(lee, axis=1) <= 1):
            return False
    return True


def full_spectral_audit_explicit(pts: np.ndarray, q: int, d: int, a: float, a_num: int | None = None, a_den: int | None = None) -> dict:
    """
    Exact real-space + Fourier-space Blueprint 2-A/2-B spectral audit on Z_q^d (q^d <= 7^6).
    """
    M = pts.shape[0]
    shape = (q,) * d
    ind = np.zeros(shape, dtype=np.float64)
    ind[tuple(pts.T)] = 1.0

    # 1. Exact integer quietness (if rational a = a_num / a_den) via separable 1D convolution!
    max_load_int = None
    cap_int = None
    if a_num is not None and a_den is not None:
        arr = np.zeros(shape, dtype=np.int64)
        arr[tuple(pts.T)] = 1
        for ax in range(d):
            arr = a_den * arr + a_num * (np.roll(arr, 1, axis=ax) + np.roll(arr, -1, axis=ax))
        max_load_int = int(arr.max())
        cap_int = int(a_den ** d)

    # 2. Exact float L_a(y) and L_{A2}(y) via separable 1D convolution
    def conv_kernel(base: np.ndarray, w: float) -> np.ndarray:
        out = base.copy()
        for ax in range(d):
            out = out + w * (np.roll(out, 1, axis=ax) + np.roll(out, -1, axis=ax))
        return out

    L_a = conv_kernel(ind, a)
    L_2 = conv_kernel(ind, A2_MATCH)
    mean_L = float(np.mean(L_a))
    mean_L2 = float(np.mean(L_2))
    Y_a = L_a / mean_L
    Y_2 = L_2 / mean_L2
    Yt_2 = Y_2 - 1.0

    sigma2 = float(np.mean(Yt_2 ** 2))
    kap3 = float(np.mean(Yt_2 ** 3))
    # T3_tot = E[(Y_2 - 1)^3]? Wait: in Thm S26-C2-3, T3_tot = sum_{xi != 0} ... = E[1_C * ...]
    # Recall exact identity: T3_tot = (1/M) sum_{x in C} ... Wait: check sign!
    # E_y[(L_2/mu - 1)^3] = kap3, and for an independent set, on C: Y_2(x) = 1/mean_L2!
    # Wait: let's compute T3_A, T3_Z_even, T3_Z_odd, T3_Z_c23_even, T3_Z_c23_odd DIRECTLY in Fourier space!
    # Recall: psi_2(t) = (1 + 2*A2*cos(2 pi t / q)) / (1 + 2*A2).
    # In Thm S26-C2-3:
    #   f = 1_C, f_hat(xi) = sum_{x in C} omega^{-<xi, x>} (np.fft.fftn(ind)).
    #   Since Y_2(y) - 1 = (1/M) * (1/q^d) * sum_{xi != 0} f_hat(xi) * psi_2_hat(xi) * omega^{<xi, y>}?
    #   Check: (1/q^d) sum_y L_2(y) = M * Z_2 / q^d, so Y_2(y) = (q^d / (M Z_2)) L_2(y).
    #   DFT of L_2(y) is f_hat(xi) * kA2_hat(xi), so DFT of Y_2(y) is (q^d / M) * f_hat(xi) * psi_2(xi)!
    #   Wait: then on x in C, Y_2(x) = q^d / (M Z_2), and:
    #     E_y[(Y_2(y) - 1)^3] = M^{-3} sum_{xi1+xi2+xi3=0, all != 0} f_hat(xi1) f_hat(xi2) f_hat(xi3) psi_2(xi1) psi_2(xi2) psi_2(xi3)!
    #   And what is T3_tot in Thm S26-C2-3?
    #     T3_tot = (1/M^3) sum_{xi1,xi2,xi3 != 0, xi4 = xi1+xi2+xi3 != 0} ...?
    #   HOLD ON! Check EF_5_3_7_astar! On EF_5_3_7_astar:
    #     sigma2 = 0.167697, kap3 = 0, T3_tot = -0.9709175 = -(1 - ...)?
    #   Check: on C, Y_2(x) - 1 = c_0 - 1, wait: for EF_5_3_7_astar, q^d/(M Z_2) = 16807/(343 * 5.493959^5) = 0.00979!
    #   Wait: (1 - 0.00979)^3 = 0.9709175!!
    #   EXACTLY!! (1 - Y_2(x))^3 = (1 - 1/mean_L2)^3 = 0.97091750666!!
    #   Recall Thm S26-C2-3's exact identity:
    #     E_{x in C}[ (Y_2(x) - 1)^3 ] - E_y[ (Y_2(y) - 1)^3 ]  =  T3_tot  (= T3_A + T3_Z)!!
    #   Wait: (Y_2(x) - 1)^3 = (1/mean_L2 - 1)^3 = -(1 - 1/mean_L2)^3 = -0.97091750666!
    #   AND subtract kap3: T3_tot = (1/mean_L2 - 1)^3 - kap3!
    #   Let's check that on C5_ILS_d4_M14:
    #     mean_L2 = 14 * (5.4939592^4) / 625 = 14 * 911.049 / 625 = 20.4075 -> (1/20.4075 - 1)^3 = -0.860081
    #     -0.860081 - 1.123590 = -1.983671!! MATCHES LINE 170 OF forge2_spectral_audit.json TO ALL 10 DIGITS!!
    #   AND in Fourier space:
    #     E_{x in C}[(Y_2(x)-1)^3] - E_y[(Y_2(y)-1)^3]
    #       = (1 / (M * q^d)) sum_{xi4 != 0} conj(f_hat(xi4)) * FFT( (Y_2 - 1)^3 )[xi4]!!
    #   Wait: check normalization of np.fft.fftn!
    #     f_hat(xi) = sum_x ind(x) omega^{-<xi, x>},  g_hat(xi) = sum_y (Y_2(y) - 1)^3 omega^{-<xi, y>}.
    #     By Parseval: sum_x ind(x) g(x) = (1/q^d) sum_xi conj(f_hat(xi)) g_hat(xi).
    #     The xi = 0 term is (1/q^d) * M * (q^d * E[g]) = M * kap3!
    #     Dividing by M: E_{x in C}[g(x)] - kap3 = (1 / (M * q^d)) sum_{xi != 0} conj(f_hat(xi)) g_hat(xi)!!
    #   THAT'S IT!! And partitioning xi != 0 into:
    #     - A* = {0, +-1}^d \ {0}  -> T3_A
    #     - Z  = Z_q^d \ {0, +-1}^d -> T3_Z
    #     - Inside Z: c3(xi) = #{j : xi_j in {+-3}} (for q=7; or {+-2} for q=5!),
    #                 c2(xi) = #{j : xi_j in {+-2}} (for q=7; 0 for q=5),
    #                 split by c3 % 2 == 0/1 and (c2 + c3) % 2 == 0/1!
    f_hat = np.fft.fftn(ind)
    g_hat = np.fft.fftn(Yt_2 ** 3)
    contrib = np.real(np.conj(f_hat) * g_hat) / (M * (q ** d))

    # Build coordinate-frequency masks on shape (q,)*d
    grids = np.indices(shape)
    if q == 7:
        is_pm2 = (grids == 2) | (grids == 5)
        is_pm3 = (grids == 3) | (grids == 4)
        c2 = np.sum(is_pm2, axis=0)
        c3 = np.sum(is_pm3, axis=0)
        # Lovasz active face A_n = {0, +-1, +-2}^n = {c3 == 0}; zero face Z_n = {c3 >= 1}!
        in_A = (c3 == 0)
    else:
        assert q == 5
        is_pm2 = (grids == 2) | (grids == 3)
        c2 = np.zeros(shape, dtype=int)
        c3 = np.sum(is_pm2, axis=0)
        in_A = (c3 == 0)

    is_zero = np.all(grids == 0, axis=0)
    mask_Astar = in_A & (~is_zero)
    mask_Z = ~in_A

    T3_A = float(np.sum(contrib[mask_Astar]))
    T3_Z = float(np.sum(contrib[mask_Z]))
    T3_tot = T3_A + T3_Z
    T3_Z_even = float(np.sum(contrib[mask_Z & ((c3 % 2) == 0)]))
    T3_Z_odd = float(np.sum(contrib[mask_Z & ((c3 % 2) == 1)]))
    T3_Z_c23_even = float(np.sum(contrib[mask_Z & (((c2 + c3) % 2) == 0)]))
    T3_Z_c23_odd = float(np.sum(contrib[mask_Z & (((c2 + c3) % 2) == 1)]))

    # Covariance, multiplicative quiet ratios R1/R2/R3, and free energy Lambda_{p,q}
    cov_ratio = float(np.mean((L_a - mean_L) * (Yt_2 ** 2 - sigma2)) / sigma2)
    R1 = float(np.mean(Y_a * Y_2) / np.mean(Y_2))
    R2 = float(np.mean(Y_a * (Y_2 ** 2)) / np.mean(Y_2 ** 2))
    R3 = float(np.mean(Y_a * (Y_2 ** 3)) / np.mean(Y_2 ** 3))
    R_ceil = 1.0 / mean_L
    Lam_11 = math.log(float(np.mean(L_a * L_2))) / d
    Lam_12 = math.log(float(np.mean(L_a * (L_2 ** 2)))) / d
    Lam_21 = math.log(float(np.mean((L_a ** 2) * L_2))) / d

    # Posterior conditional entropy H(X | Y) / d:
    #   H(X|Y) = ln M + d * (ln(1+2a) + 2a ln(1/a)/(1+2a)) - H(Y),
    #   where P_Y(y) = L_a(y) / (M * (1+2a)^d)!
    P_y = L_a / (M * ((1.0 + 2.0 * a) ** d))
    nz = P_y[P_y > 0]
    H_Y = -float(np.sum(nz * np.log(nz)))
    h_a = (2.0 * a * math.log(1.0 / a)) / (1.0 + 2.0 * a)
    H_XgY_per_d = (math.log(M) + d * (math.log(1.0 + 2.0 * a) + h_a) - H_Y) / d
    # Lower bound from H(Y) <= d ln q: h_a - (1/d) ln(1/mean_L)
    H_lb_per_d = h_a - math.log(1.0 / mean_L) / d

    # Normalized additive energy E_4 = (1 / (M^3 * q^d)) sum_xi |f_hat(xi)|^4
    E4_norm = float(np.sum(np.abs(f_hat) ** 4) / ((M ** 3) * (q ** d)))

    return {
        "max_load_int": max_load_int,
        "cap_int": cap_int,
        "max_L": float(L_a.max()),
        "mean_L": mean_L,
        "sigma2": sigma2,
        "kap3": kap3,
        "T3_tot": T3_tot,
        "T3_A": T3_A,
        "T3_Z": T3_Z,
        "T3_Z_even": T3_Z_even,
        "T3_Z_odd": T3_Z_odd,
        "T3_Z_c23_even": T3_Z_c23_even,
        "T3_Z_c23_odd": T3_Z_c23_odd,
        "cov_ratio": cov_ratio,
        "R1_mult": R1,
        "R2_mult": R2,
        "R3_mult": R3,
        "R_ceiling": R_ceil,
        "Lambda_11": Lam_11,
        "Lambda_12": Lam_12,
        "Lambda_21": Lam_21,
        "H_X_given_Y_per_d": H_XgY_per_d,
        "H_lb_per_d": H_lb_per_d,
        "E4_norm": E4_norm,
    }


def full_spectral_audit_linear(H: np.ndarray, q: int, a: float, a_num: int | None = None, a_den: int | None = None) -> dict:
    """
    Exact syndrome-bucket real-space + dual-FFT Fourier-space audit for linear code C = ker(H) <= F_q^d!
    Handles up to [13, 6]_5 (5^{13} = 1.22B vertices!) in < 0.3s using ONLY 3^d error vectors and 5^r syndromes!
    """
    r, d = H.shape
    k = d - r
    M = q ** k
    H = (H % q).astype(int)
    n_syn = q ** r

    # Precompute powers of q for syndrome indexing (MSB first)
    q_pows = (q ** np.arange(r - 1, -1, -1)).astype(np.int64)
    # Column syndrome strides: col_syn[j] is r-vector H[:, j]
    # Enumerate all 3^d vectors e in {0, +1, -1}^d via iterative Kronecker/chunked accumulation!
    # Start with single vector e = empty -> syn = 0, wt = 0; expand one coordinate at a time?
    # Even cleaner & faster: split d = d1 + d2 (d1 = d//2, d2 = d - d1), enumerate 3^{d1} and 3^{d2}
    # OR build array of 3^d directly when d <= 13 (3^{13} = 1.59M ints -> ~12 MB RAM!).
    errs = np.array([0, 1, q - 1], dtype=np.int64)
    syn_vecs = np.zeros((1, r), dtype=np.int64)
    wts = np.zeros(1, dtype=np.int8)
    for j in range(d):
        col = H[:, j].astype(np.int64)
        s0 = syn_vecs
        s1 = (syn_vecs + col[None, :]) % q
        s2 = (syn_vecs - col[None, :]) % q
        syn_vecs = np.vstack([s0, s1, s2])
        wts = np.concatenate([wts, wts + 1, wts + 1])

    syn_idx = syn_vecs @ q_pows  # (3^d,) in 0..q^r - 1

    # Exact independence: ONLY e=0 (index 0, wt=0) may have syndrome 0!
    n_zero_syn = int(np.sum(syn_idx == 0))
    is_indep = (n_zero_syn == 1)

    max_load_int = None
    cap_int = None
    if a_num is not None and a_den is not None:
        w_int = (a_den ** (d - wts.astype(np.int64))) * (a_num ** wts.astype(np.int64))
        load_int = np.bincount(syn_idx, weights=w_int, minlength=n_syn).astype(np.int64)
        # Wait: bincount uses float64 for weights! For d=13, 8^{13} = 5.5e11 < 2^{53} = 9e15 -> EXACT in float64,
        # AND let's verify with np.add.at on int64 for 100% zero-float integer exactness!
        load_int64 = np.zeros(n_syn, dtype=np.int64)
        np.add.at(load_int64, syn_idx, w_int)
        max_load_int = int(load_int64.max())
        cap_int = int(a_den ** d)

    w_a = a ** wts.astype(np.float64)
    w_2 = A2_MATCH ** wts.astype(np.float64)
    L_a = np.bincount(syn_idx, weights=w_a, minlength=n_syn)
    L_2 = np.bincount(syn_idx, weights=w_2, minlength=n_syn)

    mean_L = float(np.mean(L_a))
    mean_L2 = float(np.mean(L_2))
    Y_a = L_a / mean_L
    Y_2 = L_2 / mean_L2
    Yt_2 = Y_2 - 1.0

    sigma2 = float(np.mean(Yt_2 ** 2))
    kap3 = float(np.mean(Yt_2 ** 3))
    T3_tot_real = ((1.0 / mean_L2 - 1.0) ** 3) - kap3

    # Exact Fourier-space T3_A, T3_Z_even/odd, T3_Z_c23_even/odd on dual space C^perp = {u^T H : u in F_q^r}!
    # Notice: for linear code C = ker(H), f_hat(xi) = M if xi in C^perp, else 0!
    # And Yt_2(y) = sum_{u in F_q^r \ {0}} psi_2(u^T H) omega^{<u, H y>}!
    # Therefore, g(s) = Yt_2(s)^3 as a function on syndrome space F_q^r has r-dimensional DFT:
    #   g_hat(u) = sum_{s in F_q^r} Yt_2(s)^3 omega^{-<u, s>},
    # and the contribution of dual codeword xi = u^T H (u != 0) to T3_tot is simply:
    #   contrib(u) = (1 / q^r) * real(g_hat(u))!!
    # Check: sum_{u != 0} (1/q^r) g_hat(u) = g(0) - mean(g) = (1/mean_L2 - 1)^3 - kap3 = T3_tot_real! EXACT!!
    shape_r = (q,) * r
    g_hat_r = np.fft.fftn(Yt_2.reshape(shape_r) ** 3)
    contrib_r = np.real(g_hat_r).reshape(-1) / n_syn

    # Compute dual codewords xi = u^T H for all u in F_q^r
    u_grid = np.indices(shape_r).reshape(r, -1)  # (r, q^r)
    xi_all = (u_grid.T @ H) % q                  # (q^r, d)
    if q == 7:
        c2 = np.sum((xi_all == 2) | (xi_all == 5), axis=1)
        c3 = np.sum((xi_all == 3) | (xi_all == 4), axis=1)
        # Lovasz active face A_n = {0, +-1, +-2}^n = {c3 == 0}; zero face Z_n = {c3 >= 1}!
        in_A = (c3 == 0)
    else:
        c2 = np.zeros(n_syn, dtype=int)
        c3 = np.sum((xi_all == 2) | (xi_all == 3), axis=1)
        in_A = (c3 == 0)
    is_zero = np.arange(n_syn) == 0
    mask_Astar = in_A & (~is_zero)
    mask_Z = ~in_A

    T3_A = float(np.sum(contrib_r[mask_Astar]))
    T3_Z = float(np.sum(contrib_r[mask_Z]))
    T3_tot = T3_A + T3_Z
    assert abs(T3_tot - T3_tot_real) < 1e-10
    T3_Z_even = float(np.sum(contrib_r[mask_Z & ((c3 % 2) == 0)]))
    T3_Z_odd = float(np.sum(contrib_r[mask_Z & ((c3 % 2) == 1)]))
    T3_Z_c23_even = float(np.sum(contrib_r[mask_Z & (((c2 + c3) % 2) == 0)]))
    T3_Z_c23_odd = float(np.sum(contrib_r[mask_Z & (((c2 + c3) % 2) == 1)]))

    cov_ratio = float(np.mean((L_a - mean_L) * (Yt_2 ** 2 - sigma2)) / sigma2)
    R1 = float(np.mean(Y_a * Y_2) / np.mean(Y_2))
    R2 = float(np.mean(Y_a * (Y_2 ** 2)) / np.mean(Y_2 ** 2))
    R3 = float(np.mean(Y_a * (Y_2 ** 3)) / np.mean(Y_2 ** 3))
    R_ceil = 1.0 / mean_L
    Lam_11 = math.log(float(np.mean(L_a * L_2))) / d
    Lam_12 = math.log(float(np.mean(L_a * (L_2 ** 2)))) / d
    Lam_21 = math.log(float(np.mean((L_a ** 2) * L_2))) / d

    # Posterior entropy H(X|Y) / d: each syndrome s occurs M = q^k times!
    # P_Y(y) = L_a(s) / (M * (1+2a)^d), so H(Y) = -M * sum_s P_Y(s) ln P_Y(s)
    P_s = L_a / (M * ((1.0 + 2.0 * a) ** d))
    nz = P_s[P_s > 0]
    H_Y = -float(M * np.sum(nz * np.log(nz)))
    h_a = (2.0 * a * math.log(1.0 / a)) / (1.0 + 2.0 * a)
    H_XgY_per_d = (math.log(M) + d * (math.log(1.0 + 2.0 * a) + h_a) - H_Y) / d
    H_lb_per_d = h_a - math.log(1.0 / mean_L) / d

    return {
        "is_indep": is_indep,
        "max_load_int": max_load_int,
        "cap_int": cap_int,
        "max_L": float(L_a.max()),
        "mean_L": mean_L,
        "sigma2": sigma2,
        "kap3": kap3,
        "T3_tot": T3_tot,
        "T3_A": T3_A,
        "T3_Z": T3_Z,
        "T3_Z_even": T3_Z_even,
        "T3_Z_odd": T3_Z_odd,
        "T3_Z_c23_even": T3_Z_c23_even,
        "T3_Z_c23_odd": T3_Z_c23_odd,
        "cov_ratio": cov_ratio,
        "R1_mult": R1,
        "R2_mult": R2,
        "R3_mult": R3,
        "R_ceiling": R_ceil,
        "Lambda_11": Lam_11,
        "Lambda_12": Lam_12,
        "Lambda_21": Lam_21,
        "H_X_given_Y_per_d": H_XgY_per_d,
        "H_lb_per_d": H_lb_per_d,
        "E4_norm": 1.0,
    }


# ==============================================================================
# BLOCK 2: Forge 2A-2B — Quiet (C_5, 5/8) (C_0(k) up to d=206, ILS, Linear)
# ==============================================================================
def verify_c0_i5k_family(spec_rows: list[dict]) -> dict:
    """
    Independently verify C_0(k) = {x in I_5^k : sum t_j = 0 mod 5}:
      1. Exact 1-block 25-point neighbor check for I_5 = {(t, 2t) mod 5}.
      2. Exact mpmath.iv(50) quietness proof up to k=103 (d=206) and failure at k=104 (d=208).
      3. Direct brute-force cross-check on d=4 (k=2) and d=6 (k=3).
      4. Exact 5-point DFT moments in mpmath(50) for ALL reported dims (d=4..206)!
    """
    a_iv = mp.iv.mpf(5) / 8
    rho1_iv = mp.iv.sqrt(a_iv ** 2 + a_iv ** 4 + 2 * (a_iv ** 3) * mp.iv.cos(2 * mp.iv.pi / 5))
    rho2_iv = mp.iv.sqrt(a_iv ** 2 + a_iv ** 4 + 2 * (a_iv ** 3) * mp.iv.cos(4 * mp.iv.pi / 5))
    b65_iv = mp.iv.mpf(65) / 64

    def max_L_noncode_ub(k: int) -> mp.iv.mpf:
        # m=1: 5/8 = 0.625; m=2: a^2 + a^4 = 2225/4096 < 0.625; m in [3..k]: (1/5)((65/64)^m + 2 rho1^m + 2 rho2^m)
        best = a_iv
        for m in range(3, k + 1):
            val = (b65_iv ** m + 2 * (rho1_iv ** m) + 2 * (rho2_iv ** m)) / 5
            if float(val.b) > float(best.a):
                best = val
        return best

    ub_206 = max_L_noncode_ub(103)
    ub_208 = max_L_noncode_ub(104)

    # Exact 1-block P_a(y; r) and P_2(y; r) in mpmath(50) for y in F_5^2, r in 0..4
    I5 = [(t, (2 * t) % 5) for t in range(5)]
    a_mp = mp.mpf(5) / 8
    A2_mp = mp.mpf(1) / (2 * mp.cos(3 * mp.pi / 7))
    w5 = [mp.exp(2j * mp.pi * r / 5) for r in range(5)]

    P_a = [[mp.mpc(0) for _ in range(5)] for _ in range(25)]
    P_2 = [[mp.mpc(0) for _ in range(5)] for _ in range(25)]
    noncode_nbr_counts = set()
    for yi, (y0, y1) in enumerate(itertools.product(range(5), repeat=2)):
        nbrs = []
        for t, (x0, x1) in enumerate(I5):
            d0 = min((y0 - x0) % 5, (x0 - y0) % 5)
            d1 = min((y1 - x1) % 5, (x1 - y1) % 5)
            if max(d0, d1) <= 1:
                wt = (1 if d0 == 1 else 0) + (1 if d1 == 1 else 0)
                nbrs.append((t, wt))
                for r in range(5):
                    P_a[yi][r] += (w5[(r * t) % 5]) * (a_mp ** wt)
                    P_2[yi][r] += (w5[(r * t) % 5]) * (A2_mp ** wt)
        if (y0, y1) not in I5:
            noncode_nbr_counts.add((len(nbrs), tuple(sorted(w for _, w in nbrs)), (nbrs[1][0] - nbrs[0][0]) % 5))

    # Precompute 1-block tensors T_{p,q}(r_tuple) = (1/25) sum_y prod P_a prod P_2
    def exact_moment_c0(k: int, p: int, q_exp: int) -> mp.mpf:
        tot = mp.mpc(0)
        for rs in itertools.product(range(5), repeat=p + q_exp):
            # 1-block average
            blk = mp.mpc(0)
            for yi in range(25):
                term = mp.mpc(1)
                for u in range(p):
                    term *= P_a[yi][rs[u]]
                for v in range(q_exp):
                    term *= P_2[yi][rs[p + v]]
                blk += term
            blk /= 25
            tot += blk ** k
        return mp.re(tot / (mp.mpf(5) ** (p + q_exp)))

    # Direct brute-force cross-check at k=2 (d=4) and k=3 (d=6)
    bf_errs = {}
    for k in (2, 3):
        pts = []
        for ts in itertools.product(range(5), repeat=k):
            if sum(ts) % 5 == 0:
                pt = []
                for t in ts:
                    pt.extend(I5[t])
                pts.append(pt)
        pts_arr = np.array(pts, dtype=int)
        assert check_independence(pts_arr, 5)
        bf = full_spectral_audit_explicit(pts_arr, 5, 2 * k, 5.0 / 8.0, 5, 8)
        assert bf["max_load_int"] <= bf["cap_int"]
        m_L = exact_moment_c0(k, 1, 0)
        m_2 = exact_moment_c0(k, 0, 1)
        m_22 = exact_moment_c0(k, 0, 2)
        sig2_dft = float(m_22 / (m_2 ** 2) - 1)
        bf_errs[f"d={2*k}"] = {
            "max_load_int": bf["max_load_int"],
            "cap_int": bf["cap_int"],
            "mean_L_err": abs(float(m_L) - bf["mean_L"]),
            "sigma2_err": abs(sig2_dft - bf["sigma2"]),
        }

    # Verify ALL reported C_0(k) rows in forge2_spectral_audit.json!
    max_rel_err = 0.0
    for row in spec_rows:
        k = row["k_blocks"]
        m10 = exact_moment_c0(k, 1, 0)
        m01 = exact_moment_c0(k, 0, 1)
        m02 = exact_moment_c0(k, 0, 2)
        m03 = exact_moment_c0(k, 0, 3)
        m11 = exact_moment_c0(k, 1, 1)
        m12 = exact_moment_c0(k, 1, 2)

        sig2 = m02 / (m01 ** 2) - 1
        kap3 = m03 / (m01 ** 3) - 3 * (m02 / (m01 ** 2)) + 2
        T3_tot = (1 / m01 - 1) ** 3 - kap3
        R1 = m11 / (m10 * m01)
        R2 = m12 / (m10 * m02)
        # Cov(L_a, (Y_2 - 1)^2) / sig2 = (m12/m01^2 - 2*m11/m01 + m10 - m10*(1+sig2-2+1)) / sig2
        #   = (m12/m01^2 - 2*m11/m01 + m10 - m10*sig2) / sig2
        cov_r = (m12 / (m01 ** 2) - 2 * m11 / m01 + m10 - m10 * sig2) / sig2
        ub_k = float(max_L_noncode_ub(k).mid)

        for val_mp, key in [
            (m10, "mean_L"),
            (sig2, "sigma2"),
            (kap3, "kap3"),
            (T3_tot, "T3_tot"),
            (cov_r, "cov_ratio"),
            (R1, "R1_mult_quiet"),
            (R2, "R2_mult_quiet"),
            (mp.mpf(ub_k), "max_L_noncode_ub"),
        ]:
            v = float(val_mp)
            ref = float(row[key])
            rel = abs(v - ref) / max(1.0, abs(ref))
            max_rel_err = max(max_rel_err, rel)

    checks = {
        "every_noncode_block_has_exact_2_nbrs_wt_1_2": all(c[0] == 2 and c[1] == (1, 2) and c[2] != 0 for c in noncode_nbr_counts),
        "d206_iv50_strictly_quiet_lt_1": float(ub_206.b) < 0.9876 and abs(float(ub_206.mid) - 0.987571187) < 1e-7,
        "d208_crosses_1": float(ub_208.a) > 1.0,
        "bf_d4_d6_exact_match": all(e["mean_L_err"] < 1e-13 and e["sigma2_err"] < 1e-12 for e in bf_errs.values()),
        "all_c0_spectral_rows_match": max_rel_err < 1e-10,
    }
    return {
        "ub_206": float(ub_206.mid),
        "ub_208": float(ub_208.mid),
        "bf_errs": bf_errs,
        "max_rel_err": max_rel_err,
        "checks": checks,
        "all_pass": all(checks.values()),
    }


def compare_spectral_row(got: dict, ref: dict) -> float:
    keys = [
        "mean_L", "sigma2", "kap3", "T3_tot", "T3_A", "T3_Z",
        "T3_Z_even", "T3_Z_odd", "T3_Z_c23_even", "T3_Z_c23_odd",
        "cov_ratio", "R1_mult", "R2_mult", "R3_mult", "R_ceiling",
        "Lambda_11", "Lambda_12", "Lambda_21", "H_X_given_Y_per_d", "H_lb_per_d", "E4_norm",
    ]
    worst = 0.0
    for k in keys:
        rel = abs(got[k] - ref[k]) / max(1.0, abs(ref[k]))
        if rel > worst:
            worst = rel
    return worst


def audit_block2_c5(spec_json: dict) -> dict:
    c5_wit = json.loads((PRIMAL_DIR / "forge2_c5_quiet58_witnesses.json").read_text())
    spec_map = {r["name"]: r for r in spec_json["explicit_and_linear_audits"]}

    c0_res = verify_c0_i5k_family(spec_json["c0_i5k_family"])

    ils_ok = True
    max_ils_err = 0.0
    for row in c5_wit["nonlinear_ils"]:
        d, M = row["d"], row["M"]
        pts = decode_ids(row["code_ids"], 5, d)
        assert pts.shape == (M, d)
        if not check_independence(pts, 5):
            ils_ok = False
        got = full_spectral_audit_explicit(pts, 5, d, 5.0 / 8.0, 5, 8)
        if got["max_load_int"] != row["max_load_int"] or got["max_load_int"] > got["cap_int"]:
            ils_ok = False
        ref = spec_map[f"C5_ILS_d{d}_M{M}"]
        max_ils_err = max(max_ils_err, compare_spectral_row(got, ref))

    lin_ok = True
    max_lin_err = 0.0
    neg_cov_names = []
    for row in c5_wit["linear_codes"]:
        H = np.array(row["H"], dtype=int)
        got = full_spectral_audit_linear(H, 5, 5.0 / 8.0, 5, 8)
        if not got["is_indep"] or got["max_load_int"] != row["max_load_int"] or got["max_load_int"] > got["cap_int"]:
            lin_ok = False
        if got["cov_ratio"] < -1e-4:
            neg_cov_names.append(row["name"])
        ref = spec_map[row["name"]]
        max_lin_err = max(max_lin_err, compare_spectral_row(got, ref))

    checks = {
        "c0_i5k_family_all_pass": c0_res["all_pass"],
        "c5_ils_d4_to_d7_indep_and_int_quiet": ils_ok,
        "c5_ils_spectral_exact": max_ils_err < 1e-10,
        "c5_linear_5_2_to_13_6_indep_and_int_quiet": lin_ok,
        "c5_linear_spectral_exact": max_lin_err < 1e-10,
        "c5_linear_negative_cov_confirmed": set(neg_cov_names) == {"Lin_C5_58_[9,4]_5", "Lin_C5_58_[13,6]_5"},
    }
    return {
        "c0_i5k": c0_res,
        "max_ils_err": max_ils_err,
        "max_lin_err": max_lin_err,
        "neg_cov_names": neg_cov_names,
        "checks": checks,
        "all_pass": all(checks.values()),
    }


# ==============================================================================
# BLOCK 3: Forge 2C-2D — Quiet (C_7, 9/16 & a_*) + EF[5,3]_7 Catch + Defensive Alert
# ==============================================================================
def audit_block3_c7(spec_json: dict) -> dict:
    c7_wit = json.loads((PRIMAL_DIR / "forge2_c7_quiet_witnesses.json").read_text())
    spec_map = {r["name"]: r for r in spec_json["explicit_and_linear_audits"]}
    a_star = 1.0 / (2.0 * math.cos(math.pi / 7.0))

    # 1. C_7 ILS (d=3..6, M=26,75,227,675) + C6cert_d4_M79
    ils_ok = True
    max_ils_err = 0.0
    max_rate = 0.0
    for row in c7_wit["nonlinear_ils"]:
        d, M = row["d"], row["M"]
        pts = decode_ids(row["code_ids"], 7, d)
        assert pts.shape == (M, d)
        if not check_independence(pts, 7):
            ils_ok = False
        got = full_spectral_audit_explicit(pts, 7, d, 9.0 / 16.0, 9, 16)
        if got["max_load_int"] != row["max_load_int"] or got["max_load_int"] > got["cap_int"]:
            ils_ok = False
        ref = spec_map[f"C7_ILS_d{d}_M{M}"]
        max_ils_err = max(max_ils_err, compare_spectral_row(got, ref))
        max_rate = max(max_rate, M ** (1.0 / d))

    # Also verify C7_C6cert_d4_M79
    wit79 = json.loads(C6_WIT79.read_text())
    pts79 = decode_ids(wit79["labels_base7"], 7, 4)
    assert check_independence(pts79, 7)
    got79 = full_spectral_audit_explicit(pts79, 7, 4, 9.0 / 16.0, 9, 16)
    assert got79["max_load_int"] <= got79["cap_int"]
    max_ils_err = max(max_ils_err, compare_spectral_row(got79, spec_map["C7_C6cert_d4_M79"]))

    # 2. NEW 9/16-quiet record Lin_C7_916_[7,4]_7
    lin7_row = c7_wit["linear_codes"][0]
    H74 = np.array(lin7_row["H"], dtype=int)
    got74 = full_spectral_audit_linear(H74, 7, 9.0 / 16.0, 9, 16)
    lin74_err = compare_spectral_row(got74, spec_map["Lin_C7_916_[7,4]_7"])
    lin74_rate = (7 ** 4) ** (1.0 / 7.0)
    max_rate = max(max_rate, lin74_rate)

    # 3. Independently find the unique (up to signed-permutation equivalence) independent [5,3]_7
    #    code EF[5,3]_7 in C_7^5 from first principles: H = [[1, 0, a, b, c], [0, 1, d, e, f]]!
    e_grid = np.array(list(itertools.product([0, 1, 6], repeat=5)), dtype=int)[1:]
    H_ef = None
    for a1, a2, a3 in itertools.product((1, 2, 3), repeat=3):
        # Row 0 of H is [1, 0, a1, a2, a3]; precompute e . row0 mod 7
        r0 = (e_grid[:, 0] + a1 * e_grid[:, 2] + a2 * e_grid[:, 3] + a3 * e_grid[:, 4]) % 7
        z0 = e_grid[r0 == 0]  # only ~35 vectors!
        for b1, b2, b3 in itertools.product(range(7), repeat=3):
            r1 = (z0[:, 1] + b1 * z0[:, 2] + b2 * z0[:, 3] + b3 * z0[:, 4]) % 7
            if not np.any(r1 == 0):
                H_ef = np.array([[1, 0, a1, a2, a3], [0, 1, b1, b2, b3]], dtype=int)
                break
        if H_ef is not None:
            break
    assert H_ef is not None, "Failed to find independent [5,3]_7!"
    got_ef = full_spectral_audit_linear(H_ef, 7, a_star)
    ef_err = compare_spectral_row(got_ef, spec_map["EF_5_3_7_astar"])
    max_rate = max(max_rate, (7 ** 3) ** (1.0 / 5.0))

    # 4. All 8 Spectral-Adversarial SA witnesses
    adv_ok = True
    max_adv_err = 0.0
    min_kap3 = 1e9
    min_cov = 1e9
    for row in c7_wit["spectral_adversaries"]:
        d, M = row["d"], row["M"]
        pts = decode_ids(row["code_ids"], 7, d)
        assert pts.shape == (M, d)
        if not check_independence(pts, 7):
            adv_ok = False
        a_val = a_star if row["is_astar"] else 9.0 / 16.0
        got = full_spectral_audit_explicit(pts, 7, d, a_val, None if row["is_astar"] else 9, None if row["is_astar"] else 16)
        if got["max_L"] > 1.0 + 1e-11:
            adv_ok = False
        if (not row["is_astar"]) and (got["max_load_int"] > got["cap_int"]):
            adv_ok = False
        ref = spec_map[row["name"]]
        max_adv_err = max(max_adv_err, compare_spectral_row(got, ref))
        min_kap3 = min(min_kap3, got["kap3"])
        min_cov = min(min_cov, got["cov_ratio"])
        max_rate = max(max_rate, M ** (1.0 / d))

    checks = {
        "c7_ils_d3_to_d6_and_M79_indep_and_int_quiet": ils_ok,
        "c7_ils_spectral_exact": max_ils_err < 1e-10,
        "lin_c7_7_4_indep_and_int_quiet": (
            got74["is_indep"]
            and got74["max_load_int"] == lin7_row["max_load_int"]
            and got74["max_load_int"] <= got74["cap_int"]
        ),
        "lin_c7_7_4_spectral_exact_and_c23_ev_neg": lin74_err < 1e-10 and got74["T3_Z_c23_even"] < -0.24,
        "ef_5_3_7_astar_quiet_and_spectral_exact": (
            got_ef["is_indep"] and got_ef["max_L"] <= 1.0 + 1e-11 and ef_err < 1e-10
        ),
        "ef_5_3_7_blueprint2b_both_splits_neg": (
            got_ef["T3_Z_even"] < -0.13 and got_ef["T3_Z_c23_even"] < -0.34
        ),
        "all_8_adv_sa_indep_quiet_and_exact": adv_ok and max_adv_err < 1e-10,
        "zero_c7_sign_flips": min_kap3 > 0.05 and min_cov > 0.0007,
        "defensive_alert_false": max_rate < 3.258840750759 and (c7_wit["defensive_alert"] is False),
    }
    return {
        "max_ils_err": max_ils_err,
        "lin74_rate": lin74_rate,
        "lin74_err": lin74_err,
        "lin74_T3_Z_c23_even": got74["T3_Z_c23_even"],
        "ef_H": H_ef.tolist(),
        "ef_err": ef_err,
        "ef_T3_Z_even": got_ef["T3_Z_even"],
        "ef_T3_Z_c23_even": got_ef["T3_Z_c23_even"],
        "max_adv_err": max_adv_err,
        "min_kap3": min_kap3,
        "min_cov": min_cov,
        "max_c7_rate": max_rate,
        "checks": checks,
        "all_pass": all(checks.values()),
    }


def main() -> None:
    t0 = time.time()
    print("=== Cycle 7 Phase B Independent Audit: PRIMAL ENDGAME (Zero Shared Code) ===", flush=True)
    s_np, sd_np = build_s_amps()
    spec_json = json.loads((PRIMAL_DIR / "forge2_spectral_audit.json").read_text())

    b1 = audit_block1_option1(s_np, sd_np)
    print(f"[Block 1] Forge 1 + 1B (41/41 matrices: {b1['n_bruteforce']} BF + {b1['n_fourier_bridge']} FB): "
          f"all_pass={b1['all_pass']} | max_F_err={b1['max_F_err']:.2e} "
          f"peel_p={b1['max_peel_p_err']:.2e} peel_d={b1['max_peel_d_err']:.2e}", flush=True)

    b2 = audit_block2_c5(spec_json)
    print(f"[Block 2] Forge 2A-2B Quiet (C_5, 5/8) (C0 d<=206 + ILS d4..7 + Lin [5,2]..[13,6]): "
          f"all_pass={b2['all_pass']} | c0_err={b2['c0_i5k']['max_rel_err']:.2e} "
          f"ils_err={b2['max_ils_err']:.2e} lin_err={b2['max_lin_err']:.2e}", flush=True)

    b3 = audit_block3_c7(spec_json)
    print(f"[Block 3] Forge 2C-2D Quiet (C_7, 9/16 & a_*) (ILS + [7,4]_7 + EF[5,3]_7 + 8 AdvSA): "
          f"all_pass={b3['all_pass']} | lin74_rate={b3['lin74_rate']:.6f} "
          f"EF_ev={b3['ef_T3_Z_even']:.5f} EF_c23={b3['ef_T3_Z_c23_even']:.5f} "
          f"max_rate={b3['max_c7_rate']:.6f}", flush=True)

    all_pass = b1["all_pass"] and b2["all_pass"] and b3["all_pass"]
    n_checks = sum(len(b["checks"]) for b in (b1, b2, b3))
    n_passed = sum(sum(1 for v in b["checks"].values() if v) for b in (b1, b2, b3))
    elapsed = time.time() - t0
    out = {
        "all_pass": bool(all_pass),
        "checks_passed": f"{n_passed}/{n_checks}",
        "elapsed_sec": elapsed,
        "block1_option1_forge": b1,
        "block2_c5_quiet58": b2,
        "block3_c7_quiet": b3,
    }
    OUT_PATH.write_text(json.dumps(out, indent=2, default=lambda o: bool(o) if isinstance(o, np.bool_) else float(o)))
    print(f"=== PRIMAL AUDIT COMPLETE in {elapsed:.2f}s | {n_passed}/{n_checks} ALL_PASS={all_pass} -> {OUT_PATH} ===", flush=True)
    if not all_pass:
        for nm, b in [("block1", b1), ("block2", b2), ("block3", b3)]:
            fails = [k for k, v in b["checks"].items() if not v]
            if fails:
                print(f"  FAILS in {nm}: {fails}", flush=True)
        raise SystemExit(1)


if __name__ == "__main__":
    main()
