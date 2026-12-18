r"""Stage 41 Phase 1 — Move 4 WP 4.3: Actual 3-Block [I_r | M | B_3] U-Sensitive Fusion
on S41-11 (M_Opus), Stage 40 Killers, and WP 4.1's Certified r = 6 Extremizers.

Evaluates ALL FOUR re-awakened U-sensitive 3-block tools from 00_HISTORY_CHECK_STAGE41.md §4.3
directly on actual 3-block linear codes [I_r | M | B_3]:
  1. Tool 1 — Stage 31/32 A2-Blade (k >= 1) exact 3-AP hole recursion Z_k, zero-LP
     Optimistic Sinkhorn Equalizer (Prop R32-3) certified LP_tile(M; U_k) * vbar^k,
     and exact certified FFT-ADMM vartheta'(G(M; U_k)) * vbar^k.
  2. Tool 2 — Stage 32 Prop R32-6 covered-subspace bound vbar^{m_3-k} <= 7(1 + |Z_k cap xi^perp|)
     and Thm S32-1A.6 antipodal hyperplane Fourier bias.
  3. Tool 3 — Stage 31 Thm S31-2A.1 3-block Edmonds basis re-pairing (swapping columns of
     [I_r | M | B_3] to form alternative edge-free M' representing the EXACT SAME linear code!)
     and measuring exact |Z(M')| and certified vartheta'(G(M')) drop across the re-pairing orbit!
  4. Tool 4 — Stage 32 Thm S32-1A.1 exact GF(7) Quotient Nullstellensatz D_min(Z_k) (certifying
     m_3 <= k + D_min(Z_k)/2 with ZERO LP!) & Stage 26 Cycle 13 signed 3-block parity sum
     sum_{v in V} psi_2(v) vs unsigned sum |psi_2(v)| and exact 11.76% Delta_2 island mass.

Hygiene: CUDA_VISIBLE_DEVICES="", OMP/OPENBLAS/MKL_NUM_THREADS=5, python -B -W error.
"""

from __future__ import annotations

import json
import math
import time
from itertools import combinations, combinations_with_replacement, product
from pathlib import Path

import numpy as np
from scipy.fft import fftn, ifftn

Q = 7
U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VBAR7 = 7.0 / TH7
F0 = 7.0 / (VBAR7 * VBAR7)
RHO_STAR = math.log(F0) / math.log(VBAR7)
R_W_CRIT = 1.0 - math.log(TH7) / math.log(7.0)

A2_LOV = -1.0 / (2.0 * math.cos(4.0 * math.pi / 7.0))
PSI2 = np.array([1.0 + 2.0 * A2_LOV * math.cos(2.0 * math.pi * k / 7.0) for k in range(7)], dtype=float)
PSI2 /= PSI2[0]
R1_PSI = -math.log(abs(PSI2[3])) / math.log(7.0)
R2_PSI = -math.log(abs(PSI2[1])) / math.log(7.0)
S5_MASK = np.array([True, True, False, True, True, False, True], dtype=bool)

H7_1D = np.array([1.0, U1, 0.0, 0.0, 0.0, 0.0, U1], dtype=float)
MU_LOV_1D = H7_1D / VBAR7

WP41_IN = Path(
    "/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/"
    "phase1_moves/scripts/m4_wp41_fmax6_census_out.json"
)
OUT_PATH = Path(
    "/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/"
    "phase1_moves/scripts/m4_wp43_3block_fusion_out.json"
)

M_H5 = np.array([[1, 1], [2, 4]], dtype=int)
M_OPUS_M0 = np.array([[2, 0, 0, 0], [5, 3, 0, 0], [0, 0, 2, 5], [0, 0, 2, 3]], dtype=int)
M_OPUS = (M_OPUS_M0 + np.outer([4, 3, 1, 3], [5, 2, 3, 4])) % Q
M_KILLER_U2466 = (
    np.block([[M_H5, np.zeros((2, 2), int)], [np.zeros((2, 2), int), M_H5]])
    + np.outer([2, 4, 6, 6], [1, 3, 1, 3])
) % Q


def pows_vec(r: int) -> np.ndarray:
    return np.array([Q ** (r - 1 - j) for j in range(r)], dtype=int)


def is_edge_free(M: np.ndarray) -> bool:
    r = M.shape[0]
    T = np.array(list(product((-1, 0, 1), repeat=r)), dtype=int)
    T_nz = np.delete(T, (3**r) // 2, axis=0)
    Mb = (T_nz @ M.T) % Q
    dist = np.minimum(Mb, Q - Mb)
    return bool(np.all(np.max(dist, axis=1) >= 2))


def inv_mod7(A: np.ndarray) -> np.ndarray | None:
    """Exact Gauss-Jordan inverse over F_7 (returns None if singular)."""
    n = A.shape[0]
    M = np.hstack([A.copy() % Q, np.eye(n, dtype=int)])
    for col in range(n):
        piv = -1
        for row in range(col, n):
            if M[row, col] % Q != 0:
                piv = row
                break
        if piv == -1:
            return None
        if piv != col:
            M[[col, piv]] = M[[piv, col]]
        inv = pow(int(M[col, col]), -1, Q)
        M[col] = (M[col] * inv) % Q
        for row in range(n):
            if row != col and M[row, col] != 0:
                M[row] = (M[row] - int(M[row, col]) * M[col]) % Q
    return M[:, n:]


def build_soft_tile_f0(M: np.ndarray, U_cols: list[list[int]]) -> tuple[np.ndarray, np.ndarray]:
    """Build exact peeled soft-tile probability distribution f_{0, U_k} on F_7^r
    and exact boolean covered mask S_k = supp(f_{0, U_k}) via exact r-D FFT convolution."""
    r = M.shape[0]
    shape = (Q,) * r
    pows = pows_vec(r)
    T = np.array(list(product((-1, 0, 1), repeat=r)), dtype=int)
    wts = np.prod(MU_LOV_1D[T % Q], axis=1)

    a_dist = np.zeros(Q**r, dtype=float)
    np.add.at(a_dist, (T % Q) @ pows, wts)
    b_dist = np.zeros(Q**r, dtype=float)
    np.add.at(b_dist, ((T @ M.T) % Q) @ pows, wts)

    prod_hat = fftn(a_dist.reshape(shape), workers=5) * fftn(b_dist.reshape(shape), workers=5)
    for u in U_cols:
        u_arr = np.array(u, dtype=int) % Q
        u_dist = np.zeros(Q**r, dtype=float)
        u_dist[0] += MU_LOV_1D[0]
        u_dist[int(u_arr @ pows)] += MU_LOV_1D[1]
        u_dist[int(((-u_arr) % Q) @ pows)] += MU_LOV_1D[1]
        prod_hat = prod_hat * fftn(u_dist.reshape(shape), workers=5)

    f0 = np.maximum(0.0, ifftn(prod_hat, workers=5).real).ravel()
    # Exact integer boolean mask S_k via recursive 3-AP expansion (zero FP threshold error!)
    MT = (T @ M.T) % Q
    S_mask = np.zeros(Q**r, dtype=bool)
    for i in range(T.shape[0]):
        S_mask[((T + MT[i][None, :]) % Q) @ pows] = True
    for u in U_cols:
        u_arr = np.array(u, dtype=int) % Q
        S_grid = S_mask.reshape(shape)
        # S_k = S_{k-1} U (S_{k-1} + u) U (S_{k-1} - u)
        S_plus = np.roll(S_grid, shift=tuple(int(x) for x in u_arr), axis=tuple(range(r)))
        S_minus = np.roll(S_grid, shift=tuple(int(-x) for x in u_arr), axis=tuple(range(r)))
        S_mask = (S_grid | S_plus | S_minus).ravel()
    # Verify f0[0] == vbar^{-(2r+k)}
    k = len(U_cols)
    expected_f0_0 = VBAR7 ** (-(2 * r + k))
    assert abs(float(f0[0]) - expected_f0_0) < 1e-12, f"f0[0]={f0[0]} != {expected_f0_0} (code not edge-free!)"
    return f0, S_mask


def optimistic_sinkhorn_lp_tile(f0: np.ndarray, S_mask: np.ndarray, r: int, k: int, iters: int = 120) -> dict:
    """Zero-LP certified Optimistic Multiplicative Sinkhorn Equalizer (Stage 32 Prop R32-3)
    upper-bounding LP_tile(M; U_k) = max{sum g : g(0)=1, g>=0 on {0}UZ_k, (T*g)(x) <= 1}.

    Exact zero-solver dual certificate for ANY probability vector p in Delta(F_7^r):
      For any feasible g (g>=0 on {0}UZ_k, g(0)=1, (T*g)(x) <= 1 for all x):
        1 >= sum_x p(x) (T*g)(x) = (T*p)(0) + sum_{z in Z_k} g(z) (T*p)(z)
          >= (T*p)(0) + (min_{z in Z_k} (T*p)(z)) * (sum(g) - 1)
      Wait: T(x) = f0(x) / f0(0) = vol(T) * f0(x) where vol(T) = vbar^{2r+k}!
      So if m_p := min_{z in Z_k} (T*p)(z) > 0:
        sum(g) <= 1 + (1 - (T*p)(0)) / m_p <= 1 + 1 / m_p  [EXACT 1-LINE DUAL CERTIFICATE!]
    """
    shape = (Q,) * r
    N = Q**r
    Z_mask = ~S_mask
    n_holes = int(Z_mask.sum())
    cap_dk = (F0**r) / (VBAR7**k)
    if n_holes == 0:
        return {
            "n_holes": 0,
            "lp_tile_cert_ub": 1.0,
            "lifted_lp_tile_ub": VBAR7**k,
            "lifted_ratio_to_F0r": (VBAR7**k) / (F0**r),
            "log_void_per_r": -math.log((VBAR7**k) / (F0**r)) / r,
        }

    vol_T = VBAR7 ** (2 * r + k)
    T_hat = fftn((f0 * vol_T).reshape(shape), workers=5)  # T is even, so T_hat is real!

    # Optimistic mirror descent / Sinkhorn on p in Delta(F_7^r) maximizing min_{z in Z_k} (T*p)(z)
    # and q in Delta(Z_k) minimizing max_x (T*q)(x)!
    p = np.full(N, 1.0 / N, dtype=float)
    q_dist = np.zeros(N, dtype=float)
    q_dist[Z_mask] = 1.0 / n_holes
    p_avg = np.zeros(N, dtype=float)
    q_avg = np.zeros(N, dtype=float)

    best_ub = float(1 + n_holes)
    best_lb_hom = 1.0
    prev_Tp = np.zeros(N, dtype=float)
    prev_Tq = np.zeros(N, dtype=float)

    eta = 0.8
    for it in range(1, iters + 1):
        Tp = ifftn(T_hat * fftn(p.reshape(shape), workers=5), workers=5).real.ravel()
        Tq = ifftn(T_hat * fftn(q_dist.reshape(shape), workers=5), workers=5).real.ravel()

        # Check certified UB from current p (and running average p_avg)
        m_p = float(np.min(Tp[Z_mask]))
        if m_p > 1e-15:
            ub_cur = 1.0 + max(0.0, 1.0 - float(Tp[0])) / m_p
            if ub_cur < best_ub:
                best_ub = ub_cur
        max_Tq = float(np.max(Tq))
        if max_Tq > 1e-15:
            lb_hom = 1.0 / max_Tq
            if lb_hom > best_lb_hom:
                best_lb_hom = lb_hom

        # Optimistic multiplicative weights update
        g_p = 2.0 * Tq - prev_Tq if it > 1 else Tq
        g_q = 2.0 * Tp - prev_Tp if it > 1 else Tp
        prev_Tq = Tq
        prev_Tp = Tp

        # p maximizes <p, Tq> -> multiply by exp(+eta * g_p / max)
        s_p = float(np.max(np.abs(g_p))) + 1e-15
        log_p = eta * (g_p / s_p)
        log_p -= float(np.max(log_p))
        p *= np.exp(log_p)
        p /= float(np.sum(p))

        # q minimizes <q, Tp> on Z_k -> multiply by exp(-eta * g_q / max)
        s_q = float(np.max(np.abs(g_q[Z_mask]))) + 1e-15
        log_q = -eta * (g_q[Z_mask] / s_q)
        log_q -= float(np.max(log_q))
        q_sub = q_dist[Z_mask] * np.exp(log_q)
        q_sub /= float(np.sum(q_sub))
        q_dist[Z_mask] = q_sub

        if it > iters // 4:
            p_avg += p
            q_avg += q_dist

    # Final certified evaluation on averaged dual p_avg
    p_avg /= float(np.sum(p_avg))
    Tp_avg = ifftn(T_hat * fftn(p_avg.reshape(shape), workers=5), workers=5).real.ravel()
    m_avg = float(np.min(Tp_avg[Z_mask]))
    if m_avg > 1e-15:
        ub_avg = 1.0 + max(0.0, 1.0 - float(Tp_avg[0])) / m_avg
        best_ub = min(best_ub, ub_avg)

    lifted_ub = (VBAR7**k) * best_ub
    ratio = lifted_ub / (F0**r)
    return {
        "n_holes": n_holes,
        "cap_dk": cap_dk,
        "lp_tile_hom_lb": best_lb_hom,
        "lp_tile_cert_ub": best_ub,
        "lifted_lp_tile_ub": lifted_ub,
        "lifted_ratio_to_F0r": ratio,
        "log_void_per_r": -math.log(ratio) / r if ratio > 0 else 0.0,
    }


def fft_admm_vartheta_prime_any(r: int, S_mask: np.ndarray, max_iter: int = 1200) -> dict:
    """Certified r-D FFT ADMM [lb, ub] for vartheta'(Cay(F_7^r, S \\ {0}))."""
    shape = (Q,) * r
    N = Q**r
    Z_grid = ~S_mask.reshape(shape)
    if not np.any(Z_grid):
        return {"lb": 1.0, "ub": 1.0, "gap": 0.0}
    rev_sl = (slice(None, None, -1),) * r
    axes = tuple(range(r))
    shifts = (1,) * r
    zero_idx = (0,) * r

    def sym_even(arr):
        return 0.5 * (arr + np.roll(arr[rev_sl], shift=shifts, axis=axes))

    g = np.zeros(shape, dtype=float)
    g[zero_idx] = 1.0
    z = g.copy()
    u = np.zeros(shape, dtype=float)
    rho = 30.0
    best_lb, best_ub = 1.0, float(N)
    for it in range(1, max_iter + 1):
        g_new = np.where(Z_grid, np.maximum(0.0, z - u + 1.0 / rho), 0.0)
        g_new[zero_idx] = 1.0
        z_new = ifftn(np.maximum(0.0, fftn(g_new + u, workers=5).real), workers=5).real
        r_mat = g_new - z_new
        s_mat = rho * (z_new - z)
        u = u + r_mat
        g, z = g_new, z_new
        if it % 30 == 0 or it == max_iter:
            g_sym = np.where(Z_grid, np.maximum(0.0, sym_even(g)), 0.0)
            g_sym[zero_idx] = 1.0
            delta = max(0.0, -float(np.min(fftn(g_sym, workers=5).real)))
            best_lb = max(best_lb, 1.0 + (float(np.sum(g_sym)) - 1.0) / (1.0 + delta))
            u_hat = fftn(sym_even(u), workers=5).real
            W_hat = np.maximum(0.0, -rho * u_hat) / float(N)
            W_hat[zero_idx] = 1.0
            W = ifftn(W_hat, workers=5).real
            eps = max(0.0, float(np.max(W[Z_grid])))
            if N * eps < 1.0 - 1e-12:
                best_ub = min(best_ub, (N * float(W[zero_idx]) - N * eps) / (1.0 - N * eps))
            if best_ub - best_lb < 1e-4 * best_ub:
                break
            rn, sn = float(np.linalg.norm(r_mat)), float(np.linalg.norm(s_mat))
            if rn > 10.0 * sn:
                rho *= 2.0
                u *= 0.5
            elif sn > 10.0 * rn:
                rho *= 0.5
                u *= 2.0
    return {"lb": best_lb, "ub": best_ub, "gap": best_ub - best_lb}


def prop_r32_6_and_antipodal_bias(Z_mask: np.ndarray, r: int, k: int) -> dict:
    """Tool 2: Exact Fourier bias of 1_{Z_k} (Thm S32-1A.6) and best hyperplane Prop R32-6 bound."""
    shape = (Q,) * r
    n_holes = int(Z_mask.sum())
    if n_holes == 0:
        lifted_r32_6 = 7.0 * (VBAR7**k)
        return {
            "n_holes": 0,
            "xi_star": [0] * r,
            "antipodal_bias": 0.0,
            "frac_perp_xi_star": 0.0,
            "frac_pm3_xi_star": 0.0,
            "min_hyp_holes": 0,
            "min_hyp_xi": [0] * r,
            "lifted_R32_6_ub": lifted_r32_6,
            "lifted_R32_6_ratio_F0r": lifted_r32_6 / (F0**r),
        }

    Z_grid = Z_mask.astype(float).reshape(shape)
    Z_hat = fftn(Z_grid, workers=5).real
    Z_hat[(0,) * r] = 0.0
    # Most negative Fourier mode (antipodal shell concentration!)
    flat_min = int(np.argmin(Z_hat))
    xi_star = np.unravel_index(flat_min, shape)
    min_hat = float(Z_hat[xi_star])
    bias = min_hat / float(n_holes)

    # Decode Z points
    Z_idx = np.where(Z_mask)[0]
    Z_pts = np.empty((n_holes, r), dtype=int)
    rem = Z_idx.copy()
    for j in range(r - 1, -1, -1):
        Z_pts[:, j] = rem % Q
        rem //= Q

    # Check exact antipodal distribution along xi_star
    dots_star = (Z_pts @ np.array(xi_star, dtype=int)) % Q
    frac_perp_star = float(np.mean(dots_star == 0))
    frac_pm3_star = float(np.mean((dots_star == 3) | (dots_star == 4)))

    # Search for minimum |Z_k cap xi^perp| over:
    # - ALL projective hyperplanes at r = 4 (400 hyperplanes),
    # - Top 200 most-negative/positive Fourier modes + coordinate/sum hyperplanes at r = 6!
    min_cnt = n_holes
    best_xi = list(xi_star)
    if r == 4:
        for vec in product(range(Q), repeat=4):
            if vec == (0, 0, 0, 0):
                continue
            fnz = next(x for x in vec if x != 0)
            if fnz != 1:
                continue
            cnt = int(np.sum((Z_pts @ np.array(vec, dtype=int)) % Q == 0))
            if cnt < min_cnt:
                min_cnt = cnt
                best_xi = list(vec)
    else:
        # Top 250 smallest (most negative) Fourier modes
        order = np.argsort(Z_hat.ravel())[:250]
        for idx_f in order:
            if idx_f == 0:
                continue
            vec = np.unravel_index(int(idx_f), shape)
            cnt = int(np.sum((Z_pts @ np.array(vec, dtype=int)) % Q == 0))
            if cnt < min_cnt:
                min_cnt = cnt
                best_xi = [int(x) for x in vec]

    lifted_r32_6 = (VBAR7**k) * 7.0 * (1.0 + min_cnt)
    return {
        "n_holes": n_holes,
        "xi_star": [int(x) for x in xi_star],
        "antipodal_bias": bias,
        "frac_perp_xi_star": frac_perp_star,
        "frac_pm3_xi_star": frac_pm3_star,
        "min_hyp_holes": min_cnt,
        "min_hyp_xi": best_xi,
        "lifted_R32_6_ub": lifted_r32_6,
        "lifted_R32_6_ratio_F0r": lifted_r32_6 / (F0**r),
    }


def gf7_row_rank_and_solvable(A: np.ndarray, b: np.ndarray) -> bool:
    """Exact GF(7) linear system solvability test: exists w in F_7^m with A w = b (mod 7)?"""
    n_rows, n_cols = A.shape
    M = np.hstack([A % Q, b.reshape(-1, 1) % Q]).astype(np.int16)
    row = 0
    for col in range(n_cols):
        if row >= n_rows:
            break
        piv = -1
        for r_i in range(row, n_rows):
            if M[r_i, col] != 0:
                piv = r_i
                break
        if piv == -1:
            continue
        if piv != row:
            M[[row, piv]] = M[[piv, row]]
        inv = pow(int(M[row, col]), -1, Q)
        M[row, col:] = (M[row, col:] * inv) % Q
        # Vectorized elimination of rows below
        factors = M[row + 1 :, col]
        nz = np.where(factors != 0)[0] + (row + 1)
        if len(nz) > 0:
            M[nz, col:] = (M[nz, col:] - np.outer(M[nz, col], M[row, col:])) % Q
        row += 1
    # Solvable iff no zero row has nonzero RHS
    return bool(np.all(M[row:, -1] == 0))


def exact_dmin_nullstellensatz(Z_mask: np.ndarray, r: int, max_D: int = 4) -> dict:
    """Tool 4A: Stage 32 Thm S32-1A.1 exact GF(7) Quotient Nullstellensatz D_min(Z_k).
    Tests D = 0, 2, 4 (max_D=4 gives exact m_3 - k <= 0, 1, 2 or >= 3). Also counts full 7-pt lines."""
    Z_idx = np.where(Z_mask)[0]
    n_holes = len(Z_idx)
    if n_holes == 0:
        return {"n_holes": 0, "n_lines": 0, "D_min": 0, "m3_minus_k_ub": 0}

    pows = pows_vec(r)
    coords = np.empty((n_holes, r), dtype=int)
    rem = Z_idx.copy()
    for j in range(r - 1, -1, -1):
        coords[:, j] = rem % Q
        rem //= Q

    # Antipodal representatives Z_pos
    Z_pos = []
    for pt in coords:
        for c in pt:
            if c != 0:
                if c <= 3:
                    Z_pos.append(pt)
                break
    Z_pos = np.array(Z_pos, dtype=int)
    n_pos = len(Z_pos)

    # Count full 7-point lines {v, 2v, 3v, 4v, 5v, 6v} subset Z_k (Thm S32-1A.2(2): 1 line => D_min >= 6!)
    lines = 0
    for pt in Z_pos:
        if Z_mask[int(((2 * pt) % Q) @ pows)] and Z_mask[int(((3 * pt) % Q) @ pows)]:
            lines += 1
    n_lines = lines // 3  # each line has 3 antipodal pairs in Z_pos
    if n_lines > 0:
        return {"n_holes": n_holes, "n_lines": n_lines, "D_min_ge": 6, "m3_minus_k_ub": ">=3 (line obstruction)"}

    # Test D = 2 (even degree-2 monomials: r*(r+1)/2 cols)
    monoms_2 = list(combinations_with_replacement(range(r), 2))
    E2 = np.empty((n_pos, len(monoms_2)), dtype=np.int16)
    for c_i, (i1, i2) in enumerate(monoms_2):
        E2[:, c_i] = (Z_pos[:, i1] * Z_pos[:, i2]) % Q
    ones = np.ones(n_pos, dtype=np.int16)
    if gf7_row_rank_and_solvable(E2, ones):
        return {"n_holes": n_holes, "n_lines": 0, "D_min": 2, "m3_minus_k_ub": 1}

    if max_D >= 4 and n_pos <= 600:
        monoms_4 = list(combinations_with_replacement(range(r), 4))
        E4 = np.empty((n_pos, len(monoms_2) + len(monoms_4)), dtype=np.int16)
        E4[:, : len(monoms_2)] = E2
        for c_i, tup in enumerate(monoms_4):
            val = np.ones(n_pos, dtype=np.int16)
            for idx_j in tup:
                val = (val * Z_pos[:, idx_j]) % Q
            E4[:, len(monoms_2) + c_i] = val
        if gf7_row_rank_and_solvable(E4, ones):
            return {"n_holes": n_holes, "n_lines": 0, "D_min": 4, "m3_minus_k_ub": 2}
        return {"n_holes": n_holes, "n_lines": 0, "D_min_ge": 6, "m3_minus_k_ub": ">=3"}

    return {"n_holes": n_holes, "n_lines": 0, "D_min_ge": 4, "m3_minus_k_ub": ">=2 (n_pos too large for D=4)"}


def edmonds_3block_repairing(M: np.ndarray, B3_cols: list[list[int]], max_swaps: int = 30) -> dict:
    """Tool 3: Stage 31 Thm S31-2A.1 3-block Edmonds basis re-pairing on H = [I_r | M | B_3].
    Swaps 1 or 2 columns of B_3 into the M-block (or exchanges columns across the 3 blocks),
    keeps the EXACT SAME linear code ker(H), and measures min |Z(M')| & certified vartheta'(G(M'))!"""
    r = M.shape[0]
    m3 = len(B3_cols)
    if m3 == 0:
        return {"n_tested": 0, "min_holes_Mprime": None}
    B3 = np.array(B3_cols, dtype=int).T  # r x m3
    H = np.hstack([np.eye(r, dtype=int), M % Q, B3 % Q])  # r x (2r + m3)
    n_tot = H.shape[1]

    # Collect distinct re-paired edge-free M' matrices by choosing (I_set, M_set) disjoint r-subsets of [n_tot]
    # prioritizing swaps that pull ALL or some B_3 columns into M_set or I_set!
    rng = np.random.default_rng(41043 + r * 100 + m3)
    candidates_Mp = []
    seen = set()

    # Deterministic 1-column swaps: replace 1 col of M with 1 col of B_3 (or 1 col of I with 1 col of B_3)
    trials = []
    for b_idx in range(2 * r, n_tot):
        for m_idx in range(r, 2 * r):
            I_s = list(range(r))
            M_s = [c for c in range(r, 2 * r) if c != m_idx] + [b_idx]
            trials.append((I_s, M_s, f"swap_M{m_idx-r}_B{b_idx-2*r}"))
        for i_idx in range(r):
            I_s = [c for c in range(r) if c != i_idx] + [b_idx]
            M_s = list(range(r, 2 * r))
            trials.append((I_s, M_s, f"swap_I{i_idx}_B{b_idx-2*r}"))
    # Also random 2-column & multi-column B_3 swaps into (I_s, M_s)
    for t_i in range(60):
        perm = rng.permutation(n_tot).tolist()
        # Force at least 1 B_3 column into M_s or I_s
        trials.append((sorted(perm[:r]), sorted(perm[r : 2 * r]), f"rand_basis_{t_i}"))

    pows = pows_vec(r)
    T = np.array(list(product((-1, 0, 1), repeat=r)), dtype=int)
    for I_s, M_s, tag in trials:
        H_I = H[:, I_s]
        inv_I = inv_mod7(H_I)
        if inv_I is None:
            continue
        M_p = (inv_I @ H[:, M_s]) % Q
        if inv_mod7(M_p) is None:
            continue
        key = tuple(M_p.ravel().tolist())
        if key in seen:
            continue
        seen.add(key)
        # Since H is edge-free, EVERY invertible pair (H_I, H_M) automatically gives edge-free M_p!
        assert is_edge_free(M_p)
        MT = (T @ M_p.T) % Q
        S_m = np.zeros(Q**r, dtype=bool)
        for i in range(T.shape[0]):
            S_m[((T + MT[i][None, :]) % Q) @ pows] = True
        nh = int(Q**r - S_m.sum())
        candidates_Mp.append((nh, tag, M_p, S_m))
        if len(candidates_Mp) >= max_swaps:
            break

    candidates_Mp.sort(key=lambda x: x[0])
    # Certify vartheta'(G(M')) on the 3 smallest-hole re-pairings!
    best_certs = []
    for nh, tag, M_p, S_m in candidates_Mp[:3]:
        ad = fft_admm_vartheta_prime_any(r, S_m, max_iter=1500)
        best_certs.append({
            "tag": tag,
            "n_holes": nh,
            "vartheta_prime_lb": ad["lb"],
            "vartheta_prime_ub": ad["ub"],
            "F_ub": ad["ub"] / (F0**r),
            "F_root_ub": (ad["ub"] / (F0**r)) ** (1.0 / r),
        })

    return {
        "n_distinct_repairings_tested": len(candidates_Mp),
        "min_holes_Mprime": candidates_Mp[0][0] if candidates_Mp else None,
        "max_holes_Mprime": candidates_Mp[-1][0] if candidates_Mp else None,
        "best_repairing_certs": best_certs,
    }


def signed_3block_psi2_check(M: np.ndarray, B3_cols: list[list[int]]) -> dict:
    """Tool 4B: Exact Stage 26 Cycle 13 signed 3-block parity sum sum_{v in V} psi_2(v)
    vs unsigned sum |psi_2(v)| and exact 11.76% Delta_2 island mass share."""
    r = M.shape[0]
    pts = np.array(list(product(range(Q), repeat=r)), dtype=int)
    MT_xi = (pts @ M) % Q
    if len(B3_cols) > 0:
        B3 = np.array(B3_cols, dtype=int).T
        B3T_xi = (pts @ B3) % Q
        am = np.all(S5_MASK[pts], axis=1) & np.all(S5_MASK[MT_xi], axis=1) & np.all(S5_MASK[B3T_xi], axis=1)
        V = np.hstack([pts[am], MT_xi[am], B3T_xi[am]])
    else:
        am = np.all(S5_MASK[pts], axis=1) & np.all(S5_MASK[MT_xi], axis=1)
        V = np.hstack([pts[am], MT_xi[am]])

    w_sgn = np.prod(PSI2[V], axis=1)
    w_abs = np.abs(w_sgn)
    w_nz = w_abs.copy()
    w_nz[0] = 0.0
    n_act = len(V)
    sum_sgn = float(w_sgn.sum())
    sum_abs = float(w_abs.sum())
    if float(w_nz.sum()) > 0.0:
        p0 = float(np.sum(w_nz * np.mean(V == 0, axis=1)) / np.sum(w_nz))
        p1 = float(np.sum(w_nz * np.mean((V == 3) | (V == 4), axis=1)) / np.sum(w_nz))
        p2 = float(np.sum(w_nz * np.mean((V == 1) | (V == 6), axis=1)) / np.sum(w_nz))
    else:
        p0, p1, p2 = 1.0, 0.0, 0.0
    h7 = (-p0 * math.log(p0) - p1 * math.log(p1 / 2.0) - p2 * math.log(p2 / 2.0)) / math.log(7.0) if min(p0, p1, p2) > 0 else 0.0
    gap = (R_W_CRIT + h7 - 1.0) - (p1 * R1_PSI + p2 * R2_PSI) if min(p0, p1, p2) > 0 else -1.0
    return {
        "n_blocks_len": 2 * r + len(B3_cols),
        "m3": len(B3_cols),
        "code_rate": 7.0 ** ((r + len(B3_cols)) / float(2 * r + len(B3_cols))),
        "active_dual_codewords": n_act,
        "sum_signed_psi2": sum_sgn,
        "sum_abs_psi2": sum_abs,
        "cancellation_ratio_sgn_over_abs": sum_sgn / sum_abs if sum_abs > 0 else 0.0,
        "mean_type": [p0, p1, p2],
        "in_11_76_island": gap > 0.0,
        "island_gap": gap,
    }


def analyze_3block_instance(label: str, M: np.ndarray, base_thp_ub: float, B3_cols: list[list[int]]) -> dict:
    r = M.shape[0]
    m3 = len(B3_cols)
    print(f"\n--- [WP 4.3] Analyzing {label} (r={r}, m3={m3}, base thp_ub={base_thp_ub:.5f} = {base_thp_ub/F0**r:.5f} F0^{r}) ---", flush=True)

    peel_levels = []
    for k in range(0, min(m3, 2) + 1):
        U_k = B3_cols[:k]
        f0, S_k = build_soft_tile_f0(M, U_k)
        Z_k = ~S_k
        sink = optimistic_sinkhorn_lp_tile(f0, S_k, r, k, iters=120)
        thp_k = fft_admm_vartheta_prime_any(r, S_k, max_iter=1200)
        lifted_thp_ub = (VBAR7**k) * thp_k["ub"]
        r32_6 = prop_r32_6_and_antipodal_bias(Z_k, r, k)
        nullst = exact_dmin_nullstellensatz(Z_k, r, max_D=4)
        lvl = {
            "k": k,
            "U_k": U_k,
            "n_holes_Zk": int(Z_k.sum()),
            "sinkhorn_LP_tile": sink,
            "lifted_vartheta_prime_lb": (VBAR7**k) * thp_k["lb"],
            "lifted_vartheta_prime_ub": lifted_thp_ub,
            "lifted_vartheta_prime_ratio_F0r": lifted_thp_ub / (F0**r),
            "prop_R32_6": r32_6,
            "nullstellensatz_S32_1A1": nullst,
        }
        peel_levels.append(lvl)
        print(
            f"  k={k}: |Z_k|={int(Z_k.sum()):5d}, Sinkhorn_LP_lifted={sink['lifted_ratio_to_F0r']:.4f} F0^{r} "
            f"(void/r={sink['log_void_per_r']:+.4f}), lifted_thp={lifted_thp_ub/F0**r:.4f} F0^{r}, "
            f"R32-6={r32_6['lifted_R32_6_ratio_F0r']:.3f} F0^{r} (bias={r32_6['antipodal_bias']:+.3f}), "
            f"Nullst={nullst}",
            flush=True,
        )

    edmonds = edmonds_3block_repairing(M, B3_cols, max_swaps=40)
    if edmonds["best_repairing_certs"]:
        b0 = edmonds["best_repairing_certs"][0]
        print(
            f"  Edmonds re-pairing ({edmonds['n_distinct_repairings_tested']} distinct M'): "
            f"|Z(M')| range [{edmonds['min_holes_Mprime']}, {edmonds['max_holes_Mprime']}], "
            f"best M' ({b0['tag']}): thp_ub={b0['vartheta_prime_ub']:.5f} ({b0['F_ub']:.5f} F0^{r}, root={b0['F_root_ub']:.5f})",
            flush=True,
        )

    sgn3 = signed_3block_psi2_check(M, B3_cols)
    print(
        f"  Signed 3-block psi2: rate={sgn3['code_rate']:.5f}, |V cap S5|={sgn3['active_dual_codewords']}, "
        f"sgn={sgn3['sum_signed_psi2']:.5f}, abs={sgn3['sum_abs_psi2']:.4f}, "
        f"ratio={sgn3['cancellation_ratio_sgn_over_abs']:.5f}, island={sgn3['in_11_76_island']} (gap={sgn3['island_gap']:+.5f})",
        flush=True,
    )

    return {
        "label": label,
        "r": r,
        "m3": m3,
        "B3_cols": B3_cols,
        "base_vartheta_prime_ub": base_thp_ub,
        "base_F_ub": base_thp_ub / (F0**r),
        "peel_levels": peel_levels,
        "edmonds_repairing": edmonds,
        "signed_3block_psi2": sgn3,
    }


def main() -> None:
    t0 = time.perf_counter()
    assert WP41_IN.exists(), f"Missing WP 4.1 output: {WP41_IN}"
    with WP41_IN.open("r", encoding="utf-8") as f:
        wp41 = json.load(f)

    results = []
    # 1. Opus S41-11 witness (r = 4)
    op = wp41["S41_11_r4_audit"]
    results.append(
        analyze_3block_instance(
            "S41_11_Opus_r4",
            np.array(op["M"], dtype=int),
            float(op["vartheta_prime_exact"]),
            op["m3_and_3block"]["sample_B3_cols"],
        )
    )

    # 2. Stage 40 Killer u=[2,4,6,6], v=[1,3,1,3] (r = 4) — find its exact m3 first
    _, S_k = build_soft_tile_f0(M_KILLER_U2466, [])
    Z_k = ~S_k
    pows4 = pows_vec(4)
    Z_idx = np.where(Z_k)[0]
    killer_B3 = []
    if len(Z_idx) > 0:
        # Pick 1 antipodal hole (since true vartheta' = 2.571 < vbar^2 = 4.452, m_3 <= 1!)
        pt = []
        rem = int(Z_idx[0])
        for j in range(3, -1, -1):
            pt.append(rem % Q)
            rem //= Q
        killer_B3 = [list(reversed(pt))]
    results.append(analyze_3block_instance("S40_killer_1313_u2466_r4", M_KILLER_U2466, 2.57123, killer_B3))

    # 3. WP 4.1D global champion th_219 + WP 4.1B champions (trkB_225, trkC1_212, trkC2_187) + WP 4.1 evo_452 + baseline
    wp41b_path = Path(
        "/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/"
        "phase1_moves/scripts/m4_wp41b_fmax6_ascent_out.json"
    )
    wp41d_path = Path(
        "/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/"
        "phase1_moves/scripts/m4_wp41d_th219_climb_out.json"
    )
    with wp41b_path.open("r", encoding="utf-8") as f:
        wp41b = json.load(f)
    with wp41d_path.open("r", encoding="utf-8") as f:
        wp41d = json.load(f)

    # Helper to find exact m_3 <= 3 sample B_3 cols for any r=6 matrix
    def find_b3_r6(M6: np.ndarray, max_m3: int = 3) -> list[list[int]]:
        _, S_m = build_soft_tile_f0(M6, [])
        Z_m = ~S_m
        pows6 = pows_vec(6)
        Z_idx = np.where(Z_m)[0]
        if len(Z_idx) == 0:
            return []
        coords = np.empty((len(Z_idx), 6), dtype=np.int8)
        rem = Z_idx.copy()
        for j in range(5, -1, -1):
            coords[:, j] = rem % Q
            rem //= Q
        pos = []
        for i in range(len(Z_idx)):
            for j in range(6):
                c = int(coords[i, j])
                if c != 0:
                    if c <= 3:
                        pos.append(coords[i].astype(int))
                    break
        Z_pos = np.array(pos, dtype=int)
        n_pos = len(Z_pos)
        rng_b = np.random.default_rng(777)
        sub = rng_b.choice(n_pos, size=min(600, n_pos), replace=False) if n_pos > 600 else np.arange(n_pos)
        best = [Z_pos[int(sub[0])].tolist()]
        for ai in range(len(sub)):
            ua = Z_pos[int(sub[ai])]
            ri = sub[ai + 1 :]
            if len(ri) == 0:
                continue
            rest = Z_pos[ri]
            ok = Z_m[((rest + ua) % Q) @ pows6] & Z_m[((rest - ua) % Q) @ pows6]
            gb = ri[ok]
            if len(gb) == 0:
                continue
            if len(best) < 2:
                best = [ua.tolist(), Z_pos[int(gb[0])].tolist()]
            if max_m3 >= 3:
                for bi in range(len(gb)):
                    ub = Z_pos[int(gb[bi])]
                    cc = gb[bi + 1 :]
                    if len(cc) == 0:
                        continue
                    rc = Z_pos[cc]
                    okc = (
                        Z_m[((rc + ub) % Q) @ pows6]
                        & Z_m[((rc - ub) % Q) @ pows6]
                        & Z_m[((rc + ua + ub) % Q) @ pows6]
                        & Z_m[((rc + ua - ub) % Q) @ pows6]
                        & Z_m[((rc - ua + ub) % Q) @ pows6]
                        & Z_m[((rc - ua - ub) % Q) @ pows6]
                    )
                    if np.any(okc):
                        ic = int(cc[int(np.where(okc)[0][0])])
                        return [ua.tolist(), ub.tolist(), Z_pos[ic].tolist()]
        return best

    # Global champion th_219!
    c_219 = next(c for c in wp41d["ultra_certified"] if c["label"] == "th_219")
    M_219 = np.array(c_219["M"], dtype=int)
    results.append(analyze_3block_instance("WP41D_th_219_GLOBAL_CHAMP_r6", M_219, float(c_219["thp_ub"]), find_b3_r6(M_219, 3)))

    # Key WP 4.1B champions: trkB_225 (BUT=0, 12.898), trkC1_212 (dense rk-1), trkC2_187 (zero 2x2)
    b_map = {c["label"]: c for c in wp41b["certified_r6_champions"]}
    for lab_b in ("trkB_225", "trkC1_212", "trkC2_187"):
        cb = b_map[lab_b]
        results.append(
            analyze_3block_instance(
                f"WP41B_{lab_b}_r6",
                np.array(cb["M"], dtype=int),
                float(cb["vartheta_prime_ub"]),
                cb["m3_info"]["sample_B3_cols"],
            )
        )

    # WP 4.1 evo_452 + reg1_rk1_166
    c_map = {c["label"]: c for c in wp41["certified_champions"]}
    for lab_a in ("evo_452", "reg1_rk1_166"):
        ca = c_map[lab_a]
        results.append(
            analyze_3block_instance(
                f"WP41_{lab_a}_r6",
                np.array(ca["M"], dtype=int),
                float(ca["vartheta_prime_ub"]),
                ca["m3_and_3block"]["sample_B3_cols"],
            )
        )

    cal_4p2 = wp41["calibrations"]["MOpus_oplus_MH5"]
    results.append(
        analyze_3block_instance(
            "baseline_MOpus_oplus_MH5_r6",
            np.array(cal_4p2["M"], dtype=int),
            float(cal_4p2["vartheta_prime_ub"]),
            cal_4p2["m3_and_3block"]["sample_B3_cols"],
        )
    )

    elapsed = time.perf_counter() - t0
    out = {
        "constants": {"VBAR7": VBAR7, "F0": F0, "F0_4": F0**4, "F0_6": F0**6, "RHO_STAR": RHO_STAR},
        "instances": results,
        "elapsed_s": elapsed,
    }
    with OUT_PATH.open("w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"\n[WP 4.3] DONE in {elapsed:.2f}s -> {OUT_PATH}", flush=True)


if __name__ == "__main__":
    main()
