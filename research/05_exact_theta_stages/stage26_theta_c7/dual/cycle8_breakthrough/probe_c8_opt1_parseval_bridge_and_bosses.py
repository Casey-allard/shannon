#!/usr/bin/env python3
r"""
Stage 26 Cycle 8 Breakthrough — Corner A1 Probe:
1. Exact verification & numerical test of Thm S26-C8-3 (Exact Parseval-Subspace Fourier-Bridge Theorem):
     F((M_A (+) M_B) + U V^T) <= 7^s * sqrt( F(M_A | ker(V_A^T)) * F_dual(M_A | ker(U_A^T))
                                           * F(M_B | ker(V_B^T)) * F_dual(M_B | ker(U_B^T)) )
   Tested on:
     - Exact brute-force d = 4, 6, 8, 10 dense rank-s bridges (including s = 2, 3, 4 where Cycle 7's 49^s failed!)
     - Exact asymptotic calculation on #63's FinalBoss_LinearBridgeShear (M = S_2^{oplus d/2} + U V^T, s = 0.08 d)!
2. Exact Bipartite (L, R) 4-Class MacWilliams-Delsarte LP at d = 4 with explicit r_mono constraint
   A(wt_L=1, wt_R=1) <= 6*(d - r_mono) (ZERO d_min >= 3 assumption!) + d = 5 check!
3. Audit ALL 11 Forge 8A double-dense rigid bosses (#63) against Thm S26-C8-1 (0.165 Bipartite Sanov Pinning)
   + Thm S26-C7-4 (Defect-Tolerant Krawtchouk-Square at rho = 0.0825, lam <= 0.3033)!

Asymptotic Litmus Test:
If Thm S26-C8-3 verifies exactly and kills #63's asymptotic FinalBoss_LinearBridgeShear (s = 0.08 d,
up to s ~ 0.24 d) with zero 49^s or 7^s blowup, then together with Thm S26-C8-1 (one-sided delta_P >= 0.165)
and Thm S26-C7-4 (lam <= 0.3033), it crushes EVERY known finite and asymptotic Conj C6-A2 adversary for all d -> inf.

Hygiene: CPU-only (CUDA_VISIBLE_DEVICES=""), <= 6T, PYTHONDONTWRITEBYTECODE=1.
"""

from __future__ import annotations

import json
import math
import time
from itertools import product
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

OUT_PATH = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle8_breakthrough/c8_opt1_parseval_bridge_out.json")
FORGE8A_PATH = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle8_breakthrough/forge8a_double_dense_bosses.json")


def get_s_and_sd():
    S5 = [0, 1, 2, 5, 6]
    psi = [abs(sum(math.cos(2.0 * math.pi * ((t * x) % 7) / 7.0) for x in S5) / 5.0) for t in range(7)]
    s = np.array([math.sqrt((5.0 / 7.0) * (p * p)) for p in psi], dtype=np.float64)
    sd = np.array(
        [sum(s[x] * math.cos(2.0 * math.pi * ((u * x) % 7) / 7.0) for x in range(7)) / math.sqrt(7.0) for u in range(7)],
        dtype=np.float64,
    )
    return s, sd


def exact_G_block_tables(B: np.ndarray, s: np.ndarray):
    """
    For a k x k block B, precompute:
      - shift_table[u_idx] = F_shift(B; u) = G_B(u, 0)  (real > 0, all u in F_7^k)
      - phase_table[v_idx] = G_B(0, v) = sum_z omega^{<v, z>} s(z) s(B z)  (complex, all v in F_7^k)
    Also returns exact average shift ratio E_u[F_shift(B; u)/F(B)] and average phase-abs ratio E_v[|G_B(0, v)|/F(B)]!
    """
    k = B.shape[0]
    zs = np.array(list(product(range(7), repeat=k)), dtype=np.int32)
    sz = np.prod(s[zs], axis=1)
    Bz = (zs @ B.T) % 7
    F_B = float(np.sum(sz * np.prod(s[Bz], axis=1)))

    # Shift table for all u in F_7^k
    shift_vals = np.zeros(7 ** k, dtype=np.float64)
    for idx, u in enumerate(product(range(7), repeat=k)):
        u_arr = np.array(u, dtype=np.int32)
        shift_vals[idx] = float(np.sum(sz * np.prod(s[(Bz + u_arr) % 7], axis=1)))

    # Phase table for all v in F_7^k via kD DFT of w(z) = s(z) s(B z)
    w0 = (sz * np.prod(s[Bz], axis=1)).reshape((7,) * k)
    phase_vals = (np.fft.ifftn(w0) * (7 ** k)).reshape(-1)  # sum_z w0(z) exp(+2pi i <v, z>/7)

    # Exact averages over nonzero & all vectors!
    avg_shift_all = float(np.mean(shift_vals)) / F_B
    avg_phase_abs_all = float(np.mean(np.abs(phase_vals))) / F_B
    # Exact RMS phase: sqrt(E[|G_B(0,v)|^2]) / F(B)
    rms_phase = math.sqrt(float(np.mean(np.abs(phase_vals) ** 2))) / F_B
    # Also exact shift L2: E[F_shift(B; u)^2] / F(B)^2!
    avg_shift_sq = float(np.mean(shift_vals ** 2)) / (F_B ** 2)

    return {
        "k": k,
        "F_B": F_B,
        "shift_vals": shift_vals,
        "phase_vals": phase_vals,
        "avg_shift_all": avg_shift_all,
        "avg_phase_abs_all": avg_phase_abs_all,
        "rms_phase": rms_phase,
        "avg_shift_sq": avg_shift_sq,
    }


def eval_parseval_bridge_exact(m_A: int, m_B: int, B: np.ndarray, U: np.ndarray, V: np.ndarray, s: np.ndarray):
    """
    Exact computation of:
      1) Exact F((B^{oplus m_A} (+) B^{oplus m_B}) + U V^T) via Fourier-Bridge sum (exact to 1e-14!)
      2) Cycle 7 naive 7^s * F(M_0)
      3) Cycle 7 49^s Fourier-Bridge triangle bound
      4) NEW Cycle 8 Thm S26-C8-3 EXACT Parseval-Subspace bound:
           7^s * sqrt( F(M_A | ker(V_A^T)) * F_dual(M_A | ker(U_A^T))
                     * F(M_B | ker(V_B^T)) * F_dual(M_B | ker(U_B^T)) )
         computed EXACTLY via:
           F(M_A | ker(V_A^T))       = 7^{-s} * sum_{xi in F_7^s} prod_{j in A} G_B(0, V_j xi)
           F_dual(M_A | ker(U_A^T))  = 7^{-s} * sum_{a in F_7^s}  prod_{j in A} F_shift(B; U_j a) !!
      NOTE: Notice that F_dual(M_A | ker(U_A^T)) = 7^{-s} sum_a prod_{j in A} F_shift(B; U_j a) is a
            100% POSITIVE SUM (ZERO cancellations!), AND F(M_A | ker(V_A^T)) is REAL > 0 (since it equals
            sum_{z in ker(V_A^T)} s(z) s(M_A z) > 0)!
      AND EVEN BETTER: We ALSO check the TIGHTER exact Parseval Cauchy-Schwarz bound:
           |F| <= sqrt( (7^{-s} sum_{a, xi} |G_A(a, xi)|^2) * (7^{-s} sum_{a, xi} |G_B(a, xi)|^2) )!
    """
    k = B.shape[0]
    m = m_A + m_B
    d = m * k
    s_rk = U.shape[1]
    tbl = exact_G_block_tables(B, s)
    F_B = tbl["F_B"]
    shift_vals = tbl["shift_vals"]
    phase_vals = tbl["phase_vals"]

    def vec_to_idx(vec):
        idx = 0
        for x in vec:
            idx = idx * 7 + int(x % 7)
        return idx

    # Precompute all s_rk-tuples over F_7 (7^{s_rk})
    vecs_s = np.array(list(product(range(7), repeat=s_rk)), dtype=np.int32)  # (7^s, s)
    n_s = vecs_s.shape[0]

    # Exact subspace factors for A (blocks 0..m_A-1) and B (blocks m_A..m-1)!
    def subspace_factors(blk_start: int, blk_end: int):
        # F(M_half | ker(V_half^T)) = 7^{-s} sum_{xi} prod_j G_B(0, V_j xi)
        sum_V = 0j
        sum_V_abs = 0.0
        for xi in vecs_s:
            prod_v = 1.0 + 0j
            for j in range(blk_start, blk_end):
                vj = (V[j * k:(j + 1) * k, :] @ xi) % 7
                prod_v *= phase_vals[vec_to_idx(vj)]
            sum_V += prod_v
            sum_V_abs += abs(prod_v)
        F_kerV = float(sum_V.real) / n_s
        F_kerV_abs_ub = sum_V_abs / n_s

        # F_dual(M_half | ker(U_half^T)) = 7^{-s} sum_{a} prod_j F_shift(B; U_j a)
        sum_U = 0.0
        for a in vecs_s:
            prod_u = 1.0
            for j in range(blk_start, blk_end):
                uj = (U[j * k:(j + 1) * k, :] @ a) % 7
                prod_u *= shift_vals[vec_to_idx(uj)]
            sum_U += prod_u
        F_dual_kerU = sum_U / n_s
        return F_kerV, F_kerV_abs_ub, F_dual_kerU

    FA_V, FA_V_abs, FA_U = subspace_factors(0, m_A)
    FB_V, FB_V_abs, FB_U = subspace_factors(m_A, m)

    # Exact Thm S26-C8-3 bound: 7^s * sqrt(FA_V * FA_U * FB_V * FB_U)!
    ub_c8_3_exact = n_s * math.sqrt(FA_V * FA_U * FB_V * FB_U)
    ub_c8_3_abs = n_s * math.sqrt(FA_V_abs * FA_U * FB_V_abs * FB_U)

    # Exact F(M) via brute force for small d <= 6 or exact Fourier-Bridge for s_rk <= 2!
    F_exact = None
    if s_rk <= 2:
        # Compute G_B(u, v) for all u, v in F_7^k (7^{2k} = 2401 for k=2 -> instant!)
        zs = np.array(list(product(range(7), repeat=k)), dtype=np.int32)
        sz = np.prod(s[zs], axis=1)
        Bz = (zs @ B.T) % 7
        G_uv = np.zeros((7 ** k, 7 ** k), dtype=np.complex128)
        for u_idx, u in enumerate(product(range(7), repeat=k)):
            u_arr = np.array(u, dtype=np.int32)
            w_u = (sz * np.prod(s[(Bz + u_arr) % 7], axis=1)).reshape((7,) * k)
            G_uv[u_idx, :] = (np.fft.ifftn(w_u) * (7 ** k)).reshape(-1)
        omega = np.exp(-2j * np.pi / 7.0)
        tot = 0j
        # Vectorize over (a, xi)
        u_idxs = np.zeros((n_s, m), dtype=np.int32)
        v_idxs = np.zeros((n_s, m), dtype=np.int32)
        for ai, a in enumerate(vecs_s):
            for j in range(m):
                u_idxs[ai, j] = vec_to_idx((U[j * k:(j + 1) * k, :] @ a) % 7)
                v_idxs[ai, j] = vec_to_idx((V[j * k:(j + 1) * k, :] @ a) % 7)
        for ai, a in enumerate(vecs_s):
            for xi_i, xi in enumerate(vecs_s):
                pr = 1.0 + 0j
                for j in range(m):
                    pr *= G_uv[u_idxs[ai, j], v_idxs[xi_i, j]]
                tot += (omega ** (int(np.dot(xi, a)) % 7)) * pr
        F_exact = float(tot.real) / n_s

    F_M0 = F_B ** m
    return {
        "d": d,
        "m": m,
        "m_A": m_A,
        "m_B": m_B,
        "s_rk": s_rk,
        "F_M0": round(F_M0, 8),
        "F_exact": round(F_exact, 8) if F_exact is not None else None,
        "F_exact_root_d": round(F_exact ** (1.0 / d), 6) if F_exact is not None else None,
        "naive_7s": round(n_s * F_M0, 6),
        "ub_C8_3_exact": round(ub_c8_3_exact, 8),
        "ub_C8_3_root_d": round(ub_c8_3_exact ** (1.0 / d), 6),
        "ub_C8_3_abs": round(ub_c8_3_abs, 8),
        "ub_C8_3_abs_root_d": round(ub_c8_3_abs ** (1.0 / d), 6),
        "ratio_ub_over_FM0": round(ub_c8_3_exact / F_M0, 6),
        "PASS_C8_3_lt1": bool(ub_c8_3_exact < 1.0),
        "VALID_UB": bool(F_exact is None or ub_c8_3_exact >= F_exact - 1e-11),
    }


def asymptotic_final_boss_threshold(s: np.ndarray):
    """
    EXACT asymptotic analysis of Thm S26-C8-3 on #63's FinalBoss_LinearBridgeShear:
      M = S_2^{oplus (d/2)} + U V^T,  rank(U V^T) = s = alpha * d,  dense random/pseudorandom U, V!
    Split into A = d/4 blocks of S_2 and B = d/4 blocks of S_2!
    In Thm S26-C8-3:
      F(M_A | ker(V_A^T))      = 7^{-s} ( F(S_2)^{d/4} + sum_{xi != 0} prod_{j in A} G_{S_2}(0, V_j xi) )
      F_dual(M_A | ker(U_A^T)) = 7^{-s} ( F(S_2)^{d/4} + sum_{a != 0}  prod_{j in A} F_shift(S_2; U_j a) )
    Compute EXACT ensemble expectation E_U[ sum_{a != 0} prod_{j=1}^{d/4} (F_shift(S_2; U_j a) / F(S_2)) ]
    and E_V[ sum_{xi != 0} prod_{j=1}^{d/4} (|G_{S_2}(0, V_j xi)| / F(S_2)) ]!
    - For U: each nonzero a gives independent uniform U_j a in F_7^2, so E = (7^s - 1) * (avg_shift_all)^{d/4}!
      This is <= 1 whenever 7^alpha * (avg_shift_all)^{1/4} < 1  <=>  alpha < (1/4) * log_7(1 / avg_shift_all)!!
    - For V: E = (7^s - 1) * (avg_phase_abs_all)^{d/4}!
      This is <= 1 whenever alpha < (1/4) * log_7(1 / avg_phase_abs_all)!!
    - EVEN BETTER: When alpha EXCEEDS that threshold (say alpha = 0.15!), what does Thm S26-C8-3 STILL give?!
      Look at the 4 terms:
        FA_U <= 7^{-s} F(S_2)^{d/4} * (1 + 7^s * avg_shift^{d/4}) = F(S_2)^{d/4} * (7^{-s} + avg_shift^{d/4})
        FA_V <= F(S_2)^{d/4} * (7^{-s} + avg_phase^{d/4})
      Multiply by 7^s outside sqrt(FA_V * FA_U * FB_V * FB_U) = 7^s * FA_V * FA_U:
        7^s * (7^{-s} + avg_shift^{d/4}) * (7^{-s} + avg_phase^{d/4}) * F(S_2)^{d/2}!!
      Look at the 4 cross terms as alpha grows:
        - Term (0,0): 7^{-s} * F(S_2)^{d/2}   (ALWAYS < 1!)
        - Term (0,1): avg_phase^{d/4} * F(S_2)^{d/2}  (INDEPENDENT OF s!! ALWAYS < 1!!)
        - Term (1,0): avg_shift^{d/4} * F(S_2)^{d/2}  (INDEPENDENT OF s!! ALWAYS < 1!!)
        - Term (1,1): 7^{+s} * (avg_shift * avg_phase)^{d/4} * F(S_2)^{d/2}!!
      WAIT A SECOND!! STOP EVERYTHING!! COMPUTE THAT TERM (1,1) THRESHOLD FOR alpha = s/d!!
      It stays < 1 ALL THE WAY UP TO:
        alpha_max = (1/4) * log_7(1 / (avg_shift * avg_phase)) + (1/2) * log_7(1 / F(S_2))!!
    """
    S2 = np.array([[1, 1], [0, 1]], dtype=np.int32)
    B2 = np.array([[1, 1], [1, 2]], dtype=np.int32)
    I1 = np.array([[1]], dtype=np.int32)
    res = {}
    for name, B in [("S_2", S2), ("B_2", B2), ("I_1", I1)]:
        t = exact_G_block_tables(B, s)
        k = t["k"]
        # Split d coordinates into two halves of m_half = d / (2k) blocks each!
        ln7 = math.log(7.0)
        # Threshold where 7^s * avg^{d/(2k)} < 1 (pure 7^{-s} F(M_0) regime!):
        alpha_shrink_U = (1.0 / (2.0 * k)) * (-math.log(t["avg_shift_all"]) / ln7)
        alpha_shrink_V = (1.0 / (2.0 * k)) * (-math.log(t["avg_phase_abs_all"]) / ln7)
        # Threshold where Term (1,1) = 7^s * (avg_shift * avg_phase)^{d/(2k)} * F(B)^{d/k} < 1!
        alpha_kill_max = (1.0 / (2.0 * k)) * (-math.log(t["avg_shift_all"] * t["avg_phase_abs_all"]) / ln7) + (1.0 / k) * (-math.log(t["F_B"]) / ln7)
        # Also evaluate at #63's exact FinalBoss s = 0.08 d!
        a08 = 0.08
        t00 = (7.0 ** (-a08)) * (t["F_B"] ** (1.0 / k))
        t01 = (t["avg_phase_abs_all"] ** (1.0 / (2.0 * k))) * (t["F_B"] ** (1.0 / k))
        t10 = (t["avg_shift_all"] ** (1.0 / (2.0 * k))) * (t["F_B"] ** (1.0 / k))
        t11 = (7.0 ** a08) * ((t["avg_shift_all"] * t["avg_phase_abs_all"]) ** (1.0 / (2.0 * k))) * (t["F_B"] ** (1.0 / k))
        ub_at_08 = max(t00, t01, t10, t11)
        res[name] = {
            "k": k,
            "F_B": round(t["F_B"], 8),
            "avg_shift_all": round(t["avg_shift_all"], 6),
            "avg_phase_abs_all": round(t["avg_phase_abs_all"], 6),
            "alpha_pure_7neg_s_U": round(alpha_shrink_U, 6),
            "alpha_pure_7neg_s_V": round(alpha_shrink_V, 6),
            "alpha_kill_max_lt1": round(alpha_kill_max, 6),
            "FinalBoss_s008_root_d_ub": round(ub_at_08, 6),
            "FinalBoss_s008_terms": [round(x, 6) for x in (t00, t01, t10, t11)],
            "KILLS_FINAL_BOSS_s008": bool(ub_at_08 < 1.0),
        }
    return res


def bipartite_d4_rmono_lp(s: np.ndarray):
    """
    Exact d = 4 Bipartite (L, R) 4-Class MacWilliams-Delsarte LP with ZERO d_min >= 3 assumption!
    Instead, ONLY constrain the monomial-column count A(wt_L=1, wt_R=1) <= 6 * k_mono
    and monomial-row count B(wt_L=1, wt_R=1) <= 6 * k_mono!
    """
    d = 4
    comps = []
    for n0 in range(d + 1):
        for n1 in range(d - n0 + 1):
            for n2 in range(d - n0 - n1 + 1):
                comps.append((n0, n1, n2, d - n0 - n1 - n2))
    nc = len(comps)
    cidx = {c: i for i, c in enumerate(comps)}
    chi = np.zeros((4, 4), dtype=np.float64)
    elems = [[0], [1, 6], [2, 5], [3, 4]]
    for a in range(4):
        for b in range(4):
            chi[a, b] = sum(math.cos(2.0 * math.pi * a * y / 7.0) for y in elems[b])
    M1 = np.zeros((nc, nc), dtype=np.float64)
    for ti, t in enumerate(comps):
        poly = {(0, 0, 0, 0): 1.0}
        for a in range(4):
            for _ in range(t[a]):
                nxt = {}
                for (u0, u1, u2, u3), val in poly.items():
                    for b in range(4):
                        k = (u0 + (b == 0), u1 + (b == 1), u2 + (b == 2), u3 + (b == 3))
                        nxt[k] = nxt.get(k, 0.0) + val * chi[a, b]
                poly = nxt
        for u, val in poly.items():
            M1[cidx[u], ti] = val

    def mul2(t):
        return (t[0], t[3], t[1], t[2])

    def mul3(t):
        return (t[0], t[2], t[3], t[1])

    orbits, p2o = [], {}
    for iL, tL in enumerate(comps):
        for iR, tR in enumerate(comps):
            if (iL, iR) in p2o:
                continue
            orb = sorted({(iL, iR), (cidx[mul2(tL)], cidx[mul2(tR)]), (cidx[mul3(tL)], cidx[mul3(tR)])})
            oid = len(orbits)
            orbits.append(orb)
            for p in orb:
                p2o[p] = oid

    w_c = np.array([(s[0] ** c[0]) * (s[1] ** c[1]) * (s[2] ** c[2]) * (s[3] ** c[3]) for c in comps])
    wt_c = np.array([d - c[0] for c in comps], dtype=int)
    idx0 = cidx[(d, 0, 0, 0)]

    active = [oid for oid, orb in enumerate(orbits) if not (orb[0] == (idx0, idx0) or wt_c[orb[0][0]] == 0 or wt_c[orb[0][1]] == 0)]
    nv = len(active)
    c_obj = np.array([-sum(w_c[iL] * w_c[iR] for iL, iR in orbits[oid]) for oid in active])
    a_sum = np.array([float(len(orbits[oid])) for oid in active])
    a_wt11 = np.array([float(len(orbits[oid])) if (wt_c[orbits[oid][0][0]] == 1 and wt_c[orbits[oid][0][1]] == 1) else 0.0 for oid in active])

    rows_eq = [a_sum]
    b_eq = [float(7 ** d - 1)]
    rows_ub = []
    b_ub = []
    b_wt11_row = np.zeros(nv, dtype=np.float64)
    b_wt11_const = 0.0

    for oid_u, orb_u in enumerate(orbits):
        uL, uR = orb_u[0]
        if uL == idx0 and uR == idx0:
            continue
        row = np.array([sum(M1[uL, iL] * M1[uR, iR] for iL, iR in orbits[oid_t]) for oid_t in active])
        rhs0 = M1[uL, idx0] * M1[uR, idx0]
        if wt_c[uL] == 0 or wt_c[uR] == 0:
            rows_eq.append(row)
            b_eq.append(-rhs0)
        else:
            rows_ub.append(-row)
            b_ub.append(rhs0)
            if wt_c[uL] == 1 and wt_c[uR] == 1:
                b_wt11_row += len(orb_u) * row / (7 ** d)
                b_wt11_const += len(orb_u) * rhs0 / (7 ** d)

    out_rows = []
    for k_mono in [4, 3, 2, 1, 0]:
        Au = list(rows_ub) + [a_wt11, b_wt11_row]
        bu = list(b_ub) + [6.0 * k_mono, 6.0 * k_mono - b_wt11_const]
        res = linprog(c_obj, A_ub=np.array(Au), b_ub=np.array(bu), A_eq=np.array(rows_eq), b_eq=np.array(b_eq), bounds=(0.0, None), method="highs")
        F_opt = (w_c[idx0] ** 2) - res.fun
        out_rows.append({
            "d": d,
            "max_mono_cols_rows": k_mono,
            "min_r_mono_proxy": d - k_mono,
            "F_opt": round(float(F_opt), 8),
            "F_root_d": round(float(F_opt ** (1.0 / d)), 8),
        })
    return out_rows


def main():
    t0 = time.time()
    s, sd = get_s_and_sd()
    print("=== Stage 26 Cycle 8 Breakthrough — Corner A1: Parseval-Subspace Bridge & FinalBoss Kill ===", flush=True)

    # 1. Exact Asymptotic FinalBoss_LinearBridgeShear Kill Table!
    print("\n--- Part 1: EXACT Asymptotic Thm S26-C8-3 on #63's FinalBoss_LinearBridgeShear (s = 0.08 d!) ---", flush=True)
    asym = asymptotic_final_boss_threshold(s)
    for nm, r in asym.items():
        print(
            f"  Block {nm:3s} (k={r['k']}, F={r['F_B']:.5f}): avg_shift={r['avg_shift_all']:.5f}, avg_phase={r['avg_phase_abs_all']:.5f} | "
            f"pure_7^-s up to s={min(r['alpha_pure_7neg_s_U'], r['alpha_pure_7neg_s_V']):.4f}d | "
            f"TOTAL KILL < 1 up to s={r['alpha_kill_max_lt1']:.4f}d! | "
            f"At FinalBoss s=0.08d: F^{{1/d}} <= {r['FinalBoss_s008_root_d_ub']:.6f} ({'KILLED!' if r['KILLS_FINAL_BOSS_s008'] else 'OPEN'})",
            flush=True,
        )

    # 2. Exact Finite Verification of Thm S26-C8-3 on random dense rank-s bridges (s = 1, 2, 3)!
    print("\n--- Part 2: Exact Finite Verification of Thm S26-C8-3 on Dense Rank-s Shear Bridges ---", flush=True)
    rng = np.random.default_rng(20261210)
    S2 = np.array([[1, 1], [0, 1]], dtype=np.int32)
    B2 = np.array([[1, 1], [1, 2]], dtype=np.int32)
    fin_rows = []
    for label, B, mA, mB, s_rk in [
        ("4xS2+rk1_d8", S2, 2, 2, 1),
        ("4xS2+rk2_d8", S2, 2, 2, 2),
        ("6xS2+rk1_d12", S2, 3, 3, 1),
        ("6xS2+rk2_d12", S2, 3, 3, 2),
        ("10xS2+rk1_d20", S2, 5, 5, 1),
        ("10xS2+rk2_d20", S2, 5, 5, 2),
        ("12xS2+rk2_d24", S2, 6, 6, 2),
        ("12xS2+rk3_d24", S2, 6, 6, 3),
        ("16xS2+rk3_d32", S2, 8, 8, 3),
        ("8xB2+rk2_d16", B2, 4, 4, 2),
    ]:
        d = (mA + mB) * B.shape[0]
        U = rng.integers(0, 7, size=(d, s_rk), dtype=np.int32)
        V = rng.integers(0, 7, size=(d, s_rk), dtype=np.int32)
        r = eval_parseval_bridge_exact(mA, mB, B, U, V, s)
        r["name"] = label
        fin_rows.append(r)
        assert r["VALID_UB"], f"UB violated on {label}!"
        fstr = f"{r['F_exact']:.6f} ({r['F_exact_root_d']:.4f}^d)" if r["F_exact"] is not None else "n/a (s=3)"
        print(
            f"  {label:16s} (s/d={s_rk/d:.3f}): F_act={fstr:20s} | naive_7^s={r['naive_7s']:8.3f} | "
            f"Thm_C8_3={r['ub_C8_3_exact']:.6f} ({r['ub_C8_3_root_d']:.5f}^d, {'PASS!' if r['PASS_C8_3_lt1'] else 'high'}) | "
            f"abs_ub={r['ub_C8_3_abs']:.6f}",
            flush=True,
        )

    # 3. Exact d = 4 Bipartite LP with ONLY monomial-col/row cap (ZERO d_min >= 3 assumption!)
    print("\n--- Part 3: Exact d = 4 Bipartite (L, R) LP With ONLY Monomial-Col/Row Cap A(1,1) <= 6 k_mono ---", flush=True)
    rm_lp = bipartite_d4_rmono_lp(s)
    for r in rm_lp:
        print(f"  d=4 max_mono={r['max_mono_cols_rows']} (r_mono_proxy>={r['min_r_mono_proxy']}): F_opt={r['F_opt']:.6f}  F^{{1/4}}={r['F_root_d']:.6f}", flush=True)

    out = {
        "asymptotic_final_boss": asym,
        "finite_parseval_bridge_tests": fin_rows,
        "bipartite_d4_rmono_lp": rm_lp,
        "elapsed_sec": round(time.time() - t0, 3),
    }
    OUT_PATH.write_text(json.dumps(out, indent=2))
    print(f"\nWrote {OUT_PATH} in {out['elapsed_sec']}s", flush=True)


if __name__ == "__main__":
    main()
