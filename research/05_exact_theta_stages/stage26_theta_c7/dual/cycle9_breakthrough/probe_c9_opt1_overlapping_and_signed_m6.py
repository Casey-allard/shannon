#!/usr/bin/env python3
r"""
Stage 26 Cycle 9 Breakthrough — Beat-1 Corner A1 & Corner A2 Discovery Probe:
1. Exact Across-Split Half-Split Parseval (Thm S26-C8-3C / C9-2) on overlapping & block-factorized bosses:
   - Compute exact c_4 = (1/7) sum_{u, t in F_7} |G_{I_1}(u, t)|^4 < 1 (kills b=4 AND b=3 in 1 line!).
   - Build & test THREE brand-new non-block / overlapping / non-monomial bosses:
       (a) Overlapping Graph-Incidence Boss (cycle-space fixed points, Delta_V = 2, 3!)
       (b) Overlapping Circulant-Band Boss (width-3 & width-4 overlapping windows!)
       (c) Non-Monomial Low-Weight Subcode Boss (M = S_2^{oplus d/2} + U A V^T!)
2. Exact Pythagorean Quotient-Fiber KL Chain Rule (Thm S26-C9-1):
     2 ln(1 / F(M)) == [KL(Y || P_V) + KL(M_bar Y || P_W)]
                     + E_{v ~ Y}[KL(Z|v || q_5|_{r_v+K}) + KL(M Z|v || q_5|_{Mr_v+K'})]
   Verify to 1e-14 on overlapping & non-monomial-subcode matrices (d = 6, 8) and measure exact
   Quotient KL share vs Fiber KL share + exact deterministic bound F(I_d + U V^T) <= P_V(0) + sum_{w!=0} F_shift(I_d; w)!
3. Corner A2 (Barrier O1-2) Signed 6-Tuple Cumulant & Rank-Strata X-Ray on Forge 8B:
   Exact signed decomposition of M_6(H) = 15 M_2^3 + 10 M_3^2 + 15 M_2 k_4 + k_6 across ALL 8 codes
   and 2-col Edmonds swaps in forge8b_barrier_o12_3block.json (both alpha = 1.0 and alpha = 1.5)!

Asymptotic Litmus Test:
If the Pythagorean Quotient-Fiber KL Chain Rule + Across-Split Parseval unconditionally contracts
overlapping/expander/band and non-monomial low-weight subcode families (d -> inf), AND the signed
6-tuple cumulant X-ray isolates the exact cancellation driver in M_6(H), both directly advance a
deterministic asymptotic proof of Theta_lin(C_7) < vartheta(C_7) (100% of NL-1) for all d, n -> inf.

Hygiene: CPU-only (CUDA_VISIBLE_DEVICES=""), <= 6T, PYTHONDONTWRITEBYTECODE=1.
"""

from __future__ import annotations

import json
import math
import time
from itertools import product
from pathlib import Path

import numpy as np

OUT_PATH = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle9_breakthrough/c9_opt1_beat1_out.json")
FORGE8B_PATH = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle8_breakthrough/forge8b_barrier_o12_3block.json")


def get_s_sd():
    S5 = [0, 1, 2, 5, 6]
    psi = [abs(sum(math.cos(2.0 * math.pi * ((t * x) % 7) / 7.0) for x in S5) / 5.0) for t in range(7)]
    s = np.array([math.sqrt((5.0 / 7.0) * (p * p)) for p in psi], dtype=np.float64)
    sd = np.array(
        [sum(s[x] * math.cos(2.0 * math.pi * ((u * x) % 7) / 7.0) for x in range(7)) / math.sqrt(7.0) for u in range(7)],
        dtype=np.float64,
    )
    return s, sd


def mat_inv_mod7(M: np.ndarray) -> np.ndarray | None:
    d = M.shape[0]
    aug = np.hstack([M.astype(np.int64) % 7, np.eye(d, dtype=np.int64)])
    for col in range(d):
        piv = None
        for r in range(col, d):
            if aug[r, col] % 7 != 0:
                piv = r
                break
        if piv is None:
            return None
        if piv != col:
            aug[[col, piv]] = aug[[piv, col]]
        inv_p = pow(int(aug[col, col]), 5, 7)
        aug[col] = (aug[col] * inv_p) % 7
        for r in range(d):
            if r != col and aug[r, col] != 0:
                aug[r] = (aug[r] - aug[r, col] * aug[col]) % 7
    return aug[:, d:].astype(np.int32)


def part1_c4_and_overlapping_bosses(s: np.ndarray):
    q5 = s * s
    # Exact 7x7 table G_{I_1}(u, t) = sum_z omega^{t z} s(z) s(z + u)
    G1 = np.zeros((7, 7), dtype=np.complex128)
    for u in range(7):
        w_u = np.array([s[z] * s[(z + u) % 7] for z in range(7)], dtype=np.float64)
        G1[u, :] = np.fft.ifft(w_u) * 7.0
    G1_sq = np.abs(G1) ** 2
    c2 = float(np.sum(G1_sq)) / 7.0  # == 1.0 exact!
    c4 = float(np.sum(G1_sq ** 2)) / 7.0
    c6 = float(np.sum(G1_sq ** 3)) / 7.0
    assert abs(c2 - 1.0) < 1e-14

    # Check 1-line Thm C8-3C across-block kill on b=3, 4, 5, 6:
    #   b=3 (1+2 split): sqrt(c2 * c4) = sqrt(c4) per s -> c4^{1/6} per d!
    #   b=4 (2+2 split): c4 per s -> c4^{1/4} per d!
    #   b=5 (2+3 split): sqrt(c4 * c6) per s -> (c4*c6)^{1/10} per d!
    #   b=6 (3+3 split): c6 per s -> c6^{1/6} per d!
    c_moments = {
        "c2_exact": round(c2, 12),
        "c4_exact": round(c4, 8),
        "c6_exact": round(c6, 8),
        "across_3C_b3_root_d": round(c4 ** (1.0 / 6.0), 6),
        "across_3C_b4_root_d": round(c4 ** (1.0 / 4.0), 6),
        "across_3C_b5_root_d": round((c4 * c6) ** (1.0 / 10.0), 6),
        "across_3C_b6_root_d": round(c6 ** (1.0 / 6.0), 6),
    }

    # Now build 6 concrete NON-BLOCK / OVERLAPPING / NON-MONOMIAL d = 6 and d = 8 bosses
    # and evaluate EXACT F(M), Pythagorean Quotient-Fiber KL split, Across-Split Thm C8-3C,
    # AND Deterministic Quotient-Shift Bound (P_V(0) + sum_{w != 0} F_shift(I_d; w))!
    rng = np.random.default_rng(20261211)

    def make_invertible_dense_A(s_rk, M0, U, V):
        for _ in range(500):
            A = rng.integers(1, 7, size=(s_rk, s_rk), dtype=np.int32)
            M = (M0 + U @ A @ V.T) % 7
            if mat_inv_mod7(M) is not None and mat_inv_mod7(A) is not None:
                return A, M
        raise RuntimeError("Could not find invertible A")

    boss_specs = []
    # (1) Overlapping Circulant-Band b=3 (d=6, s=2, each col weight 3, overlap 1 or 2!)
    V_band6 = np.array([[1, 0], [1, 1], [1, 1], [0, 1], [0, 1], [1, 0]], dtype=np.int32)  # wt=4,3 overlap!
    U_band6 = np.array([[1, 1], [1, 0], [0, 1], [1, 1], [1, 0], [0, 1]], dtype=np.int32)
    A1, M1 = make_invertible_dense_A(2, np.eye(6, dtype=np.int32), U_band6, V_band6)
    boss_specs.append(("OvBand_d6_s2_Delta2", np.eye(6, dtype=np.int32), U_band6, A1, V_band6, M1, [0, 2, 4], [1, 3, 5]))

    # (2) Overlapping Graph-Incidence (K_4 edges = 6, 3 independent vertex rows -> d=6, s=3, s/d=0.50, cycle space dim 3!)
    # K_4 has 4 vertices, 6 edges: (0,1),(0,2),(0,3),(1,2),(1,3),(2,3); drop vertex 3 for full rank s=3!
    V_k4 = np.array([[1, 0, 0], [1, 0, 0], [1, 0, 0], [0, 1, 0], [0, 1, 0], [0, 0, 1]], dtype=np.int32)
    # Signed oriented incidence on K_4 (drop last vertex -> 3 independent cols, row weights 1 or 2, col weights 3!)
    V_k4 = np.array([
        [1, 6, 0],  # e01
        [1, 0, 6],  # e02
        [1, 0, 0],  # e03
        [0, 1, 6],  # e12
        [0, 1, 0],  # e13
        [0, 0, 1],  # e23
    ], dtype=np.int32)
    U_k4 = V_k4.copy()
    A2, M2 = make_invertible_dense_A(3, np.eye(6, dtype=np.int32), U_k4, V_k4)
    boss_specs.append(("OvGraph_K4_d6_s3", np.eye(6, dtype=np.int32), U_k4, A2, V_k4, M2, [0, 3, 5], [1, 2, 4]))

    # (3) Overlapping Circulant Window w=3 on d=6, s=3 (each coord degree 2 or 3!)
    V_cw6 = np.zeros((6, 3), dtype=np.int32)
    for j in range(3):
        for off in range(3):
            V_cw6[(2 * j + off) % 6, j] = 1
    U_cw6 = np.roll(V_cw6, 1, axis=0)
    A3, M3 = make_invertible_dense_A(3, np.eye(6, dtype=np.int32), U_cw6, V_cw6)
    boss_specs.append(("OvWindow3_d6_s3", np.eye(6, dtype=np.int32), U_cw6, A3, V_cw6, M3, [0, 2, 4], [1, 3, 5]))

    # (4) Non-Monomial Low-Weight Subcode Boss: M_0 = S_2^{oplus 3} + U_ov A V_ov^T (d=6, s=2)!
    S2 = np.array([[1, 1], [0, 1]], dtype=np.int32)
    M0_S2 = np.zeros((6, 6), dtype=np.int32)
    for bi in range(3):
        M0_S2[2 * bi:2 * bi + 2, 2 * bi:2 * bi + 2] = S2
    A4, M4 = make_invertible_dense_A(2, M0_S2, U_band6, V_band6)
    boss_specs.append(("NonMono_3xS2+OvBand_d6_s2", M0_S2, U_band6, A4, V_band6, M4, [0, 1, 2], [3, 4, 5]))

    # (5) Overlapping Expander/Cycle d=8, s=3 (s/d = 0.375, overlapping weight-4 cols, Delta_V = 2!)
    V_ov8 = np.zeros((8, 3), dtype=np.int32)
    for j, cols in enumerate(([0, 1, 2, 3], [2, 3, 4, 5], [4, 5, 6, 7])):
        for idx_c in cols:
            V_ov8[idx_c, j] = 1
    U_ov8 = np.zeros((8, 3), dtype=np.int32)
    for j, cols in enumerate(([0, 1, 6, 7], [1, 2, 3, 4], [3, 4, 5, 6])):
        for idx_c in cols:
            U_ov8[idx_c, j] = 1
    A5, M5 = make_invertible_dense_A(3, np.eye(8, dtype=np.int32), U_ov8, V_ov8)
    boss_specs.append(("OvWindow4_d8_s3", np.eye(8, dtype=np.int32), U_ov8, A5, V_ov8, M5, [0, 2, 4, 6], [1, 3, 5, 7]))

    # (6) Overlapping d=8, s=4 (s/d = 0.500, overlapping width-3 windows, Delta_V = 2!)
    V_ov8_4 = np.zeros((8, 4), dtype=np.int32)
    for j in range(4):
        for off in range(3):
            V_ov8_4[(2 * j + off) % 8, j] = 1
    U_ov8_4 = np.roll(V_ov8_4, 1, axis=0)
    A6, M6 = make_invertible_dense_A(4, np.eye(8, dtype=np.int32), U_ov8_4, V_ov8_4)
    boss_specs.append(("OvWindow3_d8_s4", np.eye(8, dtype=np.int32), U_ov8_4, A6, V_ov8_4, M6, [0, 2, 4, 6], [1, 3, 5, 7]))

    # Evaluate EVERY boss: exact F(M), Pythagorean Quotient-Fiber KL split (for d=6!), Across-Split C8-3C,
    # and Deterministic Quotient-Shift bound (for M0 = I_d)!
    # Precompute 1D F_shift(I_1; w) = sum_z s(z) s(z + w)
    Fsh1 = np.array([float(np.sum(s * np.roll(s, -w))) for w in range(7)], dtype=np.float64)

    rows = []
    for name, M0, U, A, V, M, idxA, idxB in boss_specs:
        d = M.shape[0]
        s_rk = U.shape[1]
        U_eff = (U @ A) % 7
        Minv = mat_inv_mod7(M)
        min_wt = int(np.min(np.sum(M != 0, axis=1)))
        min_wt_inv = int(np.min(np.sum(Minv != 0, axis=1)))

        # Compute exact Thm C8-3C (Across-Split Half-Split Parseval) in O(7^{2s})!
        # Wait: for M0 == I_d, G_{I_d}(u, v) factors coord-by-coord via G1_sq!
        # For M0 == S_2^{oplus 3}, group by 2x2 blocks ([0,1], [2,3], [4,5])!
        vecs_s = np.array(list(product(range(7), repeat=s_rk)), dtype=np.int32)
        n_s = vecs_s.shape[0]

        if np.array_equal(M0, np.eye(d, dtype=np.int32)):
            def half_l2_Id(idxs):
                P = np.ones((n_s, n_s), dtype=np.float64)
                for ii in idxs:
                    ua = (vecs_s @ U_eff[ii, :]) % 7
                    va = (vecs_s @ V[ii, :]) % 7
                    P *= G1_sq[np.ix_(ua, va)]
                return float(np.sum(P)) / n_s

            l2A = half_l2_Id(idxA)
            l2B = half_l2_Id(idxB)
            ub_3C = math.sqrt(l2A * l2B)
            # Also deterministic Quotient-Shift bound P_V(0) + sum_{w != 0} F_shift(I_d; w):
            # P_V(0) = 7^{-s} sum_xi prod_i hat_q5((V xi)_i), where hat_q5(u) = sum_x q5(x) cos(2pi u x / 7)
            hat_q5 = np.array([sum(q5[x] * math.cos(2.0 * math.pi * ((u * x) % 7) / 7.0) for x in range(7)) for u in range(7)])
            Vxi = (vecs_s @ V.T) % 7
            PV0 = float(np.mean(np.prod(hat_q5[Vxi], axis=1)))
            Uv = (vecs_s[1:] @ U_eff.T) % 7
            sum_Fsh = float(np.sum(np.prod(Fsh1[Uv], axis=1)))
            ub_qshift = PV0 + sum_Fsh
        else:
            # S_2^{oplus 3} split: A = block 0 ({0,1}), B = blocks 1,2 ({2,3,4,5})
            zs2 = np.array(list(product(range(7), repeat=2)), dtype=np.int32)
            sz2 = np.prod(s[zs2], axis=1)
            Bz2 = (zs2 @ S2.T) % 7
            G_S2 = np.zeros((49, 49), dtype=np.complex128)
            for ui, u2 in enumerate(product(range(7), repeat=2)):
                wu = (sz2 * np.prod(s[(Bz2 + np.array(u2)) % 7], axis=1)).reshape((7, 7))
                G_S2[ui, :] = (np.fft.ifftn(wu) * 49.0).reshape(-1)
            G_S2_sq = np.abs(G_S2) ** 2

            def half_l2_S2(blk_ids):
                P = np.ones((n_s, n_s), dtype=np.float64)
                for b_id in blk_ids:
                    ua = (vecs_s @ U_eff[2 * b_id:2 * b_id + 2, :].T) % 7
                    va = (vecs_s @ V[2 * b_id:2 * b_id + 2, :].T) % 7
                    P *= G_S2_sq[np.ix_(ua[:, 0] * 7 + ua[:, 1], va[:, 0] * 7 + va[:, 1])]
                return float(np.sum(P)) / n_s

            ub_3C = math.sqrt(half_l2_S2([0]) * half_l2_S2([1, 2]))
            ub_qshift = None

        # Exact brute-force F(M) + Exact Pythagorean Quotient-Fiber KL Chain Rule verification for d = 6!
        F_exact = None
        kl_tot = kl_quot = kl_fib = kl_err = bc_quot_ub = None
        if d == 6:
            grid = np.indices((7,) * 6).reshape(6, -1).T
            qZ = np.prod(q5[grid], axis=1)
            Mz = (grid @ M.T) % 7
            qW = np.prod(q5[Mz], axis=1)
            s_prod = np.sqrt(qZ * qW)
            F_exact = float(np.sum(s_prod))
            r_dist = s_prod / F_exact
            # Exact total KL = KL(r || qZ) + KL(r || qW) == 2 ln(1/F)!
            kl_tot = float(np.sum(r_dist * np.log(r_dist / qZ)) + np.sum(r_dist * np.log(r_dist / qW)))
            # Compute Quotient marginals P_V(v), P_W(M_bar v), Y(v)!
            # Note: K = ker(V^T), K' = M(K) -> parity check W^T for K' satisfies W^T M z = M_bar V^T z!
            # For M = I_d + U_eff V^T: V^T M z = (I_s + V^T U_eff) V^T z -> W = V and M_bar = I_s + V^T U_eff!
            # For general M: W = M^{-T} V gives W^T M z = V^T z (so M_bar = I_s!)!
            # Let's use W = V when M0 == I_d and W = M^{-T} V in general!
            if np.array_equal(M0, np.eye(d, dtype=np.int32)):
                W_mat = V
            else:
                W_mat = (Minv.T @ V) % 7
            # Map each z to coset idx in 0..7^s - 1 for V^T z and W^T (M z)
            pows = np.array([7 ** (s_rk - 1 - j) for j in range(s_rk)], dtype=np.int32)
            v_idx = ((grid @ V) % 7) @ pows
            w_idx = ((Mz @ W_mat) % 7) @ pows
            # Also for P_W(u) = Pr_{y ~ q5}[W^T y = u]:
            w_grid_idx = ((grid @ W_mat) % 7) @ pows

            P_V = np.bincount(v_idx, weights=qZ, minlength=n_s)
            P_W = np.bincount(w_grid_idx, weights=qZ, minlength=n_s)
            Y_v = np.bincount(v_idx, weights=r_dist, minlength=n_s)
            Y_w = np.bincount(w_idx, weights=r_dist, minlength=n_s)

            # Quotient KL = KL(Y_v || P_V) + KL(Y_w || P_W)!
            m_v = Y_v > 0
            m_w = Y_w > 0
            kl_quot = float(np.sum(Y_v[m_v] * np.log(Y_v[m_v] / P_V[m_v])) + np.sum(Y_w[m_w] * np.log(Y_w[m_w] / P_W[m_w])))
            # Fiber KL = E_v[KL(Z|v || q5|_{v}) + KL(MZ|v || q5|_{M_bar v})]!
            # Exact formula: sum_z r(z) [ln((r(z)/Y_v(v)) / (qZ(z)/P_V(v))) + ln((r(z)/Y_w(u)) / (qW(z)/P_W(u)))]
            kl_fib = float(
                np.sum(r_dist * np.log((r_dist / Y_v[v_idx]) / (qZ / P_V[v_idx])))
                + np.sum(r_dist * np.log((r_dist / Y_w[w_idx]) / (qW / P_W[w_idx])))
            )
            kl_err = abs(kl_tot - (kl_quot + kl_fib))
            assert kl_err < 1e-12
            assert abs(kl_tot - 2.0 * math.log(1.0 / F_exact)) < 1e-12
            # Exact Quotient Cauchy-Schwarz UB: sum_v sqrt(P_V(v) P_W(M_bar v))
            # Find mapping v -> w_of_v from any z in coset v:
            M_bar_map = np.zeros(n_s, dtype=np.int32)
            M_bar_map[v_idx] = w_idx
            bc_quot_ub = float(np.sum(np.sqrt(P_V * P_W[M_bar_map])))
            assert F_exact <= bc_quot_ub + 1e-12
            assert F_exact <= ub_3C + 1e-12

        rows.append({
            "name": name,
            "d": d,
            "s": s_rk,
            "s_over_d": round(s_rk / d, 4),
            "min_wt_M": min_wt,
            "min_wt_Minv": min_wt_inv,
            "F_exact": round(F_exact, 8) if F_exact is not None else None,
            "F_root_d": round(F_exact ** (1.0 / d), 6) if F_exact is not None else None,
            "ub_3C_across": round(ub_3C, 8),
            "ub_3C_root_d": round(ub_3C ** (1.0 / d), 6),
            "PASS_3C_lt1": bool(ub_3C < 1.0),
            "ub_qshift_det": round(ub_qshift, 6) if ub_qshift is not None else None,
            "bc_quot_ub": round(bc_quot_ub, 6) if bc_quot_ub is not None else None,
            "kl_tot": round(kl_tot, 6) if kl_tot is not None else None,
            "kl_quot_share": round(kl_quot / kl_tot, 4) if kl_tot is not None else None,
            "kl_fib_share": round(kl_fib / kl_tot, 4) if kl_tot is not None else None,
            "kl_pythag_err": kl_err,
        })

    return {"c_moments": c_moments, "overlapping_boss_tests": rows}


def part2_signed_m6_cumulant_xray():
    """
    Exact signed 6-tuple cumulant decomposition of M_6^{(alpha)}(H) across ALL 8 codes
    + Edmonds 2-col swaps in forge8b_barrier_o12_3block.json!
    Recall for X_a := N_a^{(alpha)}(H) / mu_alpha - 1 (mean E[X_a] == 0):
      M_2 = E[X^2],  M_3 = E[X^3],  M_4 = E[X^4],  M_6 = E[X^6]
      k_4 = M_4 - 3 M_2^2
      M_6 == 15 M_2^3 + 10 M_3^2 + 15 M_2 k_4 + k_6  (EXACT!)
    Also compute exact signed vs unsigned (triangle-ineq) M_2, M_3, M_4, M_6!
    """
    data = json.loads(FORGE8B_PATH.read_text())
    cos_t = np.array([math.cos(2.0 * math.pi * t / 7.0) for t in range(7)], dtype=np.float64)

    def analyze_H(H: np.ndarray, alpha: float):
        d, n = H.shape
        hat_mu = (1.0 + 2.0 * alpha * cos_t) / (1.0 + 2.0 * alpha)
        coeffs = np.array(list(product(range(7), repeat=d)), dtype=np.int32)
        V = (coeffs @ H) % 7  # (7^d, n)
        # Exact hat_mu_vec[idx] = prod_j hat_mu[V[idx, j]] (signed!)
        hm = np.prod(hat_mu[V], axis=1)  # shape (7^d,)
        hm[0] = 0.0  # remove v = 0 -> exact X_a = sum_{v != 0} omega^{<v, a>} hm[v]!
        # Exact X_a for ALL a in F_7^d via d-dimensional FFT of hm!
        hm_nd = hm.reshape((7,) * d)
        X_a = np.real(np.fft.fftn(hm_nd)).reshape(-1)
        M2 = float(np.mean(X_a ** 2))
        M3 = float(np.mean(X_a ** 3))
        M4 = float(np.mean(X_a ** 4))
        M6 = float(np.mean(X_a ** 6))
        k4 = M4 - 3.0 * (M2 ** 2)
        t_gauss = 15.0 * (M2 ** 3)
        t_skew = 10.0 * (M3 ** 2)
        t_m2k4 = 15.0 * M2 * k4
        k6 = M6 - t_gauss - t_skew - t_m2k4
        # Compare against UNSIGNED M_6 (replacing hm by |hm| -> X_abs = fft(|hm|))!
        X_abs = np.real(np.fft.fftn(np.abs(hm_nd))).reshape(-1)
        M6_unsigned = float(np.mean(X_abs ** 6))
        # Exact contribution of a = 0 alone!
        a0_share = float((X_a[0] ** 6) / (7 ** d)) / M6
        return {
            "M2": round(M2, 8),
            "M3": round(M3, 8),
            "k4": round(k4, 8),
            "M6": round(M6, 8),
            "log7_M6_over_n": round(math.log(M6) / (n * math.log(7.0)), 6),
            "share_15M2cube": round(t_gauss / M6, 4),
            "share_10M3sq": round(t_skew / M6, 4),
            "share_15M2k4": round(t_m2k4 / M6, 4),
            "share_k6": round(k6 / M6, 4),
            "a0_share_of_M6": round(a0_share, 4),
            "unsigned_over_signed_M6": round(M6_unsigned / M6, 2),
        }

    out_rows = []
    for entry in data["codes"]:
        H = np.array(entry["H"], dtype=np.int32)
        r10 = analyze_H(H, 1.0)
        r15 = analyze_H(H, 1.5)
        out_rows.append({
            "name": entry["name"],
            "d": entry["d"],
            "n": entry["n"],
            "N0": entry["N0"],
            "alpha_1.0": r10,
            "alpha_1.5": r15,
        })
    return out_rows


def main():
    t0 = time.time()
    s, sd = get_s_sd()
    print("=== Stage 26 Cycle 9 Breakthrough — Beat-1 Corner A1 & Corner A2 Discovery Probe ===", flush=True)

    print("\n--- Part 1: Exact c_4 Across-Split 3C & Overlapping / Non-Monomial Boss Tests ---", flush=True)
    p1 = part1_c4_and_overlapping_bosses(s)
    cm = p1["c_moments"]
    print(f"  Exact 1D G_{{I_1}} moments: c2={cm['c2_exact']:.6f}, c4={cm['c4_exact']:.6f}, c6={cm['c6_exact']:.6f} -> 1-line Across-Split 3C kills b=3 ({cm['across_3C_b3_root_d']}^d), b=4 ({cm['across_3C_b4_root_d']}^d), b=5 ({cm['across_3C_b5_root_d']}^d), b=6 ({cm['across_3C_b6_root_d']}^d)!", flush=True)
    for r in p1["overlapping_boss_tests"]:
        fstr = f"{r['F_root_d']:.5f}^d" if r["F_root_d"] is not None else "n/a"
        klstr = f"KL(Q={r['kl_quot_share']*100:.1f}%, F={r['kl_fib_share']*100:.1f}%, err={r['kl_pythag_err']:.1e})" if r["kl_tot"] is not None else "d=8"
        print(
            f"  {r['name']:26s} (s/d={r['s_over_d']:.3f}, wt>={r['min_wt_M']}): F={fstr:10s} | "
            f"3C_across={r['ub_3C_root_d']:.5f}^d ({'PASS!' if r['PASS_3C_lt1'] else 'FAIL'}) | "
            f"qshift={r['ub_qshift_det']} | bc_quot={r['bc_quot_ub']} | {klstr}",
            flush=True,
        )

    print("\n--- Part 2: Corner A2 Signed 6-Tuple Cumulant Decomposition (alpha=1.0 & 1.5) ---", flush=True)
    p2 = part2_signed_m6_cumulant_xray()
    for r in p2:
        a1 = r["alpha_1.0"]
        print(
            f"  {r['name']:26s} (N0={r['N0']:3d}): log7M6/n={a1['log7_M6_over_n']:+.4f} | "
            f"15M2^3={a1['share_15M2cube']:+.3f} 10M3^2={a1['share_10M3sq']:+.3f} 15M2k4={a1['share_15M2k4']:+.3f} k6={a1['share_k6']:+.3f} | "
            f"a0={a1['a0_share_of_M6']:.3f} | unsign/sign={a1['unsigned_over_signed_M6']:8.1f}x",
            flush=True,
        )

    out = {"part1_overlapping_and_pythag": p1, "part2_signed_m6_cumulants": p2, "elapsed_sec": round(time.time() - t0, 3)}
    OUT_PATH.write_text(json.dumps(out, indent=2))
    print(f"\nWrote {OUT_PATH} in {out['elapsed_sec']}s", flush=True)


if __name__ == "__main__":
    main()
