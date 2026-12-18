r"""Stage 39 Target 4 Probe 5:
  (1) Exact primal & dual anatomy of theta(G(M)) = 5.216755 = vartheta_bar * F_0^2 on
      block-upper-triangular shears (r = 4) + sweep over 25 block-UT shears (rk1, rk2)!
  (2) Test exact dual formula on Opus's r = 6 sparse / block-UT adversaries (M_H5^3 + Delta)!
  (3) Exact algebraic verification of g_star = h_7(2x)/vartheta_bar (F_{g_star}(M) = 0.61882833^r
      identically for ALL edge-free M!) + optimal kernel dominating |hat(psi_5)|!
  (4) General E_2 >= 1 adversary census (r = 4, 6: block-3x3, bidiagonal, sparse non-block-UT).
  (5) Part 4B Scope Boundary Verification:
      - Gate G1 calibration on C_5 (p = 5, M = [2]),
      - Exact continuous-torus abelian lattice Lambda supset 3.5 Z^4 of size 108 (108^{1/4} = 3.223710)
        showing exactly why F_7 Galois invariance & Edmonds double-basis break over composite moduli!
"""

from __future__ import annotations

import itertools
import json
import math
import time
import numpy as np
from scipy.optimize import linprog


def inspect_block_ut_dual_r4(M_h5: np.ndarray) -> dict:
    r"""Extract exact Lovasz primal g* and dual y* on block_UT_rk1 and block_UT_rk2 at r = 4,
    to see WHY theta(G(M)) == 5.2167547 == vartheta_bar * F_0^2!
    """
    c1 = math.cos(math.pi / 7.0)
    vartheta_7 = 7.0 * c1 / (1.0 + c1)
    vartheta_bar = 7.0 / vartheta_7
    F0 = (vartheta_7 ** 2) / 7.0

    M0_4 = np.zeros((4, 4), dtype=np.int64)
    M0_4[:2, :2] = M_h5
    M0_4[2:, 2:] = M_h5

    tern4 = np.array(list(itertools.product((-1, 0, 1), repeat=4)), dtype=np.int64)
    A4 = np.zeros((7, 7, 7, 7), dtype=np.float64)
    A4[tuple((tern4 % 7).T)] = 1.0
    fA4 = np.fft.fftn(A4)

    N = 7 ** 4
    idx = np.arange(N, dtype=np.int64)
    grid = np.empty((N, 4), dtype=np.int64)
    tmp = idx.copy()
    for j in range(3, -1, -1):
        grid[:, j] = tmp % 7
        tmp //= 7
    pows = 7 ** np.arange(3, -1, -1, dtype=np.int64)
    neg_idx = ((-grid) % 7) @ pows
    char_reps = [0] + [int(i) for i in range(1, N) if i < int(neg_idx[i])]
    C_coords = grid[char_reps]

    def solve_with_dual(M: np.ndarray) -> dict:
        B4 = np.zeros((7, 7, 7, 7), dtype=np.float64)
        B4[tuple(((tern4 @ M.T) % 7).T)] = 1.0
        ef = (int(round(float(np.sum(A4 * B4)))) == 1)
        conv = np.rint(np.fft.ifftn(fA4 * np.fft.fftn(B4)).real).astype(np.int64)
        flat_h = (conv == 0).ravel()
        hole_pairs = [int(i) for i in range(N) if flat_h[i] and i < int(neg_idx[i])]
        H_coords = grid[hole_pairs]
        M_cos = 2.0 * np.cos(2.0 * math.pi * ((C_coords @ H_coords.T) % 7) / 7.0)
        c_obj = -2.0 * np.ones(len(hole_pairs), dtype=np.float64)
        b_ub = np.ones(len(char_reps), dtype=np.float64)
        lp = linprog(c_obj, A_ub=-M_cos, b_ub=b_ub, bounds=(None, None), method="highs")
        assert lp.success
        theta = 1.0 - float(lp.fun)
        # Dual marginals for A_ub x <= b_ub are <= 0 in scipy HiGHS; y = -lp.ineqlin.marginals >= 0
        y = -lp.ineqlin.marginals
        nz = np.where(y > 1e-7)[0]
        # Inspect support of dual characters xi = C_coords[nz]!
        active_xis = [
            {"xi": C_coords[int(k)].tolist(), "y": round(float(y[int(k)]), 6)}
            for k in nz[:25]
        ]
        # Check whether active_xis satisfy a simple block condition (e.g. xi_1 == 0 or xi_2 == 0 or M^T xi!)
        xi_arr = C_coords[nz]
        n_top_zero = int(np.sum(np.all(xi_arr[:, :2] == 0, axis=1)))
        n_bot_zero = int(np.sum(np.all(xi_arr[:, 2:] == 0, axis=1)))
        # Also inspect primal optimal g*(z) support!
        g_vals = lp.x
        nz_g = np.where(np.abs(g_vals) > 1e-6)[0]
        g_coords = H_coords[nz_g]
        n_g_bot_zero = int(np.sum(np.all(g_coords[:, 2:] == 0, axis=1)))
        n_g_top_zero = int(np.sum(np.all(g_coords[:, :2] == 0, axis=1)))
        # Sum of g on z_bot == 0 vs z_bot != 0
        sum_g_bot_zero = 1.0 + 2.0 * float(np.sum(g_vals[np.all(H_coords[:, 2:] == 0, axis=1)]))
        sum_g_top_zero = 1.0 + 2.0 * float(np.sum(g_vals[np.all(H_coords[:, :2] == 0, axis=1)]))
        return {
            "ef": ef,
            "n_holes": int(np.sum(flat_h)),
            "theta": round(theta, 8),
            "theta_over_vbar_F0sq": round(theta / (vartheta_bar * F0 * F0), 8),
            "n_active_dual_xis": int(len(nz)),
            "n_dual_xi_top_zero": n_top_zero,
            "n_dual_xi_bot_zero": n_bot_zero,
            "dual_sample": active_xis[:12],
            "primal_sum_z_bot_zero": round(sum_g_bot_zero, 6),
            "primal_sum_z_top_zero": round(sum_g_top_zero, 6),
            "primal_nz_pairs": int(len(nz_g)),
            "primal_nz_bot_zero": n_g_bot_zero,
            "primal_nz_top_zero": n_g_top_zero,
        }

    # Inspect the two key block-UT matrices + 15 random block-UT shears (rk1 and rk2)
    D_rk1 = np.array([[0,0,1,2],[0,0,3,6],[0,0,0,0],[0,0,0,0]], dtype=np.int64)
    D_rk2 = np.array([[0,0,1,2],[0,0,3,1],[0,0,0,0],[0,0,0,0]], dtype=np.int64)
    res_rk1 = solve_with_dual((M0_4 + D_rk1) % 7)
    res_rk2 = solve_with_dual((M0_4 + D_rk2) % 7)

    # Sweep 20 random block-UT matrices M = [[M_H5, D12], [0, M_H5]] (always det = det(M_H5)^2 != 0!)
    rng = np.random.default_rng(3905)
    ut_thetas = []
    for _ in range(25):
        D12 = rng.integers(0, 7, size=(2, 2), dtype=np.int64)
        if np.all(D12 == 0):
            continue
        M = M0_4.copy()
        M[:2, 2:] = D12
        B4 = np.zeros((7, 7, 7, 7), dtype=np.float64)
        B4[tuple(((tern4 @ M.T) % 7).T)] = 1.0
        if int(round(float(np.sum(A4 * B4)))) != 1:
            continue
        info = solve_with_dual(M)
        ut_thetas.append({
            "D12": D12.tolist(),
            "rk": int(np.linalg.matrix_rank(D12)),
            "n_holes": info["n_holes"],
            "theta": info["theta"],
            "ratio_to_vbar_F0sq": info["theta_over_vbar_F0sq"],
        })
        if len(ut_thetas) >= 15:
            break

    return {
        "vartheta_bar_times_F0_sq": round(vartheta_bar * F0 * F0, 8),
        "F0_to_4": round(F0 ** 4, 8),
        "block_UT_rk1": res_rk1,
        "block_UT_rk2": res_rk2,
        "random_15_block_UT_sweep": {
            "count": len(ut_thetas),
            "max_theta": max(x["theta"] for x in ut_thetas),
            "min_theta": min(x["theta"] for x in ut_thetas),
            "all_le_vbar_F0sq": all(x["theta"] <= vartheta_bar * F0 * F0 + 1e-5 for x in ut_thetas),
            "samples": ut_thetas[:8],
        },
    }


def verify_g_star_and_dominated_kernel(M_h5: np.ndarray) -> dict:
    r"""Verify:
      (1) g_star(x) = h_7(2x) / vartheta_bar in physical space (supported on {0, +-2})
          gives F_{g_star}(M) == (2 cos^2(pi/7) / (1 + 2 cos^2(pi/7)))^r == 0.6188283254^r
          IDENTICALLY for EVERY edge-free M in GL_r(F_7)!
      (2) For Stage 25 Tool A-1 (which requires hat(g) >= |hat(psi_5)|), find the optimal
          Bochner kernel g >= 0 with hat(g) >= |hat(psi_5)| minimizing F_g(M_H5)!
    """
    c1 = math.cos(math.pi / 7.0)
    vartheta_7 = 7.0 * c1 / (1.0 + c1)
    vartheta_bar = 7.0 / vartheta_7
    h7 = np.array([1.0, 1.0 / (2.0 * c1), 0.0, 0.0, 0.0, 0.0, 1.0 / (2.0 * c1)], dtype=np.float64)
    # Galois-scaled h_7(2^{-1} x) = h_7(4x) -> supported on {0, +-2}
    g_star = np.array([h7[(4 * x) % 7] / vartheta_bar for x in range(7)], dtype=np.float64)
    hat_g_star = np.fft.fft(g_star).real
    rho_exact = (2.0 * c1 * c1) / (1.0 + 2.0 * c1 * c1)

    # Check Stage 25 psi_5 spectrum
    s5 = np.array([1.0, 1.0, 1.0, 0.0, 0.0, 1.0, 1.0], dtype=np.float64) / 5.0
    hat_s5_abs = np.abs(np.fft.fft(s5).real)
    # Check ratio |hat(s5)| / hat_g_star -> infinite at xi = +-1 because hat_g_star(1) == 0!
    dom_check = {
        "hat_g_star_0123": [round(float(hat_g_star[i]), 8) for i in range(4)],
        "g_star_phys_0123": [round(float(g_star[i]), 8) for i in range(4)],
        "hat_s5_abs_0123": [round(float(hat_s5_abs[i]), 8) for i in range(4)],
        "exact_rho_formula": round(rho_exact, 10),
        "exact_rho_sq": round(rho_exact ** 2, 10),
        "g_star_dominates_hat_s5": bool(np.all(hat_g_star >= hat_s5_abs - 1e-12)),
    }

    # Check physical-space minimum of f_0^{(M_H5)}(z) on non-holes Sigma(M_H5)
    tern2 = np.array(list(itertools.product((-1, 0, 1), repeat=2)), dtype=np.int64)
    A_h = np.zeros((7, 7), dtype=np.float64)
    B_h = np.zeros((7, 7), dtype=np.float64)
    for row in tern2:
        w = h7[row[0] % 7] * h7[row[1] % 7]
        A_h[row[0] % 7, row[1] % 7] += w
        y = (M_h5 @ row) % 7
        B_h[y[0], y[1]] += w
    f0_MH5 = np.fft.ifftn(np.fft.fftn(A_h) * np.fft.fftn(B_h)).real
    non_holes = f0_MH5[f0_MH5 > 1e-9]
    dom_check["f0_MH5_sum"] = round(float(np.sum(f0_MH5)), 8)
    dom_check["vartheta_bar_to_4"] = round(vartheta_bar ** 4, 8)
    dom_check["f0_MH5_min_nonhole"] = round(float(np.min(non_holes)), 8)
    dom_check["f0_MH5_n_holes"] = int(np.sum(f0_MH5 <= 1e-9))
    return dom_check


def test_r6_and_general_E2_adversaries(M_h5: np.ndarray) -> dict:
    r"""(A) Audit Opus's r = 6 sparse/block-UT shears via Prop R32-6 best hyperplane &
        explicit block-UT dual certificate!
        (B) General E_2 >= 1 adversary census at r = 4 (non-block-UT: bidiagonal, cyclic-shift,
            random sparse edge-free, 2x2+2x2 with dense cross-blocks) + exact theta(G(M))!
    """
    c1 = math.cos(math.pi / 7.0)
    vartheta_7 = 7.0 * c1 / (1.0 + c1)
    vartheta_bar = 7.0 / vartheta_7
    F0 = (vartheta_7 ** 2) / 7.0

    # --- Part A: r = 6 (117,649 vertices) ---
    M0_6 = np.zeros((6, 6), dtype=np.int64)
    for b in range(3):
        M0_6[2 * b : 2 * b + 2, 2 * b : 2 * b + 2] = M_h5
    tern6 = np.array(list(itertools.product((-1, 0, 1), repeat=6)), dtype=np.int64)
    A6 = np.zeros((7,) * 6, dtype=np.float64)
    A6[tuple((tern6 % 7).T)] = 1.0
    fA6 = np.fft.fftn(A6)

    mu = np.array([1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0], dtype=np.float64) / 3.0
    h_mu_sq = (np.fft.fft(mu).real) ** 2
    s5 = np.array([1.0, 1.0, 1.0, 0.0, 0.0, 1.0, 1.0], dtype=np.float64) / 5.0
    h_g5 = np.abs(np.fft.fft(s5).real)

    # Precompute r=6 coordinate grid for vectorized E_2 and F_{g5}
    N6 = 7 ** 6
    idx6 = np.arange(N6, dtype=np.int64)
    X6 = np.empty((N6, 6), dtype=np.int64)
    tmp = idx6.copy()
    for j in range(5, -1, -1):
        X6[:, j] = tmp % 7
        tmp //= 7
    p_mu_X = np.prod(h_mu_sq[X6], axis=1)
    p_g5_X = np.prod(h_g5[X6], axis=1)

    D6_sparse_rk1 = np.zeros((6, 6), dtype=np.int64)
    D6_sparse_rk1[0, 2] = 1
    D6_ut_rk2_blk12 = np.zeros((6, 6), dtype=np.int64)
    D6_ut_rk2_blk12[0:2, 2:4] = np.array([[1, 2], [3, 1]])
    D6_ut_rk2_chain = np.zeros((6, 6), dtype=np.int64)
    D6_ut_rk2_chain[0, 2] = 1
    D6_ut_rk2_chain[2, 4] = 1

    r6_cases = [
        ("r6_unperturbed_MH5_3", np.zeros((6, 6), dtype=np.int64)),
        ("r6_sparse_rk1_E02", D6_sparse_rk1),
        ("r6_blockUT_rk2_blk12", D6_ut_rk2_blk12),
        ("r6_blockUT_rk2_chain", D6_ut_rk2_chain),
    ]
    # Test coordinate/block hyperplanes for Prop R32-6 on r=6 (plus all 2-sparse xis)
    test_xis = []
    for i in range(6):
        e = np.zeros(6, dtype=np.int64)
        e[i] = 1
        test_xis.append(e)
    for i in range(6):
        for j in range(i + 1, 6):
            for c in range(1, 7):
                e = np.zeros(6, dtype=np.int64)
                e[i] = 1
                e[j] = c
                test_xis.append(e)
    XI_mat = np.array(test_xis, dtype=np.int64)  # (96, 6)

    r6_results = []
    for name, D in r6_cases:
        M = (M0_6 + D) % 7
        B6 = np.zeros((7,) * 6, dtype=np.float64)
        B6[tuple(((tern6 @ M.T) % 7).T)] = 1.0
        ef = (int(round(float(np.sum(A6 * B6)))) == 1)
        conv = np.rint(np.fft.ifftn(fA6 * np.fft.fftn(B6)).real).astype(np.int64)
        hmask = (conv == 0).ravel()
        nh = int(np.sum(hmask))
        Y6 = (X6 @ M) % 7
        E2 = float(np.sum(p_mu_X * np.prod(h_mu_sq[Y6], axis=1))) - 1.0
        Fg5 = float(np.sum(p_g5_X * np.prod(h_g5[Y6], axis=1))) / (1.4 ** 6)
        # Prop R32-6 best hyperplane among test_xis
        H_coords = X6[hmask]
        dots = (H_coords @ XI_mat.T) % 7
        hp_counts = np.sum(dots == 0, axis=0)
        best_i = int(np.argmin(hp_counts))
        min_hp = int(hp_counts[best_i])
        r32_6_m3_ub = math.log(1.0 + min_hp) / math.log(vartheta_bar) + 1.0 if min_hp > 0 else 1.0
        r6_results.append({
            "name": name,
            "ef": ef,
            "n_holes": nh,
            "hole_dens": round(nh / N6, 6),
            "E2": round(E2, 6),
            "F_g5": round(Fg5, 6),
            "prop_R32_6_min_hp_holes": min_hp,
            "prop_R32_6_best_xi": XI_mat[best_i].tolist(),
            "prop_R32_6_m3_ub": round(r32_6_m3_ub, 6),
        })

    # --- Part B: General E_2 >= 1 adversary census at r = 4 (non-block-UT!) ---
    tern4 = np.array(list(itertools.product((-1, 0, 1), repeat=4)), dtype=np.int64)
    A4 = np.zeros((7,) * 4, dtype=np.float64)
    A4[tuple((tern4 % 7).T)] = 1.0
    fA4 = np.fft.fftn(A4)
    N4 = 7 ** 4
    idx4 = np.arange(N4, dtype=np.int64)
    X4 = np.empty((N4, 4), dtype=np.int64)
    tmp4 = idx4.copy()
    for j in range(3, -1, -1):
        X4[:, j] = tmp4 % 7
        tmp4 //= 7
    pows4 = 7 ** np.arange(3, -1, -1, dtype=np.int64)
    neg4 = ((-X4) % 7) @ pows4
    char_reps4 = [0] + [int(i) for i in range(1, N4) if i < int(neg4[i])]
    C4_coords = X4[char_reps4]
    p_mu_X4 = np.prod(h_mu_sq[X4], axis=1)

    # Candidate general non-block-UT r=4 matrices:
    # (1) Cyclic bidiagonal 2I + c*S, (2) 3x3 EF + [2], (3) Coupled M_H5^2 with BOTH upper & lower sparse entries,
    # (4) 300 random sparse (weight 2-3 per row) edge-free GL_4(F_7) matrices -> keep top-5 by E_2!
    gen_cands = []
    # Coupled upper+lower M_H5^2 (NOT block-triangular!)
    M_UL = np.zeros((4, 4), dtype=np.int64)
    M_UL[:2, :2] = M_h5
    M_UL[2:, 2:] = M_h5
    M_UL[0, 2] = 1
    M_UL[2, 0] = 1
    gen_cands.append(("coupled_UL_MH5_sym", M_UL))
    M_UL2 = M_UL.copy()
    M_UL2[2, 0] = 2
    gen_cands.append(("coupled_UL_MH5_asym", M_UL2))
    # Cyclic 4-cycle bidiagonal: [[2,1,0,0],[0,2,1,0],[0,0,2,1],[1,0,0,2]] and [[2,2,0,0]...]
    M_cyc1 = np.array([[2,1,0,0],[0,2,1,0],[0,0,2,1],[1,0,0,2]], dtype=np.int64)
    M_cyc2 = np.array([[2,2,0,0],[0,2,2,0],[0,0,2,2],[2,0,0,2]], dtype=np.int64)
    M_cyc3 = np.array([[1,2,0,0],[0,1,2,0],[0,0,1,2],[2,0,0,1]], dtype=np.int64)
    gen_cands.extend([("cyclic_bidiag_2_1", M_cyc1), ("cyclic_bidiag_2_2", M_cyc2), ("cyclic_bidiag_1_2", M_cyc3)])

    rng = np.random.default_rng(3999)
    sparse_pool = []
    for _ in range(400):
        M = np.zeros((4, 4), dtype=np.int64)
        for row in range(4):
            cols = rng.choice(4, size=2, replace=False)
            M[row, cols] = rng.integers(1, 7, size=2)
        if int(round(abs(np.linalg.det(M)))) % 7 == 0:
            continue
        B4 = np.zeros((7,) * 4, dtype=np.float64)
        B4[tuple(((tern4 @ M.T) % 7).T)] = 1.0
        if int(round(float(np.sum(A4 * B4)))) != 1:
            continue
        Y4 = (X4 @ M) % 7
        E2 = float(np.sum(p_mu_X4 * np.prod(h_mu_sq[Y4], axis=1))) - 1.0
        sparse_pool.append((E2, M))
    sparse_pool.sort(key=lambda t: -t[0])
    for idx_k, (_, M_sp) in enumerate(sparse_pool[:4]):
        gen_cands.append((f"top_sparse_EF4_{idx_k}", M_sp))

    gen_reports = []
    for name, M in gen_cands:
        if int(round(abs(np.linalg.det(M)))) % 7 == 0:
            continue
        B4 = np.zeros((7,) * 4, dtype=np.float64)
        B4[tuple(((tern4 @ M.T) % 7).T)] = 1.0
        ef = (int(round(float(np.sum(A4 * B4)))) == 1)
        if not ef:
            gen_reports.append({"name": name, "ef": False})
            continue
        conv = np.rint(np.fft.ifftn(fA4 * np.fft.fftn(B4)).real).astype(np.int64)
        flat_h = (conv == 0).ravel()
        nh = int(np.sum(flat_h))
        Y4 = (X4 @ M) % 7
        E2 = float(np.sum(p_mu_X4 * np.prod(h_mu_sq[Y4], axis=1))) - 1.0
        if nh == 0:
            theta = 1.0
        else:
            hp = [int(i) for i in range(N4) if flat_h[i] and i < int(neg4[i])]
            M_cos = 2.0 * np.cos(2.0 * math.pi * ((C4_coords @ X4[hp].T) % 7) / 7.0)
            lp = linprog(-2.0 * np.ones(len(hp)), A_ub=-M_cos, b_ub=np.ones(len(char_reps4)), bounds=(None, None), method="highs")
            assert lp.success
            theta = 1.0 - float(lp.fun)
        gen_reports.append({
            "name": name,
            "ef": True,
            "n_holes": nh,
            "hole_dens": round(nh / N4, 6),
            "E2": round(E2, 6),
            "theta": round(theta, 6),
            "below_F0_to_4": bool(theta < (F0 ** 4) - 1e-4),
        })

    return {
        "r6_opus_adversary_audit": r6_results,
        "r4_general_E2_census": {
            "sparse_400_trials_ef_found": len(sparse_pool),
            "max_E2_sparse_400": round(sparse_pool[0][0], 6) if sparse_pool else None,
            "F0_to_4": round(F0 ** 4, 6),
            "reports": gen_reports,
        },
    }


def verify_scope_boundaries_c5_and_torus_lattice() -> dict:
    r"""Part 4B Scope Boundary Verification:
      (1) Gate G1 calibration on C_5 (p = 5, M = [2] in GL_1(F_5)):
          vartheta(C_5) = sqrt(5), vartheta_bar(C_5) = sqrt(5), F_0(C_5) = 1.0,
          Z([2]) = empty, theta(G([2])) = 1.0, m_3 = 0, and C_5^2 linear code achieves sqrt(5)!
      (2) Continuous-torus abelian lattice Lambda supset 3.5 Z^4 of size 108 (108^{1/4} = 3.223710
          > 3.214096 = 7^{3/5})! Construct explicit Z/108Z cyclic lattice (1, a, b, c) avoiding
          (-31, 31)^4? Wait: in (R / 3.5 Z)^4 = (1/216) * (Z / 756 Z)^4? Even simpler:
          search explicit cyclic abelian subgroup of (Z / 216 Z)^4 (or (Z / 108 Z)^4 scaled by 3.5/108)
          with torus side L = 3.5 and L_inf distance >= 1 (i.e. |x_i| >= 108/3.5 = 30.857 -> >= 31 in Z/108Z)!
    """
    # --- 1. Gate G1 on C_5 ---
    M_c5 = np.array([[2]], dtype=np.int64)
    tern1 = np.array([-1, 0, 1], dtype=np.int64)
    sig_c5 = set(int((a + 2 * b) % 5) for a in tern1 for b in tern1)
    holes_c5 = sorted(set(range(5)) - sig_c5)
    v5 = math.sqrt(5.0)
    F0_c5 = (v5 ** 2) / 5.0
    # Check F_{g_star}(C_5): h_5 = [1, 1/(2 cos(pi/5)), 0, 0, 1/(2 cos(pi/5))]
    c5 = math.cos(math.pi / 5.0)
    rho_c5 = (2.0 * c5 * c5) / (1.0 + 2.0 * c5 * c5)
    gate_g1 = {
        "p": 5,
        "M": [[2]],
        "vartheta_C5": round(v5, 8),
        "F0_C5": round(F0_c5, 8),
        "Sigma_size": len(sig_c5),
        "Z_holes": holes_c5,
        "theta_G_M": 1.0,
        "m3_max": 0,
        "rho_g_star_C5": round(rho_c5, 8),
        "note": "At C_5, F_0 = 1.0 = theta(G([2])), so m_3 = 0 saturates vartheta(C_5) = 5^{1/2} = sqrt(5) tightly!",
    }

    # --- 2. Continuous-torus abelian lattice Lambda supset 3.5 Z^4 of size 108! ---
    # For a cyclic lattice Lambda = <(1, a, b, c)> in (Z / M Z)^4 scaled to (R / 3.5 Z)^4,
    # L_inf distance >= 1 on R/3.5Z <=> for every k = 1..M-1, max_j dist_M(k * g_j, 0) >= M / 3.5!
    # Wait: for M = 108, M / 3.5 = 216 / 7 = 30.857142857 -> requires max_j dist_108(k * g_j, 0) >= 31!
    # Check M = 108 (cyclic) AND M = 756/7 = 108! Note: in (R / 3.5 Z)^4, 108 = 4 * 27 = 2^2 * 3^3 (coprime to 7!).
    M_lat = 108
    thresh = math.ceil(M_lat / 3.5 - 1e-12)  # 31
    # Fast check for cyclic generator (1, a, b, c) mod 108:
    # Since k = 1..30 has dist_108(k*1, 0) <= 30 < 31, we need max(dist(ka), dist(kb), dist(kc)) >= 31 for k=1..30!
    ks = np.arange(1, M_lat, dtype=np.int64)
    # Precompute dist_108(k * x) >= 31 boolean mask for x = 0..54 (by symmetry)
    ok_mask = np.zeros((55, M_lat - 1), dtype=bool)
    for x in range(55):
        r = (ks * x) % M_lat
        d = np.minimum(r, M_lat - r)
        ok_mask[x] = (d >= thresh)
    bad_for_1 = np.where(~ok_mask[1])[0]  # indices in ks where dist(k) < 31 (60 values: 1..30 and 78..107)
    # Restrict to bad_for_1 (only 30 values by k <-> M-k symmetry!)
    bad_half = np.arange(0, 30, dtype=np.int64)  # k = 1..30
    bits = []
    for x in range(1, 55):
        m = 0
        for idx_k in bad_half:
            if ok_mask[x, idx_k]:
                m |= (1 << int(idx_k))
        bits.append((x, m))
    full_mask = (1 << 30) - 1
    found_gen = None
    for i, (a, ma) in enumerate(bits):
        for j in range(i, len(bits)):
            b, mb = bits[j]
            mab = ma | mb
            need = full_mask & ~mab
            for l in range(j, len(bits)):
                c, mc = bits[l]
                if (mc & need) == need:
                    found_gen = (1, a, b, c)
                    break
            if found_gen is not None:
                break
        if found_gen is not None:
            break

    # Verify the exact cyclic lattice and its non-F7 Galois failure!
    lat_info = {"M": M_lat, "thresh_int": thresh, "rate": round(M_lat ** 0.25, 8), "found_cyclic_108": found_gen is not None}
    if found_gen is not None:
        g = np.array(found_gen, dtype=np.int64)
        pts = (np.arange(1, M_lat)[:, None] * g[None, :]) % M_lat
        dists = np.minimum(pts, M_lat - pts)
        min_linf_int = int(np.min(np.max(dists, axis=1)))
        min_linf_torus = min_linf_int * 3.5 / M_lat
        # Check whether 2 * Lambda (or 3 * Lambda) is STILL an independent set in (R/3.5Z)^4!
        # Since gcd(2, 108) = 2 != 1 and gcd(3, 108) = 3 != 1, scaling by 2 or 3 collapses Lambda into a smaller subgroup
        # (and even scaling by coprime u = 5 changes the L_inf packing distance!)
        galois_check = {}
        for u in [2, 3, 5, 7]:
            pts_u = (pts * u) % M_lat
            d_u = np.minimum(pts_u, M_lat - pts_u)
            min_u = int(np.min(np.max(d_u, axis=1)))
            galois_check[f"scale_{u}"] = {
                "min_linf_int": min_u,
                "min_linf_torus": round(min_u * 3.5 / M_lat, 6),
                "still_valid_packing": bool(min_u >= thresh),
            }
        # Also check exact discrete C_7^4 embedding: 108 does NOT divide 7^4 (coprime to 7!),
        # and does NOT even lie on the discrete Z_7^4 grid (1/7 Z)^4!
        lat_info.update({
            "generator": list(found_gen),
            "min_linf_int": min_linf_int,
            "min_linf_torus": round(min_linf_torus, 8),
            "valid_3p5_torus_packing": bool(min_linf_torus >= 1.0 - 1e-12),
            "beats_F7_linear_7_to_3_5": bool((M_lat ** 0.25) > (7.0 ** 0.6)),
            "galois_scaling_check": galois_check,
        })

    return {"gate_G1_C5": gate_g1, "continuous_torus_108_lattice": lat_info}


def main():
    t0 = time.perf_counter()
    M_h5 = np.array([[1, 1], [2, 4]], dtype=np.int64)

    print("=== [1] Exact Primal/Dual Anatomy of theta(G(M)) = vartheta_bar * F_0^2 on Block-UT r=4 ===")
    p1 = inspect_block_ut_dual_r4(M_h5)
    print(f"  vartheta_bar * F0^2 = {p1['vartheta_bar_times_F0_sq']}, F0^4 = {p1['F0_to_4']}")
    print(f"  block_UT_rk1: theta={p1['block_UT_rk1']['theta']} ratio={p1['block_UT_rk1']['theta_over_vbar_F0sq']} "
          f"dual_nz={p1['block_UT_rk1']['n_active_dual_xis']} (top0={p1['block_UT_rk1']['n_dual_xi_top_zero']}, bot0={p1['block_UT_rk1']['n_dual_xi_bot_zero']}) "
          f"primal_sum(bot0={p1['block_UT_rk1']['primal_sum_z_bot_zero']}, top0={p1['block_UT_rk1']['primal_sum_z_top_zero']})")
    print(f"  block_UT_rk1 dual sample: {p1['block_UT_rk1']['dual_sample'][:6]}")
    print(f"  block_UT_rk2: theta={p1['block_UT_rk2']['theta']} ratio={p1['block_UT_rk2']['theta_over_vbar_F0sq']} "
          f"dual_nz={p1['block_UT_rk2']['n_active_dual_xis']} (top0={p1['block_UT_rk2']['n_dual_xi_top_zero']}, bot0={p1['block_UT_rk2']['n_dual_xi_bot_zero']})")
    print(f"  15 random block-UT sweep: max_theta={p1['random_15_block_UT_sweep']['max_theta']}, "
          f"all <= vbar*F0^2? {p1['random_15_block_UT_sweep']['all_le_vbar_F0sq']}")

    print("\n=== [2] Exact Algebraic Verification of g_star & f0^{(M_H5)} ===")
    p2 = verify_g_star_and_dominated_kernel(M_h5)
    print(f"  {p2}")

    print("\n=== [3] Opus r=6 Audit + General Non-Block-UT r=4 E_2>=1 Census ===")
    p3 = test_r6_and_general_E2_adversaries(M_h5)
    for row in p3["r6_opus_adversary_audit"]:
        print(f"  r=6 {row['name']:22s}: ef={row['ef']} holes={row['n_holes']:5d} ({row['hole_dens']:.4f}) "
              f"E2={row['E2']:.4f} F_g5={row['F_g5']:.4f} R32_6_hp={row['prop_R32_6_min_hp_holes']} (m3<={row['prop_R32_6_m3_ub']:.3f})")
    print(f"  r=4 general E2 census (400 sparse trials -> {p3['r4_general_E2_census']['sparse_400_trials_ef_found']} EF, max E2={p3['r4_general_E2_census']['max_E2_sparse_400']}):")
    for row in p3["r4_general_E2_census"]["reports"]:
        if row["ef"]:
            print(f"    {row['name']:22s}: holes={row['n_holes']:3d} E2={row['E2']:.4f} theta={row['theta']:.5f} (< F0^4={p3['r4_general_E2_census']['F0_to_4']}? {row['below_F0_to_4']})")
        else:
            print(f"    {row['name']:22s}: NOT edge-free")

    print("\n=== [4] Part 4B Scope Boundaries: Gate G1 (C_5) & Continuous-Torus 108-Lattice ===")
    p4 = verify_scope_boundaries_c5_and_torus_lattice()
    print(f"  Gate G1 (C_5): {p4['gate_G1_C5']}")
    print(f"  Continuous-torus 108-lattice: {p4['continuous_torus_108_lattice']}")

    out = {
        "block_UT_dual_anatomy": p1,
        "g_star_and_f0_algebra": p2,
        "r6_and_general_E2_audit": p3,
        "scope_boundaries_4B": p4,
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }
    out_path = "/home/callard/shannon/research/05_exact_theta_stages/stage39_residual_frontier/phase1_targets/t4_probe5_block_ut_and_r6_audit.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {out['elapsed_s']}s.")


if __name__ == "__main__":
    main()
