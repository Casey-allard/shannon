#!/usr/bin/env python3
r"""
Stage 26 Cycle 15 Quorum — Hat 1 Option 15-B1 Adversarial X-Ray:
Nonlinear 3-Block Coordinate-Split Fiber-Exclusion Gram/Schrijver Pushforward (`15-B1a`)
& Unfiltered +-3/mix1 (3,3,1)/(3,2,2)/(3,2,1) 3-Wave Bispectrum (`15-B1b`, ZERO 0.1981 Low-Pass!)
(`forge15a_option15b_fiber_and_bispectrum.py`, `primal-architect`, <= 7T CPU).

Mandatory Asymptotic Litmus Test:
  If this succeeds, it moves the certified asymptotic corridor
  `3.258840066218353 <= Theta(C_7) <= 3.317667207395` on the unrestricted nonlinear track
  (`Option 15-B1`) by testing exact nonlinear 3-block coordinate-split fiber-exclusion
  Gram/Schrijver pushforwards K_lambda(b, b') & G_lambda(b, b') AND exact unfiltered +-3
  3-wave bispectra inside 1_C^3 = 1_C across 12 physical C_7 codes vs G1-PT (C5^4 Product &
  Non-Product Prefix Tree) and BOTH TOL_Rand & greedy-smoothed TOL_Filt, isolating which
  nonlinear C_7 mechanism genuinely survives every permanent filter.

Strictly obeys Cycle 15 Unanimous Kills K15-1..K15-4 (ZERO cavity K(C), ZERO raw 1_{S(C)}
idempotency, ZERO sealed W32.3/DSW/Upsilon recompute, ZERO global shift-void Z_nl(U)).
"""

import json
import math
import os
import time
import numpy as np

os.environ.setdefault("OMP_NUM_THREADS", "7")

OUT_BASE = "/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle15_quorum"
os.makedirs(OUT_BASE, exist_ok=True)
DEFENSIVE_ALERT_THRESHOLD = 3.258840750759

TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
TH5 = math.sqrt(5.0)
A_STAR_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
A2_7 = -1.0 / (2.0 * math.cos(4.0 * math.pi / 7.0))
A_STAR_5 = 1.0 / (2.0 * math.cos(math.pi / 5.0))


def verify_cycle_independent(coords, mod_m):
    arr = np.array(coords, dtype=np.int64) % mod_m
    M, d = arr.shape
    assert len(set(map(tuple, arr.tolist()))) == M
    for i in range(M):
        diffs = (arr[i + 1:] - arr[i]) % mod_m
        adj = (diffs == 0) | (diffs == 1) | (diffs == mod_m - 1)
        if np.any(np.all(adj, axis=1)):
            raise AssertionError(f"Dependent pair in C_{mod_m}^{d} at {i}")
    return arr


def conv_prod_grid(ind_grid, t_val, mod_m):
    d = ind_grid.ndim
    k1d = np.zeros(mod_m, dtype=np.float64)
    k1d[0] = 1.0
    k1d[1] = t_val
    k1d[-1] = t_val
    hk = np.fft.fft(k1d).real
    fh = hk
    for _ in range(d - 1):
        fh = np.multiply.outer(fh, hk)
    return np.fft.ifftn(np.fft.fftn(ind_grid) * fh).real


def build_tol_filt_d5(grid5, seed=20261501):
    """Build greedy-L_{a_*}-smoothed non-independent TOL_Filt_d5_M400 control (matching #223 Frontier trap!)."""
    rng = np.random.default_rng(seed)
    N5 = 7 ** 5
    ind = np.zeros((7,) * 5, dtype=np.float64)
    chosen = rng.choice(N5, size=400, replace=False)
    for cid in chosen:
        ind[tuple(int(x) for x in grid5[cid])] = 1.0
    # 60 greedy swaps reducing sum L_{a_*}(u)^2 (smooths L_{a_*} while keeping non-independence!)
    cur_set = set(int(x) for x in chosen)
    for _ in range(80):
        La = conv_prod_grid(ind, A_STAR_7, 7)
        # Find highest-La chosen point and lowest-La unchosen point
        c_list = list(cur_set)
        c_vals = np.array([La[tuple(int(x) for x in grid5[c])] for c in c_list])
        worst_c = c_list[int(np.argmax(c_vals))]
        # Sample 120 unchosen candidates and pick lowest La
        cand_ids = [int(x) for x in rng.integers(0, N5, size=120) if int(x) not in cur_set]
        if not cand_ids:
            continue
        u_vals = np.array([La[tuple(int(x) for x in grid5[c])] for c in cand_ids])
        best_u = cand_ids[int(np.argmin(u_vals))]
        if u_vals.min() + 0.05 < c_vals.max():
            ind[tuple(int(x) for x in grid5[worst_c])] = 0.0
            ind[tuple(int(x) for x in grid5[best_u])] = 1.0
            cur_set.remove(worst_c)
            cur_set.add(best_u)
    return [grid5[c].tolist() for c in sorted(cur_set)]


def load_cycle15_codes():
    codes = []

    # 1. Exact C7^3_opt33 (33 vertices)
    with open("/home/callard/shannon/external/c7_proof_bundle/certificates/witness_k3_33.json") as f:
        w3_data = json.load(f)
    w3 = w3_data["words"] if isinstance(w3_data, dict) and "words" in w3_data else w3_data
    codes.append(("C7^3_opt33", 7, 3, [[int(z) % 7 for z in row] for row in w3], True))

    # 2. euler_d4_108
    with open("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/euler_d4_108.json") as f:
        codes.append(("euler_d4_108", 7, 4, json.load(f)["vertices"], True))

    # 3. Exact EF[5,3]_7
    grid5 = np.zeros((7 ** 5, 5), dtype=np.int64)
    idx5 = np.arange(7 ** 5, dtype=np.int64)
    for j in range(4, -1, -1):
        grid5[:, j] = idx5 % 7
        idx5 //= 7
    ef5 = None
    for a1 in range(1, 7):
        for a2 in range(1, 7):
            for b1 in range(1, 7):
                for b2 in range(1, 7):
                    H = np.array([[1, 0, 1, a1, a2], [0, 1, 2, b1, b2]], dtype=np.int64)
                    syn = (grid5 @ H.T) % 7
                    cw = grid5[(syn[:, 0] == 0) & (syn[:, 1] == 0)]
                    if int(np.sum(np.all(np.minimum(cw, 7 - cw) <= 1, axis=1))) == 1:
                        ef5 = cw.tolist()
                        break
                if ef5:
                    break
            if ef5:
                break
        if ef5:
            break
    codes.append(("EF_5_3_7_astar", 7, 5, ef5, True))

    # 4. Cycle 10/11/12 quiet nonlinear forged C_7 codes (9 codes -> 12 total physical C_7!)
    with open("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle10_endgame/forge10a_nonlinear_y2_cumulant_xray.json") as f:
        for r in json.load(f)["adversarial_y2_forged"]:
            if r["name"] in ("AdvY2_QuietNL_d5_M325", "AdvY2_QuietNL_d5_M305", "AdvY2_MaxK10_Quiet_d5_M315", "AdvY2_MinM10_d4_M96"):
                codes.append((r["name"], 7, r["d"], r["coords"], True))
    with open("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle11_quorum/forge11a_galois_triad_and_mirror_atom.json") as f:
        for r in json.load(f)["adversarial_q1_q2_forged"]:
            codes.append((r["name"], 7, r["d"], r["coords"], True))
    with open("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle12_quorum/forge12a_option12a_subcube_and_z3_adversaries.json") as f:
        for r in json.load(f)["forged_option12a_adversaries"]:
            codes.append((r["name"], 7, r["d"], r["coords"], True))

    # 5. C_5 Gate G1 & G1-PT controls
    I5 = [(0, 0), (1, 2), (2, 4), (3, 1), (4, 3)]
    c5_prod = [list(a + b) for a in I5 for b in I5]
    codes.append(("C5^4_Product_I5x2", 5, 4, c5_prod, True))

    shifts = [(0, 0), (1, 0), (2, 3), (3, 1), (4, 2)]
    flips = [1, 1, -1, 1, -1]
    c5_tree = [
        [a[0], a[1], (flips[idx_a] * bx + shifts[idx_a][0]) % 5, (by + shifts[idx_a][1]) % 5]
        for idx_a, a in enumerate(I5) for bx, by in I5
    ]
    codes.append(("C5^4_NonProd_PrefixTree", 5, 4, c5_tree, True))

    # 6. TOLERANCE Controls: TOL_Rand AND greedy-L_{a_*}-smoothed TOL_Filt!
    rng_r = np.random.default_rng(20261400)
    tol_rand = grid5[rng_r.choice(7 ** 5, size=400, replace=False)].tolist()
    codes.append(("TOL_Rand_d5_M400", 7, 5, tol_rand, False))
    codes.append(("TOL_Filt_d5_M400", 7, 5, build_tol_filt_d5(grid5), False))

    return codes


def analyze_15b1a_fiber_exclusion(arr, mod_m, must_ind):
    """Part A (15-B1a): Nonlinear Coordinate-Split Fiber-Exclusion Gram & Schrijver Pushforward!
    Splits [d] = A cup {ax} (|A| = d - 1, |B| = 1) across ALL d axes ax in [0..d-1]:
      - Verifies neighboring-fiber exclusion: (C_b - C_{b'}) cap {-1,0,1}^{d-1} == empty for |b - b'|_cyc == 1!
      - Builds exact 1-step indicator overlap G_lam(b, b') = <1_{C_b}, 1_{C_{b'}} * mu_lam>
        (EXACTLY ZERO on adjacent fibers |b - b'| = 1 and diagonal |C_b| * mu_lam(0)^{d-1}!)
      - Builds exact smoothed-cloud PSD Gram K_lam(b, b') = <1_{C_b} * mu_lam, 1_{C_{b'}} * mu_lam>
        for lam in {1/2, a_*}!
      - Measures:
        * Exact fiber balance std(|C_b|) / mean(|C_b|),
        * Exact G_{a_*} pushforward ratio R_G := (1^T G_{a_*} 1) / Tr(G_{a_*}) (vs vartheta(C_m)!),
        * Exact 1D DFT spectral energy of K_{a_*} and K_{1/2} on Perron mode (k=3 on C_7, k=2 on C_5)
          vs non-Perron modes (k=1, 2 on C_7; k=1 on C_5)!
    """
    M, d = arr.shape
    a_star = A_STAR_7 if mod_m == 7 else A_STAR_5
    z_astar = 1.0 + 2.0 * a_star
    perron_k = 3 if mod_m == 7 else 2

    axis_reports = []
    for ax in range(d):
        A_cols = [j for j in range(d) if j != ax]
        dA = d - 1
        shapeA = (mod_m,) * dA

        # Build fiber indicators ind_b on Z_m^{d-1}
        fib_inds = np.zeros((mod_m,) + shapeA, dtype=np.float64)
        fib_sizes = np.zeros(mod_m, dtype=np.int64)
        for row in arr:
            b = int(row[ax])
            a_pt = tuple(int(row[j]) for j in A_cols)
            fib_inds[(b,) + a_pt] = 1.0
            fib_sizes[b] += 1

        # Convolve each fiber with mu_{a_*} and mu_{1/2} on Z_m^{d-1}
        k_ast = np.zeros(mod_m, dtype=np.float64); k_ast[0] = 1.0 / z_astar; k_ast[1] = a_star / z_astar; k_ast[-1] = a_star / z_astar
        k_half = np.zeros(mod_m, dtype=np.float64); k_half[0] = 0.5; k_half[1] = 0.25; k_half[-1] = 0.25
        hk_ast = np.fft.fft(k_ast).real
        hk_half = np.fft.fft(k_half).real
        fh_ast = hk_ast
        fh_half = hk_half
        for _ in range(dA - 1):
            fh_ast = np.multiply.outer(fh_ast, hk_ast)
            fh_half = np.multiply.outer(fh_half, hk_half)

        sm_ast = np.empty_like(fib_inds)
        sm_half = np.empty_like(fib_inds)
        for b in range(mod_m):
            fb_fft = np.fft.fftn(fib_inds[b])
            sm_ast[b] = np.fft.ifftn(fb_fft * fh_ast).real
            sm_half[b] = np.fft.ifftn(fb_fft * fh_half).real

        # Flatten for exact Gram & overlap products
        F_flat = fib_inds.reshape(mod_m, -1)
        A_flat = sm_ast.reshape(mod_m, -1)
        H_flat = sm_half.reshape(mod_m, -1)

        G_ast = F_flat @ A_flat.T        # G_{a_*}(b, b') = <1_{C_b}, 1_{C_{b'}} * mu_{a_*}>
        K_ast = A_flat @ A_flat.T        # K_{a_*}(b, b') = <1_{C_b} * mu_{a_*}, 1_{C_{b'}} * mu_{a_*}>
        K_half = H_flat @ H_flat.T

        # Check exact neighboring-fiber exclusion: G_ast[b, (b+1)%m] == 0!
        adj_max_viol = max(abs(float(G_ast[b, (b + 1) % mod_m])) for b in range(mod_m))
        if must_ind:
            assert adj_max_viol < 1e-11, f"Neighboring fiber exclusion violated: {adj_max_viol}"
            # Also verify diagonal equals |C_b| * (1/z_astar)^{d-1}
            diag_exp = fib_sizes * ((1.0 / z_astar) ** dA)
            assert np.max(np.abs(np.diag(G_ast) - diag_exp)) < 1e-11

        # Pushforward ratio R_G = (1^T G_{a_*} 1) / Tr(G_{a_*})
        # Note: since G_{a_*} >= 0 and G_{a_*}[b, b+-1] = 0, its row-sum/diag ratio reflects the 1D quotient weight!
        tr_G = float(np.trace(G_ast))
        sum_G = float(np.sum(G_ast))
        R_G = sum_G / tr_G if tr_G > 0 else 0.0

        # Exact circulant-averaged profile g_k(s) = mean_b K(b, b+s) and its 1D DFT spectrum!
        prof_Kast = np.array([np.mean([K_ast[b, (b + s) % mod_m] for b in range(mod_m)]) for s in range(mod_m)])
        prof_Khalf = np.array([np.mean([K_half[b, (b + s) % mod_m] for b in range(mod_m)]) for s in range(mod_m)])
        spec_Kast = np.fft.fft(prof_Kast).real
        spec_Khalf = np.fft.fft(prof_Khalf).real
        # Non-DC spectral energy fraction on Perron mode +-perron_k!
        nz_ast = float(np.sum(spec_Kast[1:]))
        nz_half = float(np.sum(spec_Khalf[1:]))
        perr_frac_Kast = float(2.0 * spec_Kast[perron_k] / nz_ast) if nz_ast > 1e-15 else 0.0
        perr_frac_Khalf = float(2.0 * spec_Khalf[perron_k] / nz_half) if nz_half > 1e-15 else 0.0
        # Exact ratio of max eigenvalue of normalized K_{a_*} to trace
        eig_Kast = np.linalg.eigvalsh(K_ast)
        # Adjacent-pair smoothed overlap fraction in K_{a_*}: mean_{b} K_{a_*}(b, b+1) / mean_b K_{a_*}(b, b)
        adj_ov_Kast = float(prof_Kast[1] / prof_Kast[0]) if prof_Kast[0] > 0 else 0.0

        axis_reports.append({
            "axis": ax,
            "adj_exclusion_max_viol": adj_max_viol,
            "fiber_size_cv": float(np.std(fib_sizes) / np.mean(fib_sizes)),
            "R_G_pushforward": R_G,
            "Kast_perron_nz_frac": perr_frac_Kast,
            "Khalf_perron_nz_frac": perr_frac_Khalf,
            "Kast_adj_overlap_ratio": adj_ov_Kast,
            "Kast_min_eig_over_max": float(eig_Kast[0] / eig_Kast[-1]) if eig_Kast[-1] > 0 else 0.0,
        })

    return {
        "adj_exclusion_max_viol_all_axes": max(r["adj_exclusion_max_viol"] for r in axis_reports),
        "fiber_cv_mean": float(np.mean([r["fiber_size_cv"] for r in axis_reports])),
        "R_G_pushforward_mean": float(np.mean([r["R_G_pushforward"] for r in axis_reports])),
        "R_G_pushforward_max": max(r["R_G_pushforward"] for r in axis_reports),
        "Kast_perron_nz_frac_mean": float(np.mean([r["Kast_perron_nz_frac"] for r in axis_reports])),
        "Khalf_perron_nz_frac_mean": float(np.mean([r["Khalf_perron_nz_frac"] for r in axis_reports])),
        "Kast_adj_overlap_mean": float(np.mean([r["Kast_adj_overlap_ratio"] for r in axis_reports])),
        "axes": axis_reports,
    }


def analyze_15b1b_unfiltered_bispectrum(arr, mod_m):
    r"""Part B (15-B1b): EXACT Unfiltered 3-Wave Bispectrum Inside 1_C^3 = 1_C (ZERO 0.1981 Low-Pass!).
    Decomposes exact Parseval identity:
      sum_x 1_C(x)^3 == |C|
    across disjoint Fourier shells (F_0 DC, F_P pure Perron {0,+-perr}^d\{0},
    F_M mixed Perron+non-Perron, F_N zero-Perron {0,+-non_perr}^d\{0})
    via exact spatial triple products sum_x F_a(x) F_b(x) F_c(x) / |C|!
    On C_7 ALSO decomposes the C_7-exclusive 3-frequency triad sectors:
      - T(3,3,1): sum F_{pure3}^2 * F_{pure1} / |C|   (Perron-Perron-1 triad)
      - T(3,2,2): sum F_{pure3} * F_{pure2}^2 / |C|   (C_7-EXCLUSIVE Perron-2-2 triad! ZERO C_5 analog!)
      - T(3,2,1): sum F_{pure3} * F_{pure2} * F_{pure1} / |C| (C_7-EXCLUSIVE 3-2-1 triad!)
    """
    M, d = arr.shape
    shape = (mod_m,) * d
    ind = np.zeros(shape, dtype=np.float64)
    for row in arr:
        ind[tuple(int(x) for x in row)] = 1.0

    F_hat = np.fft.fftn(ind)
    # Build frequency coordinate grids on Z_m^d
    axes_g = np.meshgrid(*([np.arange(mod_m, dtype=np.int64)] * d), indexing="ij")
    freq_cd = np.stack([np.minimum(g, mod_m - g) for g in axes_g], axis=-1)  # values in {0, 1, 2} (C5) or {0, 1, 2, 3} (C7)

    perr_val = 3 if mod_m == 7 else 2
    is_dc = np.all(freq_cd == 0, axis=-1)
    has_perr = np.any(freq_cd == perr_val, axis=-1)
    has_nonperr = np.any((freq_cd > 0) & (freq_cd < perr_val), axis=-1)

    mask_0 = is_dc
    mask_P = (~is_dc) & has_perr & (~has_nonperr)   # pure Perron {0, +-perr}^d \ {0}
    mask_M = has_perr & has_nonperr                 # mixed Perron + non-Perron (mix1!)
    mask_N = (~is_dc) & (~has_perr) & has_nonperr   # zero Perron (support of f_0!)
    assert int(np.sum(mask_0) + np.sum(mask_P) + np.sum(mask_M) + np.sum(mask_N)) == (mod_m ** d)

    def inv_shell(mask):
        return np.fft.ifftn(np.where(mask, F_hat, 0.0)).real

    F0 = inv_shell(mask_0)
    FP = inv_shell(mask_P)
    FM = inv_shell(mask_M)
    FN = inv_shell(mask_N)

    # Verify exact spatial reconstruction 1_C == F0 + FP + FM + FN and cube identity sum (F0+FP+FM+FN)^3 == M!
    recon_err = float(np.max(np.abs((F0 + FP + FM + FN) - ind)))
    assert recon_err < 1e-11

    # Exact 2-point Parseval energy fractions (non-DC)
    eP = float(np.sum(FP * FP))
    eM = float(np.sum(FM * FM))
    eN = float(np.sum(FN * FN))
    e_tot_nz = eP + eM + eN

    # Exact 10 unordered triple-coupling contributions to (1/|C|) sum_x 1_C(x)^3 == 1.000000!
    # Include multinomial weights (1 for aaa, 3 for aab, 6 for abc) so all 10 terms sum EXACTLY to 1.0!
    shells = [("0", F0), ("P", FP), ("M", FM), ("N", FN)]
    triples = {}
    tot_sum = 0.0
    for i in range(4):
        for j in range(i, 4):
            for k in range(j, 4):
                mult = 1 if (i == j == k) else (3 if (i == j or j == k) else 6)
                lbl = f"{shells[i][0]}{shells[j][0]}{shells[k][0]}"
                val = mult * float(np.sum(shells[i][1] * shells[j][1] * shells[k][1])) / float(M)
                triples[lbl] = val
                tot_sum += val
    cube_id_err = abs(tot_sum - 1.0)
    assert cube_id_err < 1e-10, f"Cube idempotency err: {cube_id_err}"

    # C_7-exclusive pure 3-frequency-class triads (ZERO C_5 analog for 3-2-2 and 3-2-1!)
    c7_triads = None
    if mod_m == 7:
        has1 = np.any(freq_cd == 1, axis=-1)
        has2 = np.any(freq_cd == 2, axis=-1)
        has3 = np.any(freq_cd == 3, axis=-1)
        m_p1 = (~is_dc) & has1 & (~has2) & (~has3)
        m_p2 = (~is_dc) & has2 & (~has1) & (~has3)
        m_p3 = (~is_dc) & has3 & (~has1) & (~has2)
        F_p1 = inv_shell(m_p1)
        F_p2 = inv_shell(m_p2)
        F_p3 = inv_shell(m_p3)
        c7_triads = {
            "T_331_norm": 3.0 * float(np.sum(F_p3 * F_p3 * F_p1)) / float(M),
            "T_322_norm_C7_EXCL": 3.0 * float(np.sum(F_p3 * F_p2 * F_p2)) / float(M),
            "T_321_norm_C7_EXCL": 6.0 * float(np.sum(F_p3 * F_p2 * F_p1)) / float(M),
            "T_112_norm": 3.0 * float(np.sum(F_p1 * F_p1 * F_p2)) / float(M),
            "E_p1_frac": float(np.sum(F_p1 * F_p1)) / e_tot_nz,
            "E_p2_frac": float(np.sum(F_p2 * F_p2)) / e_tot_nz,
            "E_p3_frac": float(np.sum(F_p3 * F_p3)) / e_tot_nz,
        }

    # Exact edge-annihilation verification: (1_C * 1_C)|_E == 0 (for physical codes!)
    # Check sum_{x in C} (L_1(x) - 1) == 0 where L_1 is box convolution!
    box_c = np.rint(conv_prod_grid(ind, 1.0, mod_m)).astype(np.int64)
    edge_conflicts = int(np.sum(box_c[ind > 0.5] - 1)) // 2

    return {
        "cube_idempotency_err": cube_id_err,
        "edge_conflicts": edge_conflicts,
        "energy_frac_P_pure_perron": eP / e_tot_nz,
        "energy_frac_M_mix_perron": eM / e_tot_nz,
        "energy_frac_N_zero_perron": eN / e_tot_nz,
        "triples_sum_to_1": triples,
        "c7_exclusive_triads": c7_triads,
    }


def main():
    t0 = time.time()
    print("=== Stage 26 Cycle 15 — Hat 1 Option 15-B1 Nonlinear Fiber-Exclusion & Unfiltered 3-Wave Bispectrum X-Ray ===\n", flush=True)
    codes = load_cycle15_codes()
    print(f"Loaded {len(codes)} codes (12 physical C_7 + 2 C_5^4 G1-PT controls + 2 TOL_Rand/TOL_Filt controls).\n", flush=True)

    hdr1 = (
        f"  {'Code Name':32s} | {'m,d,M':10s} | {'AdjViol':7s} | {'R_G':7s} | {'K*Perr%':7s} | "
        f"{'E_M%':6s} | {'T_MMM':>7s} | {'T_PMM':>7s} | {'T_PPN':>7s} | {'T_322':>7s}"
    )
    print(hdr1, flush=True)
    print("  " + "-" * (len(hdr1) - 2), flush=True)

    records = []
    max_c7_rate = 0.0
    for nm, mod_m, d, coords, must_ind in codes:
        if must_ind:
            arr = verify_cycle_independent(coords, mod_m)
        else:
            arr = np.array(coords, dtype=np.int64) % mod_m
        M = arr.shape[0]
        rate = M ** (1.0 / d)
        if mod_m == 7 and must_ind:
            max_c7_rate = max(max_c7_rate, rate)
            assert rate <= DEFENSIVE_ALERT_THRESHOLD

        fib = analyze_15b1a_fiber_exclusion(arr, mod_m, must_ind)
        bisp = analyze_15b1b_unfiltered_bispectrum(arr, mod_m)
        if must_ind:
            assert bisp["edge_conflicts"] == 0
        else:
            assert bisp["edge_conflicts"] > 0 and fib["adj_exclusion_max_viol_all_axes"] > 1e-6

        tr = bisp["triples_sum_to_1"]
        t322 = f"{bisp['c7_exclusive_triads']['T_322_norm_C7_EXCL']:+7.4f}" if bisp["c7_exclusive_triads"] else "     --"
        print(
            f"  {nm:32s} | {mod_m},{d},{M:3d}   | {fib['adj_exclusion_max_viol_all_axes']:7.4f} | "
            f"{fib['R_G_pushforward_mean']:7.4f} | {100*fib['Kast_perron_nz_frac_mean']:6.2f}% | "
            f"{100*bisp['energy_frac_M_mix_perron']:5.1f}% | {tr['MMM']:+7.4f} | {tr['PMM']:+7.4f} | "
            f"{tr['PPN']:+7.4f} | {t322}",
            flush=True,
        )
        records.append({
            "name": nm, "mod_m": mod_m, "d": d, "M": M, "rate": rate,
            "must_be_indep": must_ind,
            "part_a_fiber_exclusion": fib,
            "part_b_unfiltered_bispectrum": bisp,
        })

    out = {
        "cycle": 15,
        "module": "forge15a_option15b_fiber_and_bispectrum",
        "elapsed_sec": round(time.time() - t0, 3),
        "defensive_alert": bool(max_c7_rate > DEFENSIVE_ALERT_THRESHOLD),
        "max_c7_rate_seen": max_c7_rate,
        "codes": records,
    }
    out_path = os.path.join(OUT_BASE, "forge15a_option15b_fiber_and_bispectrum.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\n[DONE] Saved {out_path} in {out['elapsed_sec']:.2f}s (max_c7_rate={max_c7_rate:.6f}, defensive_alert={out['defensive_alert']})", flush=True)


if __name__ == "__main__":
    main()
