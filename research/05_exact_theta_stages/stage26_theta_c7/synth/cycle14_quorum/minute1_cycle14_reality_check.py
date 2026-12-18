r"""
Stage 26 Cycle 14 — Stage 1 Minute-1 Killer Reality Checks (`cross-field-synth`).
Runs BEFORE ANY Phase-3 compute (`CUDA_VISIBLE_DEVICES=""`, <= 4T, `-B -W error`):

  Check 1(a): Exact Helly-2 3-Word & Fixed-k Dilution Theorem (`oid=196` vs d_H > D_n expurgation!)
              + exact B_d-symmetric Delsarte LP for theta'(C_7^d, d_H >= 4) on d = 4..7!
  Check 1(b): Macroscopic Helly-2 m-Clique Packing (m = e^{Omega(n)}) vs Guard G1-PT (C_5 prefix trees)
              AND vs TOLERANCE.md random non-independent sets (exposing what MUST be coupled!).
  Check 2:    Option 14-B Final 11.76% Delta_2 Interior Island Sharp Pre-Flight:
              (i) exact 606/5,151 island & V_rand unsigned impossibility wall;
              (ii) exact Thm S26-C10-1 Galois K_7-PSD (edge-free!) test on all 606 island points;
              (iii) exact EF[5,3]_7 signed vs unsigned 3-block anatomy & signed S_w(M) check!
"""
from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path

import mpmath as mp
import numpy as np
from scipy.optimize import linprog

ROOT = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7")
OUT_PATH = ROOT / "synth" / "cycle14_quorum" / "minute1_cycle14_reality_check_out.json"


def check_1a_helly2_dilution_and_expurgated_lp() -> dict:
    mp.mp.dps = 60
    mp.iv.dps = 50
    pi = mp.iv.pi
    a_star = 1 / (2 * mp.iv.cos(pi / 7))
    v7 = 7 / (1 + 2 * a_star)
    a_f = float(mp.mpf(a_star._mpi_[0]))
    v7_f = float(mp.mpf(v7._mpi_[0]))

    # 1. Exhaustive classification of ALL 3-word a_*-quiet overloads (1 <= h1 <= h2 <= h3) with all pairs quiet!
    # A pair at distances (h_i, h_j) from u is a_*-quiet iff a_*^{h_i} + a_*^{h_j} <= 1 (i.e. NOT (1, 1)).
    overloads_3 = []
    for h1 in range(1, 8):
        for h2 in range(h1, 8):
            if a_f**h1 + a_f**h2 > 1.0:
                continue  # pair already violates a_*-quietness!
            for h3 in range(h2, 8):
                val = a_f**h1 + a_f**h2 + a_f**h3
                if val > 1.0:
                    overloads_3.append({"h": [h1, h2, h3], "load": round(val, 8), "max_min_pair_dH": h1 + h2})
    assert [o["h"] for o in overloads_3] == [[1, 2, 2], [1, 2, 3]]
    val_3a2 = float(mp.mpf((3 * a_star**2)._mpi_[1]))
    val_a_2a3 = float(mp.mpf((a_star + 2 * a_star**3)._mpi_[1]))
    val_a_a2_a4 = float(mp.mpf((a_star + a_star**2 + a_star**4)._mpi_[1]))
    assert val_3a2 < 1.0 and val_a_2a3 < 1.0 and val_a_a2_a4 < 1.0

    # Fixed-k annihilation threshold D(k): if pairwise d_H >= D, at most one word has h <= (D-1)//2
    # and all other (k-1) words have h >= ceil(D/2). Check worst-case load a_*^1 + (k-1)*a_*^{D-1} vs a_*^h + (k-1)*a_*^{D-h}:
    # Since h_1 + h_j >= D for j >= 2, max of a_*^{h_1} + (k-1) a_*^{D - h_1} over h_1 in [1, D//2] is at h_1=1 or h_1=D//2!
    fixed_k_thresholds = {}
    for k in (3, 4, 5, 6, 8, 10):
        for D in range(2, 30):
            worst = max(a_f**h1 + (k - 1) * (a_f ** max(D - h1, h1)) for h1 in range(1, D // 2 + 1))
            if worst < 1.0:
                fixed_k_thresholds[f"k={k}"] = {"D_annihilate": D, "max_load_at_D": round(worst, 6)}
                break

    # 2. Exact B_d-symmetric Schrijver theta'(C_7^d, d_H >= 4) LP for d = 4, 5, 6, 7!
    # Variables: f(shape) >= 0 on sorted folded shapes s in {0,1,2,3}^d with f(0..0) = 1,
    # f(shape) = 0 if confusable (max(s) <= 1 and nonzero) OR if Hamming weight nnz(s) <= 3!
    # PSD constraint: sum_{s} f(s) * K_d(freq_shape, s) >= 0 for every frequency shape!
    cos7 = np.array([math.cos(2 * math.pi * k / 7) for k in range(7)])
    lp_expurg = {}
    for d in (4, 5, 6, 7, 8):
        shapes = list(itertools.combinations_with_replacement(range(4), d))
        n_sh = len(shapes)
        sh_to_idx = {sh: i for i, sh in enumerate(shapes)}
        # Orbit size of each sorted folded shape s in Z_7^d:
        # d! / prod(mult!) * 2^{nnz(s)}
        orbit_sz = np.zeros(n_sh)
        for idx, sh in enumerate(shapes):
            mults = [sh.count(v) for v in range(4)]
            nnz = d - mults[0]
            sz = math.factorial(d)
            for m in mults:
                sz //= math.factorial(m)
            orbit_sz[idx] = sz * (2**nnz)
        assert int(round(np.sum(orbit_sz))) == 7**d

        # Build exact character matrix C[freq_idx, phys_idx] = sum_{x in orbit(phys)} cos(2pi * freq . x / 7):
        # Compute via dynamic programming / 1D factorization over sorted shapes? Even cleaner:
        # for each freq f (fixed representative in {0,1,2,3}^d) and phys shape s, sum over all signed permutations of s!
        # Since d <= 7, number of distinct permutations of a shape is <= 7!/...; or use polynomial expansion:
        # For fixed freq f = (f_1..f_d), prod_{r=1}^d (sum_{v=0}^3 c_r(v) z_v) has coeff of z_0^{m0} z_1^{m1} z_2^{m2} z_3^{m3}
        # equal to (1 / mults!) * sum_{x in orbit(s)} cos(2pi f.x / 7)!!
        # WAIT: THAT'S GENIUS AND O(n_sh^2 * d)!!
        # For fixed f, at coordinate r, a value with folded dist v contributes:
        #   v=0: 1; v=1: 2*cos(2pi f_r * 1 / 7); v=2: 2*cos(2pi f_r * 2 / 7); v=3: 2*cos(2pi f_r * 3 / 7)!
        # Multiplying these d linear forms in (z_0, z_1, z_2, z_3) gives ALL shape character sums simultaneously in 1 ms!!
        C_mat = np.zeros((n_sh, n_sh))
        for fi, f_sh in enumerate(shapes):
            poly = {(0, 0, 0, 0): 1.0}
            for fr in f_sh:
                w0 = 1.0
                w1 = 2.0 * cos7[(fr * 1) % 7]
                w2 = 2.0 * cos7[(fr * 2) % 7]
                w3 = 2.0 * cos7[(fr * 3) % 7]
                nxt: dict[tuple[int, int, int, int], float] = {}
                for (m0, m1, m2, m3), val in poly.items():
                    nxt[(m0 + 1, m1, m2, m3)] = nxt.get((m0 + 1, m1, m2, m3), 0.0) + val * w0
                    nxt[(m0, m1 + 1, m2, m3)] = nxt.get((m0, m1 + 1, m2, m3), 0.0) + val * w1
                    nxt[(m0, m1, m2 + 1, m3)] = nxt.get((m0, m1, m2 + 1, m3), 0.0) + val * w2
                    nxt[(m0, m1, m2, m3 + 1)] = nxt.get((m0, m1, m2, m3 + 1), 0.0) + val * w3
                poly = nxt
            for si, s_sh in enumerate(shapes):
                m_tup = (s_sh.count(0), s_sh.count(1), s_sh.count(2), s_sh.count(3))
                C_mat[fi, si] = poly[m_tup]

        # Test LP for min_dH in (1 [standard theta'], 4 [kills ALL 3-word quiet overloads!]):
        res_d = {}
        for min_dh in (1, 4):
            bounds = []
            for idx, sh in enumerate(shapes):
                nnz = d - sh.count(0)
                if nnz == 0:
                    bounds.append((1.0, 1.0))
                elif max(sh) <= 1 or nnz < min_dh:
                    bounds.append((0.0, 0.0))
                else:
                    bounds.append((0.0, None))
            # Maximize sum_s orbit_sz[s] * f[s] s.t. -C_mat @ f <= 0:
            sol = linprog(c=-orbit_sz, A_ub=-C_mat, b_ub=np.zeros(n_sh), bounds=bounds, method="highs")
            assert sol.success
            opt = float(-sol.fun)
            res_d[f"dH>={min_dh}"] = {"M": round(opt, 6), "root": round(opt ** (1.0 / d), 6)}
        lp_expurg[f"d={d}"] = res_d

    return {
        "three_word_quiet_overloads": overloads_3,
        "3_a_star_sq": round(val_3a2, 8),
        "a_plus_2a3": round(val_a_2a3, 8),
        "a_plus_a2_plus_a4": round(val_a_a2_a4, 8),
        "fixed_k_dH_annihilation": fixed_k_thresholds,
        "theta_prime_expurgated_dH4": lp_expurg,
        "theta7": round(v7_f, 8),
    }


def check_1b_macroscopic_helly2_cliques() -> dict:
    a7 = 1.0 / (2.0 * math.cos(math.pi / 7))
    v7 = 7.0 / (1.0 + 2.0 * a7)
    A2 = 1.0 / (2.0 * math.cos(3.0 * math.pi / 7))
    a5 = (math.sqrt(5.0) - 1.0) / 2.0
    v5 = math.sqrt(5.0)

    # Exact asymptotic exponential rates for Macroscopic Helly-2 vs Guard G1-PT (C_5) vs TOLERANCE:
    c5_clique_rate = v5              # H_cov(C) = K_{|C|} on C_5!
    c5_max_ball_I5 = math.sqrt(2.0)  # Exact max_y |I_5^m cap B_y| = 2^{n/2}!
    c7_avg_cov_deg = 5.0 * v7 / 7.0  # 2.369762^n
    c7_avg_ball = 3.0 * v7 / 7.0     # 1.421857^n
    c7_quiet_ball_ub = 1.0 / a7      # 1.801938^n (from sum_{x in K} a_*^{h} <= 1!)

    # Explicit finite-code measurements on C5^4_PrefixTree, EF53_d5_M343, AdvY2_QuietNL_d5_M325, & TOLERANCE RandNonIndep_d5_M400!
    def analyze_code(q: int, coords: np.ndarray, is_c7: bool) -> dict:
        d = coords.shape[1]
        M = len(coords)
        # Compute max_y |C cap B_y| via fast box convolution:
        ind = np.zeros((q,) * d, dtype=int)
        for pt in coords:
            ind[tuple(pt)] += 1
        ball = ind.copy()
        for ax in range(d):
            ball = ball + np.roll(ball, 1, axis=ax) + np.roll(ball, -1, axis=ax)
        max_ball = int(np.max(ball))

        # Compute co-visibility adjacency matrix (l_inf dist <= 2):
        diff = (coords[:, None, :] - coords[None, :, :]) % q
        dist = np.minimum(diff, q - diff)
        linf = np.max(dist, axis=2)
        cov_adj = (linf <= 2)
        np.fill_diagonal(cov_adj, False)
        avg_cov_deg = float(np.mean(np.sum(cov_adj, axis=1)))
        # Verify on C_5 whether cov_adj is complete (clique size == M!):
        is_complete = bool(np.all(cov_adj | np.eye(M, dtype=bool)))
        # Compute Y2|_C max on C_7:
        y2_on_c_max = None
        if is_c7:
            k2 = np.array([1.0, A2, 0.0, 0.0, 0.0, 0.0, A2])
            y2 = ind.astype(float)
            for ax in range(d):
                y2 = y2 + A2 * (np.roll(y2, 1, axis=ax) + np.roll(y2, -1, axis=ax))
            y2_on_c_max = round(float(np.max(y2[tuple(coords.T)])), 4)
        # Check physical edges (linf == 1):
        n_edges = int(np.sum(linf == 1)) // 2
        return {
            "q": q, "d": d, "M": M, "n_edges": n_edges,
            "max_ball_size": max_ball, "max_ball_root": round(max_ball ** (1.0 / d), 4),
            "avg_cov_deg": round(avg_cov_deg, 2), "avg_cov_deg_root": round(avg_cov_deg ** (1.0 / d), 4),
            "H_cov_complete": is_complete,
            "Y2_on_C_max": y2_on_c_max,
        }

    rng = np.random.default_rng(1414)
    shifts = rng.integers(0, 5, size=(5, 2))
    C5_4 = np.array([(x, (2 * x) % 5, (y + int(shifts[x, 0])) % 5, (2 * y + int(shifts[x, 1])) % 5)
                     for x in range(5) for y in range(5)], dtype=int)
    C_ef = (np.indices((7, 7, 7)).reshape(3, -1).T @ np.array([[-1, -2, 1, 0, 0], [-1, -4, 0, 1, 0], [-3, -1, 0, 0, 1]], dtype=int)) % 7
    f10a = json.loads((ROOT / "primal" / "cycle10_endgame" / "forge10a_nonlinear_y2_cumulant_xray.json").read_text())
    C_qnl = np.array(next(r for r in f10a["adversarial_y2_forged"] if r["name"] == "AdvY2_QuietNL_d5_M325")["coords"], dtype=int) % 7
    idx_r = rng.choice(7**5, size=400, replace=False)
    C_rand = np.array([(idx // 2401, (idx // 343) % 7, (idx // 49) % 7, (idx // 7) % 7, idx % 7) for idx in idx_r], dtype=int)

    return {
        "asymptotic_rates": {
            "C5_omega_Hcov": round(c5_clique_rate, 6),
            "C5_max_ball_I5": round(c5_max_ball_I5, 6),
            "C7_avg_cov_deg": round(c7_avg_cov_deg, 6),
            "C7_avg_ball": round(c7_avg_ball, 6),
            "C7_quiet_ball_ub_inv_astar": round(c7_quiet_ball_ub, 6),
        },
        "finite_benchmarks": {
            "C5^4_PrefixTree": analyze_code(5, C5_4, False),
            "EF53_d5_M343": analyze_code(7, C_ef, True),
            "AdvY2_QuietNL_d5_M325": analyze_code(7, C_qnl, True),
            "TOLERANCE_RandNonIndep_d5_M400": analyze_code(7, C_rand, True),
        },
    }


def check_2_delta2_island_preflight() -> dict:
    a7 = 1.0 / (2.0 * math.cos(math.pi / 7))
    A2 = 1.0 / (2.0 * math.cos(3.0 * math.pi / 7))
    v7 = 7.0 / (1.0 + 2.0 * a7)
    RW = math.log(v7) / math.log(7.0)
    psi1 = (1.0 + 2.0 * A2 * math.cos(2 * math.pi / 7)) / (1.0 + 2.0 * A2)
    psi3 = (1.0 + 2.0 * A2 * math.cos(6 * math.pi / 7)) / (1.0 + 2.0 * A2)  # == -a_*!

    # 1. Exact 100-step Delta_2 simplex sweep (5,151 points):
    # (a) V_rand unsigned gap R_rand(p) - R_need(p) -> exact 606 / 5,151 = 11.7647% island!
    # (b) TEST Thm S26-C10-1 Galois K_7-PSD (EDGE-FREE!) bound R_C10(p) vs R_need(p) on ALL 606 island points!
    mu0 = v7 / 7.0
    mu1_2 = 1.0 - mu0
    thetas = np.linspace(0.0, math.pi, 721)
    # Precompute |d_{g, theta}(a)| for a in {0, 1, 3} and g in {1, 2, 3}:
    c_vals = {
        (g, a): math.cos(2 * math.pi * g * a / 7)
        for g in (1, 2, 3) for a in (0, 1, 3)
    }
    log7_d = {}
    for g in (1, 2, 3):
        arr = np.zeros((3, len(thetas)))
        for idx_a, a in enumerate((0, 1, 3)):
            d_val = np.abs(math.sqrt(mu0) * np.cos(thetas) + math.sqrt(mu1_2) * np.sin(thetas) * c_vals[(g, a)])
            arr[idx_a] = -2.0 * np.log(np.maximum(d_val, 1e-300)) / math.log(7.0)
        log7_d[g] = arr

    n_grid = 100
    n_tot = 0
    n_island_rand = 0
    n_island_c10 = 0
    n_island_min_rand_c10 = 0
    peak_rand = (-10.0, None)
    peak_c10 = (-10.0, None)
    peak_min = (-10.0, None)
    p029_details = {}

    for i0 in range(n_grid + 1):
        for i3 in range(n_grid + 1 - i0):
            i1 = n_grid - i0 - i3
            n_tot += 1
            p0, p3, p1 = i0 / n_grid, i3 / n_grid, i1 / n_grid
            H = 0.0
            for pv in (p0, p3, p1):
                if pv > 0:
                    H -= pv * math.log(pv)
            H += (p1 + p3) * math.log(2.0)
            R_rand = H / math.log(7.0) - RW
            R_need = -(p1 * math.log(abs(psi1)) + p3 * math.log(abs(psi3))) / math.log(7.0)
            gap_rand = R_rand - R_need

            # Thm S26-C10-1 edge-free upper bound on (1/n) log_7 |V cap T(p)|:
            # min_{g in {1,2,3}} min_theta (-2/ln7) * (p0 ln|d(0)| + p1 ln|d(1)| + p3 ln|d(3)|)
            p_vec = np.array([p0, p1, p3])
            R_c10 = min(float(np.min(p_vec @ log7_d[g])) for g in (1, 2, 3))
            gap_c10 = R_c10 - R_need
            gap_min = min(gap_rand, gap_c10)

            if gap_rand > 0:
                n_island_rand += 1
            if gap_c10 > 0:
                n_island_c10 += 1
            if gap_min > 0:
                n_island_min_rand_c10 += 1
            if gap_rand > peak_rand[0]:
                peak_rand = (gap_rand, (p0, p3, p1))
            if gap_c10 > peak_c10[0]:
                peak_c10 = (gap_c10, (p0, p3, p1))
            if gap_min > peak_min[0]:
                peak_min = (gap_min, (p0, p3, p1))
            if (i0, i3, i1) == (29, 32, 39):
                p029_details = {
                    "R_rand": round(R_rand, 8), "R_c10_galois_psd": round(R_c10, 8),
                    "R_need": round(R_need, 8), "gap_rand": round(gap_rand, 8),
                    "gap_c10": round(gap_c10, 8), "c10_beats_rand": bool(R_c10 < R_rand),
                }

    assert n_tot == 5151 and n_island_rand == 606

    # 2. Check EF[5,3]_7 dual code V (49 codewords in F_7^5): exact signed vs unsigned sum of hat_psi_2!
    H53 = np.array([[1, 0, 1, 1, 3], [0, 1, 2, 4, 1]], dtype=int)
    V49 = (np.indices((7, 7)).reshape(2, -1).T @ H53) % 7
    psi_tab = np.array([1.0, psi1, 0.0, psi3, psi3, 0.0, psi1])
    vals = np.prod(psi_tab[V49], axis=1)
    ef53_signed_all = float(np.sum(vals))
    ef53_signed_nz = float(np.sum(vals[1:]))
    ef53_unsigned_nz = float(np.sum(np.abs(vals[1:])))
    ef53_l2_nz = float(np.sum(vals[1:] ** 2))
    # Exact Poisson identity check: sum_{v in V} hat_psi_2(v) == |V| / (1 + 2 A2)^5!
    assert abs(ef53_signed_all - 49.0 / ((1.0 + 2.0 * A2) ** 5)) < 1e-14

    # 3. Check what 2-block unsigned drop-3rd-block bound gives on random M:
    # ||hat_psi_2||_1^2 / 7 = 1.743964 > 1 (loses +0.1098n!), vs signed std_dev 7^{-0.065240 n}!
    l1_psi = 1.0 + 2 * abs(psi1) + 2 * abs(psi3)
    l2_sq_psi = 1.0 + 2 * (psi1**2) + 2 * (psi3**2)
    rand_stddev_log7 = 0.5 * math.log(l2_sq_psi / v7) / math.log(7.0)

    return {
        "n_grid_pts": n_tot,
        "island_V_rand": {"count": n_island_rand, "pct": round(100.0 * n_island_rand / n_tot, 2), "peak_gap": round(peak_rand[0], 8), "peak_p": list(peak_rand[1])},
        "island_C10_galois_psd": {"count": n_island_c10, "pct": round(100.0 * n_island_c10 / n_tot, 2), "peak_gap": round(peak_c10[0], 8), "peak_p": list(peak_c10[1])},
        "island_min_rand_and_C10": {"count": n_island_min_rand_c10, "pct": round(100.0 * n_island_min_rand_c10 / n_tot, 2), "peak_gap": round(peak_min[0], 8), "peak_p": list(peak_min[1])},
        "peak_029_032_039_details": p029_details,
        "EF53_dual_V49": {
            "signed_all": round(ef53_signed_all, 8),
            "signed_nz": round(ef53_signed_nz, 8),
            "unsigned_nz": round(ef53_unsigned_nz, 8),
            "unsigned_all_root5": round((1.0 + ef53_unsigned_nz) ** 0.2, 6),
            "l2_nz_M2": round(ef53_l2_nz, 8),
        },
        "V_rand_2nd_moment_stddev_log7": round(rand_stddev_log7, 8),
        "drop_3rd_block_l1sq_over_7": round((l1_psi**2) / 7.0, 6),
    }


def main() -> None:
    t0 = time.time()
    c1a = check_1a_helly2_dilution_and_expurgated_lp()
    c1b = check_1b_macroscopic_helly2_cliques()
    c2 = check_2_delta2_island_preflight()
    elapsed = round(time.time() - t0, 3)

    out = {"ALL_PASS": True, "elapsed_sec": elapsed, "check_1a_helly2_dilution": c1a, "check_1b_macro_helly2": c1b, "check_2_delta2_island": c2}
    OUT_PATH.write_text(json.dumps(out, indent=2))

    print("=== Stage 26 Cycle 14 Minute-1 Killer Reality Checks ===", flush=True)
    print(f"  [Check 1a] 3-word quiet overloads: {c1a['three_word_quiet_overloads']} (ONLY min h == 1; 3*a*^2={c1a['3_a_star_sq']}<1)", flush=True)
    print(f"             Fixed-k d_H annihilation: {c1a['fixed_k_dH_annihilation']}", flush=True)
    print(f"             Exact theta'(C_7^d, d_H>=4) root:", {k: (v['dH>=1']['root'], v['dH>=4']['root']) for k, v in c1a['theta_prime_expurgated_dH4'].items()}, flush=True)
    print(f"  [Check 1b] Macro Helly-2 rates: {c1b['asymptotic_rates']}", flush=True)
    for k, v in c1b["finite_benchmarks"].items():
        print(f"             {k:32s}: max_ball={v['max_ball_size']}({v['max_ball_root']}^d), avg_cov={v['avg_cov_deg']}({v['avg_cov_deg_root']}^d), complete={v['H_cov_complete']}, Y2|_C={v['Y2_on_C_max']}", flush=True)
    print(f"  [Check 2 ] Delta_2 island (5,151 pts): V_rand={c2['island_V_rand']['count']} ({c2['island_V_rand']['pct']}%, peak={c2['island_V_rand']['peak_gap']} @ {c2['island_V_rand']['peak_p']})", flush=True)
    print(f"             Thm C10-1 Galois K_7-PSD:  {c2['island_C10_galois_psd']['count']} ({c2['island_C10_galois_psd']['pct']}%, peak={c2['island_C10_galois_psd']['peak_gap']} @ {c2['island_C10_galois_psd']['peak_p']})", flush=True)
    print(f"             MIN(V_rand, C10-1):        {c2['island_min_rand_and_C10']['count']} ({c2['island_min_rand_and_C10']['pct']}%, peak={c2['island_min_rand_and_C10']['peak_gap']} @ {c2['island_min_rand_and_C10']['peak_p']})", flush=True)
    print(f"             At (0.29,0.32,0.39):       {c2['peak_029_032_039_details']}", flush=True)
    print(f"             EF[5,3]_7 dual V49:        {c2['EF53_dual_V49']}", flush=True)
    print(f"=== COMPLETE in {elapsed:.3f}s -> {OUT_PATH} ===", flush=True)


if __name__ == "__main__":
    main()
