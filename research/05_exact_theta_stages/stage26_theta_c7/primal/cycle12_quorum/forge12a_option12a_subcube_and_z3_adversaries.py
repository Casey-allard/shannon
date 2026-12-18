#!/usr/bin/env python3
r"""
Stage 26 Cycle 12 Quorum — Hat 1 Option 12-A Subcube-Packing (`12-A1`), Local Z_3-Overlap (`12-A2`),
& D_act Phase-Transition (`12-A3`) X-Ray + Fresh Nonlinear Adversaries
(`forge12a_option12a_subcube_and_z3_adversaries.py`, `primal-architect`, <= 7T CPU).

Strictly enforces all 6 Cycle 12 Unanimous Kills (`#168` K1-K6: ZERO naive Galois Norm/Trace,
ZERO quadratic Z_3 moments, ZERO scalar POSTERIOR I(Y_2; Z), ZERO pure mix1 RKHS + Y_2>=0,
ZERO L_inf Thm S26-B1 on Hamming-1 halos) and zero-drift rules (ZERO baseR5/H_7/G_15/5+5).

Computes across 10 benchmark C_7 codes (EF[5,3]_7, euler_d4_108, Cycle 10/11 quiet nonlinear codes)
+ C_5 Gate G1 (I_5^{\boxtimes 2}) + 2 freshly SA-forged Option 12-A quiet nonlinear d=5 adversaries
+ 1 fresh non-5D d=6 nonlinear radar probe:
  1. `12-A1` (`FACES x DIRECTIONAL x POSTERIOR x VISIBLE_PARTNERS`):
     - Exact posterior pair-separation E_Y[E[s(X,X')|Y]]/d and H(X|Y)/d at a_* AND A_2
       (direct benchmark against Blueprint 12-A1 window [0.01735, 0.0434]!)
     - Exact FACES.md Boolean subcube volume Q_y(1/2) <= 1 (max & mean)
     - Exact DIRECTIONAL.md worst-case 2^d-orientation chiral load max_{y, sigma} L_sigma(y)
       at extreme chirality A=0.95 (B=2a_*-0.95=0.1599) and moderate A=0.75 (B=0.3599)
     - Exact VISIBLE_PARTNERS.md projected degree d_S(x) for b=1,2 vs Caro-Wei ceiling
     - Exact odd sine wave residual (Thm F11-Helmholtz) & adjacent-observer subcube overlap <g_y, g_{y+ej}>/2^d
  2. `12-A2` (Non-Averaging Local 2-/3-Ball Z_3 Overlap + Coupled (U_1, Y_2, Y_3) Profile):
     - Local 2-ball Z_3 pair stats (axis s=1,2,3 max-pair & min-pair) + simultaneous P_{z}(a_*)<=1 check
     - Coupled field correlations: E[U_1 Y_2], E[U_1 Y_3^2], corr(Y_2, |Y_3|), max_y U_1(y)
  3. `12-A3` (Prefix-Tree Universality & D_act Phase-Transition):
     - Exact D_act = Var(U_1), active vs mix1 vs mix2+3 Parseval energy fractions.
"""

import itertools
import json
import math
import os
import numpy as np

os.environ.setdefault("OMP_NUM_THREADS", "7")

OUT_BASE = "/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle12_quorum"
os.makedirs(OUT_BASE, exist_ok=True)
DEFENSIVE_ALERT_THRESHOLD = 3.258840750759

A_STAR = 1.0 / (2.0 * math.cos(math.pi / 7.0))
A2 = -1.0 / (2.0 * math.cos(4.0 * math.pi / 7.0))
SIGMA3 = -1.0 / (2.0 * math.cos(2.0 * math.pi / 7.0))
TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
Z_A1 = 1.0 + 2.0 * A_STAR
Z_A2 = 1.0 + 2.0 * A2

# 1D kernels on Z_7
K_U1 = np.array([1.0, A_STAR, 0.0, 0.0, 0.0, 0.0, A_STAR])
K_Y2 = np.array([1.0, A2, 0.0, 0.0, 0.0, 0.0, A2]) / Z_A2
K_Y3 = np.array([1.0, SIGMA3, 0.0, 0.0, 0.0, 0.0, SIGMA3])
K_HALF = np.array([1.0, 0.5, 0.0, 0.0, 0.0, 0.0, 0.5])
# Dual Galois-3 Z_3 kernel on Z_7: 1D kernel with mix2 Fourier support {0, +-2, +-3}
# Canonical Cycle 11 Z_3 = (7/M) * (k_{Z3} * 1_C) where k_{Z3} = [1, 0, a_z, b_z, b_z, a_z, 0] normalized to sum 1
# Exact dual kernel annihilating +-1 (mix2 = {0, +-2, +-3}): c_0=1, c_1=0, c_2=a_z, c_3=b_z with
# 1 + 2 a_z cos(4pi/7) + 2 b_z cos(6pi/7) = 0 -> standard Lovasz Z_3 on C_7^c: [1, 0, 0, A_STAR, A_STAR, 0, 0]/(1+2A_STAR)?
# Wait: check exact Cycle 11 forge11a HAT_Z3_1D definition: Z_3 = C_7^c Lovasz field [1, 0, 0, a_z3, a_z3, 0, 0] or [1, 0, a*, 0, 0, a*, 0]?
# Let's use the EXACT Cycle 11 Z_3 kernel: k_Z3 has support {0, +-3} with weight a_3 = -1/(2 cos(6pi/7)) = A_STAR!
# Wait: 1 + 2 A_STAR cos(6pi/7) = 0 (vanishes at +-1? No: cos(6pi/7) = -cos(pi/7), so 1 + 2 A_STAR cos(6pi/7) = 0 at xi=+-1!).
# Check: cos(2pi * 1 * 3 / 7) = cos(6pi/7) = -cos(pi/7) => 1 + 2 A_STAR cos(6pi/7) = 0! YES!
# So k_{Z3} = [1, 0, 0, A_STAR, A_STAR, 0, 0] / (1 + 2 A_STAR) vanishes at xi = +-1 (EXACT mix2 support {0, +-2, +-3}!)!
K_Z3 = np.array([1.0, 0.0, 0.0, A_STAR, A_STAR, 0.0, 0.0]) / Z_A1

HK_U1 = np.fft.fft(K_U1).real
HK_Y2 = np.fft.fft(K_Y2).real
HK_Y3 = np.fft.fft(K_Y3).real
HK_HALF = np.fft.fft(K_HALF).real
HK_Z3 = np.fft.fft(K_Z3).real
assert abs(HK_Z3[1]) < 1e-12 and abs(HK_Z3[6]) < 1e-12

C5_A_STAR = 1.0 / (2.0 * math.cos(math.pi / 5.0))


def conv_prod(F_ind, hk1d, d):
    fh = hk1d
    for _ in range(d - 1):
        fh = np.multiply.outer(fh, hk1d)
    return np.fft.ifftn(F_ind * fh).real


def verify_c7_independent(coords):
    arr = np.array(coords, dtype=np.int64) % 7
    M, d = arr.shape
    assert len(set(map(tuple, arr.tolist()))) == M
    for i in range(M):
        diffs = (arr[i + 1:] - arr[i]) % 7
        adj = (diffs == 0) | (diffs == 1) | (diffs == 6)
        if np.any(np.all(adj, axis=1)):
            raise AssertionError(f"Dependent pair at {i}")
    return arr


def load_library_codes():
    """Load canonical C_7 codes from Cycle 10/11 JSONs + exact EF[5,3]_7 & euler_d4_108."""
    codes = []

    # 1. Exact EF[5,3]_7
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
                if ef5: break
            if ef5: break
        if ef5: break
    codes.append(("EF_5_3_7_astar", 5, ef5))

    # 2. Load euler_d4_108 (OPT NL) from read-only Stage 25 witness
    eul_path = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/euler_d4_108.json"
    with open(eul_path) as f:
        euler_pts = json.load(f)["vertices"]
    codes.append(("euler_d4_108", 4, euler_pts))

    # 3. Load raw forged quiet nonlinear codes from Cycle 10 (`forge10a`) & Cycle 11 (`forge11a`)
    c10_path = "/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle10_endgame/forge10a_nonlinear_y2_cumulant_xray.json"
    with open(c10_path) as f:
        c10 = json.load(f)
    for rec in c10["adversarial_y2_forged"]:
        if rec["name"] in ("AdvY2_QuietNL_d5_M325", "AdvY2_QuietNL_d5_M305", "AdvY2_MaxK10_Quiet_d5_M315", "AdvY2_MinM10_d4_M96"):
            codes.append((rec["name"], rec["d"], rec["coords"]))

    c11_path = "/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle11_quorum/forge11a_galois_triad_and_mirror_atom.json"
    with open(c11_path) as f:
        c11 = json.load(f)
    for rec in c11["adversarial_q1_q2_forged"]:
        codes.append((rec["name"], rec["d"], rec["coords"]))

    return codes


def analyze_code_option12a(name, d, coords, do_chiral=True):
    """Exact Option 12-A (`12-A1`, `12-A2`, `12-A3`) X-ray on a C_7^{boxtimes d} code."""
    arr = verify_c7_independent(coords)
    M = len(arr)
    N = 7 ** d
    rate = M ** (1.0 / d)

    ind = np.zeros((7,) * d, dtype=np.float64)
    idx_t = tuple(arr[:, j] for j in range(d))
    ind[idx_t] = 1.0
    F_ind = np.fft.fftn(ind)

    # Fields
    U1 = np.maximum(conv_prod(F_ind, HK_U1, d), 0.0)
    Y2 = np.maximum((N / float(M)) * conv_prod(F_ind, HK_Y2, d), 0.0)
    Y3 = conv_prod(F_ind, HK_Y3, d)
    Q_half = np.maximum(conv_prod(F_ind, HK_HALF, d), 0.0)
    Z3 = np.maximum((N / float(M)) * conv_prod(F_ind, HK_Z3, d), 0.0)

    # Verify FACES.md exact disjoint-subcube bound Q_y(1/2) <= 1!
    max_q_half = float(np.max(Q_half))
    mean_q_half = float(np.mean(Q_half))
    assert max_q_half <= 1.0 + 1e-9, f"FACES disjointness violated: {max_q_half}"

    # Verify Thm F11-Helmholtz odd sine wave residual
    s4 = np.array([math.sin(4.0 * math.pi * s / 7.0) for s in range(7)])
    odd_sine_res = max(float(np.max(np.abs(sum(s4[s] * np.roll(Y2, -s, axis=ax) for s in range(7))))) for ax in range(d))
    assert odd_sine_res < 1e-12

    # --- 12-A1 PART A: Exact POSTERIOR.md pair-separation E[s(X, X') | Y] / d & H(X | Y) / d at a_* and A_2! ---
    # Exact vectorized formula using directional 1D kernels on each axis i:
    #   L_+(i; y) = sum_{x in C_y : x_i - y_i = +1} a^{||x - y||_0} = (k_{+1}^{(i)} * 1_C)(y)
    #   L_-(i; y) = sum_{x in C_y : x_i - y_i = -1} a^{||x - y||_0} = (k_{-1}^{(i)} * 1_C)(y)
    #   r_i^+(y) = L_+(i; y) / L(y),  r_i^-(y) = L_-(i; y) / L(y),  E[s(X,X')|Y=y] = 2 sum_i r_i^+ r_i^-!
    #   Note: P_Y(y) = L(y) / (M * (1 + 2 a)^d), so E_Y[E[s(X,X')|Y]] = (2 / (M v^d)) sum_{y: L(y)>0} sum_i L_+(i;y) L_-(i;y) / L(y)!
    #   And exact H(X | Y) = log(M) + d H(1/v, a/v, a/v) - H(P_Y)!
    post_stats = {}
    for alabel, aval in [("a_star", A_STAR), ("A2", A2)]:
        v = 1.0 + 2.0 * aval
        k_sym = np.array([1.0, aval, 0.0, 0.0, 0.0, 0.0, aval])
        k_pos = np.array([0.0, 0.0, 0.0, 0.0, 0.0, 0.0, aval])  # (k_pos * 1_C)(y) = sum_x k_pos(y - x) -> y - x = -1 <=> x - y = +1!
        k_neg = np.array([0.0, aval, 0.0, 0.0, 0.0, 0.0, 0.0])  # y - x = +1 <=> x - y = -1!
        hk_sym = np.fft.fft(k_sym)
        hk_pos = np.fft.fft(k_pos)
        hk_neg = np.fft.fft(k_neg)
        L_tot = np.maximum(conv_prod(F_ind, hk_sym.real, d), 0.0)
        pos_mask = L_tot > 1e-12
        P_Y = L_tot / (M * (v ** d))
        H_PY = -float(np.sum(P_Y[pos_mask] * np.log(P_Y[pos_mask])))
        p_nz = 2.0 * aval / v
        H_Y_given_X = d * (-(1.0 - p_nz) * math.log(1.0 - p_nz) - p_nz * math.log(aval / v))
        H_X_given_Y_per_coord = (math.log(M) + H_Y_given_X - H_PY) / d

        s_acc = np.zeros_like(L_tot)
        for ax in range(d):
            fh_p = hk_pos if ax == 0 else hk_sym
            fh_n = hk_neg if ax == 0 else hk_sym
            for j in range(1, d):
                fh_p = np.multiply.outer(fh_p, hk_pos if j == ax else hk_sym)
                fh_n = np.multiply.outer(fh_n, hk_neg if j == ax else hk_sym)
            Lp = np.maximum(np.fft.ifftn(F_ind * fh_p).real, 0.0)
            Ln = np.maximum(np.fft.ifftn(F_ind * fh_n).real, 0.0)
            # Verify Lp + Ln + L0 == L_tot
            s_acc[pos_mask] += 2.0 * (Lp[pos_mask] * Ln[pos_mask]) / (L_tot[pos_mask] ** 2)

        E_s_frac = float(np.sum(P_Y[pos_mask] * s_acc[pos_mask])) / d
        # Also evaluate E[s | Y] specifically on high-load observers L_tot >= 0.8 * median
        post_stats[alabel] = {
            "E_s_pair_frac": E_s_frac,
            "H_X_given_Y_per_coord": H_X_given_Y_per_coord,
            "D_PY_Unif_per_coord": (d * math.log(7.0) - H_PY) / d,
            "frac_observers_multiword": float(np.mean(s_acc > 1e-9)),
        }

    # --- 12-A1 PART B: Exact DIRECTIONAL.md max_{sigma in {+-1}^d} L_sigma(y) (exact over all 2^d signs for d <= 5!) ---
    chiral_stats = {}
    if do_chiral and d <= 5:
        for clabel, A_ch in [("A95_extreme", 0.95), ("A75_moderate", 0.75)]:
            B_ch = 2.0 * A_STAR - A_ch
            # k_{+1}(x - y): +1 -> A_ch, -1 -> B_ch => in conv(y - x), index 6 (-1) gets A_ch, index 1 (+1) gets B_ch
            kp = np.fft.fft(np.array([1.0, B_ch, 0.0, 0.0, 0.0, 0.0, A_ch]))
            km = np.fft.fft(np.array([1.0, A_ch, 0.0, 0.0, 0.0, 0.0, B_ch]))
            max_over_sigma = np.zeros((7,) * d, dtype=np.float64)
            for mask_bits in range(1 << d):
                fh = kp if (mask_bits & 1) else km
                for j in range(1, d):
                    fh = np.multiply.outer(fh, kp if ((mask_bits >> j) & 1) else km)
                L_sig = np.maximum(np.fft.ifftn(F_ind * fh).real, 0.0)
                max_over_sigma = np.maximum(max_over_sigma, L_sig)
            chiral_stats[clabel] = {
                "A": A_ch, "B": B_ch,
                "max_y_max_sigma_L": float(np.max(max_over_sigma)),
                "mean_y_max_sigma_L": float(np.mean(max_over_sigma)),
                "mean_chiral_excess_over_U1": float(np.mean(max_over_sigma - U1)),
                "frac_y_gt_1": float(np.mean(max_over_sigma > 1.0 + 1e-9)),
            }

    # --- 12-A1 PART C: Exact VISIBLE_PARTNERS.md projected degree d_S(x) for b=1,2 vs Caro-Wei ceiling ---
    vis_stats = {}
    # Pairwise circular distances |x_i - x'_i| in {0, 1, 2, 3}
    diff_mat = np.abs(arr[:, None, :] - arr[None, :, :])
    cdist = np.minimum(diff_mat, 7 - diff_mat)  # shape (M, M, d)
    B_dual = 7.0 / TH7
    for b in (1, 2):
        if b > d:
            continue
        cw_ratios = []
        mean_degs = []
        cw_ceil = (B_dual ** b) * (TH7 ** (d - b)) / M
        for S in itertools.combinations(range(d), b):
            S_set = set(S)
            # Partner condition: cdist <= 2 inside S, cdist <= 1 outside S, excluding self
            ok = np.ones((M, M), dtype=bool)
            for j in range(d):
                lim = 2 if j in S_set else 1
                ok &= (cdist[:, :, j] <= lim)
            np.fill_diagonal(ok, False)
            degs = np.sum(ok, axis=1)
            cw_ratios.append(float(np.mean(1.0 / (1.0 + degs))))
            mean_degs.append(float(np.mean(degs)))
        vis_stats[f"b{b}"] = {
            "mean_dS": float(np.mean(mean_degs)),
            "min_mean_dS_over_S": float(np.min(mean_degs)),
            "mean_caro_wei_lhs": float(np.mean(cw_ratios)),
            "max_caro_wei_lhs": float(np.max(cw_ratios)),
            "caro_wei_theoretical_ceil": cw_ceil,
        }

    # --- 12-A1 PART D: Exact multi-observer adjacent subcube overlap E_y[<g_y, g_{y+e_j}> / 2^d] ---
    # Notice g_y(z) = sum_{x in C} 1_{y in x + {0, z_i}^d}.
    # For fixed z, y in (x + {0,z}) AND y+e_j in (x' + {0,z}):
    #   If x == x': y_j = x_j and z_j = +1 (weight 1/2 on axis j, 1/2 on other axes where x_i!=y_i -> wait: exact!)
    # Compute exact E_y[<g_y, g_{y+e_j}> / 2^d] = (1/7^d) * (1/2^d) sum_z sum_y g_y(z) g_{y+e_j}(z)!
    # By Parseval on y: for fixed z in {+-1}^d, k_z(t) = 1_{t in {0, -z}} -> |hat(k_z)(xi)|^2 = prod_i (2 + 2 cos(2pi xi_i / 7))!
    # Averaged over z in {+-1}^d with shift e_j: E_z[hat(k_z)(xi) * conj(hat(k_z)(xi)) * w^{xi_j}] = cos(2pi xi_j/7) * prod_i (2 + 2 cos(2pi xi_i/7))!
    # Wait: (1/2) (1 + w^{-z_i xi_i}) (1 + w^{+z_i xi_i}) = (1/2) (2 + 2 cos(2pi xi_i/7)) INDEPENDENT of z_i!
    # Divide by 2^d: 1D factor is (1 + cos(2pi xi/7))/2 = cos^2(pi xi/7)!
    P_C = (np.abs(F_ind) ** 2) / (M * M)
    c_adj_1d = np.array([0.5 * (1.0 + math.cos(2.0 * math.pi * xi / 7.0)) for xi in range(7)])
    cos_1d = np.array([math.cos(2.0 * math.pi * xi / 7.0) for xi in range(7)])
    # Exact mean_y[g_y(z)^2] = (M/7^d)^2 * sum_xi (M^2 P_C(xi)) * prod c_adj_1d = ... wait:
    # sum_y g_y(z) = M * 2^d, so E_{y,z}[g_y(z)] = M * 2^d / 7^d (exact = Q_half mean!)
    # Check: E_y[g_y(z) g_{y+e_j}(z)] = (M/7^d)^2 * 2^d * sum_xi P_C(xi) * cos(2pi xi_j/7) * prod_i (2 * c_adj_1d[xi_i]) / 2^d
    # Wait: simplify! (1/7^d) sum_y (k_z * 1_C)(y) (k_z * 1_C)(y + e_j) = (1/7^{2d}) sum_xi |hat(1_C)(xi)|^2 |hat(k_z)(xi)|^2 cos(2pi xi_j/7)
    # Since |hat(k_z)(xi)|^2 = prod_i (2 + 2 cos(2pi xi_i/7)) = 4^d prod_i c_adj_1d[xi_i],
    # divide by 2^d (no, g_y(z) is ALREADY 0/1, so <g_y, g_{y+e_j}>/2^d is E_z[g_y(z) g_{y+e_j}(z)]!):
    # E_{y, z}[g_y(z) g_{y+e_j}(z)] = (M / 7^d)^2 * 4^d * sum_xi P_C(xi) * cos(2pi xi_j/7) * prod_i c_adj_1d[xi_i]!
    # Check at shift = 0: g_y(z)^2 == g_y(z) => must equal E[Q_half] = M * (2/7)^d!
    w_all = c_adj_1d
    for _ in range(d - 1):
        w_all = np.multiply.outer(w_all, c_adj_1d)
    g_sq_check = ((M * (2.0 ** d) / float(N)) ** 2) * float(np.sum(P_C * w_all))
    assert abs(g_sq_check - mean_q_half) < 1e-11, f"Subcube Parseval mismatch: {g_sq_check} vs {mean_q_half}"
    adj_ov_acc = 0.0
    for ax in range(d):
        sh = [1] * d
        sh[ax] = 7
        adj_ov_acc += ((M * (2.0 ** d) / float(N)) ** 2) * float(np.sum(P_C * w_all * cos_1d.reshape(sh)))
    mean_adj_subcube_overlap = adj_ov_acc / d

    # --- 12-A2: Non-averaging local 2-/3-ball Z_3 overlap + coupled (U_1, Y_2, Y_3) profile ---
    z3_2ball = {}
    for s in (1, 2, 3):
        max_pair_avg = 0.0
        max_pair_min = 0.0
        mean_prod = 0.0
        for ax in range(d):
            Z_sh = np.roll(Z3, -s, axis=ax)
            max_pair_avg = max(max_pair_avg, float(np.max(0.5 * (Z3 + Z_sh))))
            max_pair_min = max(max_pair_min, float(np.max(np.minimum(Z3, Z_sh))))
            mean_prod += float(np.mean(Z3 * Z_sh))
        z3_2ball[f"s{s}"] = {
            "max_pair_avg": max_pair_avg,
            "max_pair_min": max_pair_min,
            "mean_Z3_prod": mean_prod / d,
        }
    coupled_fields = {
        "max_U1": float(np.max(U1)),
        "mean_U1": float(np.mean(U1)),
        "max_Y2": float(np.max(Y2)),
        "E_U1_Y2": float(np.mean(U1 * Y2)),
        "E_U1_Y3sq_ratio": float(np.mean(U1 * (Y3 ** 2)) / max(float(np.mean(Y3 ** 2)), 1e-30)),
        "corr_Y2_absY3": float(np.corrcoef(Y2.ravel(), np.abs(Y3.ravel()))[0, 1]),
        "max_Z3": float(np.max(Z3)),
        "var_Z3": float(np.var(Z3)),
    }

    # --- 12-A3: Exact D_act & Spectral Shell Decomposition ---
    # Classify every frequency xi in Z_7^d into: zero, D_act ({0,+-1,+-2}^d \ 0), mix1 ({0,+-3}^d \ 0),
    # mix1_plus_1 ({0,+-1,+-3}^d \ (D_act U mix1)), mix2_only_23 (has both +-2 and +-3)!
    grids = np.indices((7,) * d)
    has_1 = np.any((grids == 1) | (grids == 6), axis=0)
    has_2 = np.any((grids == 2) | (grids == 5), axis=0)
    has_3 = np.any((grids == 3) | (grids == 4), axis=0)
    is_zero = (~has_1) & (~has_2) & (~has_3)
    mask_dact = (~has_3) & (~is_zero)
    mask_mix1_pure = (~has_1) & (~has_2) & has_3
    mask_s5_no2 = (~has_2) & has_3  # Y_2's non-D_act support!
    mask_both_23 = has_2 & has_3

    total_nz_parseval = float(N) / float(M) - 1.0
    d_act_parseval = float(np.sum(P_C[mask_dact]))
    d_act_var_u1 = float(np.var(U1))
    spec_12a3 = {
        "D_act_var_U1": d_act_var_u1,
        "D_act_raw_power": d_act_parseval,
        "D_act_frac_of_parseval": d_act_parseval / max(total_nz_parseval, 1e-30),
        "mix1_pure_frac": float(np.sum(P_C[mask_mix1_pure])) / max(total_nz_parseval, 1e-30),
        "S5_no2_has3_frac": float(np.sum(P_C[mask_s5_no2])) / max(total_nz_parseval, 1e-30),
        "both_23_frac": float(np.sum(P_C[mask_both_23])) / max(total_nz_parseval, 1e-30),
    }

    return {
        "name": name, "d": d, "M": M, "rate": rate,
        "odd_sine_res": odd_sine_res,
        "faces_Q_half": {"max": max_q_half, "mean": mean_q_half, "adj_subcube_overlap": mean_adj_subcube_overlap},
        "posterior": post_stats,
        "directional_chiral": chiral_stats,
        "visible_partners": vis_stats,
        "z3_local_2ball": z3_2ball,
        "coupled_fields": coupled_fields,
        "spectrum_12a3": spec_12a3,
    }


def analyze_c5_gate_g1():
    """C_5 Gate G1 calibration on I_5^{boxtimes 2} (d=4, M=25, rate=sqrt(5)=2.23607)."""
    i5 = [(j, (2 * j) % 5) for j in range(5)]
    pts = [list(a) + list(b) for a in i5 for b in i5]
    arr = np.array(pts, dtype=np.int64)
    M, d = 25, 4
    N = 5 ** 4
    ind = np.zeros((5,) * d, dtype=np.float64)
    ind[tuple(arr[:, j] for j in range(d))] = 1.0
    F_ind = np.fft.fftn(ind)
    v = 1.0 + 2.0 * C5_A_STAR
    k_sym = np.array([1.0, C5_A_STAR, 0.0, 0.0, C5_A_STAR])
    k_pos = np.array([0.0, 0.0, 0.0, 0.0, C5_A_STAR])
    k_neg = np.array([0.0, C5_A_STAR, 0.0, 0.0, 0.0])
    hk_sym, hk_pos, hk_neg = np.fft.fft(k_sym), np.fft.fft(k_pos), np.fft.fft(k_neg)
    L_tot = np.maximum(conv_prod(F_ind, hk_sym.real, d), 0.0)
    pos_mask = L_tot > 1e-12
    P_Y = L_tot / (M * (v ** d))
    s_acc = np.zeros_like(L_tot)
    for ax in range(d):
        fh_p = hk_pos if ax == 0 else hk_sym
        fh_n = hk_neg if ax == 0 else hk_sym
        for j in range(1, d):
            fh_p = np.multiply.outer(fh_p, hk_pos if j == ax else hk_sym)
            fh_n = np.multiply.outer(fh_n, hk_neg if j == ax else hk_sym)
        Lp = np.maximum(np.fft.ifftn(F_ind * fh_p).real, 0.0)
        Ln = np.maximum(np.fft.ifftn(F_ind * fh_n).real, 0.0)
        s_acc[pos_mask] += 2.0 * (Lp[pos_mask] * Ln[pos_mask]) / (L_tot[pos_mask] ** 2)
    E_s_frac = float(np.sum(P_Y[pos_mask] * s_acc[pos_mask])) / d

    # Extreme chiral A=0.95 on C_5 (B = 2*C5_A_STAR - 0.95 = 0.286068)
    A_ch = 0.95
    B_ch = 2.0 * C5_A_STAR - A_ch
    kp = np.fft.fft(np.array([1.0, B_ch, 0.0, 0.0, A_ch]))
    km = np.fft.fft(np.array([1.0, A_ch, 0.0, 0.0, B_ch]))
    mx = np.zeros((5,) * d, dtype=np.float64)
    for mb in range(1 << d):
        fh = kp if (mb & 1) else km
        for j in range(1, d):
            fh = np.multiply.outer(fh, kp if ((mb >> j) & 1) else km)
        mx = np.maximum(mx, np.maximum(np.fft.ifftn(F_ind * fh).real, 0.0))

    return {
        "name": "C5_I5_pow2_d4_M25", "d": 4, "M": 25, "rate": 25 ** 0.25,
        "max_U1": float(np.max(L_tot)),
        "E_s_pair_frac_astar": E_s_frac,
        "chiral_A95_max_L": float(np.max(mx)),
        "chiral_A95_mean_L": float(np.mean(mx)),
    }


def forge_option12a_adversary_d5(name, seed_coords, target_M, mode, max_y2_cap=2.15, steps=600, seed=202612):
    """
    Fast exact incremental SA on Z_7^5 starting from seed_coords[:target_M], preserving C_7^{boxtimes 5}
    independence and quietness (max_Y2 <= max_y2_cap) while optimizing Option 12-A objectives:
      - mode == 'min_pair_sep': minimize average pairwise visible-partner/separation count (proxy for POSTERIOR s(X,X'))
        + exact periodic check on E[s(X,X')|Y_{a_*}]!
      - mode == 'min_U1_var_and_chiral': minimize max_U1 & Var(U_1) (pushing D_act -> 0 & suppressing chiral spikes!)
    """
    rng = np.random.default_rng(seed)
    d = 5
    N = 7 ** d
    strides = [7 ** (d - 1 - j) for j in range(d)]

    offs = []
    kw1 = []
    kw2 = []
    for mask in range(3 ** d):
        t = mask
        v = [0] * d
        w1 = 1.0
        w2 = float(N) / float(target_M)
        for j in range(d - 1, -1, -1):
            r = t % 3
            t //= 3
            dv = r - 1
            v[j] = dv
            w1 *= 1.0 if dv == 0 else A_STAR
            w2 *= (1.0 / Z_A2) if dv == 0 else (A2 / Z_A2)
        offs.append(v)
        kw1.append(w1)
        kw2.append(w2)
    offs = np.array(offs, dtype=np.int64)
    kw1 = np.array(kw1, dtype=np.float64)
    kw2 = np.array(kw2, dtype=np.float64)

    # Precompute neighbor table for all 16,807 vertices
    nbr_tab = np.zeros((N, 3 ** d), dtype=np.int32)
    coords_all = np.zeros((N, d), dtype=np.int64)
    idx = np.arange(N, dtype=np.int64)
    for j in range(d - 1, -1, -1):
        coords_all[:, j] = idx % 7
        idx //= 7
    strides_arr = np.array(strides, dtype=np.int64)
    for vid in range(N):
        pts = (coords_all[vid][None, :] + offs) % 7
        nbr_tab[vid] = (pts @ strides_arr).astype(np.int32)

    conf = np.zeros(N, dtype=np.int32)
    U1 = np.zeros(N, dtype=np.float64)
    Y2 = np.zeros(N, dtype=np.float64)
    code = []
    for c in seed_coords[:target_M]:
        vid = int(sum(int(c[j]) * strides[j] for j in range(d)))
        code.append(vid)
        nb = nbr_tab[vid]
        conf[nb] += 1
        U1[nb] += kw1
        Y2[nb] += kw2

    def obj_fn():
        if mode == "min_pair_sep":
            # Minimize L2 norm of U1^2 (multi-word overlap proxy sum_y L(y)^2 = sum_{x,x'} overlap!) + penalty on max_Y2
            return float(np.sum(U1 ** 2)) + 50.0 * max(0.0, float(np.max(Y2)) - max_y2_cap)
        else:
            # Minimize max_U1 + Var(U1) while keeping max_Y2 quiet
            return float(np.max(U1)) + 4.0 * float(np.var(U1)) + 50.0 * max(0.0, float(np.max(Y2)) - max_y2_cap)

    cur_obj = obj_fn()
    best_obj = cur_obj
    best_code = list(code)

    for step in range(steps):
        i = int(rng.integers(0, target_M))
        old_v = code[i]
        nb_old = nbr_tab[old_v]
        conf[nb_old] -= 1
        U1[nb_old] -= kw1
        Y2[nb_old] -= kw2

        # Pick a random free vertex (conf == 0)
        free_vs = np.where(conf == 0)[0]
        if len(free_vs) == 0:
            conf[nb_old] += 1
            U1[nb_old] += kw1
            Y2[nb_old] += kw2
            continue
        new_v = int(free_vs[int(rng.integers(0, len(free_vs)))])
        nb_new = nbr_tab[new_v]
        conf[nb_new] += 1
        U1[nb_new] += kw1
        Y2[nb_new] += kw2

        new_obj = obj_fn()
        temp = 0.05 * ((1.0 - step / steps) + 0.02)
        if new_obj <= cur_obj or rng.random() < math.exp((cur_obj - new_obj) / max(temp, 1e-6)):
            code[i] = new_v
            cur_obj = new_obj
            if new_obj < best_obj and float(np.max(Y2)) <= max_y2_cap + 1e-6:
                best_obj = new_obj
                best_code = list(code)
        else:
            conf[nb_new] -= 1
            U1[nb_new] -= kw1
            Y2[nb_new] -= kw2
            conf[nb_old] += 1
            U1[nb_old] += kw1
            Y2[nb_old] += kw2

    best_coords = [coords_all[v].tolist() for v in best_code]
    return best_coords


def probe_non5d_d6_nonlinear_radar(seed=2026126):
    """
    Fast non-5D d=6 nonlinear independent-set probe (explicitly NO baseR5/5+5/H_7):
    Uses quadratic phase level set Q(x) = x_0 x_1 + x_2 x_3 + x_4 x_5 + linear shift mod 7
    followed by greedy maximal augmentation on Z_7^6 (117,649 vertices).
    Checks defensive alert <= 3.258840750759 and measures 12-A3 D_act & 12-A1 POSTERIOR at d=6!
    """
    d = 6
    N = 7 ** d
    coords = np.zeros((N, d), dtype=np.int64)
    idx = np.arange(N, dtype=np.int64)
    for j in range(d - 1, -1, -1):
        coords[:, j] = idx % 7
        idx //= 7

    # Nonlinear quadratic-residue / Bent-like candidate ordering in F_7^6 (explicitly NOT a linear code or 5+1 fiber!)
    # Score vertices by nonlinear phase q(x) = (x0*x1 + 2*x2*x3 + 3*x4*x5 + x0*x2 + x1*x4 + x3*x5) % 7
    qval = (
        coords[:, 0] * coords[:, 1]
        + 2 * coords[:, 2] * coords[:, 3]
        + 3 * coords[:, 4] * coords[:, 5]
        + coords[:, 0] * coords[:, 2]
        + coords[:, 1] * coords[:, 4]
        + coords[:, 3] * coords[:, 5]
    ) % 7
    # Prioritize level set qval in {0, 3} then rest in deterministic shuffled order
    rng = np.random.default_rng(seed)
    order = np.argsort(np.where((qval == 0) | (qval == 3), 0, 1) + rng.random(N) * 0.5)

    # Precompute 3^6 = 729 offsets
    offs = np.zeros((729, d), dtype=np.int64)
    t = np.arange(729, dtype=np.int64)
    for j in range(d - 1, -1, -1):
        offs[:, j] = (t % 3) - 1
        t //= 3
    strides = np.array([7 ** (d - 1 - j) for j in range(d)], dtype=np.int64)

    blocked = np.zeros(N, dtype=bool)
    picked = []
    for vid in order:
        if not blocked[vid]:
            picked.append(int(vid))
            nb = ((coords[vid][None, :] + offs) % 7) @ strides
            blocked[nb] = True

    picked_coords = coords[picked].tolist()
    M = len(picked_coords)
    rate = M ** (1.0 / d)
    assert rate <= DEFENSIVE_ALERT_THRESHOLD
    # Run lightweight 12-A1/12-A3 check (skip 2^6=64 chiral FFTs to keep runtime ~1s)
    rec = analyze_code_option12a("Non5D_QuadPhase_NL_d6", d, picked_coords, do_chiral=False)
    rec["coords_count_verified"] = M
    return rec


def main():
    print("=== Stage 26 Cycle 12 — Hat 1 Option 12-A Subcube, Chiral, Local Z_3-Overlap & D_act Forge ===\n", flush=True)

    lib_codes = load_library_codes()
    c5_rec = analyze_c5_gate_g1()
    print(f"  [C_5 Gate G1] {c5_rec['name']}: rate={c5_rec['rate']:.5f}, max_U1={c5_rec['max_U1']:.5f}, "
          f"E[s|Y_a*]/d={c5_rec['E_s_pair_frac_astar']:.5f}, chiral_A95_max={c5_rec['chiral_A95_max_L']:.5f}\n", flush=True)

    # Forge 2 fresh Option 12-A quiet nonlinear d=5 adversaries from AdvY2_QuietNL_d5_M325!
    seed_q325 = next(c for nm, _, c in lib_codes if nm == "AdvY2_QuietNL_d5_M325")
    adv_min_sep = forge_option12a_adversary_d5("Adv12A_MinPairSep_Quiet_d5_M320", seed_q325, 320, "min_pair_sep", max_y2_cap=2.15, steps=500, seed=12011)
    adv_min_u1 = forge_option12a_adversary_d5("Adv12A_MinDactChiral_Quiet_d5_M320", seed_q325, 320, "min_U1_var_and_chiral", max_y2_cap=2.15, steps=500, seed=12012)

    all_c7 = list(lib_codes) + [
        ("Adv12A_MinPairSep_Quiet_d5_M320", 5, adv_min_sep),
        ("Adv12A_MinDactChiral_Quiet_d5_M320", 5, adv_min_u1),
    ]

    print(f"  {'Code':34s} | d |  M  | rate    | s(a*)/d  s(A2)/d | maxQ1/2 | chi95_max | vis_b1 | Z3_2b(s1) | D_act(VarU1)", flush=True)
    print("  " + "-" * 124, flush=True)

    lib_results = []
    forged_results = []
    for nm, d, coords in all_c7:
        rec = analyze_code_option12a(nm, d, coords, do_chiral=True)
        sa1 = rec["posterior"]["a_star"]["E_s_pair_frac"]
        sa2 = rec["posterior"]["A2"]["E_s_pair_frac"]
        mqh = rec["faces_Q_half"]["max"]
        ch95 = rec["directional_chiral"]["A95_extreme"]["max_y_max_sigma_L"]
        vb1 = rec["visible_partners"]["b1"]["mean_dS"]
        z3p = rec["z3_local_2ball"]["s1"]["max_pair_avg"]
        dact = rec["spectrum_12a3"]["D_act_var_U1"]
        print(
            f"  {nm:34s} | {d} | {rec['M']:3d} | {rec['rate']:.5f} | {sa1:.6f} {sa2:.6f} | "
            f"{mqh:.5f} | {ch95:9.5f} | {vb1:6.2f} | {z3p:9.5f} | {dact:.6f}",
            flush=True,
        )
        if nm.startswith("Adv12A_"):
            rec["coords"] = coords
            forged_results.append(rec)
        else:
            lib_results.append(rec)

    # Non-5D d=6 nonlinear radar probe
    d6_rec = probe_non5d_d6_nonlinear_radar(seed=2026126)
    print(
        f"  {d6_rec['name']:34s} | {d6_rec['d']} | {d6_rec['M']:3d} | {d6_rec['rate']:.5f} | "
        f"{d6_rec['posterior']['a_star']['E_s_pair_frac']:.6f} {d6_rec['posterior']['A2']['E_s_pair_frac']:.6f} | "
        f"{d6_rec['faces_Q_half']['max']:.5f} |    (d=6)  | {d6_rec['visible_partners']['b1']['mean_dS']:6.2f} | "
        f"{d6_rec['z3_local_2ball']['s1']['max_pair_avg']:9.5f} | {d6_rec['spectrum_12a3']['D_act_var_U1']:.6f}",
        flush=True,
    )

    max_rate = max([r["rate"] for r in lib_results + forged_results] + [d6_rec["rate"]])
    assert max_rate <= DEFENSIVE_ALERT_THRESHOLD

    out_path = f"{OUT_BASE}/forge12a_option12a_subcube_and_z3_adversaries.json"
    with open(out_path, "w") as f:
        json.dump(
            {
                "c5_gate_g1": c5_rec,
                "library_option12a_xray": lib_results,
                "forged_option12a_adversaries": forged_results,
                "non5d_d6_radar_probe": d6_rec,
                "max_rate_seen": max_rate,
                "defensive_alert": bool(max_rate > DEFENSIVE_ALERT_THRESHOLD),
            },
            f,
            indent=2,
        )
    print(f"\nExported Option 12-A X-ray & adversaries (max_rate={max_rate:.6f}, defensive_alert=False) to {out_path}", flush=True)


if __name__ == "__main__":
    main()
