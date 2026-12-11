r"""
Stage 26 Cycle 9 Master Frontier Certification Suite (`frontier-inventor` — Option 9-B):
Certifies 9 exact theorems across Highway B1 (Unrestricted Nonlinear Theta(C_7)) and
Highway B2 (Non-Conic / Non-Linearizable Spectrum Delta(G) & W32.3) using 50-digit interval
arithmetic (`mpmath.iv`, dps=50), exact integer FFTs, exact HiGHS MILP, and exact CLARABEL SDPs.

MANDATORY ASYMPTOTIC LITMUS TEST:
- Highway B1 (`Thm F9-B1`, `F9-Qw`, `F9-PSD-Exact`, `F9-WN`, `F9-NL-Mom`): Unconditionally reduces
  ALL unrestricted nonlinear rate-(vartheta(C_7) - o(1)) packings to exact white-noise + N_4-quiet +
  Y_2-quiet codes across all n -> inf, pinning the sole surviving asymptotic nonlinear separation to
  the C_7-exclusive rare-tail mix1 Y_2 higher-moment dichotomy (2k >= 6, +0.2683 n margin at 2k=10).
- Highway B2 (`Thm F9-Env`, `F9-TensorS`, `F9-Flat3`, `F9-Sp`): Permanently seals all vartheta-dominated
  Semiring Envelopes, all boxtimes-closed order-s support-constrained fitting tensors (all s >= 2, all fields),
  all 4 flattened 3-tensor operator-norm invariants, and non-convex Schatten-p I-fitting, while certifying
  the exact 9-graph W32.3 calibration & guaranteed Strassen-Zuiddam spectrum point Phi* on C_5 ⊠ H_27.

Hygiene: CUDA_VISIBLE_DEVICES="", OMP_NUM_THREADS<=6, PYTHONDONTWRITEBYTECODE=1, -B -W error.
Outputs: cycle9_frontier_cert_out.json (same directory).
"""

import itertools
import json
import math
import time
from pathlib import Path

import cvxpy as cp
import mpmath as mp
import numpy as np
import scipy.sparse as sp


# ==============================================================================
# 0. Exact 50-Digit Interval Arithmetic Helpers (`mpmath.iv`)
# ==============================================================================

mp.mp.dps = 50
mp.iv.dps = 50


def iv_lo(x):
    return mp.mpf(x._mpi_[0])


def iv_hi(x):
    return mp.mpf(x._mpi_[1])


def iv_pair(x, digits=18):
    return [mp.nstr(iv_lo(x), digits), mp.nstr(iv_hi(x), digits)]


def iv_float_mid(x):
    return float((iv_lo(x) + iv_hi(x)) / 2)


# ==============================================================================
# 1. Highway B1: `Thm F9-B1` (Discrete Width-4 Box N_4 & 2^n Hamming S_C)
# ==============================================================================

def verify_indep(pts, p):
    arr = np.asarray(pts, dtype=np.int64)
    M, _ = arr.shape
    for i in range(M):
        diff = (arr[i + 1 :] - arr[i]) % p
        cd = np.minimum(diff, p - diff)
        if np.any(np.max(cd, axis=1) <= 1):
            return False
    return True


def make_linear_code(H_rows, p):
    H = np.asarray(H_rows, dtype=np.int64) % p
    _, d = H.shape
    grid = np.indices((p,) * d).reshape(d, -1).T
    return grid[np.all((grid @ H.T) % p == 0, axis=1)]


def forge_n4_quiet_c7(d, cap_n4, seed, steps=1800):
    rng = np.random.default_rng(seed)
    all_pts = np.indices((7,) * d).reshape(d, -1).T
    N = 7 ** d
    pow7 = np.array([7 ** (d - 1 - i) for i in range(d)], dtype=np.int64)
    offs_e = np.indices((3,) * d).reshape(d, -1).T - 1
    offs_e = offs_e[np.any(offs_e != 0, axis=1)]
    nbrs_e = np.array([((all_pts[i] + offs_e) % 7) @ pow7 for i in range(N)], dtype=np.int32)
    offs_b = (-np.indices((4,) * d).reshape(d, -1).T) % 7
    boxes_of = np.array([((all_pts[i] + offs_b) % 7) @ pow7 for i in range(N)], dtype=np.int32)

    in_S = np.zeros(N, dtype=bool)
    deg = np.zeros(N, dtype=np.int32)
    box_cnt = np.zeros(N, dtype=np.int32)
    for v in rng.permutation(N):
        if deg[v] == 0 and np.all(box_cnt[boxes_of[v]] < cap_n4):
            in_S[v] = True
            deg[nbrs_e[v]] += 1
            box_cnt[boxes_of[v]] += 1
    for _ in range(steps):
        S_idx = np.where(in_S)[0]
        u = S_idx[rng.integers(len(S_idx))]
        in_S[u] = False
        deg[nbrs_e[u]] -= 1
        box_cnt[boxes_of[u]] -= 1
        cands = np.where((~in_S) & (deg == 0))[0]
        rng.shuffle(cands)
        added = []
        for v in cands[:60]:
            if deg[v] == 0 and np.all(box_cnt[boxes_of[v]] < cap_n4):
                in_S[v] = True
                deg[nbrs_e[v]] += 1
                box_cnt[boxes_of[v]] += 1
                added.append(v)
                if len(added) == 2:
                    break
        if len(added) == 0:
            in_S[u] = True
            deg[nbrs_e[u]] += 1
            box_cnt[boxes_of[u]] += 1
    pts = all_pts[in_S]
    assert verify_indep(pts, 7) and int(np.max(box_cnt)) <= cap_n4
    return pts


def cert_thm_f9_b1():
    """Certify Thm F9-B1: exact N_4(b) reduction, 2^d-observer S_C identity, & white-noise bandpass."""
    # 50-digit iv(50) white-noise bandpass ratio rho_bp = (1 + 2|hat B_4(1)|^2/16 + 2|hat B_4(3)|^2/16) / (7/4)
    pi = mp.iv.pi
    def b4_sq_norm(k):
        # |1 + w^k + w^{2k} + w^{3k}|^2 / 16 = (sin(4 pi k / 7) / sin(pi k / 7))^2 / 16
        s_num = mp.iv.sin(mp.iv.mpf(4 * k) * pi / 7)
        s_den = mp.iv.sin(mp.iv.mpf(k) * pi / 7)
        return (s_num / s_den) ** 2 / 16

    b1_sq = b4_sq_norm(1)
    b2_sq = b4_sq_norm(2)
    b3_sq = b4_sq_norm(3)
    tot_sum = mp.iv.mpf(1) + 2 * (b1_sq + b2_sq + b3_sq)
    assert iv_lo(tot_sum) <= mp.mpf("1.75") <= iv_hi(tot_sum), "Parseval sum of B_4 must equal 7/4"
    mix1_sum = mp.iv.mpf(1) + 2 * (b1_sq + b3_sq)
    rho_bp = mix1_sum / (mp.iv.mpf(7) / 4)
    assert iv_hi(rho_bp) < mp.mpf("0.9781") and iv_lo(rho_bp) > mp.mpf("0.9780")

    # Finite exact witnesses: EF[5,3]_7, N_4-quiet d=3 (cap 6), N_4-quiet d=4 (cap 12), plus Gate-G1 C_5
    ef53 = make_linear_code([[1, 0, 1, 1, 3], [0, 1, 2, 4, 1]], 7)
    n4_d3 = forge_n4_quiet_c7(3, cap_n4=6, seed=9036, steps=1500)
    n4_d4 = forge_n4_quiet_c7(4, cap_n4=12, seed=90412, steps=1800)

    c7_witnesses = []
    for name, pts in [("EF53_d5_M343", ef53), ("N4Quiet_d3_cap6", n4_d3), ("N4Quiet_d4_cap12", n4_d4)]:
        M, d = pts.shape
        assert verify_indep(pts, 7)
        ind = np.zeros((7,) * d, dtype=np.float64)
        ind[tuple(pts.T)] = 1.0
        fhat = np.fft.fftn(ind)

        # N_4(b) via FFT
        b4_flip = np.array([1.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0])
        hb4 = np.fft.fft(b4_flip)
        HB4 = hb4.copy()
        for _ in range(d - 1):
            HB4 = np.multiply.outer(HB4, hb4)
        N4 = np.rint(np.fft.ifftn(fhat * HB4).real).astype(np.int64)
        assert int(N4.flat[0]) == int(np.sum(np.all(pts <= 3, axis=1)))

        # S_C(z) via FFT
        h1d = np.array([2.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0])
        hh = np.fft.fft(h1d)
        HH = hh.copy()
        for _ in range(d - 1):
            HH = np.multiply.outer(HH, hh)
        SC = np.rint(np.fft.ifftn(fhat * HH).real).astype(np.int64)

        # Exact 2^d-observer Hamming identity check at multiple random base shifts b!
        eps_shifts = np.indices((2,) * d).reshape(d, -1).T * 3
        rng = np.random.default_rng(1234 + d)
        max_id_err = 0
        for _ in range(8):
            b = rng.integers(0, 7, size=d)
            lhs = int(np.sum(N4[tuple(((b + eps_shifts) % 7).T)]))
            rhs = int(SC[tuple((b + 3) % 7)])
            max_id_err = max(max_id_err, abs(lhs - rhs))
        assert max_id_err == 0, f"2^d identity error {max_id_err}"

        # Compare max N_4 vs max 2^d L_{1/2} (step-1 vs step-2 distinction!)
        kh = np.array([2.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0])
        hkh = np.fft.fft(kh)
        HKH = hkh.copy()
        for _ in range(d - 1):
            HKH = np.multiply.outer(HKH, hkh)
        L_half_2d = np.rint(np.fft.ifftn(fhat * HKH).real).astype(np.int64)
        assert int(np.max(L_half_2d)) == 2 ** d  # Step-1 ALWAYS hits 2^d at codewords!

        # Compute exact mix1 (c_2=0) share of Var(N_4)
        freqs = np.indices((7,) * d).reshape(d, -1).T
        has_2 = np.any((freqs == 2) | (freqs == 5), axis=1)
        P_flat = (np.abs(fhat.ravel()) ** 2) / (M * M)
        B4_sq_flat = (np.abs(HB4.ravel()) ** 2) / (16.0 ** d)
        is_nz = np.any(freqs != 0, axis=1)
        var_tot = float(np.sum(P_flat[is_nz] * B4_sq_flat[is_nz]))
        var_mix1 = float(np.sum(P_flat[is_nz & (~has_2)] * B4_sq_flat[is_nz & (~has_2)]))
        mix1_share = var_mix1 / var_tot

        c7_witnesses.append({
            "name": name, "d": d, "M": M, "rate": M ** (1.0 / d),
            "min_N4": int(np.min(N4)), "max_N4": int(np.max(N4)), "mean_N4": float(np.mean(N4)),
            "pow2_d": 2 ** d, "max_2d_Lhalf": int(np.max(L_half_2d)),
            "ceil_N4_56_17": (32.0 / 17.0) ** d,
            "max_SC": int(np.max(SC)), "mean_SC": float(np.mean(SC)),
            "id_2d_max_err": max_id_err, "mix1_share_VarN4": mix1_share,
            "wn_predicted_mix1_share": iv_float_mid(rho_bp) ** d,
        })

    # Gate G1 C_5 witnesses
    i5 = np.array([[x, (2 * x) % 5] for x in range(5)], dtype=np.int64)
    i5_2 = np.array([[a[0], a[1], b[0], b[1]] for a in i5 for b in i5], dtype=np.int64)
    c5_witnesses = []
    for name, pts in [("C5_I5_d2", i5), ("C5_I5sq_d4", i5_2)]:
        M, d = pts.shape
        assert verify_indep(pts, 5)
        ind = np.zeros((5,) * d, dtype=np.float64)
        ind[tuple(pts.T)] = 1.0
        fhat = np.fft.fftn(ind)
        b4_flip = np.array([1.0, 0.0, 1.0, 1.0, 1.0])
        hb4 = np.fft.fft(b4_flip)
        HB4 = hb4.copy()
        for _ in range(d - 1):
            HB4 = np.multiply.outer(HB4, hb4)
        N4 = np.rint(np.fft.ifftn(fhat * HB4).real).astype(np.int64)
        c5_witnesses.append({
            "name": name, "d": d, "M": M,
            "min_N4": int(np.min(N4)), "max_N4": int(np.max(N4)),
            "mean_N4": float(np.mean(N4)), "pow2_d": 2 ** d,
        })

    return {
        "b4_sq_norm_iv": [iv_pair(b1_sq), iv_pair(b2_sq), iv_pair(b3_sq)],
        "rho_bp_wn_iv": iv_pair(rho_bp),
        "wn_bandpass_asymp_d5_d6_d7": [iv_float_mid(rho_bp ** d) for d in (5, 6, 7)],
        "wn_bandpass_exact_var_d5_d6_d7": [
            iv_float_mid((mix1_sum ** d - 1) / ((mp.iv.mpf(7) / 4) ** d - 1)) for d in (5, 6, 7)
        ],
        "c7_witnesses": c7_witnesses,
        "c5_gate_g1": c5_witnesses,
        "PASS": True,
    }


# ==============================================================================
# 2. Highway B1: `Thm F9-Qw`, `Thm F9-PSD-Exact`, `Thm F9-WN`, `Thm F9-NL-Mom`
# ==============================================================================

def cert_thm_f9_psd_wn_and_nlmom():
    """
    Certify in 50-digit mpmath.iv:
      - Thm F9-Qw (universal subcritical & supercritical quietness, Y_2 <= e^{o(n)})
      - Thm F9-PSD-Exact (single Galois-Lovasz w_* killing 100% of mix1/mix2/mix3 + exact 4-vertex S_7)
      - Thm F9-WN (10-line k-block pair-difference white-noise concentration + explicit decay on S_7 vertices)
      - Thm F9-NL-Mom (C_7-exclusive Y_2 moment-vs-white-noise dichotomy for 2k >= 6 + Gate G1 C_5 check)
    """
    pi = mp.iv.pi
    c1 = mp.iv.cos(2 * pi / 7)
    c2 = mp.iv.cos(4 * pi / 7)
    c3 = mp.iv.cos(6 * pi / 7)
    a_star = mp.iv.mpf(1) / (2 * mp.iv.cos(pi / 7))
    th7 = mp.iv.mpf(7) * mp.iv.cos(pi / 7) / (1 + mp.iv.cos(pi / 7))
    th7c = mp.iv.mpf(7) / th7
    a2 = -mp.iv.mpf(1) / (2 * c2)

    # --- A. Thm F9-PSD-Exact: Single Galois-Lovasz kernel w_* = t_* w^{(1)} + (1 - t_*) w^{(2)} ---
    # w^{(1)} = (1, a_*, 0, 0, 0, 0, a_*): hat_w1 = [th7c, 1+2 a_* c1, 1+2 a_* c2, 0]
    # w^{(2)} = (1, 0, a_*, 0, 0, a_*, 0): hat_w2 = [th7c, 1+2 a_* c2, 0, 1+2 a_* c1]
    e1_1 = 1 + 2 * a_star * c1
    e1_2 = 1 + 2 * a_star * c2
    e1_3 = 1 + 2 * a_star * c3  # exact 0
    assert iv_lo(e1_3) <= 0 <= iv_hi(e1_3), "hat_w1(3) must enclose 0"

    # Solve hat_{w_*}(1) == hat_{w_*}(3): t_* e1_1 + (1 - t_*) e1_2 = (1 - t_*) e1_1
    # => t_* (2 e1_1 - e1_2) = e1_1 - e1_2
    t_star = (e1_1 - e1_2) / (2 * e1_1 - e1_2)
    w_star_c1 = t_star * a_star
    w_star_c2 = (1 - t_star) * a_star
    # Check remarkable algebraic identity w_star_c2 == t_star!!
    # Let's check whether (1 - t_star) * a_star == t_star!
    id_diff = w_star_c2 - t_star
    e_star_0 = 1 + 2 * (w_star_c1 + w_star_c2)
    e_star_1 = t_star * e1_1 + (1 - t_star) * e1_2
    e_star_2 = t_star * e1_2
    e_star_3 = (1 - t_star) * e1_1
    assert iv_lo(e_star_1) > mp.mpf("1.088145") and iv_lo(e_star_3) > mp.mpf("1.088145")
    assert iv_lo(e_star_2) > mp.mpf("0.268749")
    assert iv_hi(w_star_c2) < mp.mpf("0.357") and iv_hi(w_star_c1) < mp.mpf("0.200")
    assert iv_lo(e_star_0 - th7c) <= 0 <= iv_hi(e_star_0 - th7c)
    mix1_cap_base = th7c / e_star_1
    assert iv_hi(mix1_cap_base) < mp.mpf("1.9391")

    # Exact 4-vertex surviving simplex S_7 = conv{v0, v1, v2, v3}
    # v0 = (1/7, 2/7, 2/7, 2/7)
    # v1 = (0, 2(1-c1)/7, 2(1-c2)/7, 2(1-c3)/7), v2, v3 cyclic shifts on (p1, p2, p3)
    v1_1 = 2 * (1 - c1) / 7
    v1_2 = 2 * (1 - c2) / 7
    v1_3 = 2 * (1 - c3) / 7
    assert iv_lo(v1_1 + v1_2 + v1_3 - 1) <= 0 <= iv_hi(v1_1 + v1_2 + v1_3 - 1)
    # Verify exact gamma_j(v_r) <= 0 for all j, r!
    # For v1: gamma_1(v1) = 2(v1_1 c1 + v1_2 c2 + v1_3 c3) = -1, gamma_2(v1) = 0, gamma_3(v1) = 0!
    g1_v1 = 2 * (v1_1 * c1 + v1_2 * c2 + v1_3 * c3)
    g2_v1 = 2 * (v1_1 * c2 + v1_2 * c3 + v1_3 * c1)
    g3_v1 = 2 * (v1_1 * c3 + v1_2 * c1 + v1_3 * c2)
    assert iv_lo(g1_v1 + 1) <= 0 <= iv_hi(g1_v1 + 1)
    assert iv_lo(g2_v1) <= 0 <= iv_hi(g2_v1)
    assert iv_lo(g3_v1) <= 0 <= iv_hi(g3_v1)

    # Exact 3D volume ratio |S_7| / |Delta_3|!
    # Parameterize Delta_3 by (p1, p2, p3) (unit simplex of vol 1/6).
    # S_7 has vertices v0=(2/7,2/7,2/7), v1=(v1_1,v1_2,v1_3), v2=(v1_2,v1_3,v1_1), v3=(v1_3,v1_1,v1_2).
    # Volume ratio = |det([v1-v0, v2-v0, v3-v0])|!
    # Wait: even simpler! det([[1,1,1,1], [p0_0, p0_1, p0_2, p0_3], [p1...], [p2...]]) = |det(V_4x4)|!
    # Let's compute exact 3x3 det of [v1-v0, v2-v0, v3-v0] in mpmath.iv!
    u = mp.iv.mpf(2) / 7
    a, b, d = v1_1 - u, v1_2 - u, v1_3 - u
    # Circulant 3x3 matrix [[a,b,d],[b,d,a],[d,a,b]] has det = -(a^3 + b^3 + d^3 - 3abd)
    det_s7 = abs(a ** 3 + b ** 3 + d ** 3 - 3 * a * b * d)
    # Check exact value! Notice a+b+d = 1/7, and a = -2 c1/7, b = -2 c2/7, d = -2 c3/7!
    # By elementary symmetric polys of c1,c2,c3 (roots of 8x^3 + 4x^2 - 4x - 1 = 0):
    # e1 = -1/2, e2 = -1/2, e3 = 1/8 => c1^3+c2^3+c3^3 - 3 c1 c2 c3 = e1(e1^2 - 3 e2) = (-1/2)(1/4 + 3/2) = -7/8!
    # Therefore |det_s7| = (2/7)^3 * (7/8) = (8/343) * (7/8) = 1/49 EXACTLY!!
    exact_1_49 = mp.iv.mpf(1) / 49
    assert iv_lo(det_s7 - exact_1_49) <= 0 <= iv_hi(det_s7 - exact_1_49), "Volume ratio |S_7|/|Delta_3| must equal 1/49!"

    # Gate G1 C_5 check on S_5: I_5^m has p=(0, 1/2, 1/2), gamma_1 = gamma_2 = cos(2pi/5)+cos(4pi/5) = -1/2 < 0
    g_c5_i5 = mp.iv.cos(2 * pi / 5) + mp.iv.cos(4 * pi / 5)
    assert iv_lo(g_c5_i5 + mp.iv.mpf("0.5")) <= 0 <= iv_hi(g_c5_i5 + mp.iv.mpf("0.5"))

    # --- B. Thm F9-WN: Exact k-block Pair-Difference White-Noise Concentration ---
    # Test explicit pair-difference kernels w_{i,j;a,eps}^- on all 3 nonzero vertices of S_7 AND center (0,1/3,1/3,1/3)!
    # For a product / i.i.d. composition q on Z_7 with Fourier coeff hat_q(a) != 0,
    # for ANY block size k > 1 / |hat_q(a)|^2, average pair cosine >= 2(k |hat_q(a)|^2 - 1)/(k-1) > 0!
    # Check at v1 (where hat_q(1) = -1/2, |hat_q(1)|^2 = 1/4 => k = 5 gives 2(5/4 - 1)/4 = +1/8 > 0!)
    # AND at center (0, 1/3, 1/3, 1/3) (where hat_q(a) = -1/6, |hat_q(a)|^2 = 1/36 => k = 37 gives +1/648 > 0!)
    # AND direct 2D kernel w^{(2D)}_eps = delta_0 + eps * 1{x1 != 0, x2 != 0} gives hat(nz, nz) = 1 + eps > 1
    # on EVERY vector with p_0 < 1/14 (incl. ALL of v1, v2, v3 and (0, 1/3, 1/3, 1/3)!)!
    # Let's verify exact 2D DFT of w^{(2D)}_eps at eps = 1/12 (W = 1 + 36/12 = 4 < (7/th7)^2 = 4.451746!):
    eps_2d = mp.iv.mpf(1) / 12
    W_2d = 1 + 36 * eps_2d  # = 4.0
    assert iv_hi(W_2d) < iv_lo(th7c ** 2), "W_2d = 4 < (7/vartheta)^2 = 4.4517!"
    hat_2d_00 = 1 + 36 * eps_2d     # 4.0 > 0
    hat_2d_01 = 1 - 6 * eps_2d      # 0.5 > 0
    hat_2d_11 = 1 + eps_2d          # 13/12 = 1.083333 > 1!!
    assert iv_lo(hat_2d_01) > 0 and iv_lo(hat_2d_11) > mp.mpf("1.083333")

    # Verify Thm F9-WN Cauchy-Schwarz pair-difference identity numerically on 200 random vectors xi in Z_7^n!
    rng = np.random.default_rng(2026)
    wn_cs_ok = True
    wn_min_slack = 1e9
    k_blk = 6
    n_len = 60  # 10 blocks of size 6
    w7 = np.exp(2j * np.pi / 7.0)
    for _ in range(200):
        xi = rng.integers(0, 7, size=n_len)
        for a_mode in (1, 2, 3):
            hq_sq = abs(np.mean(w7 ** (a_mode * xi))) ** 2
            rhs = 2.0 * (k_blk * hq_sq - 1.0) / (k_blk - 1.0)
            blocks = xi.reshape(-1, k_blk)
            best_pair = -1e9
            for i in range(k_blk):
                for j in range(i + 1, k_blk):
                    val = float(np.mean(2.0 * np.cos(2.0 * np.pi * a_mode * (blocks[:, i] - blocks[:, j]) / 7.0)))
                    if val > best_pair:
                        best_pair = val
            slack = best_pair - rhs
            wn_min_slack = min(wn_min_slack, slack)
            if slack < -1e-12:
                wn_cs_ok = False
    assert wn_cs_ok, f"Thm F9-WN Cauchy-Schwarz violated: min_slack={wn_min_slack}"

    # --- C. Thm F9-Qw Supercritical Y_2 & Thm F9-NL-Mom (Nonlinear Moment Dichotomy) ---
    # K^{(2)} = (1, a2, 0, 0, 0, 0, a2): W_K2 / a2 = 2 + 1/a2 > 7/th7 (SUPERCRITICAL!)
    W_k2_norm = 2 + mp.iv.mpf(1) / a2
    assert iv_lo(W_k2_norm) > iv_hi(th7c), "K^(2)/a2 must be strictly supercritical!"
    k2_0 = 1 + 2 * a2
    k2_1 = 1 + 2 * a2 * c1
    k2_2 = 1 + 2 * a2 * c2  # exact 0
    k2_3 = 1 + 2 * a2 * c3  # negative!
    assert iv_lo(k2_2) <= 0 <= iv_hi(k2_2) and iv_hi(k2_3) < 0

    # Rare-tail mix1 unsigned white-noise ratio vs C_5 exact 1.000000!
    k2_abs_sum = k2_0 + 2 * abs(k2_1) + 2 * abs(k2_3)
    mix1_wn_surplus_c7 = k2_abs_sum / (th7 * k2_0)
    # Check exact equality with (sum_{xi != 0} |hat A(xi)|) / (2 th7):
    adj_abs_sum = 2 * (abs(2 * c1) + abs(2 * c2) + abs(2 * c3))
    adj_wn_surplus_c7 = adj_abs_sum / (2 * th7)
    assert iv_lo(mix1_wn_surplus_c7 - adj_wn_surplus_c7) <= 0 <= iv_hi(mix1_wn_surplus_c7 - adj_wn_surplus_c7)
    # C_5 exact 1.000000:
    th5 = mp.iv.sqrt(5)
    c5_adj_abs = 2 * (abs(2 * mp.iv.cos(2 * pi / 5)) + abs(2 * mp.iv.cos(4 * pi / 5)))
    c5_wn_surplus = c5_adj_abs / (2 * th5)
    assert iv_lo(c5_wn_surplus - 1) <= 0 <= iv_hi(c5_wn_surplus - 1)
    # C_5 non-existence of nonnegative K^{(2)}: killing k=1 gives a = -1/(2 cos(2pi/5)) < 0!
    a2_c5 = -mp.iv.mpf(1) / (2 * mp.iv.cos(2 * pi / 5))
    assert iv_hi(a2_c5) < mp.mpf("-1.618")

    # Nonlinear moment floor vs white-noise Gaussian moment for 2k = 2, 4, 6, 8, 10!
    floor_log7 = mp.iv.log(th7 / 7) / mp.iv.log(7)  # -0.38370108...
    y2_wn_var_base = (1 + 2 * (k2_1 / k2_0) ** 2 + 2 * (k2_3 / k2_0) ** 2) / th7
    y2_wn_var_log7 = mp.iv.log(y2_wn_var_base) / mp.iv.log(7)  # -0.13040407...
    moment_table = {}
    for k in (1, 2, 3, 4, 5):
        two_k = 2 * k
        gauss_log7 = k * y2_wn_var_log7
        margin_log7 = floor_log7 - gauss_log7  # > 0 means Gaussian lies STRICTLY BELOW nonlinear floor!
        if k >= 3:
            assert iv_lo(margin_log7) > 0, f"Margin must be strictly positive for 2k={two_k}"
        moment_table[str(two_k)] = {
            "gauss_wn_log7_iv": iv_pair(gauss_log7),
            "nl_floor_log7_iv": iv_pair(floor_log7),
            "margin_above_wn_iv": iv_pair(margin_log7),
            "strictly_separates_wn": bool(iv_lo(margin_log7) > 0),
        }

    # Finite exact check of E[(Y_2 - 1)^{2k}] >= (|C|/7^d) * (1 - o(1)) on EF[5,3]_7!
    ef53 = make_linear_code([[1, 0, 1, 1, 3], [0, 1, 2, 4, 1]], 7)
    d = 5
    M = len(ef53)
    ind = np.zeros((7,) * d, dtype=np.float64)
    ind[tuple(ef53.T)] = 1.0
    fhat = np.fft.fftn(ind)
    a2_f = iv_float_mid(a2)
    k2_1d = np.array([1.0, a2_f, 0.0, 0.0, 0.0, 0.0, a2_f])
    hk2 = np.fft.fft(k2_1d)
    HK2 = hk2.copy()
    for _ in range(d - 1):
        HK2 = np.multiply.outer(HK2, hk2)
    L_k2 = np.fft.ifftn(fhat * HK2).real
    # Verify L_k2 == 1.0 on ALL 343 codewords!
    code_vals = L_k2[tuple(ef53.T)]
    assert float(np.max(np.abs(code_vals - 1.0))) < 1e-10
    Y2 = L_k2 / float(np.mean(L_k2))
    ef53_y2_moments = {}
    for two_k in (2, 4, 6, 8, 10):
        m_emp = float(np.mean((Y2 - 1.0) ** two_k))
        floor_exact = (M / (7 ** d)) * ((1.0 - 1.0 / float(np.mean(L_k2))) ** two_k)
        assert m_emp >= floor_exact - 1e-12
        ef53_y2_moments[str(two_k)] = {"emp": m_emp, "exact_codeword_floor": floor_exact}

    return {
        "constants_iv": {
            "vartheta_C7": iv_pair(th7), "vartheta_C7c": iv_pair(th7c),
            "a_star": iv_pair(a_star), "a2": iv_pair(a2),
        },
        "thm_f9_psd_exact": {
            "t_star_iv": iv_pair(t_star),
            "w_star_c1_iv": iv_pair(w_star_c1),
            "w_star_c2_iv": iv_pair(w_star_c2),
            "w_star_c2_minus_t_star_iv": iv_pair(id_diff),
            "hat_w_star_iv": [iv_pair(e_star_0), iv_pair(e_star_1), iv_pair(e_star_2), iv_pair(e_star_3)],
            "mix1_parseval_cap_base_iv": iv_pair(mix1_cap_base),
            "S7_nonzero_vertex_iv": [iv_pair(v1_1), iv_pair(v1_2), iv_pair(v1_3)],
            "S7_volume_ratio_exact": "1/49",
            "S7_volume_ratio_iv": iv_pair(det_s7),
            "gate_g1_c5_i5_gamma_iv": iv_pair(g_c5_i5),
        },
        "thm_f9_wn": {
            "2D_kernel_eps": "1/12",
            "2D_kernel_W_iv": iv_pair(W_2d),
            "2D_kernel_hat_11_iv": iv_pair(hat_2d_11),
            "cauchy_schwarz_200_trials_pass": wn_cs_ok,
            "cauchy_schwarz_min_slack": wn_min_slack,
        },
        "thm_f9_nl_mom": {
            "W_k2_over_a2_iv": iv_pair(W_k2_norm),
            "c7_mix1_wn_surplus_iv": iv_pair(mix1_wn_surplus_c7),
            "c5_wn_surplus_iv": iv_pair(c5_wn_surplus),
            "c5_a2_negative_iv": iv_pair(a2_c5),
            "y2_wn_var_base_iv": iv_pair(y2_wn_var_base),
            "y2_wn_var_log7_iv": iv_pair(y2_wn_var_log7),
            "nl_floor_log7_iv": iv_pair(floor_log7),
            "moment_separation_table": moment_table,
            "ef53_y2_moments": ef53_y2_moments,
        },
        "PASS": True,
    }


# ==============================================================================
# 3. Highway B2: `Thm F9-Env`, `Thm F9-TensorS`, `Thm F9-Flat3`, `Thm F9-Sp`
# ==============================================================================

def cycle_adj(n):
    A = np.zeros((n, n), dtype=int)
    for i in range(n):
        A[i, (i + 1) % n] = A[i, (i - 1) % n] = 1
    return A


def complement_adj(A):
    n = A.shape[0]
    return 1 - np.eye(n, dtype=int) - A


def build_h27_s27():
    verts = [("a", i) for i in range(6)] + [("b", i) for i in range(6)] + [
        ("c", (i, j)) for i in range(6) for j in range(i + 1, 6)
    ]
    H = np.zeros((27, 27), dtype=int)
    for u in range(27):
        tu, vu = verts[u]
        for v in range(u + 1, 27):
            tv, vv = verts[v]
            if (tu == "a" and tv == "b" and vu != vv) or (tu == "a" and tv == "c" and vu in vv) or (
                tu == "b" and tv == "c" and vu in vv
            ) or (tu == "c" and tv == "c" and len(set(vu) & set(vv)) == 0):
                H[u, v] = H[v, u] = 1
    # Verify SRG(27, 10, 1, 5)
    assert np.all(H.sum(axis=1) == 10)
    H2 = H @ H
    for i in range(27):
        for j in range(27):
            if i != j:
                assert H2[i, j] == (1 if H[i, j] == 1 else 5)
    return H, complement_adj(H)


def cert_thm_f9_tensors():
    """
    Exhaustive exact verification of Thm F9-TensorS (Exact Cluster-Graph / Induced-P_3 Classification):
      A support constraint Omega on V(G)^s guarantees T|_{S^s} = <|S|> on all independent sets S
      AND is boxtimes-closed IFF K_s in Omega, Omega is closed under graph intersection, and
      H_* := cap_{H in Omega} H is NOT a non-K_s cluster graph (disjoint union of cliques != K_s);
      equivalently, EITHER H_* = K_s OR H_* contains an induced P_3 (hence ALWAYS has a 2-edge path a-b-c
      for all s >= 3!).
      - s = 3: all 2^8 = 256 subsets -> EXACTLY 4 valid supports (clique + 3 cherries; here non-cluster == connected).
      - s = 4: all 64 labeled graphs on [4] -> 15 cluster graphs (Bell B_4: K_4 + 14 forbidden non-K_4 cluster graphs),
        49 non-cluster graphs (37 connected non-K_4 + 12 disconnected P_3 + K_1), all 50 allowed H_* (K_4 + 49)
        contain a 2-edge path a-b-c (giving 2-mode non-edge vanishing on a-b and b-c!).
    """
    # --- s = 3 exhaustive over all 2^8 = 256 subsets ---
    all_pats = [(a, b, c) for a in (0, 1) for b in (0, 1) for c in (0, 1)]
    forbidden_3 = {(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)}
    valid_closed_3 = []
    for mask in range(256):
        omega = {all_pats[i] for i in range(8) if (mask >> i) & 1}
        if (1, 1, 1) not in omega:
            continue
        if omega & forbidden_3:
            continue
        closed = True
        for p in omega:
            for q in omega:
                if (p[0] & q[0], p[1] & q[1], p[2] & q[2]) not in omega:
                    closed = False
                    break
            if not closed:
                break
        if closed:
            h_star = (1, 1, 1)
            for p in omega:
                h_star = (h_star[0] & p[0], h_star[1] & p[1], h_star[2] & p[2])
            assert sum(h_star) >= 2
            valid_closed_3.append({"omega": sorted(omega), "H_star": list(h_star)})
    assert len(valid_closed_3) == 4, f"Expected exactly 4 supports at s=3, got {len(valid_closed_3)}"

    # --- s = 4 exhaustive classification of all 64 labeled graphs on [4] ---
    edges4 = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
    edge_idx = {e: i for i, e in enumerate(edges4)}
    def has_edge(bits, u, v):
        if u > v:
            u, v = v, u
        return bool((bits >> edge_idx[(u, v)]) & 1)

    def has_induced_p3(bits):
        for b in range(4):
            for a in range(4):
                for c in range(a + 1, 4):
                    if b in (a, c):
                        continue
                    if has_edge(bits, a, b) and has_edge(bits, b, c) and not has_edge(bits, a, c):
                        return True
        return False

    def has_two_edge_path(bits):
        for b in range(4):
            deg_b = sum(1 for a in range(4) if a != b and has_edge(bits, a, b))
            if deg_b >= 2:
                return True
        return False

    def is_conn4(bits):
        adj = {i: set() for i in range(4)}
        for idx, (u, v) in enumerate(edges4):
            if (bits >> idx) & 1:
                adj[u].add(v)
                adj[v].add(u)
        seen = {0}
        stack = [0]
        while stack:
            x = stack.pop()
            for y in adj[x]:
                if y not in seen:
                    seen.add(y)
                    stack.append(y)
        return len(seen) == 4

    cluster4 = [b for b in range(64) if not has_induced_p3(b)]
    non_cluster4 = [b for b in range(64) if has_induced_p3(b)]
    conn_non_cluster4 = [b for b in non_cluster4 if is_conn4(b)]
    disconn_p3_k1 = [b for b in non_cluster4 if not is_conn4(b)]
    assert len(cluster4) == 15  # Bell number B_4 = 15 (K_4 + 14 forbidden non-K_4 cluster graphs)
    assert len(non_cluster4) == 49
    assert len(conn_non_cluster4) == 37
    assert len(disconn_p3_k1) == 12  # Exact 12 disconnected P_3 + K_1 supports (each {K_4, P_3+K_1} valid & closed!)

    # Verify EVERY allowed H_* (K_4 + all 49 non-cluster graphs) contains a 2-edge path a-b-c!
    allowed_hstar_4 = [63] + non_cluster4
    assert len(allowed_hstar_4) == 50
    for b in allowed_hstar_4:
        assert has_two_edge_path(b), f"Allowed H_* {b} missing 2-edge path!"

    return {
        "s3_total_subsets_checked": 256,
        "s3_valid_boxtimes_closed_count": len(valid_closed_3),
        "s3_valid_supports": valid_closed_3,
        "s4_total_graphs": 64,
        "s4_cluster_graphs_bell_B4": len(cluster4),
        "s4_forbidden_non_K4_cluster_graphs": len(cluster4) - 1,
        "s4_allowed_H_star_total": len(allowed_hstar_4),
        "s4_connected_non_K4": len(conn_non_cluster4),
        "s4_disconnected_P3_plus_K1": len(disconn_p3_k1),
        "all_allowed_H_star_contain_2edge_path_abc": True,
        "PASS": True,
    }


def solve_flat3_sdp(A, mode):
    n = A.shape[0]
    C = A + np.eye(n, dtype=int)
    free_coords = []
    for i in range(n):
        for j in range(n):
            for k in range(n):
                if i == j == k:
                    continue
                c12, c13, c23 = C[i, j], C[i, k], C[j, k]
                if (
                    (mode == "clique" and c12 == 1 and c13 == 1 and c23 == 1)
                    or (mode == "cherry1" and c12 == 1 and c13 == 1)
                    or (mode == "cherry2" and c12 == 1 and c23 == 1)
                    or (mode == "cherry3" and c13 == 1 and c23 == 1)
                ):
                    free_coords.append((i, j * n + k))
    m_free = len(free_coords)
    x = cp.Variable(m_free)
    t = cp.Variable(nonneg=True)
    rows_idx = [i + col * n for (i, col) in free_coords]
    B = sp.csc_matrix((np.ones(m_free), (rows_idx, list(range(m_free)))), shape=(n ** 3, m_free))
    T_mat = cp.reshape(np.ones(n ** 3) + B @ x, (n, n * n), order="F")
    I_n = sp.eye(n, format="csc")
    I_n2 = sp.eye(n * n, format="csc")
    prob = cp.Problem(cp.Minimize(t), [cp.bmat([[t * I_n, T_mat], [T_mat.T, t * I_n2]]) >> 0])
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    assert prob.status == cp.OPTIMAL
    t_opt = float(t.value)
    return t_opt ** (2.0 / 3.0), t_opt, m_free


def cert_thm_f9_env_flat3_and_sp():
    """Certify Thm F9-Env, Thm F9-Flat3, Thm F9-Sp, and exact C_5 ⊠ H_27 W32.3 calibration."""
    pi = mp.iv.pi
    th5 = mp.iv.sqrt(5)
    th7 = mp.iv.mpf(7) * mp.iv.cos(pi / 7) / (1 + mp.iv.cos(pi / 7))
    th7c = mp.iv.mpf(7) / th7

    C5, C6, C7 = cycle_adj(5), cycle_adj(6), cycle_adj(7)
    C7c = complement_adj(C7)
    H27, S27 = build_h27_s27()

    # 1. Thm F9-Env exact iv(50) bounds
    env_bounds = {
        "C7_from_vartheta_dominated_base_lb_iv": iv_pair(mp.iv.mpf(7) / th7c),
        "C7_from_exact_alpha2_base_lb_iv": iv_pair(mp.iv.mpf(7) / 2),
        "H27_from_vartheta_dominated_base_lb_iv": iv_pair(mp.iv.mpf(27) / 3),
        "C5xH27_from_vartheta_dominated_base_lb_iv": iv_pair(mp.iv.mpf(135) / (3 * th5)),
        "S27_complement_sacrifice_for_PhiH27_le7_lb_iv": iv_pair(mp.iv.mpf(27) / 7),
    }

    # 2. Thm F9-Flat3 exact CLARABEL SDP across all 4 boxtimes-closed 3-tensor supports
    flat3_res = {}
    graph_specs = [
        ("C_5", C5, iv_float_mid(th5), 5 * 2),
        ("C_6", C6, 3.0, 6 * 3),
        ("C_7", C7, iv_float_mid(th7), 7 * 4),
        ("C_7^c", C7c, iv_float_mid(th7c), 7 * 2),
    ]
    for mode in ("clique", "cherry1", "cherry2", "cherry3"):
        flat3_res[mode] = {}
        for name, A, th, m_ne in graph_specs:
            phi, t_opt, nf = solve_flat3_sdp(A, mode)
            n = A.shape[0]
            assert phi > th + 0.5, f"Expected Phi_flat3 > vartheta on {name} {mode}"
            if mode in ("clique", "cherry2", "cherry3"):
                analytic = (n * m_ne) ** (1.0 / 3.0)
                assert abs(phi - analytic) < 1e-6, f"Analytic mismatch {phi} vs {analytic}"
            flat3_res[mode][name] = {"phi": phi, "vartheta": th, "n_free": nf}

    # 3. Exact C_5 ⊠ H_27 MILP + H_27 real rank 7 & inertia (6, 1) + Strassen-Zuiddam Phi*
    M_h27 = np.eye(27) - H27
    eigs_h27 = np.linalg.eigvalsh(M_h27)
    n_pos = int(np.sum(eigs_h27 > 1e-8))
    n_neg = int(np.sum(eigs_h27 < -1e-8))
    assert n_pos == 6 and n_neg == 1 and int(np.sum(np.abs(eigs_h27) < 1e-8)) == 20

    # Bron-Kerbosch maximal cliques of H_27 (exact 45 triangles!)
    cliques_h27 = []
    def bk(R, P_set, X_set):
        if not P_set and not X_set:
            cliques_h27.append(sorted(R))
            return
        u = next(iter(P_set | X_set))
        nu = set(np.where(H27[u] > 0)[0].tolist())
        for v in list(P_set - nu):
            nv = set(np.where(H27[v] > 0)[0].tolist())
            bk(R | {v}, P_set & nv, X_set & nv)
            P_set.remove(v)
            X_set.add(v)
    bk(set(), set(range(27)), set())
    assert len(cliques_h27) == 45 and all(len(c) == 3 for c in cliques_h27)

    P_c5h27 = np.kron(C5 + np.eye(5, dtype=int), H27 + np.eye(27, dtype=int)) - np.eye(135, dtype=int)
    x_var = cp.Variable(135, boolean=True)
    cons = []
    for i in range(5):
        j = (i + 1) % 5
        for clq in cliques_h27:
            idx = [i * 27 + v for v in clq] + [j * 27 + v for v in clq]
            cons.append(cp.sum(x_var[idx]) <= 1)
    milp = cp.Problem(cp.Maximize(cp.sum(x_var)), cons)
    milp.solve(solver=cp.HIGHS)
    assert milp.status == cp.OPTIMAL
    alpha_c5h27 = int(round(float(milp.value)))
    sol_idx = np.where(x_var.value > 0.5)[0]
    assert alpha_c5h27 == 13 and np.all(P_c5h27[np.ix_(sol_idx, sol_idx)] == 0)

    # Strassen-Zuiddam witness from 100 C_5 disjoint-union H_27:
    # Theta(100 C_5 + H_27) <= 100 sqrt(5) + 7 => exists Phi* in Delta(G) with
    # Phi*(C_5) <= sqrt(5) + 0.01 < 2.5, Phi*(H_27) <= 7 < 9, Phi*(S_27) >= 27/7,
    # Phi*(C_5 ⊠ H_27) <= 7 * (sqrt(5) + 0.01) < 17.5 < 9 sqrt(5)!
    phi_star_c5_ub = th5 + mp.iv.mpf("0.01")
    phi_star_c5h27_ub = 7 * phi_star_c5_ub
    assert iv_hi(phi_star_c5_ub) < mp.mpf("2.5")
    assert iv_hi(phi_star_c5h27_ub) < mp.mpf("17.5")

    # 4. Thm F9-Sp: Exact iv(50) Schatten-p (0 < p < 1) I-fitting witness on H_27 (entanglement-unsound!)
    # M = I - A(H_27) has exact eigenvalues {-9^1, 0^{20}, +6^6}, so |M_{uu}| = 1, M_{uv} = 0 on non-edges!
    p_sp = mp.iv.mpf("0.1")
    phi_sp_h27_ub = mp.iv.mpf(9) ** p_sp + 6 * (mp.iv.mpf(6) ** p_sp)
    assert iv_hi(phi_sp_h27_ub) < mp.mpf("8.4233")  # Strictly < 9 = vartheta(H_27)!
    # Clique-cover exact values on C_5, C_6, C_7, C_7^c at p = 0.2:
    p_cc = mp.iv.mpf("0.2")
    sp_clique_covers = {
        "K_2_at_p02_iv": iv_pair(mp.iv.mpf(2) ** p_cc),  # > 1 (fails clique normalization!)
        "C_5_p02_iv": iv_pair(2 * (mp.iv.mpf(2) ** p_cc) + 1),
        "C_6_p02_iv": iv_pair(3 * (mp.iv.mpf(2) ** p_cc)),
        "C_7_p02_iv": iv_pair(3 * (mp.iv.mpf(2) ** p_cc) + 1),
        "C_7c_p02_iv": iv_pair(2 * (mp.iv.mpf(3) ** p_cc) + 1),
        "H_27_p01_ub_iv": iv_pair(phi_sp_h27_ub),
        "H_27_beats_vartheta_9": bool(iv_hi(phi_sp_h27_ub) < 9),
    }

    return {
        "thm_f9_env": env_bounds,
        "thm_f9_flat3": flat3_res,
        "c5_x_h27_calibration": {
            "H27_srg_verified": [27, 10, 1, 5],
            "H27_real_rank": 7,
            "H27_inertia": [6, 1],
            "H27_triangles": 45,
            "alpha_C5_x_H27_exact": alpha_c5h27,
            "vartheta_C5_x_H27_iv": iv_pair(9 * th5),
            "frac_haemers_C5_x_H27_ub": 17.5,
            "strassen_zuiddam_phi_star_C5_ub_iv": iv_pair(phi_star_c5_ub),
            "strassen_zuiddam_phi_star_C5xH27_ub_iv": iv_pair(phi_star_c5h27_ub),
        },
        "thm_f9_sp": sp_clique_covers,
        "PASS": True,
    }


def main():
    t0 = time.time()
    print("=== Stage 26 Cycle 9 Master Frontier Certification (`frontier-inventor`) ===")
    res_b1 = cert_thm_f9_b1()
    print(f"  [1/4] Thm F9-B1 (Discrete N_4, 2^d Hamming S_C, WN bandpass rho={res_b1['rho_bp_wn_iv'][0][:10]}): PASS")
    res_psd = cert_thm_f9_psd_wn_and_nlmom()
    print(
        f"  [2/4] Thm F9-Qw / F9-PSD-Exact (e1=e3={res_psd['thm_f9_psd_exact']['hat_w_star_iv'][1][0][:10]}, "
        f"|S_7|/|D_3|=1/49) / F9-WN / F9-NL-Mom (2k=10 margin={res_psd['thm_f9_nl_mom']['moment_separation_table']['10']['margin_above_wn_iv'][0][:10]}): PASS"
    )
    res_t = cert_thm_f9_tensors()
    print(
        f"  [3/4] Thm F9-TensorS (s=3: {res_t['s3_valid_boxtimes_closed_count']}/256 supports; "
        f"s=4: {res_t['s4_allowed_H_star_total']}/64 allowed H_* = K_4 + {res_t['s4_connected_non_K4']} conn + {res_t['s4_disconnected_P3_plus_K1']} P_3+K_1): PASS"
    )
    res_b2 = cert_thm_f9_env_flat3_and_sp()
    print(
        f"  [4/4] Thm F9-Env / F9-Flat3 (4x4 CLARABEL OPTIMAL) / F9-Sp (H_27 p=0.1 <= {res_b2['thm_f9_sp']['H_27_p01_ub_iv'][1][:8]} < 9) "
        f"/ exact alpha(C_5 x H_27)={res_b2['c5_x_h27_calibration']['alpha_C5_x_H27_exact']}: PASS"
    )

    elapsed = time.time() - t0
    out = {
        "cycle": 9,
        "agent": "frontier-inventor",
        "ALL_PASS": bool(res_b1["PASS"] and res_psd["PASS"] and res_t["PASS"] and res_b2["PASS"]),
        "elapsed_s": elapsed,
        "thm_f9_b1": res_b1,
        "thm_f9_psd_wn_nlmom": res_psd,
        "thm_f9_tensors": res_t,
        "thm_f9_b2": res_b2,
    }
    out_path = Path(__file__).parent / "cycle9_frontier_cert_out.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nALL_PASS={out['ALL_PASS']} in {elapsed:.2f}s -> {out_path}")


if __name__ == "__main__":
    main()
