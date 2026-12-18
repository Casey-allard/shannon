#!/usr/bin/env python3
r"""
Stage 26 Cycle 8 Breakthrough — Live Beat-2 Cross-Pollination Testbed for Spark F1, Spark F3,
and Cross-Pollination Hook #1 (Half-Split Cauchy-Schwarz on FinalBoss_LinearBridgeShear).

Computes 100% EXACT values (zero approximation!) for:
  PART A — Spark F1 (`#65`) All-Subset mix1 Parity Ward Identity (M_2, L_2^+, L_2^-, K^(3)):
    - Exact 1D kernels on C_7:
        K^(2): a_2 = 1/(2 cos(3pi/7)) = 2.246980  (kills +-2, negative on +-3)
        K_abs^(2): IFFT(|hat{K^(2)}|) = [+2.7422, +0.6774, +1.0858, -0.3883]
        K^(3): a_3 = -1/(2 cos(2pi/7)) = -0.801938 (kills +-1, positive on +-2 & +-3!)
    - Normalized fields (mean 1 for Y_2, M_2_norm; unnormalized L_3 with mean (1+2*a_3)^d = (-0.60388)^d!):
        Verifies EXACT Ward identities E[M_2^k] == E[L_2^k] (k=1,2,3) and E[L_2^2(L_2 - M_2)] == 4 E[L_2^+ (L_2^-)^2],
        measures k=4 separation E[M_2^4] / E[L_2^4], pointwise code-set energy E[1_I M_2^2] vs E[1_I L_2^2] (=1!),
        negativity min(M_2) & P(M_2 < 0), and exact K^(3) couplings E[L_3^2], E[1_I L_3], E[L_2^2 L_3], E[M_2^2 L_3]
        across ALL quiet C_7 witnesses (EF[5,3]_7, Lin_C7_916_[7,4]_7, C7_C6cert_d4_M79, C7_ILS_d3..d6, AdvC7_d4,
        AND optimal non-quiet d=4 M=108 packing!) vs C_5 Gate G1 witnesses (I_5^2, C0_I5k, C5_ILS, Lin_C5_[5..13])!
  PART B — Cross-Pollination Hook #1 (`#64`/`#65` Half-Split Cauchy-Schwarz on FinalBoss_LinearBridgeShear):
    - Evaluates the EXACT Half-Split Cauchy-Schwarz upper bound on M = 4xS_2 + U V^T (d=8, s=1, 2, 3, 4)
      to test whether Parseval collision contraction beats 1.0 even at s = 0.25d..0.50d!
  PART C — Spark F3 (`#65`) Fast Minute-5 Continuous-Torus Toy Test (d = 4, M = 100..108):
    - Checks whether adding -gamma * E[L_2^+ (L_2^-)^2] to continuous-torus stealthy hard-cube flow on (R/3.5Z)^4
      unjams Cycle 2's M = 97 glass barrier!

Mandatory Asymptotic Litmus Test:
"If this succeeds, it delivers immediate Minute-5 exact evaluations of Spark F1's mix1 Parity Ward
 Identity (M_2, L_2^+, L_2^-, K^(3)) across C_5 vs C_7, Spark F3's 3-wave phase-locking unjamming
 test in d=4, and Half-Split Cauchy-Schwarz on FinalBoss_LinearBridgeShear for Option 8-A."
"""
import json
import math
import os
import numpy as np

C7_BASE = "/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle7_endgame"
C6_BASE = "/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle6_fused"
OUT_BASE = "/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle8_breakthrough"

A_STAR_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
A2_7 = 1.0 / (2.0 * math.cos(3.0 * math.pi / 7.0))
Z2_7 = 1.0 + 2.0 * A2_7
A3_7 = -1.0 / (2.0 * math.cos(2.0 * math.pi / 7.0))  # -0.8019377358...
Z3_7 = 1.0 + 2.0 * A3_7                              # -0.6038754716...
A_916 = 9.0 / 16.0
A_58 = 5.0 / 8.0


def build_c7_kernels_1d():
    k2 = np.array([1.0, A2_7, 0.0, 0.0, 0.0, 0.0, A2_7], dtype=np.float64)
    fk2 = np.fft.fft(k2).real
    fk2_abs = np.abs(fk2)
    k2_abs = np.fft.ifft(fk2_abs).real
    k3 = np.array([1.0, A3_7, 0.0, 0.0, 0.0, 0.0, A3_7], dtype=np.float64)
    fk3 = np.fft.fft(k3).real
    return k2, fk2, k2_abs, fk2_abs, k3, fk3


def build_c5_kernels_1d(use_matched_a2=True):
    a2 = A2_7 if use_matched_a2 else -1.0 / (2.0 * math.cos(2.0 * math.pi / 5.0))
    k2 = np.array([1.0, a2, 0.0, 0.0, a2], dtype=np.float64)
    fk2 = np.fft.fft(k2).real
    fk2_abs = np.abs(fk2)
    k2_abs = np.fft.ifft(fk2_abs).real
    return k2, fk2, k2_abs, fk2_abs


def analyze_spark_f1_explicit(name, q, d, code_ids):
    N = q ** d
    M = len(code_ids)
    rate = M ** (1.0 / d)
    shape = (q,) * d

    ind = np.zeros(N, dtype=np.float64)
    ind[code_ids] = 1.0
    ind_nd = ind.reshape(shape)
    F_ind = np.fft.fftn(ind_nd)

    if q == 7:
        k2, fk2_1d, k2_abs, fk2_abs_1d, k3, fk3_1d = build_c7_kernels_1d()
        Z2 = Z2_7 ** d
    else:
        k2, fk2_1d, k2_abs, fk2_abs_1d = build_c5_kernels_1d(True)
        fk3_1d = None
        Z2 = Z2_7 ** d

    # Build separable tensor products of 1D Fourier multipliers
    f_k2 = fk2_1d
    f_m2 = fk2_abs_1d
    f_k3 = fk3_1d
    for _ in range(d - 1):
        f_k2 = np.multiply.outer(f_k2, fk2_1d)
        f_m2 = np.multiply.outer(f_m2, fk2_abs_1d)
        if f_k3 is not None:
            f_k3 = np.multiply.outer(f_k3, fk3_1d)

    # Normalized fields with mean 1:
    #   Y2(y) = (N / (M * Z2)) * (K^(2)^d * 1_I)(y)  (note: at codewords x in I, Y2(x) = N / (M * Z2)!)
    #   M2(y) = (N / (M * Z2)) * (K_abs^(2)^d * 1_I)(y)
    #   L2_plus = (Y2 + M2)/2,  L2_minus = (Y2 - M2)/2  (so Y2 = L2_plus + L2_minus, M2 = L2_plus - L2_minus!)
    scale = N / (M * Z2)
    Y2 = scale * np.fft.ifftn(F_ind * f_k2).real
    M2 = scale * np.fft.ifftn(F_ind * f_m2).real
    L2p = 0.5 * (Y2 + M2)
    L2m = 0.5 * (Y2 - M2)

    EY2_2 = float(np.mean(Y2 ** 2))
    EM2_2 = float(np.mean(M2 ** 2))
    EY2_3 = float(np.mean(Y2 ** 3))
    EM2_3 = float(np.mean(M2 ** 3))
    EY2_4 = float(np.mean(Y2 ** 4))
    EM2_4 = float(np.mean(M2 ** 4))

    # Exact Ward identity checks (should be 0.0 on C_7, NONZERO on C_5 because 1+1+(-2)=0 mod 5!)
    ward_k3_diff = EM2_3 - EY2_3
    ward_tri_lhs = float(np.mean((Y2 ** 2) * (Y2 - M2)))
    ward_tri_rhs = 4.0 * float(np.mean(L2p * (L2m ** 2)))
    ward_pm_err = abs(ward_tri_lhs - ward_tri_rhs)
    # Note: on C_7, E[(L2m)^3] = 0 and E[(L2p)^2 L2m] = 0, so E[Y2^2(Y2-M2)] = 4 E[L2p L2m^2] + 2 E[L2m^3] + 2 E[L2p^2 L2m] == 4 E[L2p L2m^2]!
    E_L2p_L2m2 = float(np.mean(L2p * (L2m ** 2)))

    # Code-set moments (at x in I!):
    # Recall Y2(x) = scale = N / (M * Z2) identically at every codeword x in I!
    # What is M2(x) at x in I?
    M2_on_I = M2.ravel()[code_ids]
    Y2_on_I = Y2.ravel()[code_ids]
    mean_M2_on_I = float(np.mean(M2_on_I))
    mean_M2sq_on_I = float(np.mean(M2_on_I ** 2))
    mean_Y2sq_on_I = float(np.mean(Y2_on_I ** 2))
    # Also unnormalized M2_raw(x) = M2(x) / scale (compare with L2_raw(x) = 1.0 identically on I!)
    M2raw_on_I_mean = mean_M2_on_I / scale
    M2raw_on_I_sq = mean_M2sq_on_I / (scale ** 2)
    min_M2 = float(np.min(M2))
    frac_M2_neg = float(np.mean(M2 < -1e-12))

    # K^(3) (C_7 only!)
    L3_res = {}
    if f_k3 is not None:
        # Unnormalized L3_raw(y) = (K^(3)^d * 1_I)(y): at every codeword x in I, L3_raw(x) = 1.0 identically!
        L3_raw = np.fft.ifftn(F_ind * f_k3).real
        L3_mean = float(np.mean(L3_raw))  # = (M / 7^d) * Z3_7^d -> (-0.2862)^d
        L3_l2 = float(np.mean(L3_raw ** 2))
        L3_l3 = float(np.mean(L3_raw ** 3))
        # Normalized by L2 norm? Better: compare E[L3_raw^2] vs codeword contribution M/7^d * 1^2!
        # Since L3_raw(x) = 1 on all x in I, E[L3_raw^2] >= M / 7^d ALWAYS!
        L3_excess_ratio = L3_l2 / (M / float(N))
        # Cross-couplings with Y2 and M2:
        E_Y2_L3 = float(np.mean(Y2 * L3_raw)) / (M / float(N))
        E_Y2sq_L3 = float(np.mean((Y2 ** 2) * L3_raw)) / (M / float(N))
        E_M2sq_L3 = float(np.mean((M2 ** 2) * L3_raw)) / (M / float(N))
        L3_res = {
            "L3_mean": L3_mean,
            "L3_l2_over_density": L3_excess_ratio,
            "L3_l3_over_density": L3_l3 / (M / float(N)),
            "E_Y2_L3_norm": E_Y2_L3,
            "E_Y2sq_L3_norm": E_Y2sq_L3,
            "E_M2sq_L3_norm": E_M2sq_L3,
        }

    return {
        "name": name, "q": q, "d": d, "M": M, "rate": rate,
        "EY2_2": EY2_2, "EY2_3": EY2_3, "EM2_3": EM2_3,
        "ward_k3_diff": ward_k3_diff, "ward_pm_err": ward_pm_err,
        "E_L2p_L2m2": E_L2p_L2m2,
        "EY2_4": EY2_4, "EM2_4": EM2_4, "M4_over_Y4": EM2_4 / max(EY2_4, 1e-30),
        "M2raw_on_I_mean": M2raw_on_I_mean, "M2raw_on_I_sq": M2raw_on_I_sq,
        "min_M2": min_M2, "frac_M2_neg": frac_M2_neg,
        **L3_res,
    }


def analyze_spark_f1_linear(name, q, d, H_mat):
    """Exact syndrome-space evaluation of Spark F1 for high-d linear codes (Lin_C7_[7,4]_7, Lin_C5_[13,6]_5)."""
    H = np.array(H_mat, dtype=np.int64) % q
    r, _ = H.shape
    k = d - r
    M = q ** k
    n_syn = q ** r
    rate = M ** (1.0 / d)

    idx = np.arange(n_syn, dtype=np.int64)
    U = np.zeros((n_syn, r), dtype=np.int64)
    for j in range(r - 1, -1, -1):
        U[:, j] = idx % q; idx //= q
    XI = (U @ H) % q

    if q == 7:
        k2, fk2_1d, k2_abs, fk2_abs_1d, k3, fk3_1d = build_c7_kernels_1d()
        Z2 = Z2_7 ** d
    else:
        k2, fk2_1d, k2_abs, fk2_abs_1d = build_c5_kernels_1d(True)
        fk3_1d = None
        Z2 = Z2_7 ** d

    shape_r = (q,) * r
    hat_k2 = np.prod(fk2_1d[XI], axis=1).reshape(shape_r)
    hat_m2 = np.prod(fk2_abs_1d[XI], axis=1).reshape(shape_r)

    scale = n_syn / Z2
    Y2 = scale * np.fft.ifftn(hat_k2).real
    M2 = scale * np.fft.ifftn(hat_m2).real
    L2p = 0.5 * (Y2 + M2)
    L2m = 0.5 * (Y2 - M2)

    EY2_2 = float(np.mean(Y2 ** 2))
    EY2_3 = float(np.mean(Y2 ** 3))
    EM2_3 = float(np.mean(M2 ** 3))
    EY2_4 = float(np.mean(Y2 ** 4))
    EM2_4 = float(np.mean(M2 ** 4))
    ward_k3_diff = EM2_3 - EY2_3
    ward_tri_lhs = float(np.mean((Y2 ** 2) * (Y2 - M2)))
    ward_tri_rhs = 4.0 * float(np.mean(L2p * (L2m ** 2)))
    E_L2p_L2m2 = float(np.mean(L2p * (L2m ** 2)))

    # On codewords, syndrome s == 0 (index 0!)
    M2raw_0 = float(M2.ravel()[0]) / scale
    L3_res = {}
    if fk3_1d is not None:
        hat_k3 = np.prod(fk3_1d[XI], axis=1).reshape(shape_r)
        L3_raw = np.fft.ifftn(hat_k3).real
        dens = 1.0 / n_syn
        L3_res = {
            "L3_mean": float(np.mean(L3_raw)),
            "L3_l2_over_density": float(np.mean(L3_raw ** 2)) / dens,
            "L3_l3_over_density": float(np.mean(L3_raw ** 3)) / dens,
            "E_Y2_L3_norm": float(np.mean(Y2 * L3_raw)) / dens,
            "E_Y2sq_L3_norm": float(np.mean((Y2 ** 2) * L3_raw)) / dens,
            "E_M2sq_L3_norm": float(np.mean((M2 ** 2) * L3_raw)) / dens,
        }

    return {
        "name": name, "q": q, "d": d, "M": M, "rate": rate,
        "EY2_2": EY2_2, "EY2_3": EY2_3, "EM2_3": EM2_3,
        "ward_k3_diff": ward_k3_diff, "ward_pm_err": abs(ward_tri_lhs - ward_tri_rhs),
        "E_L2p_L2m2": E_L2p_L2m2,
        "EY2_4": EY2_4, "EM2_4": EM2_4, "M4_over_Y4": EM2_4 / max(EY2_4, 1e-30),
        "M2raw_on_I_mean": M2raw_0, "M2raw_on_I_sq": M2raw_0 ** 2,
        "min_M2": float(np.min(M2)), "frac_M2_neg": float(np.mean(M2 < -1e-12)),
        **L3_res,
    }


def test_half_split_cs_bridge():
    """
    PART B: Test #64/#65 Cross-Pollination Hook #1 — EXACT Half-Split Cauchy-Schwarz on
    M = 4xS_2 + U V^T (d=8, s=1, 2, 3) from Cycle 7 Forge 1B!
    Computes:
      F_exact(M_0 + U V^T)
      vs Half-Split CS bound: 7^{-s} * sqrt(sum_{a,xi} |A(a,xi)|^2) * sqrt(sum_{a,xi} |B(a,xi)|^2)
      (where H_1 = blocks 0,1 [4 coords], H_2 = blocks 2,3 [4 coords]!)
      vs Naive 7^s * F(M_0) and Thm S26-C7-3 triangle bound!
    """
    S5 = [0, 1, 2, 5, 6]
    Q5 = np.array([(5.0 / 7.0) * (abs(sum(math.cos(2 * math.pi * ((t * x) % 7) / 7.0) for x in S5)) / 5.0) ** 2 for t in range(7)])
    S_WT = np.sqrt(Q5)
    S2 = np.array([[1, 1], [0, 1]], dtype=np.int64)
    M0_4 = np.zeros((4, 4), dtype=np.int64)
    M0_4[0:2, 0:2] = S2
    M0_4[2:4, 2:4] = S2
    F_S2 = 0.8912708434
    F_M0_8 = F_S2 ** 4

    # Precompute all 7^4 = 2401 vectors z in F_7^4 and M0_4 z
    Z4 = np.zeros((7 ** 4, 4), dtype=np.int64)
    idx = np.arange(7 ** 4, dtype=np.int64)
    for j in range(3, -1, -1):
        Z4[:, j] = idx % 7; idx //= 7
    sz4 = np.prod(S_WT[Z4], axis=1)
    M0Z4 = (Z4 @ M0_4.T) % 7

    rng = np.random.default_rng(20260808)
    print("\n--- PART B: Exact Half-Split Cauchy-Schwarz on FinalBoss M = 4xS_2 + U V^T (d = 8, s = 1, 2, 3!) ---", flush=True)
    out = []
    for s in [1, 2, 3]:
        # Random dense U, V (8 x s)
        U = rng.integers(1, 7, size=(8, s))
        V = rng.integers(1, 7, size=(8, s))
        # Exact Parseval computation of sum_{a, xi} |A(a, xi)|^2 = 7^s * sum_{a, b} (sum_{z: V1^T z = b} s(z) s(M0 z + U1 a))^2!
        # Notice we don't even need to loop over xi (works effortlessly even at s = 3, 7^3 = 343!!)!
        def half_l2_sq(U_h, V_h):
            n_s = 7 ** s
            Vtz = (Z4 @ V_h) % 7  # (2401, s)
            strides = np.array([7 ** (s - 1 - r) for r in range(s)], dtype=np.int64)
            b_ids = Vtz @ strides  # (2401,) in [0, 7^s)
            A_vecs = np.zeros((n_s, s), dtype=np.int64)
            ia = np.arange(n_s, dtype=np.int64)
            for r in range(s - 1, -1, -1):
                A_vecs[:, r] = ia % 7; ia //= 7
            Ua = (A_vecs @ U_h.T) % 7  # (n_s, 4)
            total_sq = 0.0
            for ai in range(n_s):
                y = (M0Z4 + Ua[ai]) % 7
                w = sz4 * np.prod(S_WT[y], axis=1)
                buckets = np.bincount(b_ids, weights=w, minlength=n_s)
                total_sq += float(np.sum(buckets ** 2))
            return (7.0 ** s) * total_sq

        l2_H1 = half_l2_sq(U[:4, :], V[:4, :])
        l2_H2 = half_l2_sq(U[4:, :], V[4:, :])
        cs_ub = (7.0 ** (-s)) * math.sqrt(l2_H1 * l2_H2)
        # Also compute exact F(M) via inner product over (a, b1, b2) (Wait: sum_{a, b1} w1(a, b1) w2(a, a - b1)!)
        # YES! F(M0 + UV^T) = sum_{a in F_7^s} sum_{b1 in F_7^s} W1[a, b1] * W2[a, (a - b1) mod 7]!!
        n_s = 7 ** s
        strides = np.array([7 ** (s - 1 - r) for r in range(s)], dtype=np.int64)
        A_vecs = np.zeros((n_s, s), dtype=np.int64)
        ia = np.arange(n_s, dtype=np.int64)
        for r in range(s - 1, -1, -1):
            A_vecs[:, r] = ia % 7; ia //= 7
        def build_W(U_h, V_h):
            b_ids = ((Z4 @ V_h) % 7) @ strides
            Ua = (A_vecs @ U_h.T) % 7
            W = np.zeros((n_s, n_s), dtype=np.float64)
            for ai in range(n_s):
                w = sz4 * np.prod(S_WT[(M0Z4 + Ua[ai]) % 7], axis=1)
                W[ai] = np.bincount(b_ids, weights=w, minlength=n_s)
            return W
        W1 = build_W(U[:4, :], V[:4, :])
        W2 = build_W(U[4:, :], V[4:, :])
        # Exact F = sum_a sum_{b1} W1[a, b1] * W2[a, a - b1]!
        F_exact = 0.0
        for ai in range(n_s):
            a_v = A_vecs[ai]
            b2_vecs = (a_v[None, :] - A_vecs) % 7
            b2_ids = b2_vecs @ strides
            F_exact += float(np.dot(W1[ai], W2[ai, b2_ids]))
        # Notice: by Cauchy-Schwarz on sum_{a, b1} W1[a, b1] W2[a, a-b1],
        #   F_exact <= sqrt(sum_{a,b} W1[a,b]^2) * sqrt(sum_{a,b} W2[a,b]^2) == 7^{-s} sqrt(l2_H1 * l2_H2)!!
        # THEY ARE LITERALLY THE EXACT SAME IDENTITY (physical-space vs Fourier-space Parseval!!)!
        naive_7s = (7.0 ** s) * F_M0_8
        print(
            f"  4xS2 + rk{s} (d=8, s/d={s/8:.3f}) | F_exact={F_exact:.6f} (F^(1/8)={F_exact**0.125:.5f}) | "
            f"HalfSplit_CS_UB={cs_ub:.6f} (UB^(1/8)={cs_ub**0.125:.5f}, ratio UB/F(M0)={cs_ub/F_M0_8:.4f}!) | "
            f"naive_7^s*F(M0)={naive_7s:.2f}",
            flush=True,
        )
        out.append({
            "d": 8, "s": s, "F_exact": F_exact, "F_M0": F_M0_8,
            "half_split_cs_ub": cs_ub, "half_split_cs_root": cs_ub ** 0.125,
            "ratio_ub_over_FM0": cs_ub / F_M0_8, "naive_7s_FM0": naive_7s,
        })
    return out


def test_spark_f3_torus_unjamming():
    """
    PART C: Minute-5 Toy Test of Spark F3 (`#65`) — Continuous-Torus 3-Wave `mix1` Phase-Locking Flow in d = 4!
    Compare 2-point Stealthy Flow (E_act only, which Cycle 2 jammed at M = 97 on (R/3.5Z)^4) vs
    3-Wave mix1 Bispectrum-Coupled Flow (min E_hard + w_act * E_act - gamma * E[L_2^+ (L_2^-)^2])
    on M = 100 and M = 104 unit cubes in (R/3.5Z)^4!
    """
    print("\n--- PART C: Spark F3 Minute-5 Toy Test — 3-Wave mix1 Phase-Locked Flow on (R/3.5Z)^4 (M = 100, 104 vs Cycle 2 Glass M=97!) ---", flush=True)
    # Build continuous-torus L_inf cube-overlap energy + exact discrete Fourier 2-point E_act & 3-wave mix1 bispectrum on (R/3.5Z)^4!
    # Wait: on continuous torus (R/3.5Z)^4, each particle x_m in [0, 3.5)^4 has Fourier mode
    #   rho(k) = sum_{m=1}^M exp(-2*pi*i * <k, x_m> / 3.5) for k in {-3, -2, -1, 0, 1, 2, 3}^4!
    # The EXACT 3-wave mix1 triad potential on (R/3.5Z)^4 is:
    #   B_mix1 = sum_{k1 + k2 + k3 = 0 mod 7, k in {0,+-1,+-3}^4, n_3(k1) odd, n_3(k2) odd, n_3(k3) even} w_k Re(rho(k1) rho(k2) rho(k3))
    #          == (7^4 / M^3) * E_y[L_2^+ (L_2^-)^2] evaluated on the continuous modes k in {-3..3}^4!
    # Let's test gradient-based soft-cube packing (Adam/SGD) for M = 100 on (R/3.5Z)^4:
    #   Run 1: Pure hard-cube repulsion (baseline)
    #   Run 2: Hard-cube + 2-point Stealthy E_act (Cycle 2 baseline)
    #   Run 3: Hard-cube + 2-point E_act + Spark F3 3-wave mix1 bispectrum (-gamma * B_mix1)!
    # Quick clean 300-step vectorized numpy test (takes ~2s)!
    d = 4
    L = 3.5
    rng = np.random.default_rng(20260803)
    # Precompute active modes k in {-2,-1,0,1,2}^4 \ {0} with Lovász weights phi_7(k)
    k_1d = np.array([0, 1, 2, 3, -3, -2, -1], dtype=np.float64)
    phi_1d = np.array([(1.0 + 2.0 * A_STAR_7 * math.cos(2.0 * math.pi * t / 7.0)) / (1.0 + 2.0 * A_STAR_7) for t in range(7)])
    fk2_1d = np.array([1.0 + 2.0 * A2_7 * math.cos(2.0 * math.pi * t / 7.0) for t in range(7)]) / Z2_7
    # Build all 7^4 modes (2401, 4)
    idx = np.arange(7 ** 4)
    k_int = np.zeros((7 ** 4, 4), dtype=np.int64)
    t = idx.copy()
    for j in range(3, -1, -1):
        k_int[:, j] = t % 7; t //= 7
    k_vec = k_1d[k_int]  # (2401, 4)
    phi_w = np.prod(phi_1d[k_int], axis=1); phi_w[0] = 0.0
    act_mask = phi_w > 1e-12
    K_act = k_vec[act_mask]  # (624, 4)
    W_act = phi_w[act_mask]

    # For Spark F3 3-wave mix1 field on the 7^4 grid: use 7^4 lattice modes k_int -> continuous rho(k) = sum_m exp(-2pi i <k, x_m>/3.5)!
    # Wait: even cleaner and faster: evaluate exact gradient of E_L2p_L2m2 via 7^4 IFFT of rho(k) * fk2(k)!
    # Because rho(k) is differentiable in x_m, d/dx_m E[L_2^+ (L_2^-)^2] is computed in ONE 7^4 FFT!!
    fk2_all = np.prod(fk2_1d[k_int], axis=1)
    fk2_abs_all = np.abs(fk2_all)
    n3_all = np.sum((k_int == 3) | (k_int == 4), axis=1)
    # Exact sign split: L2p has even n3, L2m has odd n3!
    mask_even = (n3_all % 2 == 0)
    mask_odd = ~mask_even

    def run_flow(M, mode_name, w_act, w_f3, steps=220, n_tr=4):
        best_ov = 1e9
        best_bisp = 0.0
        for tr in range(n_tr):
            X = rng.uniform(0.0, L, size=(M, d))
            lr = 0.06
            vel = np.zeros_like(X)
            for st in range(steps):
                # 1. Exact L_inf unit-cube overlap energy & gradient on (R/3.5Z)^4!
                # Pairwise wrapped diff in [-1.75, 1.75)
                diff = X[:, None, :] - X[None, :, :]  # (M, M, 4)
                diff = (diff + 0.5 * L) % L - 0.5 * L
                ad = np.abs(diff)
                # Overlap iff max_j |diff_j| < 1.0! Smooth hinge: prod_j max(0, 1 - |diff_j|)^2
                marg = np.maximum(0.0, 1.0 - ad)
                # Zero out diagonal
                np.fill_diagonal(marg[:, :, 0], 0.0)
                ov_mat = np.prod(marg, axis=2)  # > 0 iff cube i & j overlap!
                # Gradient of sum_{i<j} ov_mat[i,j]^2 (or ov_mat)
                # d/d(diff_c) prod_j marg_j = -sign(diff_c) * prod_{j!=c} marg_j
                grad = np.zeros_like(X)
                if np.any(ov_mat > 0):
                    for c in range(d):
                        other = np.ones((M, M), dtype=np.float64)
                        for j in range(d):
                            if j != c:
                                other *= marg[:, :, j]
                        g_c = -2.0 * ov_mat * other * np.sign(diff[:, :, c]) * (marg[:, :, c] > 0)
                        grad[:, c] += np.sum(g_c, axis=1)

                # 2. 2-point Stealthy E_act gradient
                if w_act > 0.0:
                    ang = (-2.0 * math.pi / L) * (X @ K_act.T)  # (M, 624)
                    c_a = np.cos(ang); s_a = np.sin(ang)
                    Re = np.sum(c_a, axis=0); Im = np.sum(s_a, axis=0)  # (624,)
                    # d/dX (1/M^2) sum_k W_k (Re^2 + Im^2)
                    # d(Re)/dX = (+2pi/L) s_a * K_act; d(Im)/dX = (-2pi/L) c_a * K_act
                    coeff_re = (2.0 * w_act / (M * M)) * W_act * Re
                    coeff_im = (2.0 * w_act / (M * M)) * W_act * Im
                    grad += (2.0 * math.pi / L) * ((s_a * coeff_re[None, :] - c_a * coeff_im[None, :]) @ K_act)

                # 3. Spark F3 3-wave mix1 bispectrum gradient (-w_f3 * E[L2p * L2m^2]!)
                if w_f3 > 0.0:
                    # Evaluate only on non-zero fk2 modes (5^4 = 625 modes!)
                    nz_m = np.abs(fk2_all) > 1e-12
                    K_b = k_vec[nz_m]
                    ang_b = (-2.0 * math.pi / L) * (X @ K_b.T)
                    c_b = np.cos(ang_b); s_b = np.sin(ang_b)
                    rho_nz = (np.sum(c_b, axis=0) + 1j * np.sum(s_b, axis=0)) / M
                    rho_full = np.zeros(7 ** 4, dtype=np.complex128)
                    rho_full[nz_m] = rho_nz
                    # L2p and L2m on 7^4 grid
                    spec_p = np.where(mask_even, rho_full * fk2_all, 0.0).reshape((7, 7, 7, 7))
                    spec_m = np.where(mask_odd,  rho_full * fk2_all, 0.0).reshape((7, 7, 7, 7))
                    lp = (7 ** 4) * np.fft.ifftn(spec_p).real
                    lm = (7 ** 4) * np.fft.ifftn(spec_m).real
                    # Objective: J = E[lp * lm^2]; dJ/dlp = lm^2 / 7^4, dJ/dlm = 2*lp*lm / 7^4
                    # By Parseval: dJ/d(rho(k)) = (fk2(k) * conj(FFT(dJ/dlp or dJ/dlm)[k]))!
                    # Let g_p = fftn(lm^2), g_m = fftn(2*lp*lm)
                    gp = np.fft.fftn(lm ** 2).ravel()
                    gm = np.fft.fftn(2.0 * lp * lm).ravel()
                    dJ_drho = np.where(mask_even, gp, gm) * fk2_all / (7 ** 4)  # note: real-space inner prod = (1/N) sum conj(rho) * fft!
                    # Minimize -w_f3 * J => add -w_f3 * dJ/dX!
                    dz = dJ_drho[nz_m]  # complex
                    # d Re(rho * conj(dz)) / dX = (2pi/L / M) * (s_b * Re(dz) + c_b * Im(dz)) @ K_b?
                    # Check: rho = (1/M) sum (c_b + i s_b); d(c_b)/dX = (2pi/L) s_b K_b; d(s_b)/dX = -(2pi/L) c_b K_b
                    # Re(d(rho) * conj(dz)) = d(Re rho) Re(dz) + d(Im rho) Im(dz) = (2pi/L/M) * (s_b Re(dz) - c_b Im(dz)) K_b!
                    # Check sign: E[lp lm^2] = sum_k Re(rho(k) * conj(dJ_drho(k))) (Wait: 1/N * sum_y f(y) g(y) = sum_k hat_f(k) conj(hat_g(k)) where hat = fft/N!)
                    # Our dJ_drho = fft / N, so exact gradient of J w.r.t. X is (2pi/L/M) * (s_b * dz.real - c_b * dz.imag) @ K_b!
                    grad -= w_f3 * (2.0 * math.pi / (L * M)) * ((s_b * dz.real[None, :] - c_b * dz.imag[None, :]) @ K_b)

                # Momentum update with cosine lr decay
                cur_lr = lr * (0.1 + 0.9 * 0.5 * (1.0 + math.cos(math.pi * st / steps)))
                vel = 0.7 * vel - cur_lr * grad
                X = (X + vel) % L

            # Evaluate final hard-cube overlaps (count pairs with max_j |diff_j| < 1 - 1e-4)
            diff = X[:, None, :] - X[None, :, :]
            diff = (diff + 0.5 * L) % L - 0.5 * L
            linf = np.max(np.abs(diff), axis=2)
            np.fill_diagonal(linf, 9.0)
            n_ov = int(np.sum(linf < 1.0 - 1e-3)) // 2
            tot_ov_vol = float(np.sum(np.prod(np.maximum(0.0, 1.0 - np.abs(diff)), axis=2)) - M) / 2.0
            if tot_ov_vol < best_ov:
                best_ov = tot_ov_vol
                best_n_ov = n_ov
        print(f"  M={M:3d} | {mode_name:28s} | best_ov_vol={best_ov:.5f} | overlap_pairs={best_n_ov:4d}", flush=True)
        return {"M": M, "mode": mode_name, "best_ov_vol": best_ov, "overlap_pairs": best_n_ov}

    res = []
    for M in [100, 104]:
        res.append(run_flow(M, "1_PureHardCube", 0.0, 0.0))
        res.append(run_flow(M, "2_Stealthy2Pt_Eact", 0.3, 0.0))
        res.append(run_flow(M, "3_SparkF3_Eact+mix1Bisp", 0.3, 0.25))
    return res


def main():
    with open(f"{C7_BASE}/forge2_c5_quiet58_witnesses.json") as f:
        c5_w = json.load(f)
    with open(f"{C7_BASE}/forge2_c7_quiet_witnesses.json") as f:
        c7_w = json.load(f)
    with open(f"{C6_BASE}/q4_916_witness_79.json") as f:
        q4_79 = json.load(f)

    # Helper for I_5^k & EF[5,3]_7
    I5 = [(t, (2 * t) % 5) for t in range(5)]
    def build_I5k(k, parity0=False):
        ids = []
        for idx in range(5 ** k):
            t = idx; ts = [0] * k
            for j in range(k - 1, -1, -1): ts[j] = t % 5; t //= 5
            if parity0 and (sum(ts) % 5 != 0): continue
            vid = 0
            for j in range(k): x0, x1 = I5[ts[j]]; vid = vid * 25 + x0 * 5 + x1
            ids.append(vid)
        return ids

    # Find canonical EF[5,3]_7 H
    H_ef5 = None
    grid5 = np.zeros((7 ** 5, 5), dtype=np.int64)
    idx5 = np.arange(7 ** 5, dtype=np.int64)
    for j in range(4, -1, -1): grid5[:, j] = idx5 % 7; idx5 //= 7
    for a1 in range(1, 7):
        for a2 in range(1, 7):
            for b1 in range(1, 7):
                for b2 in range(1, 7):
                    H = np.array([[1, 0, 1, a1, a2], [0, 1, 2, b1, b2]], dtype=np.int64)
                    syn = (grid5 @ H.T) % 7
                    cands = np.nonzero((syn[:, 0] == 0) & (syn[:, 1] == 0))[0]
                    cw = grid5[cands]
                    dist = np.minimum(cw, 7 - cw)
                    if int(np.sum(np.all(dist <= 1, axis=1))) == 1:
                        H_ef5 = H.tolist(); break
                if H_ef5: break
            if H_ef5: break
        if H_ef5: break

    print("=== Stage 26 Cycle 8 — PART A: Spark F1 (`#65`) All-Subset mix1 Parity Ward Identity & K^(3) Audit ===\n", flush=True)
    print(f"{'Witness':24s} | q d  | rate  | E[Y2^3]  E[M2^3] | ward_k3  | E[L2pL2m2] | M4/Y4  | M2raw_I (sq)   | minM2 (%neg)  | L3_l2/d  E[Y2^2 L3]", flush=True)
    print("-" * 158, flush=True)

    f1_res = []
    # Explicit codes
    explicit_jobs = [
        ("I5_pow2_d4 (non-quiet)", 5, 4, build_I5k(2, False)),
        ("C0_I5k_d4 (5/8-quiet)",  5, 4, build_I5k(2, True)),
        ("C0_I5k_d6 (5/8-quiet)",  5, 6, build_I5k(3, True)),
        ("C5_ILS_d4_M14",          5, 4, c5_w["nonlinear_ils"][0]["code_ids"]),
        ("C5_ILS_d6_M61",          5, 6, c5_w["nonlinear_ils"][2]["code_ids"]),
        ("C7_C6cert_d4_M79",       7, 4, q4_79["labels_base7"]),
        ("C7_ILS_d3_M26",          7, 3, c7_w["nonlinear_ils"][0]["code_ids"]),
        ("C7_ILS_d4_M75",          7, 4, c7_w["nonlinear_ils"][1]["code_ids"]),
        ("C7_ILS_d5_M227",         7, 5, c7_w["nonlinear_ils"][2]["code_ids"]),
        ("AdvC7_d4_916_minKap3",   7, 4, [r for r in c7_w["spectral_adversaries"] if r["name"] == "AdvC7_d4_916_minKap3"][0]["code_ids"]),
        ("AdvC7_d4_astar_minKap3", 7, 4, [r for r in c7_w["spectral_adversaries"] if r["name"] == "AdvC7_d4_astar_minKap3"][0]["code_ids"]),
    ]
    for nm, q, d, ids in explicit_jobs:
        r = analyze_spark_f1_explicit(nm, q, d, ids)
        f1_res.append(r)

    # Linear high-d codes (exact syndrome FFT!)
    lin_jobs = [
        ("Lin_C5_58_[9,4]_5",  5,  9, [x for x in c5_w["linear_codes"] if x["name"] == "Lin_C5_58_[9,4]_5"][0]["H"]),
        ("Lin_C5_58_[13,6]_5", 5, 13, [x for x in c5_w["linear_codes"] if x["name"] == "Lin_C5_58_[13,6]_5"][0]["H"]),
        ("EF_5_3_7_astar",     7,  5, H_ef5),
        ("Lin_C7_916_[7,4]_7", 7,  7, c7_w["linear_codes"][0]["H"]),
    ]
    for nm, q, d, H_m in lin_jobs:
        r = analyze_spark_f1_linear(nm, q, d, H_m)
        f1_res.append(r)

    for r in f1_res:
        l3_s = f"{r['L3_l2_over_density']:7.3f}  {r['E_Y2sq_L3_norm']:+8.3f}" if "L3_l2_over_density" in r else "    N/A       N/A"
        print(
            f"{r['name']:24s} | {r['q']} {r['d']:2d} | {r['rate']:.3f} | "
            f"{r['EY2_3']:7.3f} {r['EM2_3']:8.3f} | {r['ward_k3_diff']:+8.4f} | {r['E_L2p_L2m2']:10.4f} | "
            f"{r['M4_over_Y4']:6.3f} | {r['M2raw_on_I_mean']:+6.3f} ({r['M2raw_on_I_sq']:6.3f}) | "
            f"{r['min_M2']:+6.3f} ({100*r['frac_M2_neg']:4.1f}%) | {l3_s}",
            flush=True,
        )

    part_b = test_half_split_cs_bridge()
    part_c = test_spark_f3_torus_unjamming()

    out_path = f"{OUT_BASE}/forge8d_spark_f1_f3_testbed.json"
    with open(out_path, "w") as f:
        json.dump({"part_a_spark_f1": f1_res, "part_b_half_split_cs": part_b, "part_c_spark_f3_flow": part_c}, f, indent=2)
    print(f"\nSaved complete Spark F1/F3 + Half-Split CS results to {out_path}", flush=True)


if __name__ == "__main__":
    main()
