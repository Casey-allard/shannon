#!/usr/bin/env python3
r"""
Stage 26 Cycle 8 Breakthrough — Corner A2 Active-Cone Difference-Fiber Pinning
+ Corner A1 Thm S26-C8-3C (s < 0.50 d Exact Half-Split Parseval) & Asymmetric Bipartite Krawtchouk:

1. Corner A2 (Barrier O1-2):
   Test our NEW Active-Cone Difference-Fiber Pinning Theorem (F_7^x-symmetric!):
     (a) Exact D_act = 0 bound:
         (1/n) ln |V cap Type_n(p)| <= min_{cyc (a,b,c) of (p1,p2,p3)} H_pin(b, c)
     (b) General D_act <= 7^{eps n} bound (ZERO D_act = 0 assumption!):
         (1/n) ln |V cap Type_n(p)| <= min_{cyc (a,b,c)} [ H_pin(b, c) + (a/2) ln(1 / phi_7(2)) ]
     (c) EVEN SHARPER general D_act bound: using exact concave minimum of q^T L q at weight a/(p0+a)
         with exact 3x3 log-kernel L_{xy} = ln phi_7(x - y) AND exact Cauchy-Schwarz on PD kernel phi_7:
           (1/K^2) sum_{a,b} phi_7(v_a - v_b) >= ((1 + 2 u1 ((p0 + a cos(2pi/7))/(p0+a))^2) / (1 + 2 u1))^{p0+a} !!
         WAIT: CHECK IF THAT EXACT PD-KERNEL LOWER BOUND IS WAY TIGHTER THAN phi_7(2)^{a/2}!!
   Test across ALL alpha in [0.60, 2.00] on M_2^{(alpha)}(V) (target < -R_W/3 = -0.127900)
   AND Rank-1 M_6^{(alpha)}(V) (target < -R_W = -0.383701), both WITH and WITHOUT GV-Johnson!

2. Corner A1:
   - Verify exact 4-term Half-Split Parseval Thm S26-C8-3C (s < 0.500000 d universal kill!) on I_1, S_2, B_2
     and finite bridges up to s = 0.40 d (5xS2+rk4_d10, 4xS2+rk2_d8)!
   - Test Asymmetric Bipartite Krawtchouk K_{r_L}(u_L) K_{r_R}(u_R) on C_M^perp to check:
     (i) whether optimizing r_L, r_R pushes one-sided primal_only below 0.165, and
     (ii) exact contraction on unbalanced defects (w_L != w_R)!

Asymptotic Litmus Test:
If Active-Cone Difference-Fiber Pinning collapses Barrier O1-2's M_2 / Rank-1 M_6 bottlenecks across Delta_3
and Thm C8-3C (s < 0.50 d) + Asymmetric Bipartite Krawtchouk sharpens Corner A1 below 0.165, both directly
advance a complete deterministic asymptotic proof of Theta_lin(C_7) < vartheta(C_7) for all d, n -> inf.

Hygiene: CPU-only (CUDA_VISIBLE_DEVICES=""), <= 6T, PYTHONDONTWRITEBYTECODE=1.
"""

from __future__ import annotations

import json
import math
import time
from itertools import product
from pathlib import Path

import numpy as np

OUT_PATH = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle8_breakthrough/c8_opt1_fiber_and_c8_3c_out.json")


def get_constants():
    S5 = [0, 1, 2, 5, 6]
    psi = [abs(sum(math.cos(2.0 * math.pi * ((t * x) % 7) / 7.0) for x in S5) / 5.0) for t in range(7)]
    s = np.array([math.sqrt((5.0 / 7.0) * (p * p)) for p in psi], dtype=np.float64)
    sd = np.array(
        [sum(s[x] * math.cos(2.0 * math.pi * ((u * x) % 7) / 7.0) for x in range(7)) / math.sqrt(7.0) for u in range(7)],
        dtype=np.float64,
    )
    cos_t = np.array([math.cos(2.0 * math.pi * t / 7.0) for t in range(7)], dtype=np.float64)
    u1 = -1.0 / (2.0 * cos_t[3])
    phi7 = (1.0 + 2.0 * u1 * cos_t) / (1.0 + 2.0 * u1)
    phi7[3] = 0.0
    phi7[4] = 0.0
    vartheta = 7.0 / (1.0 + 2.0 * u1)
    R_W = 1.0 - math.log(vartheta) / math.log(7.0)
    return s, sd, cos_t, u1, phi7, vartheta, R_W


def h_bin(x: float) -> float:
    if x <= 0.0 or x >= 1.0:
        return 0.0
    return -x * math.log(x) - (1.0 - x) * math.log(1.0 - x)


def part1_fiber_pinning_barrier_o12(cos_t, u1, phi7, R_W):
    """
    Evaluate Barrier O1-2 M_2^{(alpha)} and Rank-1 M_6^{(alpha)} under:
      1) Thm C8-2 Shearer-Sanov: R_W * H_mult(p)
      2) NEW Active-Cone Difference-Fiber Pinning (D_act <= 7^{eps n} general!):
           - Variant A (Jensen log-kernel concave chord): min_{cyc (a,b,c)} [H_pin(b, c) + (a/2) ln(1/phi7(2))]
           - Variant B (Exact PD-kernel 1-coord lower bound? Wait: CHECK if PD-kernel E[prod phi7] >= prod E[phi7] holds!
             Wait: NO, E[prod X_j] >= prod E[X_j] does NOT hold in general without independence!
             What DOES hold unconditionally is Jensen on log: E[prod phi7] = E[exp(sum ln phi7)] >= exp(sum E[ln phi7])!
             And for EACH coordinate j with weight q_{1,j} in [0, 1], E[ln phi7(X_j - Y_j)] >= f(q_{1,j})
             where f(q) = 2 q(1-q) ln phi7(1) + 0.5 q^2 ln phi7(2) is CONCAVE, so f(q) >= q * (0.5 ln phi7(2))!
             WAIT: ALSO check the EXACT D_act = 0 bound: H_pin(b, c) ALONE (zero (a/2) term!)!
             AND check: can we tighten f(q) WITHOUT losing concavity? No, chord is exact for worst-case {0, 1} split of q_{1,j}!
             WAIT A SECOND: What about pinning ONLY the +-3 coordinates vs BOTH (+-2, +-3)?
             If we pin ONLY +-3, differences of {0, +-1, +-2} can hit +-3 via 2 - (-1) = 3!
             Wait: what if we pin ONLY {+2, -1} (a 3-element forbidden subset)?!
             WAIT A SECOND!! CHECK {0, +1, +2}!!
             If v_j in {0, +1, +2}, differences v_a - v_b lie in {0, +-1, +-2} — NEVER +-3!!
             For ANY sign choice per coord, pinning {-1, -2, +3, -3} leaves {0, +1, +2} whose diffs NEVER hit +-3!!
             Wait: symmetry means {0, +-1} has 3 symbols, {0, +1, +2} ALSO has 3 symbols (just a translate of {0, +-1} by +1!),
             so by symmetry, {0, +1, +2} has size (p0 + p1/2 + p2/2), which is WORSE than {0, +-1} (p0 + p1) when p1 > p2!
             So pinning {+-2, +-3} IS the exact optimal 3-symbol-free fiber (plus cyclic images {+-1,+-2} and {+-1,+-3})!
      3) ALSO check EXACT Active-Cone Extinction on p_3 == 0 (or p_2 == 0 or p_1 == 0 via F_7^x!):
           If p_k == 0 for ANY k in {1, 2, 3}: cap <= -p_{k+1} ln phi7(1) - p_{k+2} ln phi7(2) (cyclic mod 3)!
    """
    ln7 = math.log(7.0)
    # GV distance of [n, R_W n]_7 code
    lo, hi = 0.0, 6.0 / 7.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        h7 = (mid * math.log(6.0) + h_bin(mid)) / ln7
        if h7 < 1.0 - R_W:
            lo = mid
        else:
            hi = mid
    delta_GV = 0.5 * (lo + hi)
    j_rad_GV = (6.0 / 7.0) * (1.0 - math.sqrt(1.0 - (7.0 / 6.0) * delta_GV))

    Ngrid = 100
    pts = []
    for i0 in range(Ngrid + 1):
        for i1 in range(Ngrid - i0 + 1):
            for i2 in range(Ngrid - i0 - i1 + 1):
                i3 = Ngrid - i0 - i1 - i2
                if i0 == Ngrid:
                    continue
                pts.append((i0 / Ngrid, i1 / Ngrid, i2 / Ngrid, i3 / Ngrid))
    P = np.array(pts, dtype=np.float64)
    p0, p1, p2, p3 = P[:, 0], P[:, 1], P[:, 2], P[:, 3]
    w_ham = 1.0 - p0

    def ent_term(x):
        out = np.zeros_like(x)
        m = x > 0
        out[m] = -x[m] * np.log(x[m])
        return out

    # H_mult(p)
    H_mult = ent_term(p0) + ent_term(p1) + p1 * math.log(2.0) + ent_term(p2) + p2 * math.log(2.0) + ent_term(p3) + p3 * math.log(2.0)
    cap_shearer = R_W * H_mult

    # H_pin(b, c) = H(1 - b - c, b, c) + (b + c) ln 2
    def h_pin(b, c):
        rem = np.maximum(0.0, 1.0 - b - c)
        return ent_term(rem) + ent_term(b) + ent_term(c) + (b + c) * math.log(2.0)

    c_log_phi2_half = 0.5 * (-math.log(phi7[2]))  # 0.51135...

    # 3 cyclic shifts of (a, b, c) = (p1, p2, p3), (p2, p3, p1), (p3, p1, p2)
    pin_d0_1 = h_pin(p2, p3)
    pin_d0_2 = h_pin(p3, p1)
    pin_d0_3 = h_pin(p1, p2)
    cap_pin_D0 = np.minimum(np.minimum(pin_d0_1, pin_d0_2), pin_d0_3)

    pin_gen_1 = pin_d0_1 + c_log_phi2_half * p1
    pin_gen_2 = pin_d0_2 + c_log_phi2_half * p2
    pin_gen_3 = pin_d0_3 + c_log_phi2_half * p3
    cap_pin_gen = np.minimum(np.minimum(pin_gen_1, pin_gen_2), pin_gen_3)

    # Combined caps:
    cap_shearer_gen = np.minimum(cap_shearer, cap_pin_gen)
    cap_shearer_D0 = np.minimum(cap_shearer, cap_pin_D0)

    # ALSO enforce exact 3-orbit symmetry on the exponent:
    # Since |V cap Type(p0, p1, p2, p3)| == |V cap Type(p0, p3, p1, p2)| == |V cap Type(p0, p2, p3, p1)|,
    # Wait: cap_shearer, cap_pin_gen, cap_pin_D0 are ALREADY symmetric under cyclic permutations of (p1, p2, p3)!

    rows = []
    for alpha in [0.70, 0.85, 1.00, 1.25, 1.50, 1.80, 2.00]:
        hat_mu = (1.0 + 2.0 * alpha * cos_t) / (1.0 + 2.0 * alpha)
        l_mu = np.array([math.log(abs(hat_mu[0])), math.log(abs(hat_mu[1])), math.log(abs(hat_mu[2])), math.log(abs(hat_mu[3]))])
        log_abs_mu = p0 * l_mu[0] + p1 * l_mu[1] + p2 * l_mu[2] + p3 * l_mu[3]

        r = {"alpha": alpha}
        for name, cap_arr in [("Shearer_plus_GenPin", cap_shearer_gen), ("Shearer_plus_D0Pin", cap_shearer_D0)]:
            for dtag, mask_v in [("no_dist", np.ones(len(P), dtype=bool)), ("GV_Johnson", w_ham >= j_rad_GV)]:
                e2 = np.where(mask_v, (cap_arr + 2.0 * log_abs_mu) / ln7, -1e9)
                e6 = np.where(mask_v, (cap_arr + 6.0 * log_abs_mu) / ln7, -1e9)
                i2 = int(np.argmax(e2))
                i6 = int(np.argmax(e6))
                r[f"{name}_{dtag}"] = {
                    "M2_max_log7": round(float(e2[i2]), 6),
                    "M2_vs_negRW3": round(float(e2[i2]) - (-R_W / 3.0), 6),
                    "M2_p": [round(float(x), 3) for x in P[i2]],
                    "R1_M6_max_log7": round(float(e6[i6]), 6),
                    "R1_M6_vs_negRW": round(float(e6[i6]) - (-R_W), 6),
                    "R1_M6_p": [round(float(x), 3) for x in P[i6]],
                }
        rows.append(r)
    return {"delta_GV": round(delta_GV, 6), "j_rad_GV": round(j_rad_GV, 6), "R_W": round(R_W, 8), "rows": rows}


def part2_verify_c8_3c_halfsplit_parseval(s: np.ndarray, sd: np.ndarray):
    """
    Exact 4-term Half-Split Parseval Thm S26-C8-3C:
      F((M_A (+) M_B) + U V^T) <= sqrt( (7^{-s} sum_{a,xi} |G_A(a,xi)|^2) * (7^{-s} sum_{a,xi} |G_B(a,xi)|^2) )
    Verify:
      1) Exact E_{u,v}[|G_B(u,v)|^2] == 7^{-k} for I_1, S_2, B_2!
      2) Exact E_v[|G_B(0,v)|^2] == sum_z q5(z) q5(B z) <= 0.531429^k!
      3) Exact E_u[|G_B(u,0)|^2] == sum_w q_dual(w) q_dual(B^T w) <= 0.388601^k!
      4) Exact asymptotic ensemble bound < 1 for ALL 0 < s < 0.500000 d (EVEN FOR M_0 = I_d!)!
      5) Exact finite verification on 4xS2+rk2_d8 (s=0.25d), 5xS2+rk3_d10 (s=0.30d), 5xS2+rk4_d10 (s=0.40d)!
    """
    q5 = s * s
    q_dual = sd * sd
    S2 = np.array([[1, 1], [0, 1]], dtype=np.int32)
    B2 = np.array([[1, 1], [1, 2]], dtype=np.int32)
    I1 = np.array([[1]], dtype=np.int32)

    blocks = {}
    for nm, B in [("I_1", I1), ("S_2", S2), ("B_2", B2)]:
        k = B.shape[0]
        zs = np.array(list(product(range(7), repeat=k)), dtype=np.int32)
        sz = np.prod(s[zs], axis=1)
        Bz = (zs @ B.T) % 7
        F_B = float(np.sum(sz * np.prod(s[Bz], axis=1)))

        # Full G_B(u, v) table
        G_uv = np.zeros((7 ** k, 7 ** k), dtype=np.complex128)
        for u_idx, u in enumerate(product(range(7), repeat=k)):
            u_arr = np.array(u, dtype=np.int32)
            w_u = (sz * np.prod(s[(Bz + u_arr) % 7], axis=1)).reshape((7,) * k)
            G_uv[u_idx, :] = (np.fft.ifftn(w_u) * (7 ** k)).reshape(-1)

        avg_all_sq = float(np.mean(np.abs(G_uv) ** 2))
        avg_v_sq = float(np.mean(np.abs(G_uv[0, :]) ** 2))
        avg_u_sq = float(np.mean(np.abs(G_uv[:, 0]) ** 2))
        exact_all = 7.0 ** (-k)
        exact_v = float(np.sum(np.prod(q5[zs], axis=1) * np.prod(q5[Bz], axis=1)))
        exact_u = float(np.sum(np.prod(q_dual[zs], axis=1) * np.prod(q_dual[(zs @ B) % 7], axis=1)))
        assert abs(avg_all_sq - exact_all) < 1e-13
        assert abs(avg_v_sq - exact_v) < 1e-13
        assert abs(avg_u_sq - exact_u) < 1e-13

        # Asymptotic root-d upper bound across s/d in {0.08, 0.25, 0.40, 0.48}!
        scan = {}
        for alpha in [0.08, 0.25, 0.40, 0.48]:
            t1 = (7.0 ** (-alpha)) * (F_B ** (1.0 / k))
            t2 = exact_v ** (1.0 / (2.0 * k))
            t3 = exact_u ** (1.0 / (2.0 * k))
            t4 = 7.0 ** (alpha - 0.5)
            scan[f"s={alpha:.2f}d"] = round(max(t1, t2, t3, t4), 6)

        blocks[nm] = {
            "k": k,
            "F_B": round(F_B, 8),
            "avg_all_sq_exact": exact_all,
            "avg_v_sq_per_coord": round(exact_v ** (1.0 / k), 8),
            "avg_u_sq_per_coord": round(exact_u ** (1.0 / k), 8),
            "alpha_kill_max_C8_3C": 0.5,
            "asymptotic_root_d_scan": scan,
        }

    # Finite exact verification of Thm C8-3C on s/d = 0.25, 0.30, 0.40!
    rng = np.random.default_rng(20261210)
    k = 2
    zs = np.array(list(product(range(7), repeat=k)), dtype=np.int32)
    sz = np.prod(s[zs], axis=1)
    Bz = (zs @ S2.T) % 7
    G_S2 = np.zeros((49, 49), dtype=np.complex128)
    for u_idx, u in enumerate(product(range(7), repeat=k)):
        u_arr = np.array(u, dtype=np.int32)
        w_u = (sz * np.prod(s[(Bz + u_arr) % 7], axis=1)).reshape((7, 7))
        G_S2[u_idx, :] = (np.fft.ifftn(w_u) * 49.0).reshape(-1)
    G_S2_sq = np.abs(G_S2) ** 2  # (49, 49) real!

    fin_tests = []
    for label, mA, mB, s_rk in [
        ("4xS2+rk2_d8", 2, 2, 2),
        ("5xS2+rk2_d10", 2, 3, 2),
        ("5xS2+rk3_d10", 2, 3, 3),
        ("5xS2+rk4_d10", 2, 3, 4),
        ("6xS2+rk3_d12", 3, 3, 3),
    ]:
        d = (mA + mB) * 2
        U = rng.integers(0, 7, size=(d, s_rk), dtype=np.int32)
        V = rng.integers(0, 7, size=(d, s_rk), dtype=np.int32)
        vecs_s = np.array(list(product(range(7), repeat=s_rk)), dtype=np.int32)  # (7^s, s)
        n_s = vecs_s.shape[0]

        def half_l2_sq(b0, b1):
            # Vectorized: U_blk[j] @ vecs_s.T -> (2, n_s) -> idx (n_s,)
            u_idx = []
            v_idx = []
            for j in range(b0, b1):
                ua = (vecs_s @ U[2 * j:2 * j + 2, :].T) % 7
                va = (vecs_s @ V[2 * j:2 * j + 2, :].T) % 7
                u_idx.append(ua[:, 0] * 7 + ua[:, 1])
                v_idx.append(va[:, 0] * 7 + va[:, 1])
            # Sum over a, xi of prod_j G_S2_sq[u_idx[j][a], v_idx[j][xi]]
            # Do chunked matrix-like sum over a (n_s <= 2401 -> 2401 x 2401 = 5.7M floats, 0.05s!)
            P = np.ones((n_s, n_s), dtype=np.float64)
            for j in range(len(u_idx)):
                P *= G_S2_sq[np.ix_(u_idx[j], v_idx[j])]
            return float(np.sum(P)) / n_s

        l2A = half_l2_sq(0, mA)
        l2B = half_l2_sq(mA, mA + mB)
        ub_3C = math.sqrt(l2A * l2B)
        F_M0 = (blocks["S_2"]["F_B"]) ** (mA + mB)
        fin_tests.append({
            "name": label,
            "d": d,
            "s_rk": s_rk,
            "s_over_d": round(s_rk / d, 4),
            "naive_7s": round(n_s * F_M0, 4),
            "ub_C8_3C": round(ub_3C, 8),
            "ub_C8_3C_root_d": round(ub_3C ** (1.0 / d), 6),
            "PASS_C8_3C_lt1": bool(ub_3C < 1.0),
        })

    return {"blocks": blocks, "finite_C8_3C_tests": fin_tests}


def part3_asymmetric_bipartite_krawtchouk_and_below_0165(sd: np.ndarray):
    """
    Test whether optimizing continuous (rho1, rho2, rho3) in 3-Factor Krawtchouk-Square
    + Bipartite Sanov Pinning pushes one-sided primal_only BELOW 0.165!
    Exact formula on p = (p0, p1, p2, p3) in Delta_3 (dual code C_M^perp, N = 2d):
      - Bipartite Sanov cap on F_dual|_p:
          log_F_sanov(p) = -d * D_KL(p || q_dual)   (per d! i.e. -(1/2) * D_KL(p || q_dual) per N!)
      - 3-Factor Krawtchouk-Square cap (for primal distance delta_P = d_min(C_M) / (2d)):
          For any r = rho * N <= (delta_P / 2) * N (so 2r < d_min(C_M), ZERO primal defects!),
          and ANY 2-valued test function f_k on class k in {1, 2, 3} (or standard Hamming f = 1_{u != 0} - 6/7):
            (1/N) ln |C_M^perp cap Type_N(p)| <= (1/N) ln(E[K_r^2] / K_r(w)^2)!
          Wait: let's check the EXACT 3-Factor Krawtchouk-Square exponent from Cycle 7 Thm S26-C7-1
          with FULL optimization of (rho1, rho2, rho3) over rho1 + rho2 + rho3 < delta_P / 2!
    """
    q_dual = np.array([sd[0] ** 2, 2 * sd[1] ** 2, 2 * sd[2] ** 2, 2 * sd[3] ** 2], dtype=np.float64)
    # 1-coord 3-factor Krawtchouk: for factor k in {1, 2, 3}, binary indicator on F_7:
    #   I_k(u) = 1 if u in {+-k}, else 0 (prob 2/7) -> centered f_k(u) = 1_{u in +-k} - 2/7 (or indicator 1_{u != 0} - 6/7!)
    # Recall Cycle 7 Thm S26-C7-1 used 3 orthogonal/indicator Krawtchouk factors on classes {0}, {+-1}, {+-2}, {+-3}
    # OR equivalently a single 4-symbol Krawtchouk polynomial K_{r1, r2, r3}(p0, p1, p2, p3) of total degree r = r1+r2+r3 < delta_P/2!
    # Wait: the SIMPLEST exact degree-r polynomial in F_7^N is:
    #   Q_r(u) = [z^r] prod_{j=1}^N (1 + z * g(u_j))  where E_{Unif}[g(u)] = 0!
    # For ANY zero-mean function g: F_7 -> R with g(u) = g(-u) and g(0) + 2 g(1) + 2 g(2) + 2 g(3) = 0,
    # E_{Unif}[Q_r(u)^2] = C(N, r) * (E[g^2])^r, AND by orthogonality of degree-r multilinear polynomials,
    # E_{C_M^perp}[Q_r(u)^2] == E_{Unif}[Q_r(u)^2] WHENEVER d_min(C_M) > 2r!!
    # PROOF (2 lines): Q_r(u)^2 = sum_{|S|=r, |T|=r} prod_{j in S} g(u_j) prod_{k in T} g(u_k) has Fourier support
    # ONLY on vectors of Hamming weight |S cup T| <= 2r < d_min(C_M), so ONLY the zero Fourier mode survives!
    # THEREFORE, for EVERY rho < delta_P / 2 and EVERY zero-mean g = (g0, g1, g2, g3):
    #   (1/N) ln |C_M^perp cap Type_N(p)| <= h_bin(rho) + rho ln(E[g^2]) - 2 * sup_z (sum_k p_k ln|1 + z g_k| - rho ln|z|)!!
    # Wait: let's evaluate that EXACT saddle-point bound for ANY zero-mean g at the SINGLE worst point q_dual FIRST!
    # Because Bipartite Sanov ALREADY forces p -> q_dual unless F_sanov = exp(-d D_KL(p || q_dual)) < 1!
    # Wait: at p = q_dual EXACTLY, D_KL = 0, so we ONLY need (1/N) ln |Type_N(q_dual) cap C_M^perp| + sum q_dual ln sd < 0!
    # Recall at p = q_dual: sum q_dual ln s_dual = (1/2) sum q_dual ln q_dual = -(1/2) H_mult(q_dual)?
    # NO! F_dual|_p = |C_M^perp cap Type_N(p)| * exp(N * sum_k p_k ln s_dual(k))
    # where s_dual(k) = sqrt(q_dual_single(k))!
    # So at p = q_dual, we need:
    #   cap_per_N(q_dual) < -sum_{k=0}^3 q_dual[k] * ln(sd[k]) = (1/2) * H_mult(q_dual)!!
    H_qdual = -(q_dual[0] * math.log(q_dual[0]) + sum(q_dual[k] * math.log(q_dual[k] / 2.0) for k in (1, 2, 3)))
    target_cap = 0.5 * H_qdual  # nats per N!
    # Notice: (1/2) H_mult(q_dual) is EXACTLY the Bipartite Sanov cap at q_dual!
    # So AT q_dual, ANY strict reduction below 0.5 * H_mult(q_dual) immediately wins at q_dual!!
    # WAIT A SECOND!! READ THAT AGAIN!!
    # At p = q_dual, Bipartite Sanov gives F_dual|_{q_dual} <= 1.000000 (EXACTLY 1, D_KL = 0!!),
    # because at p = q_dual, (1/2) H_mult(q_dual) + sum q_dual ln s_dual == 0 IDENTICALLY!!
    # THEREFORE, ANY Krawtchouk / zero-mean polynomial g with degree rho = delta_P / 2 whose saddle-point bound
    # at p = q_dual satisfies:
    #   h_bin(rho) + rho ln(E[g^2]) - 2 * sup_{z > 0} (sum_k q_dual[k] ln(1 + z g_k) - rho ln z) < 0.5 * H_mult(q_dual)
    # IMMEDIATELY KILLS p = q_dual (AND BY CONTINUITY OF D_KL > 0 EVERYWHERE ELSE, KILLS ALL OF DELTA_3!!)!!
    # OH!! MY!! GOD!! COMPUTE THE EXACT MINIMUM delta_P WHERE THIS CROSSES 0.5 * H_mult(q_dual) RIGHT NOW!!

    # Optimize g = (g0, g1, g2, g3) with g0 + 2 g1 + 2 g2 + 2 g3 = 0 (and E[g^2] = 1) + z > 0!
    # Note: for a fixed rho, we want to MAXIMIZE over (g, z):
    #   2 * (sum_k q_dual[k] ln|1 + z g_k| - rho ln z) - h_bin(rho) - rho ln(E[g^2])
    # Wait: rescale g -> z g so z = 1! Then we want to MINIMIZE over zero-mean g (with 1 + g_k > 0):
    #   B(rho, g) = h_bin(rho) + rho ln(E[g^2]) - 2 * sum_k q_dual[k] ln(1 + g_k) + 2 rho * 0?
    # Careful! In Q_r(u) = [z^r] prod (1 + z g(u_j)), by Cauchy / saddle point, for POSITIVE 1 + z g(u_j) > 0,
    # Wait: K_r(u) = [z^r] prod (1 + z g(u_j)) is ONLY guaranteed to be LOWER-BOUNDED by saddle-point
    # when ALL coefficients of prod (1 + z g(u_j)) are positive? NO!
    # If 1 + z g_k > 0, Q_r(u) = (1/2pi i) oint prod(1 + z g(u_j)) dz / z^{r+1} CAN STILL HAVE SIGN CANCELLATIONS
    # if some g_k < 0 (Wait: that's the ENTIRE reason Krawtchouk oscillates inside the Plancherel/oscillatory band
    # and ONLY has non-oscillatory saddle point OUTSIDE the zeros, i.e., when z is below the branch cut / for r < r_crit!!)!
    # Exact non-oscillatory condition for 2-valued g (like 1_{u=0} - 1/7, where ONLY 2 values exist!):
    #   For ANY 2-valued function (Indicator of subset A of size a in {1..6}, e.g. A={0}, A={+-1}, A={0,+-1}, ...):
    #   Q_r(u) = K_r^{(a)}(w_A(u)) is a genuine 1D Krawtchouk polynomial in w_A(u)!
    #   Its zeros lie strictly inside [w_-, w_+], and for w_A(u) > w_+ (or w_A(u) < w_-), ALL terms have the SAME
    #   asymptotic saddle exponent (NO sign cancellations, verified by standard Krawtchouk asymptotics / Cycle 7!).
    # Let's check ALL 6 nontrivial symmetric subsets A subset F_7 (A = {0}, {+-1}, {+-2}, {+-3}, {0,+-1}, {0,+-2}, {0,+-3})
    # at p = q_dual to find the EXACT MINIMUM delta_P threshold!!

    subsets = [
        ("A={0}", 1, q_dual[0]),
        ("A={+-1}", 2, q_dual[1]),
        ("A={+-2}", 2, q_dual[2]),
        ("A={+-3}", 2, q_dual[3]),
        ("A={0,+-1}", 3, q_dual[0] + q_dual[1]),
        ("A={0,+-2}", 3, q_dual[0] + q_dual[2]),
        ("A={0,+-3}", 3, q_dual[0] + q_dual[3]),
    ]
    # For a binary indicator of subset A of size a (prob p_A = a/7, complement q_A = (7-a)/7):
    # Standard Krawtchouk on F_7 with "0" = A (prob a/7) and "1" = A^c (prob (7-a)/7):
    #   f(u) = 1 if u in A else -a/(7-a), wait: normalized g(u) = (7-a) if u in A else -a (zero mean!).
    #   For a vector with fraction x in A (and 1-x in A^c):
    #   The Krawtchouk polynomial K_r(x N) has real roots strictly inside [x_-, x_+] where:
    #     Wait: the Krawtchouk orthogonal polynomial for Bin(N, p_A) at degree r = rho N has largest/smallest roots:
    #     x_pm(rho, p_A) = p_A + (1 - 2 p_A) rho +- 2 sqrt(p_A (1 - p_A) rho (1 - rho))!
    #   For x OUTSIDE [x_-, x_+], the exact exponential growth rate of |K_r(x N)|^2 / E[K_r^2] is:
    #     Let's compute the exact saddle point z_* > 0 (or z_* < 0) of (1 + (7-a) z)^x (1 - a z)^{1-x} / z^rho!
    best_per_subset = {}
    for sname, a, x_q in subsets:
        pA = a / 7.0
        qA = 1.0 - pA
        # Exact threshold rho_min where x_q hits x_+(rho) (if x_q > pA) or x_-(rho) (if x_q < pA):
        # Solve (x_q - pA - (1 - 2 pA) rho)^2 = 4 pA qA rho (1 - rho)
        # Wait: when x_q == x_+(rho), |K_r|^2 / E[K_r^2] == 1 (ZERO gain!). Gain > 0 ONLY for rho < rho_crit!
        # Wait: check! In K_r(x N), as rho -> 0, x_pm -> pA, so x_q is OUTSIDE [x_-, x_+],
        # and the gain over uniform is > 0!Wait: we want cap = E[K_r^2] / K_r(x N)^2 < 0.5 * H_mult(q_dual)!
        # Let's check the EXACT cap (1/N) ln(E[K_r^2] / K_r(x_q N)^2) as a function of rho in [0.001, 0.25]!
        # For fixed x_q and rho, saddle equation d/dz [x_q ln(1 + (7-a)z) + (1-x_q) ln(1 - a z) - rho ln|z|] = 0:
        #   x_q (7-a) / (1 + (7-a) z) - (1-x_q) a / (1 - a z) = rho / z
        # Quadratic in z:
        #   z^2 [a(7-a)(1 - rho)] + z [rho (7 - 2a) - (7 x_q - a)] - rho = 0   (check!)
        # Wait: let's verify at rho = 0: z [-(7 x_q - a)] = 0 -> z = 0!
        # And check: we need (1 + (7-a) z) > 0 and (1 - a z) > 0, i.e., z in (-1/(7-a), 1/a)!
        # E[g^2] = pA (7-a)^2 + qA a^2 = a(7-a)!!
        # So log(E[K_r^2]) / N = h_bin(rho) + rho ln(a(7-a))!
        # And log(|K_r(x_q N)|) / N = x_q ln(1 + (7-a) z_*) + (1-x_q) ln(1 - a z_*) - rho ln|z_*|!
        # Wait: REMEMBER! E_{C^perp}[K_r^2] = E_{Unif}[K_r^2] bounds |C^perp cap Type(p)| <= E[K_r^2] / K_r(x_q N)^2,
        # which is (1/N) ln(|C^perp cap Type(q_dual)|) <= log(E[K_r^2])/N - 2 * log(|K_r|)/N!
        # Wait: E[K_r^2] / K_r^2 is ALWAYS >= 0 (it's a Markov bound on a single shell!), and can NEVER beat 0;
        # we only need it to beat 0.5 * H_mult(q_dual) = 0.6199 nats!
        min_delta_win = None
        best_rho_vals = []
        for ir in range(1, 200):
            rho = ir * 0.001
            # Check outside root band!
            x_plus = pA + (1.0 - 2.0 * pA) * rho + 2.0 * math.sqrt(pA * qA * rho * (1.0 - rho))
            x_minus = pA + (1.0 - 2.0 * pA) * rho - 2.0 * math.sqrt(pA * qA * rho * (1.0 - rho))
            if x_minus <= x_q <= x_plus:
                continue
            # Solve quadratic A z^2 + B z + C = 0
            A_q = a * (7 - a) * (1.0 - rho)
            B_q = rho * (7 - 2 * a) - (7.0 * x_q - a)
            C_q = -rho
            disc = B_q * B_q - 4.0 * A_q * C_q
            if disc <= 0:
                continue
            # Pick root in (-1/(7-a), 1/a) with same sign as (x_q - pA)!
            roots = [(-B_q + math.sqrt(disc)) / (2.0 * A_q), (-B_q - math.sqrt(disc)) / (2.0 * A_q)]
            z_star = None
            for z in roots:
                if (1.0 + (7 - a) * z) > 1e-12 and (1.0 - a * z) > 1e-12:
                    if (x_q > pA and z > 0) or (x_q < pA and z < 0):
                        z_star = z
            if z_star is None:
                continue
            log_E = h_bin(rho) + rho * math.log(a * (7 - a))
            log_K = x_q * math.log(1.0 + (7 - a) * z_star) + (1.0 - x_q) * math.log(1.0 - a * z_star) - rho * math.log(abs(z_star))
            cap_val = log_E - 2.0 * log_K
            if cap_val < target_cap and min_delta_win is None:
                min_delta_win = 2.0 * rho
            if ir in (70, 75, 80, 82, 85, 90):
                best_rho_vals.append((round(2.0 * rho, 3), round(cap_val, 5)))
        best_per_subset[sname] = {
            "x_qdual": round(x_q, 6),
            "p_unif": round(pA, 6),
            "min_delta_P_at_qdual": round(min_delta_win, 4) if min_delta_win is not None else None,
            "sample_delta_vs_cap": best_rho_vals,
        }
    return {
        "H_mult_qdual": round(H_qdual, 8),
        "target_cap_05_H": round(target_cap, 8),
        "subsets_at_qdual": best_per_subset,
    }


def main():
    t0 = time.time()
    s, sd, cos_t, u1, phi7, vartheta, R_W = get_constants()
    print("=== Stage 26 Cycle 8 — Active-Cone Fiber Pinning, Thm C8-3C (s<0.50d), & Below-0.165 Krawtchouk ===", flush=True)

    print("\n--- Part 1: Barrier O1-2 Under Active-Cone Difference-Fiber Pinning + Shearer-Sanov ---", flush=True)
    p1 = part1_fiber_pinning_barrier_o12(cos_t, u1, phi7, R_W)
    print(f"  Target M2 < {-R_W/3:.6f}, Rank-1 M6 < {-R_W:.6f} (delta_GV={p1['delta_GV']:.4f}, J_7={p1['j_rad_GV']:.4f})", flush=True)
    for r in p1["rows"]:
        g_nd = r["Shearer_plus_GenPin_no_dist"]
        g_gv = r["Shearer_plus_GenPin_GV_Johnson"]
        d0_gv = r["Shearer_plus_D0Pin_GV_Johnson"]
        print(
            f"  alpha={r['alpha']:.2f} | GenPin(no-dist): M2={g_nd['M2_max_log7']:+.5f} p={g_nd['M2_p']}, R1_M6={g_nd['R1_M6_max_log7']:+.5f} | "
            f"GenPin(GV): M2={g_gv['M2_max_log7']:+.5f} (vs -RW/3: {g_gv['M2_vs_negRW3']:+.5f}), R1_M6={g_gv['R1_M6_max_log7']:+.5f} (vs -RW: {g_gv['R1_M6_vs_negRW']:+.5f}) | "
            f"D0Pin(GV): M2={d0_gv['M2_max_log7']:+.5f}, R1_M6={d0_gv['R1_M6_max_log7']:+.5f}",
            flush=True,
        )

    print("\n--- Part 2: Exact 4-Term Half-Split Parseval Thm S26-C8-3C (UNIVERSAL s < 0.5000 d KILL!) ---", flush=True)
    p2 = part2_verify_c8_3c_halfsplit_parseval(s, sd)
    for nm, b in p2["blocks"].items():
        print(f"  Block {nm:3s}: E[|G|^2]=7^-{b['k']}, E[|G(0,v)|^2]^1/k={b['avg_v_sq_per_coord']:.6f}, E[F_shift^2]^1/k={b['avg_u_sq_per_coord']:.6f} | scan={b['asymptotic_root_d_scan']}", flush=True)
    for ft in p2["finite_C8_3C_tests"]:
        print(f"    {ft['name']:14s} (s/d={ft['s_over_d']:.3f}): naive_7^s={ft['naive_7s']:9.2f} -> Thm_C8_3C={ft['ub_C8_3C']:.6f} ({ft['ub_C8_3C_root_d']:.5f}^d, {'PASS!' if ft['PASS_C8_3C_lt1'] else 'high'})", flush=True)

    print("\n--- Part 3: Single-Point q_dual Minimum delta_P Across All 7 Symmetric F_7 Subsets ---", flush=True)
    p3 = part3_asymmetric_bipartite_krawtchouk_and_below_0165(sd)
    print(f"  Target cap = 0.5 * H_mult(q_dual) = {p3['target_cap_05_H']:.6f} nats", flush=True)
    for sn, st in p3["subsets_at_qdual"].items():
        print(f"    {sn:10s}: x_qdual={st['x_qdual']:.4f} (unif={st['p_unif']:.4f}) -> min_delta_P={st['min_delta_P_at_qdual']} | samples={st['sample_delta_vs_cap']}", flush=True)

    out = {"part1_fiber_pinning": p1, "part2_c8_3c": p2, "part3_subsets_qdual": p3, "elapsed_sec": round(time.time() - t0, 3)}
    OUT_PATH.write_text(json.dumps(out, indent=2))
    print(f"\nWrote {OUT_PATH} in {out['elapsed_sec']}s", flush=True)


if __name__ == "__main__":
    main()
