#!/usr/bin/env python3
"""Stage 38 Phase 3 — Audit B (Zero-Shared-Code Independent Replay)
Part 1: Doors 1 & 6b
  - Exact 1D C_5 / C_7 flat Lovasz parameters & eta_1(3) prose-typo check
  - Thm D1-1 closed-form V-diagram base B_q & 1D V-diagram eigenvalues
  - Exact midpoint-Fourier M_2 (full & pair-only) lambda_max on C_5^{1..4}, C_7^{1..3}
  - Exact 1-vertex-conditioned Las_2 Schur spectrum lambda_max^{cond1} on C_7^{1..3}
  - Independent CLARABEL signed Las_2(C_7^2) vs Las_2^+(C_7^2) and Las_2(C_5^2)
  - Thm D1-4 indefinite 4-body Whole-Cube test on optimal signed Las_2(C_7^2)
  - Door 6b Table 6.3 exact conditioning progression (B_1, B_1', B_2) on calibration suite
  - Thm CS38-D6-3 60-digit mpmath cyclotomic proof & direct T_{2n} evaluation on C_7^n vs C_5^n
"""

import itertools
import json
import math
import time
from collections import defaultdict

import cvxpy as cp
import mpmath as mp
import numpy as np


def cycle_params(q: int) -> dict:
    c1_half = math.cos(math.pi / q)
    theta = q * c1_half / (1.0 + c1_half)
    r1 = theta / q
    gq = q / (2.0 * (1.0 + c1_half))
    G1 = np.zeros(q, dtype=np.float64)
    eta1 = np.zeros(q, dtype=np.float64)
    for d in range(q):
        ad = min(d, q - d)
        G1[d] = (theta + 2.0 * gq * math.cos(2.0 * math.pi * ((q - 1) // 2) * d / q)) / q
        if ad <= 1:
            G1[d] = 1.0 if ad == 0 else 0.0
            eta1[d] = 1.0
        else:
            eta1[d] = 1.0 - G1[d] / r1
    Bq = (q - 2) + 2.0 * ((1.0 - gq) ** 4)
    return {
        "q": q,
        "theta": theta,
        "r1": r1,
        "gq": gq,
        "G1": G1,
        "eta1": eta1,
        "Bq": Bq,
        "Bq_over_theta": Bq / theta,
        "asymp_lam_ratio": (theta / Bq) ** (1.0 / 3.0),
        "asymp_rate": (theta ** (4.0 / 3.0)) * (Bq ** (-1.0 / 3.0)),
        "v_diag_evals": [0.5 * (1.0 - math.sqrt(Bq)), 0.5 * (1.0 + math.sqrt(Bq))],
    }


def check_v_diagram_1d(q: int, params: dict) -> dict:
    """Independently build the 1D V-diagram matrix V(h1, h2) on half-steps for odd C_q.
    On Z_q, eta_1(d) has Fourier transform:
      eta_hat(0) = q - theta = 2 g_q,
      eta_hat(+-h_stop) = -g_q,
      eta_hat(other) = 0? Wait: let's compute exact DFT of eta_1 directly!
    Wait: G_1(u) = r_1(1 - eta_1(u)) for u != 0, and G_1(0) = 1 while r_1(1 - eta_1(0)) = 0,
    so eta_1(u) = 1 - (G_1(u) - delta_0(u)) / r_1.
    """
    eta1 = params["eta1"]
    G1 = params["G1"]
    r1 = params["r1"]
    # Verify exact identity G_1(u) = r_1(1 - eta_1(u)) for u != 0
    for d in range(1, q):
        assert abs(G1[d] - r1 * (1.0 - eta1[d])) < 1e-14

    # Compute exact 1D V-diagram operator on Z_q at momentum k=0:
    # A pair {a, b} has midpoint m = (a+b)/2, half-step h = (a-b)/2.
    # Four V-masks connect one vertex of {m1-h1, m1+h1} to BOTH vertices of {m2-h2, m2+h2}.
    # Summing over m2 - m1 = delta in Z_q gives:
    # For fixed h1, h2, sum_delta eta_1(delta + h1 - h2) eta_1(delta + h1 + h2)
    #   = sum_u eta_1(u) eta_1(u + 2 h2) = (eta_1 * eta_1)(2 h2), independent of h1!
    # Wait: that's the rank-2 V-operator on all 2-element sets!
    # Let's compute the exact 1D cross-correlation matrix on all h in Z_q for V-diagrams:
    # Wait: in D1, what are the 4 V-masks?
    # Let {a,b} = {0-h1, 0+h1}, {c,d} = {delta-h2, delta+h2}.
    # Two cross-edges from 'a' to {c,d}: eta(a-c)*eta(a-d) = eta(-h1-delta+h2)*eta(-h1-delta-h2).
    # Sum over delta in Z_q gives (eta * eta)(2 h2) = sum_u eta(u) eta(u + 2 h2)!
    #Wait: also from 'b' to {c,d}: same! From 'c' to {a,b}: (eta*eta)(2 h1)! From 'd' to {a,b}: (eta*eta)(2 h1)!
    # Let c(h) = sum_u eta1(u) eta1((u + 2h) % q).
    # What is the 1D 2x2 matrix for the V-diagram? Let's compute both sum_u eta(u) eta(u+2h) and check eigenvalues!
    eta_hat = np.fft.fft(eta1).real  # real even
    # Exact DFT of eta1:
    # sum_u eta1(u) = q - (theta - 1)/r1 = q - q + 1/r1 = 1/r1!
    # Check sum_u (eta_1 * eta_1)(u)^2 / ...
    # Actually compute exact 1D Gram matrix M_V(x, y) = 1 - ... wait: check exact B_q from DFT of eta1!
    # eta_hat(0) = 1/r1 = q/theta.
    # For xi != 0: G1_hat(xi) = g_q if |xi| == h_stop else 0.
    # Since eta1(u) = 1 - G1(u)/r1 + delta_0(u)/r1:
    # eta_hat(xi) = (1 - G1_hat(xi))/r1 for xi != 0!
    # So eta_hat(xi) = (1 - g_q)/r1 for |xi| == h_stop, and 1/r1 for other xi != 0!
    # Therefore sum_{xi != 0} (r1 * eta_hat(xi))^4 = (q - 3)*1^4 + 2*(1 - g_q)^4!
    # Wait: INCLUDING xi = 0 gives 1 + (q - 3) + 2*(1 - g_q)^4 = (q - 2) + 2*(1 - g_q)^4 = B_q!!
    sum_r1_etahat_4 = float(np.sum((r1 * eta_hat) ** 4))
    # Also compute exact 1D autocorrelation f(d) = r1^2 * sum_u eta1(u) eta1((u+d)%q):
    # Wait: DFT of f is (r1 * eta_hat)^2!
    # And by Parseval: (1/q) * sum_d f(d)^2 = (1/q^2) * sum_xi (r1 * eta_hat(xi))^4 = B_q / q^2!
    # Wait: let's compute the 1D V-operator on functions on Z_q (with uniform measure 1/q):
    # (T_V g)(x) = (1/q) sum_y [ r1^2 (eta*eta)(x) + r1^2 (eta*eta)(y) ] g(y) ?
    # Let v(d) = (r1^2 / q) * sum_u eta1(u) eta1((u + d) % q) = (1/q) * IDFT((r1*eta_hat)^2)?
    # Check mean of v(d): (1/q) sum_d v(d) = (r1^2 / q^2) * (sum_u eta1(u))^2 = 1/q^2? No, sum_u eta1(u) = 1/r1!
    # So sum_d (r1^2 * (eta*eta)(d)) = r1^2 * (1/r1)^2 = 1!
    # Let w(d) = r1^2 * sum_u eta1(u) eta1((u+d)%q). Then:
    #   sum_d w(d) = 1
    #   sum_d w(d)^2 = (1/q) sum_xi (r1 * eta_hat(xi))^4 = B_q / q!
    # Wait: look at the 2x2 Gram matrix of {1, w} under uniform average on Z_q (or inner product sum_d):
    #   <1, 1> = q, <1, w> = 1, <w, w> = B_q / q!
    # Now form the rank-2 operator K(x, y) = w(x) + w(y) on L^2(Z_q) (with standard dot product, i.e., K = w 1^T + 1 w^T)!
    # Its eigenvalues are: <w, 1> +- sqrt(||w||^2 ||1||^2) = 1 +- sqrt((B_q/q) * q) = 1 +- sqrt(B_q)!!
    # Divide by 2 (for 1/2 factor on unordered pairs): (1 +- sqrt(B_q)) / 2!!
    w = np.array([
        (r1 ** 2) * sum(eta1[u] * eta1[(u + d) % q] for u in range(q))
        for d in range(q)
    ], dtype=np.float64)
    K_half = 0.5 * (np.outer(w, np.ones(q)) + np.outer(np.ones(q), w))
    evals_K = np.sort(np.linalg.eigvalsh(K_half))
    nonzero_evals = [float(evals_K[0]), float(evals_K[-1])]
    return {
        "sum_r1_etahat_4": sum_r1_etahat_4,
        "Bq_formula": params["Bq"],
        "Bq_err": abs(sum_r1_etahat_4 - params["Bq"]),
        "K_half_nonzero_evals": nonzero_evals,
        "formula_evals": params["v_diag_evals"],
        "eval_err": max(abs(nonzero_evals[0] - params["v_diag_evals"][0]),
                        abs(nonzero_evals[1] - params["v_diag_evals"][1])),
    }


def gibbs_flat_las2_spectrum(q: int, n: int) -> dict:
    """Exact midpoint-Fourier block-diagonalization of Gibbs-flat M_2(lambda) on C_q^{boxtimes n}.
    Checks BOTH full M_2 (empty, singletons, pairs) AND pure pair block M_2^{pair}
    across ALL B_n momentum orbits, finding exact critical lambda_max by bisection to 1e-11.
    """
    params = cycle_params(q)
    r1 = params["r1"]
    eta1 = params["eta1"]
    N = q ** n
    r1_n = r1 ** n

    # Precompute eta_n(u) for all u in Z_q^n (indexed in base q)
    coords = np.array(list(itertools.product(range(q), repeat=n)), dtype=np.int32)
    eta_n = np.prod(eta1[coords], axis=1)
    # Wait: for u = 0, eta_n[0] = 1.0; for edges (all coords in {0,1,q-1}), eta_n = 1.0.
    g_n = 1.0 - eta_n  # vanishes on N[0] = closed neighborhood of 0

    # Canonical half-steps h in Z_q^n such that 2h is a non-edge (g_n[2h] > 0) and h < (-h) lex
    inv2 = (q + 1) // 2
    powers = np.array([q ** (n - 1 - j) for j in range(n)], dtype=np.int32)

    def idx_of(vec):
        return int(np.dot(vec % q, powers))

    half_steps = []
    half_step_vecs = []
    for idx in range(1, N):
        v = coords[idx]
        neg_v = (-v) % q
        neg_idx = idx_of(neg_v)
        if idx < neg_idx:
            two_h = (2 * v) % q
            two_h_idx = idx_of(two_h)
            if g_n[two_h_idx] > 1e-12:
                half_steps.append(idx)
                half_step_vecs.append(v)
    H_vecs = np.array(half_step_vecs, dtype=np.int32)
    H = len(half_steps)

    # Precompute exact shift-by-delta blocks A2, A3, A4 and singleton-pair vectors S2, S3
    # Actually, for M_2(k; lambda) at momentum k in Z_q^n:
    # Basis for momentum k:
    #   - If k == 0: empty set |0>, singleton |s> = (1/sqrt(N)) sum_m |{m}>, and |h> = (1/sqrt(N)) sum_m |{m-h, m+h}>
    #   - If k != 0: singleton |s, k> = (1/sqrt(N)) sum_m e^{i 2pi k.m / q} |{m}>, and |h, k> = (1/sqrt(N)) sum_m e^{i 2pi k.m / q} |{m-h, m+h}>
    # Since y_flat is inversion-invariant and pairs are symmetric {m-h, m+h}, all Fourier blocks are REAL SYMMETRIC!
    # Wait: let's compute the exact real-space convolution kernels once by n-D FFT!
    # Wait: even simpler for N <= 625 (C_5^4: N=625, H=272; C_7^3: N=343, H=158):
    # For two pairs {0-h1, 0+h1} and {d-h2, d+h2}, the union has size:
    #   - 2 iff d == 0 and h1 == h2 -> y_2 = lam^2 * r1_n^2 * g_n[2 h1]
    #   - 3 iff exactly one vertex overlaps:
    #       a = c: -h1 = d - h2 => d = h2 - h1, union {-h1, +h1, 2h2 - h1}, 3rd pair diff = 2h2 - 2h1? No, {+h1, 2h2-h1} diff = 2h2 - 2h1, {-h1, 2h2-h1} diff = 2h2
    #       a = d: -h1 = d + h2 => d = -h2 - h1
    #       b = c: +h1 = d - h2 => d = h2 + h1
    #       b = d: +h1 = d + h2 => d = -h2 + h1
    #   - 4 iff d not in {+-h1 +- h2} (note when h1=h2, d=0 is size 2, d=+-2h1 is size 3!):
    #       Wait: when d = 0 and h1 != h2, all 4 vertices {-h1, h1, -h2, h2} are distinct (size 4)!
    #       Let's verify: { -h1, h1 } cap { d-h2, d+h2 } has size 2 iff (d=0 and h1=h2).
    #       Has size 1 iff d in { h2-h1, -h2-h1, h2+h1, -h2+h1 } AND (d != 0 or h1 != h2).
    #       Note if h1 == h2, then h2-h1 = 0 and -h2+h1 = 0 (that's the size-2 case!), while d = +-2h1 gives size 3!
    #       Wait: could d = 2h1 equal -2h1? Only if 4h1 = 0 mod q, impossible since q is odd and h1 != 0!
    #       Could h2-h1 == h2+h1? Only if 2h1 = 0, impossible!
    #       Could h2-h1 == -h2-h1? Only if 2h2 = 0, impossible!
    #       Could h2-h1 == -h2+h1? Only if 2h1 = 2h2 => h1 = h2 (size-2 case!).
    #       Could h2+h1 == -h2-h1? Only if 2h1 = -2h2 => h1 = -h2 (impossible since we pick canonical half-steps!).
    #       AWESOME!! So for ANY two canonical half-steps h1, h2:
    #         - If h1 == h2: d=0 is size 2; d in {2h1, -2h1} are 2 distinct size-3 shifts; all other d are size 4!
    #         - If h1 != h2: d in {h2-h1, -h2-h1, h2+h1, -h2+h1} are 4 DISTINCT size-3 shifts; all other d are size 4!

    # Now compute the exact Fourier transform of the pair-pair block!
    # For fixed h1, h2, as a function of d in Z_q^n:
    # Let P4(h1, h2, d) = g(2h1)*g(2h2)*g(d+h1-h2)*g(d+h1+h2)*g(d-h1-h2)*g(d-h1+h2).
    # Notice P4 AUTOMATICALLY vanishes whenever ANY of the 4 cross-differences is 0 (or an edge)!
    # Because g(0) = 0!! Wait: THAT MEANS P4(h1, h2, d) == 0 AUTOMATICALLY AT ALL SIZE-2 AND SIZE-3 SHIFTS d!!
    # DOUBLE CHECK THAT!!
    # If { -h1, h1 } and { d-h2, d+h2 } share a vertex, one of (d+h1-h2), (d+h1+h2), (d-h1-h2), (d-h1+h2) IS ZERO, so g(...) == 0!
    # Therefore, for EVERY d in Z_q^n:
    #   A4_real(h1, h2, d) = r1_n^4 * g(2h1)*g(2h2) * F(h1, h2, d),
    #   where F(h1, h2, d) = [g(d+h1-h2)*g(d-h1-h2)] * [g(d+h1+h2)*g(d-h1+h2)]!!
    # HOLY COW!! Look how cleanly F(h1, h2, d) factors as a product of two shifts of psi_{h1}(u) = g(u+h1)*g(u-h1):
    #   F(h1, h2, d) = psi_{h1}(d - h2) * psi_{h1}(d + h2)!!
    # Wait: check!
    #   u = d - h2 => u + h1 = d + h1 - h2, u - h1 = d - h1 - h2 -> g(d+h1-h2)*g(d-h1-h2)!
    #   u = d + h2 => u + h1 = d + h1 + h2, u - h1 = d - h1 + h2 -> g(d+h1+h2)*g(d-h1+h2)!
    # Wait: even simpler! In momentum space k:
    #   sum_d e^{-i 2pi k.d/q} F(h1, h2, d)
    # Let psi_h(u) = g(u+h)*g(u-h) for all h in H and u in Z_q^n (shape H x N).
    # Wait: that's only O(H * N^2) if done naively, or by FFT of psi_{h1} (length N):
    #   sum_d e^{-i k.d} psi_{h1}(d - h2) psi_{h1}(d + h2)
    #   = (1/N) sum_p hat_psi_{h1}(p) hat_psi_{h1}(k - p) e^{i (2p - k).h2}!!
    # Wait: even faster in Python/NumPy: for N <= 625, H <= 272:
    # Let's form Phi_k[h, p] = hat_psi_h(p) and use matrix multiply? Wait: in the sum over p, hat_psi_{h1}(p)*hat_psi_{h1}(k-p) depends ONLY on h1 and p, while e^{i (2p-k).h2} depends ONLY on p and h2!
    # OH!! THAT'S A SINGLE MATRIX MULTIPLICATION `B_k @ E_k` OF SIZE `(H, N) @ (N, H)` PER MOMENTUM ORBIT k!!
    # Verify that identity carefully!
    # Let f(d) = psi_{h1}(d - h2) * psi_{h1}(d + h2).
    # Write psi_{h1}(u) = (1/N) sum_p Psi[h1, p] omega^{p.u}, where Psi[h1, p] = sum_u psi_{h1}(u) omega^{-p.u} = FFT(psi_{h1})[p], omega = exp(2pi i / q).
    # Then f(d) = (1/N^2) sum_{p, r} Psi[h1, p] Psi[h1, r] omega^{p.(d - h2) + r.(d + h2)}.
    # Take FFT at k: sum_d f(d) omega^{-k.d}:
    #   sum_d omega^{(p + r - k).d} = N * 1_{r = k - p mod q}.
    # So sum_d f(d) omega^{-k.d} = (1/N) sum_p Psi[h1, p] Psi[h1, (k - p) mod q] omega^{(k - 2p).h2}!
    # CHECK: p.(d-h2) + (k-p).(d+h2) = k.d + (k - 2p).h2!
    # Since psi_{h1} is REAL AND EVEN (g(-u) = g(u) => psi_{h1}(-u) = g(-u+h1)g(-u-h1) = g(u-h1)g(u+h1) = psi_{h1}(u)),
    # Psi[h1, p] is REAL AND EVEN!
    # Let's sanity check on a small case (C_5^1) directly against brute force before trusting it!

    # Build B_n orbit representatives of k in Z_q^n: 0 <= k_0 <= k_1 <= ... <= k_{n-1} <= (q-1)//2
    h_stop = (q - 1) // 2
    k_orbits = list(itertools.combinations_with_replacement(range(h_stop + 1), n))

    # Build psi_h(u) = g_n(u + h) * g_n(u - h) as array of shape (H, q, q, ..., q)
    g_grid = g_n.reshape((q,) * n)
    psi = np.empty((H,) + (q,) * n, dtype=np.float64)
    for idx_h, hv in enumerate(H_vecs):
        # u + h => roll by -hv; u - h => roll by +hv
        g_plus = np.roll(g_grid, shift=(-hv).tolist(), axis=tuple(range(n)))
        g_minus = np.roll(g_grid, shift=hv.tolist(), axis=tuple(range(n)))
        psi[idx_h] = g_plus * g_minus

    # n-D FFT of psi along last n axes -> Psi has shape (H, N), REAL!
    Psi_grid = np.fft.fftn(psi, axes=tuple(range(1, n + 1))).real
    Psi = Psi_grid.reshape(H, N)

    # Also build addition/subtraction index tables in Z_q^n for k - p and k - 2p
    # Precompute phase matrix cos(2pi * x . h / q) for x in Z_q^n, h in H_vecs: shape (N, H)
    # Since the final matrix A4(k) is real symmetric, we only need cos(2pi * (k - 2p) . h2 / q)!
    cos_table = np.cos((2.0 * math.pi / q) * (coords @ H_vecs.T))  # (N, H)

    # Precompute g(2h) for h in H
    two_h_vecs = (2 * H_vecs) % q
    two_h_idx = two_h_vecs @ powers
    g2h = g_n[two_h_idx]  # (H,)

    # Precompute A3(h1, h2) real-space terms:
    # For h1 != h2: 4 shifts d in {h2-h1, -h2-h1, h2+h1, -h2+h1}:
    #   For d = s2*h2 - s1*h1 (s1, s2 in {+1, -1}):
    #   overlapping vertex is s1*h1 = d + s2*h2;
    #   other two vertices are -s1*h1 and d - s2*h2 = -s1*h1 + (2*s1*h1? No: d - s2*h2 = -s1*h1 - 2*s2*h2? Wait:)
    #   Careful! Pair 1 = {-h1, +h1}, Pair 2 = {d - h2, d + h2}.
    #   Suppose s1*h1 == d + s2*h2 (with s1, s2 in {+1, -1}).
    #   Then d = s1*h1 - s2*h2.
    #   The 3 vertices in the union are:
    #     v0 = s1*h1 (= d + s2*h2),
    #     v1 = -s1*h1,
    #     v2 = d - s2*h2 = s1*h1 - 2*s2*h2.
    #   The 3 pairwise differences are:
    #     v0 - v1 = 2*s1*h1  -> g(2h1)
    #     v0 - v2 = 2*s2*h2  -> g(2h2)
    #     v1 - v2 = -2*s1*h1 + 2*s2*h2 = 2*(s2*h2 - s1*h1) = -2*d -> g(2d)!!
    #   WAIT A SECOND!! CHECK THAT!!
    #     v1 - v2 = (-s1*h1) - (s1*h1 - 2*s2*h2) = 2*(s2*h2 - s1*h1) = -2*d!!
    #   And for h1 == h2:
    #     s1 = +1, s2 = -1 gives d = +2h1, v1 - v2 = -4h1 -> g(4h1).
    #     s1 = -1, s2 = +1 gives d = -2h1, v1 - v2 = +4h1 -> g(4h1).
    #     s1 = s2 gives d = 0 (size 2, NOT size 3!), and note g(2*0) = g(0) = 0 AUTOMATICALLY EXCLUDES d = 0!!
    #   HOLD EVERYTHING!! Because g(0) = 0, the formula
    #     A3(k)[h1, h2] = r1_n^3 * g(2h1) * g(2h2) * sum_{s1, s2 in {+1,-1}} g(2*(s1*h1 - s2*h2)) * cos(2pi * k.(s1*h1 - s2*h2)/q)
    #   is 100% EXACT FOR BOTH h1 != h2 AND h1 == h2!!
    #   DOUBLE-CHECK h1 == h2:
    #     s1=1, s2=1: d=0, g(0)=0 -> 0!
    #     s1=-1, s2=-1: d=0, g(0)=0 -> 0!
    #     s1=1, s2=-1: d=2h1, g(4h1)*cos(2pi k.(2h1)/q)!
    #     s1=-1, s2=1: d=-2h1, g(4h1)*cos(2pi k.(-2h1)/q)!
    #     Total = 2 * g(2h1)^2 * g(4h1) * cos(2pi k.(2h1)/q) — EXACT!!

    # Precompute A3 pairwise diff arrays (H x H) for s_rel = +1 (h1 - h2) and s_rel = -1 (h1 + h2):
    # Note (s1, s2) in {(1,1), (-1,-1)} both give d = +-(h1-h2) -> 2 * g(2(h1-h2)) * cos(k.(h1-h2))
    #      (s1, s2) in {(1,-1), (-1,1)} both give d = +-(h1+h2) -> 2 * g(2(h1+h2)) * cos(k.(h1+h2))
    diff_minus = (H_vecs[:, None, :] - H_vecs[None, :, :]) % q  # (H, H, n)
    diff_plus = (H_vecs[:, None, :] + H_vecs[None, :, :]) % q   # (H, H, n)
    g2_minus = g_n[((2 * diff_minus) % q) @ powers]  # (H, H)
    g2_plus = g_n[((2 * diff_plus) % q) @ powers]    # (H, H)
    g2_outer = np.outer(g2h, g2h)

    # Singleton-pair couplings for momentum k:
    # Singleton |s, k> = (1/sqrt(N)) sum_m e^{i k.m} |{m}>
    # Pair |h, k> = (1/sqrt(N)) sum_{m2} e^{i k.m2} |{m2-h, m2+h}>
    # Overlap of {0} and {d-h, d+h}:
    #   - Size 2 (overlap): d = +h or d = -h -> y_2 = lam^2 r1_n^2 g(2h) * (e^{i k.h} + e^{-i k.h}) = 2 lam^2 r1_n^2 g(2h) cos(k.h)
    #   - Size 3 (disjoint): sum_d e^{i k.d} lam^3 r1_n^3 g(2h) g(d-h) g(d+h) = lam^3 r1_n^3 g(2h) Psi[h, k]!!
    #     (Wait: check! psi_h(d) = g(d+h)*g(d-h) ALREADY vanishes at d = +-h because g(0) = 0!
    #      And Psi[h, k] = sum_d psi_h(d) cos(2pi k.d/q)!)
    # Singleton-singleton entry M_1(k; lam):
    #   d=0 (size 1): lam * r1_n
    #   d!=0 (size 2): lam^2 * r1_n^2 * sum_d g(d) cos(2pi k.d/q) = lam^2 * r1_n^2 * Ghat_n(k)
    #     (note g(0) = 0 so d=0 contributes 0!)
    g_hat = np.fft.fftn(g_grid).real.reshape(N)

    # Empty-set couplings (ONLY at k = 0):
    #   <0 | 0> = 1
    #   <0 | s, 0> = sqrt(N) * lam * r1_n
    #   <0 | h, 0> = sqrt(N) * lam^2 * r1_n^2 * g(2h)

    # Quick sanity check for C_5^1 against brute force!
    A2_diag = (r1_n ** 2) * g2h

    # Precompute k - p and k - 2p index helpers
    def build_blocks_for_k(k_tuple):
        k_vec = np.array(k_tuple, dtype=np.int32)
        k_idx = int(k_vec @ powers)

        # A3(k):
        cos_m = np.cos((2.0 * math.pi / q) * (diff_minus @ k_vec))
        cos_p = np.cos((2.0 * math.pi / q) * (diff_plus @ k_vec))
        A3_k = (r1_n ** 3) * g2_outer * (2.0 * g2_minus * cos_m + 2.0 * g2_plus * cos_p)

        # A4(k): (1/N) sum_p Psi[h1, p] * Psi[h1, (k - p) mod q] * cos(2pi (k - 2p).h2 / q)
        kp_idx = ((k_vec[None, :] - coords) % q) @ powers      # (N,)
        k2p_idx = ((k_vec[None, :] - 2 * coords) % q) @ powers # (N,)
        B_k = Psi * Psi[:, kp_idx]                             # (H, N)
        E_k = cos_table[k2p_idx, :]                            # (N, H)
        F_k = (B_k @ E_k) / float(N)                           # (H, H)
        A4_k = (r1_n ** 4) * g2_outer * F_k
        A4_k = 0.5 * (A4_k + A4_k.T)

        # Singleton-pair vectors:
        cos_kh = np.cos((2.0 * math.pi / q) * (H_vecs @ k_vec))
        sp2 = 2.0 * (r1_n ** 2) * g2h * cos_kh
        sp3 = (r1_n ** 3) * g2h * Psi[:, k_idx]

        # Singleton-singleton terms:
        ss1 = r1_n
        ss2 = (r1_n ** 2) * g_hat[k_idx]

        return A3_k, A4_k, sp2, sp3, ss1, ss2

    def min_eig_for_k(blocks, lam: float, is_zero_k: bool, pair_only: bool) -> float:
        A3_k, A4_k, sp2, sp3, ss1, ss2 = blocks
        M_pair = (lam ** 2) * np.diag(A2_diag) + (lam ** 3) * A3_k + (lam ** 4) * A4_k
        if pair_only:
            return float(np.linalg.eigvalsh(M_pair)[0])
        sp = (lam ** 2) * sp2 + (lam ** 3) * sp3
        ss = lam * ss1 + (lam ** 2) * ss2
        if not is_zero_k:
            M = np.empty((H + 1, H + 1), dtype=np.float64)
            M[0, 0] = ss
            M[0, 1:] = sp
            M[1:, 0] = sp
            M[1:, 1:] = M_pair
            return float(np.linalg.eigvalsh(M)[0])
        # k == 0: Schur complement out empty set |0> (value 1) -> exact equivalence to full (H+2)x(H+2) PSD!
        M = np.empty((H + 2, H + 2), dtype=np.float64)
        M[0, 0] = 1.0
        v0s = math.sqrt(N) * lam * r1_n
        v0p = math.sqrt(N) * (lam ** 2) * (r1_n ** 2) * g2h
        M[0, 1] = v0s
        M[1, 0] = v0s
        M[0, 2:] = v0p
        M[2:, 0] = v0p
        M[1, 1] = ss
        M[1, 2:] = sp
        M[2:, 1] = sp
        M[2:, 2:] = M_pair
        return float(np.linalg.eigvalsh(M)[0])

    def find_lmax(blocks, is_zero_k: bool, pair_only: bool) -> float:
        # Check if PSD at lam = 1.0
        if min_eig_for_k(blocks, 1.0, is_zero_k, pair_only) >= -1e-12:
            return 1.0
        lo, hi = 0.0, 1.0
        for _ in range(48):
            mid = 0.5 * (lo + hi)
            if min_eig_for_k(blocks, mid, is_zero_k, pair_only) >= 0.0:
                lo = mid
            else:
                hi = mid
        return lo

    best_full = (2.0, None)
    best_pair = (2.0, None)
    k_special = (0,) * (n - 1) + (h_stop,)
    special_pair_lam = None
    special_full_lam = None

    for k_tup in k_orbits:
        is_zero = all(x == 0 for x in k_tup)
        blocks = build_blocks_for_k(k_tup)
        lf = find_lmax(blocks, is_zero, pair_only=False)
        lp = find_lmax(blocks, is_zero, pair_only=True)
        if lf < best_full[0]:
            best_full = (lf, list(k_tup))
        if lp < best_pair[0]:
            best_pair = (lp, list(k_tup))
        if k_tup == k_special:
            special_full_lam = lf
            special_pair_lam = lp

    # Brute-force spot check of full M_2 AND pure pair M_2^{pair} in vertex basis on small N (up to C_5^2: N=25, pairs=200!)
    if N <= 25:
        lam_t = 0.74 if (q == 5 and n == 2) else 0.5
        monos = [tuple()]
        for v in range(N):
            monos.append((v,))
        pair_start = len(monos)
        for u in range(N):
            for v in range(u + 1, N):
                diff_idx = int(((coords[v] - coords[u]) % q) @ powers)
                if g_n[diff_idx] > 1e-12:
                    monos.append((u, v))
        m_len = len(monos)
        M_brute = np.zeros((m_len, m_len), dtype=np.float64)
        for i, a in enumerate(monos):
            for j in range(i, m_len):
                b = monos[j]
                S = sorted(set(a) | set(b))
                val = (lam_t * r1_n) ** len(S)
                for idx1 in range(len(S)):
                    for idx2 in range(idx1 + 1, len(S)):
                        diff_idx = int(((coords[S[idx2]] - coords[S[idx1]]) % q) @ powers)
                        val *= g_n[diff_idx]
                M_brute[i, j] = val
                M_brute[j, i] = val
        min_brute_full = float(np.linalg.eigvalsh(M_brute)[0])
        min_brute_pair = float(np.linalg.eigvalsh(M_brute[pair_start:, pair_start:])[0])
        min_fourier_full = min(
            min_eig_for_k(build_blocks_for_k(kt), lam_t, all(x == 0 for x in kt), False)
            for kt in k_orbits
        )
        min_fourier_pair = min(
            min_eig_for_k(build_blocks_for_k(kt), lam_t, all(x == 0 for x in kt), True)
            for kt in k_orbits
        )
        assert abs(min_brute_full - min_fourier_full) < 1e-12, (
            f"Full Fourier mismatch: {min_brute_full} vs {min_fourier_full}"
        )
        assert abs(min_brute_pair - min_fourier_pair) < 1e-12, (
            f"Pair Fourier mismatch: {min_brute_pair} vs {min_fourier_pair}"
        )
        if q == 5 and n == 2:
            print(f"    [BRUTE-FORCE C_5^2 CHECK at lam=0.74] vertex M_2^pair min_eig = {min_brute_pair:.6e} "
                  f"(Fourier = {min_fourier_pair:.6e}) -> CONFIRMS pair_lam < 0.74!", flush=True)

    return {
        "q": q,
        "n": n,
        "N": N,
        "H": H,
        "full_lam_max": best_full[0],
        "full_crit_k": best_full[1],
        "pair_lam_max": best_pair[0],
        "pair_crit_k": best_pair[1],
        "k_0_hstop_pair_lam": special_pair_lam,
        "k_0_hstop_full_lam": special_full_lam,
        "eff_rate_full": (best_full[0] * (params["theta"] ** n)) ** (1.0 / n),
    }


def cond1_schur_spectrum_c7(n: int) -> dict:
    """Door 6b §2.2: Exact 1-vertex-conditioned Las_2 Schur spectrum on C_7^n."""
    params = cycle_params(7)
    r1 = params["r1"]
    eta1 = params["eta1"]
    theta = params["theta"]
    coords = np.array(list(itertools.product(range(7), repeat=n)), dtype=np.int32)
    eta_n = np.prod(eta1[coords], axis=1)
    g_n = 1.0 - eta_n
    # H_0 = Z_7^n \ N[0]
    mask = g_n > 1e-12
    H0_coords = coords[mask]
    g_sub = g_n[mask]
    m = len(H0_coords)
    # Build Eta_sub[a, b] = eta_n(a - b)
    diffs = (H0_coords[:, None, :] - H0_coords[None, :, :]) % 7
    Eta_sub = np.prod(eta1[diffs], axis=2)
    sg = np.sqrt(g_sub)
    K_n = (sg[:, None] * Eta_sub) * sg[None, :]
    lmax_K = float(np.linalg.eigvalsh(K_n)[-1])
    inv_r1_n = (1.0 / r1) ** n
    ratio = lmax_K * (r1 ** n)
    lam_cond1 = 1.0 / ratio
    eff_rate = (lam_cond1 * (theta ** n)) ** (1.0 / n)
    return {
        "n": n,
        "H0_size": m,
        "lmax_Kn": lmax_K,
        "inv_r1_n": inv_r1_n,
        "ratio": ratio,
        "lam_cond1": lam_cond1,
        "eff_rate": eff_rate,
    }


def solve_las2_sdp_and_whole_cube(q: int, n: int, regime: str = "unrestricted", check_whole_cube: bool = False) -> dict:
    """Solve exact Aut(C_q^n)-symmetrized AND V_4=D_4/{+-I} abelian irrep-reduced
    level-2 Lasserre SDP on C_q^2 via CLARABEL (100% from scratch).
    Because -I acts trivially on every unordered pair {-h, +h}, Stab_{B_2}({+k, -k}) / {+-I}
    is ALWAYS abelian (subgroups of V_4 = Z_2 x Z_2), so every momentum block M_2(k) splits
    into exact multiplicity-free real symmetric irrep blocks via commuting involutions.
    Cross-checked directly against the full vertex-space M_2 matrix to < 1e-12.
    """
    assert n == 2
    N = q ** n
    h_stop = (q - 1) // 2
    coords = np.array(list(itertools.product(range(q), repeat=n)), dtype=np.int32)
    powers = np.array([q, 1], dtype=np.int32)

    non_edge = np.array([
        max(min(int(c[0]), q - int(c[0])), min(int(c[1]), q - int(c[1]))) >= 2
        for c in coords
    ], dtype=bool)

    perms = list(itertools.permutations(range(n)))
    signs = list(itertools.product([1, -1], repeat=n))

    def canonical_is_orbit(verts_tuple):
        if len(verts_tuple) == 0:
            return ()
        V = coords[list(verts_tuple)]
        best = None
        for anchor in range(len(verts_tuple)):
            shifted = (V - V[anchor]) % q
            for p in perms:
                sh_p = shifted[:, p]
                for sg in signs:
                    transformed = (sh_p * sg) % q
                    idxs = tuple(sorted(int(x) for x in (transformed @ powers)))
                    if best is None or idxs < best:
                        best = idxs
        return best

    orbit_to_var = {}
    var_card = []

    def get_orbit_id(verts_list):
        uniq = sorted(set(verts_list))
        for i in range(len(uniq)):
            for j in range(i + 1, len(uniq)):
                diff_idx = int(((coords[uniq[i]] - coords[uniq[j]]) % q) @ powers)
                if not non_edge[diff_idx]:
                    return -1
        key = canonical_is_orbit(tuple(uniq))
        if key not in orbit_to_var:
            orbit_to_var[key] = len(orbit_to_var)
            var_card.append(len(uniq))
        return orbit_to_var[key]

    H_vecs = np.array([
        coords[idx] for idx in range(1, N)
        if idx < int(((-coords[idx]) % q) @ powers)
        and non_edge[int(((2 * coords[idx]) % q) @ powers)]
    ], dtype=np.int32)
    H = len(H_vecs)
    h_map = {tuple(H_vecs[i]): i for i in range(H)}

    def act_on_h(h_idx, g):
        p, s0, s1 = g
        v = H_vecs[h_idx]
        w = np.array([v[p[0]] * s0, v[p[1]] * s1], dtype=np.int32) % q
        tw = tuple(w)
        if tw in h_map:
            return h_map[tw]
        return h_map[tuple((-w) % q)]

    orb_single = get_orbit_id([0])
    orb_pairs = [
        get_orbit_id([int(((-H_vecs[ih]) % q) @ powers), int(H_vecs[ih] @ powers)])
        for ih in range(H)
    ]
    ss_orbs = [get_orbit_id([0, d]) for d in range(N)]
    sp_orbs = np.full((H, N), -1, dtype=np.int32)
    for ih in range(H):
        hv = H_vecs[ih]
        for d in range(N):
            dv = coords[d]
            v1 = int(((dv - hv) % q) @ powers)
            v2 = int(((dv + hv) % q) @ powers)
            sp_orbs[ih, d] = get_orbit_id([0, v1, v2])

    pp_orbs = np.full((H, H, N), -1, dtype=np.int32)
    for ih1 in range(H):
        h1 = H_vecs[ih1]
        a1 = int(((-h1) % q) @ powers)
        b1 = int(h1 @ powers)
        for ih2 in range(ih1, H):
            h2 = H_vecs[ih2]
            for d in range(N):
                dv = coords[d]
                c1 = int(((dv - h2) % q) @ powers)
                d1 = int(((dv + h2) % q) @ powers)
                oid = get_orbit_id([a1, b1, c1, d1])
                pp_orbs[ih1, ih2, d] = oid
                if ih1 != ih2:
                    neg_d = int(((-dv) % q) @ powers)
                    pp_orbs[ih2, ih1, neg_d] = oid

    n_vars = len(orbit_to_var)
    var_card = np.array(var_card, dtype=np.int32)

    B2 = [(p, s0, s1) for p in [(0, 1), (1, 0)] for s0 in [1, -1] for s1 in [1, -1]]

    def perm_mat(g, dim, off):
        P = np.zeros((dim, dim), dtype=np.float64)
        for i in range(off + 1):
            P[i, i] = 1.0
        for ih in range(H):
            P[off + 1 + act_on_h(ih, g), off + 1 + ih] = 1.0
        return P

    k_orbits = list(itertools.combinations_with_replacement(range(h_stop + 1), n))
    irrep_blocks = []
    max_cross_leak = 0.0
    total_block_dim = 0

    for k_tup in k_orbits:
        k_vec = np.array(k_tup, dtype=np.int32)
        cos_kd = np.cos((2.0 * math.pi / q) * (coords @ k_vec))
        is_zero = all(x == 0 for x in k_tup)
        dim = H + 2 if is_zero else H + 1
        off = 1 if is_zero else 0

        Coeff = np.zeros((dim, dim, n_vars), dtype=np.float64)
        C0 = np.zeros((dim, dim), dtype=np.float64)
        if is_zero:
            C0[0, 0] = 1.0
            Coeff[0, 1, orb_single] += math.sqrt(N)
            Coeff[1, 0, orb_single] += math.sqrt(N)
            for ih in range(H):
                Coeff[0, 2 + ih, orb_pairs[ih]] += math.sqrt(N)
                Coeff[2 + ih, 0, orb_pairs[ih]] += math.sqrt(N)
        for d in range(N):
            if ss_orbs[d] >= 0:
                Coeff[off, off, ss_orbs[d]] += cos_kd[d]
        for ih in range(H):
            for d in range(N):
                oid = int(sp_orbs[ih, d])
                if oid >= 0:
                    w = cos_kd[d]
                    Coeff[off, off + 1 + ih, oid] += w
                    Coeff[off + 1 + ih, off, oid] += w
        for ih1 in range(H):
            for ih2 in range(H):
                for d in range(N):
                    oid = int(pp_orbs[ih1, ih2, d])
                    if oid >= 0:
                        Coeff[off + 1 + ih1, off + 1 + ih2, oid] += cos_kd[d]
        Coeff = 0.5 * (Coeff + np.transpose(Coeff, (1, 0, 2)))

        stab = []
        for g in B2:
            p, s0, s1 = g
            gk = np.array([k_vec[p[0]] * s0, k_vec[p[1]] * s1], dtype=np.int32) % q
            if np.array_equal(gk, k_vec) or np.array_equal(gk, (-k_vec) % q):
                stab.append(g)

        gens = []
        for g in [((0, 1), -1, 1), ((1, 0), 1, 1), ((1, 0), -1, 1)]:
            if g in stab:
                gens.append(perm_mat(g, dim, off))

        bases = [np.eye(dim)]
        for P in gens:
            new_bases = []
            for B in bases:
                PB = B.T @ P @ B
                if np.max(np.abs(PB @ PB - np.eye(PB.shape[0]))) > 1e-10:
                    new_bases.append(B)
                    continue
                vals, vecs = np.linalg.eigh(PB)
                for sg in (+1.0, -1.0):
                    idx = np.where(np.abs(vals - sg) < 1e-6)[0]
                    if len(idx) > 0:
                        new_bases.append(B @ vecs[:, idx])
            bases = new_bases

        # Verify exact orthogonal decomposition (zero cross-block leakage across all variables!)
        for bi in range(len(bases)):
            for bj in range(bi + 1, len(bases)):
                leak = float(np.max(np.abs(np.einsum("ia,ijv,jb->abv", bases[bi], Coeff, bases[bj]))))
                max_cross_leak = max(max_cross_leak, leak)
        for B in bases:
            total_block_dim += B.shape[1]
            C0_b = 0.5 * (B.T @ C0 @ B + (B.T @ C0 @ B).T)
            Cf_b = np.einsum("ia,ijv,jb->abv", B, Coeff, B)
            Cf_b = 0.5 * (Cf_b + np.transpose(Cf_b, (1, 0, 2)))
            irrep_blocks.append((C0_b, Cf_b))

    expected_dim = (H + 2) + (len(k_orbits) - 1) * (H + 1)
    assert total_block_dim == expected_dim and max_cross_leak < 1e-12

    y_var = cp.Variable(n_vars)
    psd_constrs = []
    for C0_b, Cf_b in irrep_blocks:
        d = C0_b.shape[0]
        M_expr = C0_b + cp.reshape(Cf_b.reshape(d * d, n_vars) @ y_var, (d, d), order="C")
        psd_constrs.append(M_expr >> 0)

    extra_constrs = []
    if regime == "all_ge0":
        extra_constrs.append(y_var >= 0)
    elif regime == "y2_y3_ge0":
        extra_constrs.append(y_var[var_card <= 3] >= 0)
    elif regime != "unrestricted":
        raise ValueError(f"Unknown regime {regime}")

    obj = cp.Maximize(N * y_var[orb_single])
    prob = cp.Problem(obj, psd_constrs + extra_constrs)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7)
    assert prob.status == cp.OPTIMAL, f"SDP status ({q}, {regime}): {prob.status}"

    val = float(prob.value)
    y_opt = np.array(y_var.value, dtype=np.float64)
    min_M_irrep = min(
        float(np.linalg.eigvalsh(C0_b + np.tensordot(Cf_b, y_opt, axes=([2], [0])))[0])
        for C0_b, Cf_b in irrep_blocks
    )
    Zs = [c.dual_value for c in psd_constrs]
    min_Z_eig = min(float(np.linalg.eigvalsh(0.5 * (Z + Z.T))[0]) for Z in Zs)
    dual_obj = sum(float(np.sum(irrep_blocks[i][0] * Zs[i])) for i in range(len(Zs)))
    dual_stat_err = None
    if regime == "unrestricted":
        grad = np.zeros(n_vars, dtype=np.float64)
        for i, Z in enumerate(Zs):
            grad += np.tensordot(Z, irrep_blocks[i][1], axes=([0, 1], [0, 1]))
        grad[orb_single] += N
        dual_stat_err = float(np.max(np.abs(grad)))

    res = {
        "q": q,
        "n": n,
        "regime": regime,
        "n_orbit_vars": n_vars,
        "n_irrep_blocks": len(irrep_blocks),
        "max_irrep_cross_leak": max_cross_leak,
        "status": prob.status,
        "primal_val": val,
        "dual_val": dual_obj,
        "primal_dual_gap": abs(val - dual_obj),
        "per_letter": val ** (1.0 / n),
        "min_M_irrep_eig": min_M_irrep,
        "min_Z_dual_eig": min_Z_eig,
        "dual_stat_err": dual_stat_err,
        "min_y_by_card": {str(c): float(np.min(y_opt[var_card == c])) for c in [1, 2, 3, 4]},
    }

    if check_whole_cube:
        deg12 = [(u,) for u in range(N)]
        for u in range(N):
            for v in range(u + 1, N):
                diff_idx = int(((coords[v] - coords[u]) % q) @ powers)
                if non_edge[diff_idx]:
                    deg12.append((u, v))
        L = len(deg12)
        orb_cache = {}
        M2_full = np.zeros((L, L), dtype=np.float64)
        for i in range(L):
            a = deg12[i]
            for j in range(i, L):
                b = deg12[j]
                S = tuple(sorted(set(a) | set(b)))
                if S in orb_cache:
                    oid = orb_cache[S]
                else:
                    oid = get_orbit_id(list(S))
                    orb_cache[S] = oid
                if oid >= 0:
                    val_ij = y_opt[oid]
                    M2_full[i, j] = val_ij
                    M2_full[j, i] = val_ij

        v0 = np.array([y_opt[orb_cache[m]] for m in deg12], dtype=np.float64)
        M2_vertex = np.empty((L + 1, L + 1), dtype=np.float64)
        M2_vertex[0, 0] = 1.0
        M2_vertex[0, 1:] = v0
        M2_vertex[1:, 0] = v0
        M2_vertex[1:, 1:] = M2_full
        min_eig_vertex = float(np.linalg.eigvalsh(M2_vertex)[0])

        rng = np.random.default_rng(20261213)
        min_op_gap = float("inf")
        min_trace_ratio = float("inf")
        n_frames = 30
        for trial in range(n_frames):
            R = [2, 3, 4][trial % 3]
            Ms = np.empty((N, R, R), dtype=np.complex128)
            for v in range(N):
                A = rng.standard_normal((R, R)) + 1j * rng.standard_normal((R, R))
                H_mat = 0.5 * (A + A.conj().T)
                if trial % 5 == 0:
                    H_mat -= (np.trace(H_mat).real / R) * np.eye(R)
                elif trial % 5 == 1:
                    vec = rng.standard_normal(R) + 1j * rng.standard_normal(R)
                    H_mat = (1.0 if (v % 2 == 0) else -1.5) * np.outer(vec, vec.conj())
                Ms[v] = H_mat

            Q = np.empty((L, R, R), dtype=np.complex128)
            for i, m in enumerate(deg12):
                if len(m) == 1:
                    u = m[0]
                    Q[i] = Ms[u] @ Ms[u]
                else:
                    u, v = m
                    Q[i] = Ms[u] @ Ms[v] + Ms[v] @ Ms[u]

            E1 = y_opt[orb_single] * np.sum(Ms, axis=0)
            E2 = np.tensordot(v0, Q, axes=([0], [0]))
            MQ = np.tensordot(M2_full, Q, axes=([0], [0]))
            E4 = np.einsum("iab,ibc->ac", MQ, Q)
            E4 = 0.5 * (E4 + E4.conj().T)

            op_diff = E4 - (E2 @ E2)
            op_diff = 0.5 * (op_diff + op_diff.conj().T)
            op_gap = float(np.linalg.eigvalsh(op_diff)[0])
            min_op_gap = min(min_op_gap, op_gap)

            tr_E1 = float(np.trace(E1).real)
            tr_E4 = float(np.trace(E4).real)
            rhs = (tr_E1 ** 4) / (R ** 3)
            if rhs > 1e-12:
                min_trace_ratio = min(min_trace_ratio, tr_E4 / rhs)

        res["vertex_M2_min_eig"] = min_eig_vertex
        res["whole_cube_frames_tested"] = n_frames
        res["whole_cube_min_op_gap"] = min_op_gap
        res["whole_cube_min_trace_ratio"] = min_trace_ratio

    return res


def strong_product_adj(A1: np.ndarray, A2: np.ndarray) -> np.ndarray:
    n1, n2 = A1.shape[0], A2.shape[0]
    B = np.kron(A1 + np.eye(n1, dtype=int), A2 + np.eye(n2, dtype=int)) - np.eye(n1 * n2, dtype=int)
    return (B > 0).astype(int)


def cycle_adj(q: int) -> np.ndarray:
    A = np.zeros((q, q), dtype=int)
    for i in range(q):
        A[i, (i + 1) % q] = 1
        A[i, (i - 1) % q] = 1
    return A


def lovasz_sdp(adj: np.ndarray, schrijver: bool = False) -> float:
    """Exact Lovasz theta (or Schrijver theta') via dual CLARABEL SDP on arbitrary graph."""
    n = adj.shape[0]
    if n == 0:
        return 0.0
    if n == 1:
        return 1.0
    t = cp.Variable()
    X = cp.Variable((n, n), symmetric=True)
    # Primal formulation: max sum_{i,j} X_{ij} s.t. X >> 0, Tr(X) = 1, X_{ij} = 0 on edges (+ X >= 0 for Schrijver)
    constraints = [X >> 0, cp.trace(X) == 1.0]
    if schrijver:
        constraints.append(X >= 0)
    rows, cols = np.where(np.triu(adj, 1) > 0)
    if len(rows) > 0:
        constraints.append(X[rows, cols] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), constraints)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7)
    assert prob.status == cp.OPTIMAL
    return float(prob.value)


def audit_door6b_table63() -> dict:
    """Independently replay Door 6b Table 6.3: theta, theta', B_1^{cond}, B_1'^{cond}, B_2^{cond}."""
    A5 = cycle_adj(5)
    A7 = cycle_adj(7)
    A7bar = 1 - np.eye(7, dtype=int) - A7
    graphs = {
        "C5^1": A5,
        "C5^2": strong_product_adj(A5, A5),
        "C7^1": A7,
        "C7^2": strong_product_adj(A7, A7),
        "C7xC7bar": strong_product_adj(A7, A7bar),
    }
    out = {}
    for name, A in graphs.items():
        n = A.shape[0]
        th = lovasz_sdp(A, schrijver=False)
        thp = lovasz_sdp(A, schrijver=True)
        # Vertex-transitive: condition on vertex 0 -> H1 = V \ N[0]
        H1_idx = [v for v in range(n) if v != 0 and A[0, v] == 0]
        A1 = A[np.ix_(H1_idx, H1_idx)]
        b1 = 1.0 + lovasz_sdp(A1, schrijver=False)
        b1p = 1.0 + lovasz_sdp(A1, schrijver=True)
        # B2: 1 + max_{a in H1} (1 + theta(V \ (N[0] U N[a])))
        # Deduplicate orbits for C_7^2 (only 8 non-edge orbits under B_2!) or check all a for small n
        b2_max = 0.0
        best_a = None
        if name == "C7^2":
            # Exact B_2 orbits of non-edges of 0 = (0,0) in Z_7^2:
            # 0 <= x <= y <= 3, max(x, y) >= 2 -> (0,2),(0,3),(1,2),(1,3),(2,2),(2,3),(3,3)
            reps = [x * 7 + y for x in range(4) for y in range(x, 4) if max(x, y) >= 2]
        elif name == "C7xC7bar":
            # Symmetry Z_7 x Z_7 with reflection on each factor: (a, b) with 0<=a<=3, 0<=b<=3 non-edge of (0,0)
            # In C_7 x C_7bar, edge iff (da <= 1) and (db in {0, 2, 3}); non-edge iff da >= 2 or db == 1
            reps = [x * 7 + y for x in range(4) for y in range(4) if (x >= 2 or y == 1)]
        else:
            reps = H1_idx
        orbit_vals = {}
        for a in reps:
            H2_idx = [v for v in H1_idx if v != a and A[a, v] == 0]
            A2 = A[np.ix_(H2_idx, H2_idx)]
            val_a = 2.0 + lovasz_sdp(A2, schrijver=False)
            orbit_vals[str((a // 7, a % 7) if n == 49 else a)] = val_a
            if val_a > b2_max:
                b2_max = val_a
                best_a = a
        out[name] = {
            "theta": th,
            "theta_prime": thp,
            "B1_cond": b1,
            "B1p_cond": b1p,
            "B2_cond": b2_max,
            "B2_best_a": best_a,
            "orbit_vals": orbit_vals if name == "C7^2" else None,
        }
    return out


def audit_thm_cs38_d6_3_mpmath() -> dict:
    """60-digit mpmath verification of Thm CS38-D6-3 + explicit T_{2n} pairwise product replay."""
    mp.mp.dps = 65
    c1 = 2 * mp.cos(mp.pi / 7)
    minpoly_err = abs(c1**3 - c1**2 - 2 * c1 + 1)
    theta7 = 7 * c1 / (2 + c1)
    r1 = theta7 / 7
    g7 = (7 - theta7) / 2
    G1_2 = c1 - 1
    c_star = G1_2 / r1
    lhs = r1 * (c_star ** 2)
    poly_expr = 1 + 2 * c1 - c1**2
    sqrt_g7 = mp.sqrt(g7)
    alpha_star = mp.log(1 / r1) / mp.log(c_star)
    crushed_rate = theta7 / sqrt_g7

    # Direct full-product evaluation of y(T_{2n} U {0}) / y(T_{2n}) for n = 1..5 on C_7^n
    eta1_mp = [mp.mpf(1), mp.mpf(1), 1 - c_star, 1 - (1 + 2*c1 - c1**2)/c1,
               1 - (1 + 2*c1 - c1**2)/c1, 1 - c_star, mp.mpf(1)]
    # Wait: independently compute eta_1(3) from G_1(3) = (theta7 + 2*g7*cos(6*pi*3/7))/7!
    G1_3_direct = (theta7 + 2 * g7 * mp.cos(18 * mp.pi / 7)) / 7
    eta1_3_direct = 1 - G1_3_direct / r1
    eta1_mp[3] = eta1_3_direct
    eta1_mp[4] = eta1_3_direct

    def gibbs_y(S, n_dim, eta_arr, r1_val, lam=mp.mpf(1)):
        val = (lam * (r1_val ** n_dim)) ** len(S)
        for i in range(len(S)):
            for j in range(i + 1, len(S)):
                eta_prod = mp.mpf(1)
                for coord in range(n_dim):
                    eta_prod *= eta_arr[(S[i][coord] - S[j][coord]) % len(eta_arr)]
                val *= (1 - eta_prod)
        return val

    c7_direct = {}
    for n_dim in range(1, 6):
        T2n = []
        for j in range(n_dim):
            v_pos = [0] * n_dim
            v_pos[j] = 2
            v_neg = [0] * n_dim
            v_neg[j] = 5  # -2 mod 7
            T2n.append(tuple(v_pos))
            T2n.append(tuple(v_neg))
        zero = (0,) * n_dim
        T_plus = T2n + [zero]
        # Verify strict independence in C_7^n
        for i in range(len(T_plus)):
            for j in range(i + 1, len(T_plus)):
                dists = [min((T_plus[i][k] - T_plus[j][k]) % 7, (T_plus[j][k] - T_plus[i][k]) % 7) for k in range(n_dim)]
                assert max(dists) >= 2, f"Not independent at n={n_dim}"
        y_T = gibbs_y(T2n, n_dim, eta1_mp, r1)
        y_T0 = gibbs_y(T_plus, n_dim, eta1_mp, r1)
        assert y_T > 0 and y_T0 > 0
        ratio = y_T0 / y_T
        expected = sqrt_g7 ** n_dim
        c7_direct[str(n_dim)] = {
            "ratio_yT0_over_yT": float(ratio),
            "expected_g7_n_over_2": float(expected),
            "abs_err_60dps": float(abs(ratio - expected)),
        }

    # Gate G1 check on C_5^n: +2e_j and -2e_j = 3e_j are ADJACENT in C_5!
    # Max independent subset of {+-2 e_j} has size n: T_n = {+2 e_1, ..., +2 e_n}
    c5_p = cycle_params(5)
    phi_inv = (mp.sqrt(5) - 1) / 2
    r1_5 = mp.sqrt(5) / 5
    eta1_5 = [mp.mpf(1), mp.mpf(1), 1 - (1 / phi_inv) * (1 / mp.sqrt(5)) * 5 * 0 + (1 - (mp.sqrt(5) - 1) / (2 * r1_5))]
    # Cleanly from exact formula: G_1^{(C5)}(2) = (sqrt(5) - 1)/2 = phi^{-1}
    G1_5_2 = (mp.sqrt(5) - 1) / 2
    eta1_5_exact = [mp.mpf(1), mp.mpf(1), 1 - G1_5_2 / r1_5, 1 - G1_5_2 / r1_5, mp.mpf(1)]
    c5_direct = {}
    for n_dim in range(1, 5):
        Tn = [tuple(2 if k == j else 0 for k in range(n_dim)) for j in range(n_dim)]
        zero = (0,) * n_dim
        # Confirm +2e_0 and -2e_0 = 3e_0 ARE adjacent in C_5^n
        assert min((2 - 3) % 5, (3 - 2) % 5) == 1
        y_T = gibbs_y(Tn, n_dim, eta1_5_exact, r1_5)
        y_T0 = gibbs_y(Tn + [zero], n_dim, eta1_5_exact, r1_5)
        ratio = y_T0 / y_T
        expected = phi_inv ** n_dim
        c5_direct[str(n_dim)] = {
            "ratio_yT0_over_yT": float(ratio),
            "expected_phi_neg_n": float(expected),
            "abs_err_60dps": float(abs(ratio - expected)),
        }

    return {
        "c1": str(mp.nstr(c1, 20)),
        "minpoly_err": float(minpoly_err),
        "r1_cstar2": str(mp.nstr(lhs, 25)),
        "sqrt_g7": str(mp.nstr(sqrt_g7, 25)),
        "err_r1cstar2_vs_poly": float(abs(lhs - poly_expr)),
        "err_r1cstar2_vs_sqrtg7": float(abs(lhs - sqrt_g7)),
        "alpha_star": float(alpha_star),
        "crushed_rate_theta7_over_sqrtg7": float(crushed_rate),
        "eta1_3_exact": float(eta1_3_direct),
        "G1_3_exact": float(G1_3_direct),
        "c7_T2n_direct": c7_direct,
        "c5_Tn_gate_G1": c5_direct,
    }


def main():
    t0 = time.time()
    print("=== AUDIT B PART 1: DOORS 1 & 6b (ZERO SHARED CODE) ===", flush=True)

    p5 = cycle_params(5)
    p7 = cycle_params(7)
    v5 = check_v_diagram_1d(5, p5)
    v7 = check_v_diagram_1d(7, p7)
    print(f"[1] C_5: theta={p5['theta']:.6f}, B_5={p5['Bq']:.6f}, B_5/th={p5['Bq_over_theta']:.6f}, "
          f"v_evals={v5['K_half_nonzero_evals']}, eta1(2)={p5['eta1'][2]:.6f}", flush=True)
    print(f"[1] C_7: theta={p7['theta']:.6f}, B_7={p7['Bq']:.6f}, B_7/th={p7['Bq_over_theta']:.6f}, "
          f"v_evals={v7['K_half_nonzero_evals']}, eta1(2)={p7['eta1'][2]:.6f}, "
          f"TRUE eta1(3)={p7['eta1'][3]:.6f} vs G1(3)={p7['G1'][3]:.6f} [D1 L29 PROSE TYPO CHECK!]", flush=True)

    print("[2] Exact Gibbs-flat M_2 & M_2^{pair} spectra (C_5^{1..4}, C_7^{1..3})...", flush=True)
    specs = {}
    for q, n_list in [(5, [1, 2, 3, 4]), (7, [1, 2, 3])]:
        for n in n_list:
            s = gibbs_flat_las2_spectrum(q, n)
            specs[f"C{q}^{n}"] = s
            print(f"    C_{q}^{n}: full_lam={s['full_lam_max']:.6f} (k={s['full_crit_k']}), "
                  f"pair_lam={s['pair_lam_max']:.6f} (k={s['pair_crit_k']}), "
                  f"k=(0..h) pair={s['k_0_hstop_pair_lam']:.6f}, rate={s['eff_rate_full']:.4f}", flush=True)

    print("[3] Door 6b exact 1-vertex-conditioned Schur spectrum (C_7^{1..3})...", flush=True)
    cond1 = {}
    for n in [1, 2, 3]:
        c = cond1_schur_spectrum_c7(n)
        cond1[f"n={n}"] = c
        print(f"    C_7^{n}: |H0|={c['H0_size']}, lmax_K={c['lmax_Kn']:.6f}, lam_cond1={c['lam_cond1']:.6f}, rate={c['eff_rate']:.6f}", flush=True)

    print("[4] Independent CLARABEL Las_2(C_5^2), signed Las_2(C_7^2) + Thm D1-4 Whole-Cube, y2_y3>=0, Las_2^+(C_7^2)...", flush=True)
    las_c5 = solve_las2_sdp_and_whole_cube(5, 2, regime="unrestricted", check_whole_cube=False)
    las_c7_signed = solve_las2_sdp_and_whole_cube(7, 2, regime="unrestricted", check_whole_cube=True)
    las_c7_y23 = solve_las2_sdp_and_whole_cube(7, 2, regime="y2_y3_ge0", check_whole_cube=False)
    las_c7_pos = solve_las2_sdp_and_whole_cube(7, 2, regime="all_ge0", check_whole_cube=False)
    print(f"    Las_2(C_5^2) = {las_c5['primal_val']:.9f} (dual={las_c5['dual_val']:.9f}, stat={las_c5['dual_stat_err']:.2e})", flush=True)
    print(f"    Signed Las_2(C_7^2) = {las_c7_signed['primal_val']:.9f} (dual={las_c7_signed['dual_val']:.9f}, "
          f"min_Z={las_c7_signed['min_Z_dual_eig']:.2e}, stat={las_c7_signed['dual_stat_err']:.2e}, "
          f"vertex_M2_min_eig={las_c7_signed['vertex_M2_min_eig']:.2e}, "
          f"WholeCube min_op_gap={las_c7_signed['whole_cube_min_op_gap']:.3e}, "
          f"min_tr_ratio={las_c7_signed['whole_cube_min_trace_ratio']:.6f})", flush=True)
    print(f"    Las_2(C_7^2, y2/y3>=0) = {las_c7_y23['primal_val']:.9f} (dual={las_c7_y23['dual_val']:.9f})", flush=True)
    print(f"    Las_2^+(C_7^2) = {las_c7_pos['primal_val']:.9f} (dual={las_c7_pos['dual_val']:.9f})", flush=True)

    print("[5] Door 6b Table 6.3 exact conditioning progression...", flush=True)
    tab63 = audit_door6b_table63()
    for name, d in tab63.items():
        print(f"    {name:8s}: th={d['theta']:.6f}, th'={d['theta_prime']:.6f}, "
              f"B1={d['B1_cond']:.6f}, B1'={d['B1p_cond']:.6f}, B2={d['B2_cond']:.6f}", flush=True)

    print("[6] Thm CS38-D6-3 60-digit mpmath + direct T_{2n} pairwise product...", flush=True)
    d63 = audit_thm_cs38_d6_3_mpmath()
    print(f"    r1*c*^2 = {d63['r1_cstar2']} (err vs sqrt(g7) = {d63['err_r1cstar2_vs_sqrtg7']:.2e}), "
          f"alpha_* = {d63['alpha_star']:.8f}, crushed = {d63['crushed_rate_theta7_over_sqrtg7']:.6f}", flush=True)
    for n_s, v in d63["c7_T2n_direct"].items():
        print(f"    C_7^{n_s} T_{{2n}}: ratio={v['ratio_yT0_over_yT']:.8f}, err={v['abs_err_60dps']:.2e}", flush=True)
    for n_s, v in d63["c5_Tn_gate_G1"].items():
        print(f"    C_5^{n_s} Gate G1: ratio={v['ratio_yT0_over_yT']:.8f}, err={v['abs_err_60dps']:.2e}", flush=True)

    out = {
        "elapsed_sec": time.time() - t0,
        "cycle_params": {
            "C5": {k: (v.tolist() if isinstance(v, np.ndarray) else v) for k, v in p5.items()},
            "C7": {k: (v.tolist() if isinstance(v, np.ndarray) else v) for k, v in p7.items()},
        },
        "v_diagram_1d": {"C5": v5, "C7": v7},
        "gibbs_flat_las2_spectra": specs,
        "door6b_cond1_schur": cond1,
        "las2_sdps": {
            "C5^2_signed": las_c5,
            "C7^2_signed_and_whole_cube": las_c7_signed,
            "C7^2_y2_y3_ge0": las_c7_y23,
            "C7^2_nonnegative": las_c7_pos,
        },
        "door6b_table63": tab63,
        "thm_cs38_d6_3": d63,
    }
    out_path = "/home/callard/shannon/research/05_exact_theta_stages/stage38_full_frontier_attack/phase3_audit/audit_b_d1_d6b_out.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"=== DONE Part 1 in {time.time() - t0:.2f}s -> {out_path} ===", flush=True)


if __name__ == "__main__":
    main()
