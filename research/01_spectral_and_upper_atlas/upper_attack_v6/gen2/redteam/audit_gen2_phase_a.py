#!/usr/bin/env python3
"""Red-team verification script for Gen 2 Phase A proposals (wild, fourier, spectrum)."""
import math
import numpy as np
from scipy.optimize import minimize

print("=== 1. [FOURIER G1b(2)] Counterexample G_U = K_2 + K_1 ===")
h_th = (2.0 / 3.0) * math.log(2.0)
log_u_over_th = math.log(3.0 / 2.0)
print(f"H_TH(K2+K1, Unif) = {h_th:.6f} > log(|U|/theta) = {log_u_over_th:.6f} (strictly greater!)")

print("\n=== 2. [FOURIER G3(3)] 1D-line cap counterexample: (2,1) code H=[1,2] ===")
# V = ker([1, 2]) = span((2, -1)) in F_7^2
bad = [((2*t)%7, (-t)%7) for t in range(1, 7) if ((2*t)%7 in (0,1,6) and (-t)%7 in (0,1,6))]
print(f"V = span((2,-1)) intersect {{0,+-1}}^2 \\ {{0}} = {bad} (EMPTY -> valid linear code with 2 cols on 1D line!)")

print("\n=== 3. [WILD W6 / Biv-GKB] Asymptotic exponential collapse constants ===")
c1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
theta = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
kraft_decay = 2.0 * theta / 7.0
diag_var_base = theta * (1.0 + 2.0 * c1 * c1) / 7.0
print(f"Expected Kraft fill decay base: 2*theta/7 = {kraft_decay:.6f} < 1")
print(f"Active diag variance base: theta*(1+2c1^2)/7 = {diag_var_base:.6f}")
print(f"c1^2 = {c1*c1:.6f} < {diag_var_base:.6f} => ratio c1^2 / diag_var_base = {c1*c1/diag_var_base:.6f} < 1!")
# Find max x = k/d where E[N_k] >> 1: H2(x) + x > log2(7/theta)
thr = math.log2(7.0 / theta)
for x in [0.526, 0.90, 0.95, 0.97, 0.98, 0.985]:
    h2 = -(x*math.log2(x) + (1-x)*math.log2(1-x))
    rate = (theta / 7.0) * (2.0 ** (h2 + x))
    c1_2x = c1 ** (2 * x)
    print(f"  x={x:.3f}: E[N_k]^(1/d) = {rate:.5f}, c1^(2x) = {c1_2x:.5f}, c1^(2x)/diag_var = {c1_2x/diag_var_base:.5f}")

print("\n=== 4. [SPECTRUM Thm 11(2) / WILD W5.3] 2-summand Square Steiner Crossing Bound ===")
# Minimize F_sq(T_+) + F_sq(T_-) subject to q_i + p_i >= M, R_+ + R_- >= M,
# q1*q2 >= R_+, q3*q4 >= R_+, p1*p4 >= R_-, p2*p3 >= R_-
for M in [5.0, 7.0, 14.0, 49.0]:
    best_val = 1e9
    best_cfg = None
    # Sample symmetric and asymmetric regimes
    rng = np.random.default_rng(123)
    for _ in range(5000):
        # Choose q_i in [1, M-1], p_i = M - q_i
        q = rng.uniform(1.0, M - 1.0, size=4)
        p = M - q
        R_plus_max = min(q[0]*q[1], q[2]*q[3])
        R_minus_max = min(p[0]*p[3], p[1]*p[2])
        if R_plus_max + R_minus_max < M:
            continue
        # Enforce ALL 7 cut-rank floors:
        # vertical {1,2}|{3,4}: R_+ + min(p1*p2, p3*p4) >= M
        # horizontal {1,4}|{2,3}: R_- + min(q1*q4, q2*q3) >= M
        # diagonal {1,3}|{2,4}: min(q1*q3, q2*q4) + min(p1*p3, p2*p4) >= M
        v_p = min(p[0]*p[1], p[2]*p[3])
        h_q = min(q[0]*q[3], q[1]*q[2])
        d_q = min(q[0]*q[2], q[1]*q[3])
        d_p = min(p[0]*p[2], p[1]*p[3])
        if d_q + d_p < M:
            continue
        R_plus_min = max(1.0, M - v_p)
        R_minus_min = max(1.0, M - h_q)
        # Also Theorem 10: R_+ + R_- >= M
        cands = [R_plus_min, min(R_plus_max, M - R_minus_min)]
        for R_plus in cands:
            R_minus = max(R_minus_min, M - R_plus)
            if R_plus < R_plus_min or R_minus < R_minus_min or R_plus > R_plus_max or R_minus > R_minus_max:
                continue
            # Optimal a in [0, 1] for T_+: minimize sqrt((1-a)^2+1) * logQ/4 + (a/2) * logR
            logQ = sum(math.log2(x) for x in q) / 4.0
            logP = sum(math.log2(x) for x in p) / 4.0
            logRp = math.log2(R_plus)
            logRm = math.log2(R_minus)
            aa = np.linspace(0.0, 1.0, 41)
            fp = np.min(2.0 ** (np.sqrt((1.0 - aa)**2 + 1.0) * logQ + 0.5 * aa * logRp))
            fm = np.min(2.0 ** (np.sqrt((1.0 - aa)**2 + 1.0) * logP + 0.5 * aa * logRm))
            if fp + fm < best_val:
                best_val = fp + fm
                best_cfg = (np.round(q, 2), np.round(p, 2), round(R_plus, 2), round(R_minus, 2), round(fp, 3), round(fm, 3))
    print(f"M={M:4.1f}: min (F_sq(T_+) + F_sq(T_-)) = {best_val:.4f} (ratio to M = {best_val/M:.4f}) at {best_cfg}")
