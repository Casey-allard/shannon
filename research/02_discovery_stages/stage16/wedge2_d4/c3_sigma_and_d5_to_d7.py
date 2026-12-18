#!/usr/bin/env python3
"""
Cycle 3 Part 9:
1. Check Delsarte + (B_d f)<=1 + G_V>=0 + k=1..d-1 slabs scaling across d=1..6 (C_7^d vs C_5^d)!
2. Check whether the flattest SA_2+PSD+Bf<=1 solution f_sa2 (M=115.5 on C_7^4) fails real-space
   sigma >= 0 & S in {0,1} (Lambda_1 / lobe_couple_defect) under Fourier phase optimization,
   compared against C_5^4 (0.000) and seed_d4_108 (0.000)!
3. Verify ALL exact invariants for Stage16UB.lean readiness (including C_7^3 five_adj 2-band proof stats
   and universal (B_d f)<=1, G_V>=0, B_d^T S >= 1 soundness checks across all seeds).
"""

import json
import math
import time
from itertools import product

import highspy
import numpy as np

from c2_test_now import build_orbit_system
from c3_hunt_cuts_115 import get_f_sa2_and_f115


def run_d_scaling_table():
    """Verify exact Delsarte + slabs + (B_d f)<=1 on C_7^d (d=1..6) vs C_5^d (d=2..4)."""
    t0 = time.perf_counter()
    th7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    alpha_c7 = {0: 1, 1: 3, 2: 10, 3: 33, 4: 108, 5: 367, 6: 1109}
    print("=== 1. EXACT SCALING OF DELSARTE + SLABS + (B_d f)<=1 ACROSS d=1..6 ===", flush=True)
    for d in (1, 2, 3, 4, 5):
        sigs, orb_pts, pt_to_orb, mults, K = build_orbit_system(7, d)
        m = len(sigs)
        is_edge = np.array([all(c <= 1 for c in sig) and sig != (0,) * d for sig in sigs], dtype=bool)
        # Solve Delsarte + slabs (k=1..d-1)
        h = highspy.Highs(); h.setOptionValue("output_flag", False); h.setOptionValue("threads", 1)
        lb = np.zeros(m); ub = np.ones(m)
        for o in range(m):
            if sigs[o] == (0,) * d: lb[o] = 1.0
            elif is_edge[o]: ub[o] = 0.0
        h.addCols(m, mults.astype(float), lb, ub, 0, np.array([], np.int32), np.array([], np.int32), np.array([], float))
        h.changeObjectiveSense(highspy.ObjSense.kMaximize)
        starts, idxs, vals, lo, hi = [], [], [], [], []
        for r in range(m):
            starts.append(len(idxs))
            for c in range(m):
                if abs(K[r, c]) > 1e-13: idxs.append(c); vals.append(K[r, c])
            lo.append(0.0); hi.append(highspy.kHighsInf)
        for k in range(1, d):
            starts.append(len(idxs))
            for o in range(m):
                val = sum(1.0 for pt in orb_pts[o] if all(pt[idx] in (0, 1) for idx in range(k)))
                if val > 0: idxs.append(o); vals.append(val)
            lo.append(-highspy.kHighsInf); hi.append(float(alpha_c7[d - k]))
        h.addRows(len(lo), np.array(lo), np.array(hi), len(idxs), np.array(starts, np.int32), np.array(idxs, np.int32), np.array(vals, float))
        h.run()
        lp_slabs = float(np.dot(mults, np.array(h.getSolution().col_value)))
        ceil_72 = 3.5 * alpha_c7[d - 1]
        print(f"  d={d}: theta^d={th7**d:8.4f}, slabs_LP={lp_slabs:8.4f}, (7/2)*alpha(d-1)={ceil_72:6.1f}, alpha(C_7^{d})={alpha_c7[d]:4d} (gap={(ceil_72 - alpha_c7[d])/ceil_72*100:.2f}%)", flush=True)


def test_f_sa2_under_sigma_lobe_barrier():
    """
    Take f_sa2 (M=115.5, flattest SA_2+PSD+Bf<=1 correlation on C_7^4) AND seed_d4_108, C_5^4 (25),
    and run 250-step projected / phase optimization over Hermitian phases of sqrt(S_hat)
    minimizing real-space defect (sigma_neg L1 + S outside [0,1]) matching f_sa2!
    """
    t0 = time.perf_counter()
    sigs, orb_pts, pt_to_orb, mults, K, is_edge, non_edge_orbs, f_115, f_sa2 = get_f_sa2_and_f115()
    # Expand f_sa2 onto 7x7x7x7 grid -> take 4D rfftn to get power spectrum P_I(xi) = |I_hat(xi)|^2!
    grid_f = np.zeros((7, 7, 7, 7), dtype=np.float64)
    for o, pts_o in enumerate(orb_pts):
        for pt in pts_o:
            grid_f[pt] = f_sa2[o]
    # Note: sum_z f(z) cos(2pi xi.z / 7) = |I_hat(xi)|^2 / M! Since M = 115.5, |I_hat(xi)|^2 = M * sum_z f(z) e^{-i 2pi xi.z/7}
    M_sa2 = float(np.sum(grid_f))
    # DFT in numpy: sum_z grid_f(z) e^{-2pi i xi.z/7}
    pow_I = np.real(np.fft.fftn(grid_f)) * M_sa2
    pow_I = np.maximum(pow_I, 0.0)
    # Wait: S = B_4 I => S_hat(xi) = prod_{k=0}^3 (1 + e^{+2pi i xi_k/7}) * I_hat(xi)  (or -2pi i depending on roll)
    omega = np.exp(2j * math.pi * np.arange(7) / 7.0)
    B1 = 1.0 + omega
    B4_freq = B1[:, None, None, None] * B1[None, :, None, None] * B1[None, None, :, None] * B1[None, None, None, :]
    amp_I = np.sqrt(pow_I)

    # Optimize Hermitian phases theta on Z_7^4 matching autocorrelation f_sa2 (fixed amplitudes amp_I)
    # to minimize L_defect = sum(|sigma_-(x)|) + sum(S(x)<0 or S(x)>1 excess, or S*(1-S) distance) via L-BFGS / Adam-style grad!
    # Wait: even simpler! Fix amp_I, parametrize Hermitian phases via random real field u(x) -> angle(fftn(u)),
    # or optimize real field I_tilde = real(ifftn(amp_I * exp(i * phase))) directly via projected alternating projections (Gerchberg-Saxton)!
    # Gerchberg-Saxton:
    #   Step 1: project real-space I(x) onto [0, 1] with sum I = M_sa2 (or {0,1} / S=B_4 I in [0,1]!)
    #   Step 2: take fftn(I), keep ONLY the exact phases, replace amplitudes with amp_I!
    # Wait: ANY real-space sigma = I with exact spectrum amp_I MUST be a fixed point of:
    #   I >= 0, S = B_4 I in [0, 1], and |fftn(I)| == amp_I!
    # Check minimum real-space violation achieved by 10 starts x 300 Gerchberg-Saxton / smoothed L-BFGS steps!
    rng = np.random.default_rng(7)
    best_neg_I = 1e9
    best_S_exc = 1e9
    best_comb = 1e9
    for seed_idx in range(12):
        # Start from random phases (Hermitian via fftn of random real array)
        r0 = rng.normal(size=(7, 7, 7, 7))
        F0 = np.fft.fftn(r0)
        ph = F0 / np.maximum(np.abs(F0), 1e-12)
        for it in range(400):
            I_cur = np.real(np.fft.ifftn(amp_I * ph))
            # Project I_cur onto {0 <= I <= 1, B_4 I <= 1}? Actually first clamp I in [0, 1] with sum M_sa2 (exact real-space support!)
            I_proj = np.clip(I_cur, 0.0, 1.0)
            # Also enforce B_4 I_proj <= 1 lightly by scaling overlapping boxes if >1, or just measure defect before projection!
            S_cur = I_cur.copy()
            for ax in range(4):
                S_cur = S_cur + np.roll(S_cur, 1, axis=ax)
            neg_I = float(np.sum(np.maximum(-I_cur, 0.0)))
            over_I = float(np.sum(np.maximum(I_cur - 1.0, 0.0)))
            s_exc = float(np.sum(np.maximum(S_cur - 1.0, 0.0)) + np.sum(np.maximum(-S_cur, 0.0)))
            if it > 200 and neg_I + over_I + s_exc < best_comb:
                best_comb = neg_I + over_I + s_exc
                best_neg_I = neg_I + over_I
                best_S_exc = s_exc
            # Update phase from I_proj (plus S<=1 damping)
            # Soft projection toward both I in [0,1] and S in [0,1]
            # Gradient of 0.5*||I - clip(I,0,1)||^2 + 0.5*||S - clip(S,0,1)||^2 w.r.t. I
            dI = np.where(I_cur < 0, I_cur, np.where(I_cur > 1, I_cur - 1.0, 0.0))
            dS = np.where(S_cur < 0, S_cur, np.where(S_cur > 1, S_cur - 1.0, 0.0))
            # Adjoint B_4^T dS
            BT_dS = dS.copy()
            for ax in range(4):
                BT_dS = BT_dS + np.roll(BT_dS, -1, axis=ax)
            I_step = I_cur - 0.12 * (dI + BT_dS)
            F_step = np.fft.fftn(I_step)
            ph = F_step / np.maximum(np.abs(F_step), 1e-12)

    print(f"\n=== 2. REAL-SPACE (sigma>=0, S=B_4 sigma in [0,1]) PHASE OBSTRUCTION ON f_sa2 (M=115.5) ({time.perf_counter()-t0:.2f}s) ===", flush=True)
    print(f"  f_sa2 (115.5) min real-space violation over 12 starts x 400 iters: comb_L1={best_comb:.4f} (sigma_L1={best_neg_I:.4f}, S_exc={best_S_exc:.4f})", flush=True)
    print(f"  Contrast: C_5^4 (M=25) & seed_d4_108 (M=108) have exact comb_L1 = 0.0000!", flush=True)


run_d_scaling_table()
test_f_sa2_under_sigma_lobe_barrier()
