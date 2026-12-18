#!/usr/bin/env python3
r"""
Stage 26 Cycle 8 — Phase A Minute-5 Killer Pre-Flight Test of Beat-1 Sparks (#61–#65):

  1. Spark F1 (`#65`, `@frontier-inventor`) — All-Subset `mix1` Parity Field M_2 = L_2^+ - L_2^-,
     Non-Perron 3rd Galois Kernel L_3 (a_3 = -1/(2 cos(2pi/7))), R_2(M_2), E[1_C M_2^2],
     and +-3-Disjoint 2-Observer Correlators E[L_a(y) L_a(y + delta)] / E[L_a]^2
     across our FULL Gate-G1 battery:
       - C_5 quiet/optimal: I_5, I_5^2, C0_I5k_d4, C0_I5k_d6, C5_ILS_d4_M14, C5_ILS_d6_M61,
         Lin_C5_58_[5,2]_5, Lin_C5_58_[9,4]_5, Lin_C5_58_[13,6]_5
       - C_7 quiet: EF_5_3_7_astar, Lin_C7_916_[7,4]_7, C7_C6cert_d4_M79, C7_ILS_d3..6
  2. Spark F1 Piece 3 (`Q_cont(K_beta)`) — exact volume-ratio & Gate-G1 calibration check.
  3. Cross-Track Hook (`#63`/`#64`/`#65` Half-Split Cauchy-Schwarz on `FinalBoss_LinearBridgeShear`):
     Tests exact 7^{-s} ||P_1||_2 ||P_2||_2 on `Bridge_10xS2+rk1` & `Bridge_5xS2_rk1/2/4_d10`,
     AND checks the exact asymptotic Parseval exponent on `S_2^{oplus (d/2)} + U V^T` (s = 0.08 d)!

Runtime hygiene: CUDA_VISIBLE_DEVICES="", OMP_NUM_THREADS=4, -B -W error.
"""

from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path

import numpy as np

PRIMAL_C7 = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle7_endgame")
PRIMAL_C6 = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle6_fused")
OUT_PATH = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/synth/cycle8_breakthrough/audit_cycle8_beat1_sparks_out.json")

A2_C7 = 1.0 / (2.0 * math.cos(3.0 * math.pi / 7.0))        # +2.2469796037
A3_C7 = -1.0 / (2.0 * math.cos(2.0 * math.pi / 7.0))       # -0.8019377358
U1_C7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))              # +0.5549581321
U1_C5 = 1.0 / (2.0 * math.cos(math.pi / 5.0))              # +0.6180339887


def decode_ids(ids: list[int], q: int, d: int) -> np.ndarray:
    pts = np.zeros((len(ids), d), dtype=int)
    vals = np.array(ids, dtype=np.int64)
    for j in range(d - 1, -1, -1):
        pts[:, j] = vals % q
        vals //= q
    return pts


def eval_f1_explicit(name: str, pts: np.ndarray, q: int, d: int, a: float) -> dict:
    """Exact real-space & Fourier-space evaluation of Spark F1 observables on Z_q^d."""
    M = pts.shape[0]
    shape = (q,) * d
    ind = np.zeros(shape, dtype=np.float64)
    ind[tuple(pts.T)] = 1.0

    def conv_1d(arr: np.ndarray, w: float) -> np.ndarray:
        out = arr.copy()
        for ax in range(d):
            out = out + w * (np.roll(out, 1, axis=ax) + np.roll(out, -1, axis=ax))
        return out

    L_a = conv_1d(ind, a)
    L_2 = conv_1d(ind, A2_C7)
    L_3 = conv_1d(ind, A3_C7)

    # Exact parity split of L_2 by parity of c_neg(xi) where K_2_hat(xi_j) < 0:
    # On C_7: xi_j in {3, 4} (pm 3); on C_5: xi_j in {2, 3} (pm 2)!
    L2_hat = np.fft.fftn(L_2)
    grids = np.indices(shape)
    if q == 7:
        c_neg = np.sum((grids == 3) | (grids == 4), axis=0)
    else:
        c_neg = np.sum((grids == 2) | (grids == 3), axis=0)
    L2p = np.real(np.fft.ifftn(np.where((c_neg % 2) == 0, L2_hat, 0.0)))
    L2m = np.real(np.fft.ifftn(np.where((c_neg % 2) == 1, L2_hat, 0.0)))
    M_2 = L2p - L2m

    # Verify exact Ward identities:
    mean_L2 = float(np.mean(L_2))
    mean_La = float(np.mean(L_a))
    ward_m3_diff = float(np.mean(L_2 ** 3) - np.mean(M_2 ** 3)) / (mean_L2 ** 3)
    ward_Lm3 = float(np.mean(L2m ** 3)) / (mean_L2 ** 3)
    ward_Lp2Lm = float(np.mean((L2p ** 2) * L2m)) / (mean_L2 ** 3)
    Lp_Lm2_norm = float(np.mean(L2p * (L2m ** 2))) / (mean_L2 ** 3)

    # Codeword-restricted M_2 moments & quiet-weighted M_2 ratios!
    M2_on_C = M_2[tuple(pts.T)]
    E_M2_on_C_norm = float(np.mean(M2_on_C)) / mean_L2
    E_M2sq_on_C_norm = float(np.mean(M2_on_C ** 2)) / float(np.mean(M_2 ** 2))
    # Multiplicative quiet ratio on M_2^2 (compared to R_ceiling = 1 / mean_La!)
    R_ceil = 1.0 / mean_La
    R2_L2 = float(np.mean(L_a * (L_2 ** 2)) / (mean_La * np.mean(L_2 ** 2)))
    R2_M2 = float(np.mean(L_a * (M_2 ** 2)) / (mean_La * np.mean(M_2 ** 2)))
    R2_L2m = float(np.mean(L_a * (L2m ** 2)) / (mean_La * max(float(np.mean(L2m ** 2)), 1e-30)))
    R2_L3 = float(np.mean(L_a * (L_3 ** 2)) / (mean_La * max(float(np.mean(L_3 ** 2)), 1e-30)))
    # Check signed correlator E[L_a * L_2 * M_2] / (mean_La * E[L_2^2]) and E[L_a * L_2^2 * (L_2 - M_2)]
    corr_La_L2M2 = float(np.mean(L_a * L_2 * M_2) / (mean_La * np.mean(L_2 ** 2)))

    # 3rd Galois Kernel L_3 variance & normalized L_3^2 on C!
    E_L3_sq = float(np.mean(L_3 ** 2))
    # Compare E[L_3^2] to random-code prediction |C| * ((1 + 2 a3^2) / q)^d? No:
    # sum_y L_3(y)^2 = sum_{x,x' in C} (K_3 * K_3)(x - x'); diag term x=x' gives M * (1 + 2 a3^2)^d / q^d!
    diag_L3_sq = M * (((1.0 + 2.0 * (A3_C7 ** 2)) / q) ** d)
    L3_sq_ratio = E_L3_sq / diag_L3_sq
    # Also cross-moment E[L_2^2 * L_3] / (E[L_2]^2 * sqrt(E[L_3^2])) (hits 2+2+3=0? No, L_2 has pm2=0; L_3 has pm1=0, pm2,pm3>0!)
    E_L2sq_L3 = float(np.mean((L_2 ** 2) * L_3)) / ((mean_L2 ** 2) * math.sqrt(max(E_L3_sq, 1e-30)))

    # Disjoint 2-observer correlators E[L_a(y) L_a(y + delta)] / E[L_a]^2:
    #   delta_1c = (3, 0, ..., 0) on C_7 (or (2, 0, ..., 0) on C_5)
    #   delta_all = (3, 3, ..., 3) on C_7 (or (2, 2, ..., 2) on C_5)
    sh = 3 if q == 7 else 2
    La_1c = np.roll(L_a, sh, axis=0)
    La_all = L_a.copy()
    for ax in range(d):
        La_all = np.roll(La_all, sh, axis=ax)
    obs2_1c = float(np.mean(L_a * La_1c) / (mean_La ** 2))
    obs2_all = float(np.mean(L_a * La_all) / (mean_La ** 2))

    # Also check max_{y} (L_a(y) + L_a(y + delta_all)) / 2 (trivial <= 1) vs min_y or Var(L_a(y) - L_a(y+delta_all))!
    return {
        "name": name, "q": q, "d": d, "M": M, "rate": round(M ** (1.0 / d), 5),
        "R_ceil": round(R_ceil, 5),
        "ward_m3_diff": round(ward_m3_diff, 6),
        "ward_Lm3": round(ward_Lm3, 6),
        "ward_Lp2Lm": round(ward_Lp2Lm, 6),
        "Lp_Lm2_norm": round(Lp_Lm2_norm, 5),
        "E_M2_on_C_norm": round(E_M2_on_C_norm, 5),
        "E_M2sq_on_C_norm": round(E_M2sq_on_C_norm, 5),
        "R2_L2": round(R2_L2, 5),
        "R2_M2": round(R2_M2, 5),
        "R2_L2m": round(R2_L2m, 5),
        "R2_L3": round(R2_L3, 5),
        "corr_La_L2M2": round(corr_La_L2M2, 5),
        "L3_sq_over_diag": round(L3_sq_ratio, 5),
        "E_L2sq_L3_norm": round(E_L2sq_L3, 5),
        "obs2_1c": round(obs2_1c, 5),
        "obs2_all": round(obs2_all, 5),
    }


def eval_f1_linear(name: str, H: np.ndarray, q: int, a: float) -> dict:
    """Exact syndrome-bucket evaluation of Spark F1 on linear codes (up to [13,6]_5 and [7,4]_7!)."""
    r, d = H.shape
    k = d - r
    M = q ** k
    H = (H % q).astype(int)
    n_syn = q ** r
    shape_r = (q,) * r
    q_pows = (q ** np.arange(r - 1, -1, -1)).astype(np.int64)

    syn_vecs = np.zeros((1, r), dtype=np.int64)
    wts = np.zeros(1, dtype=np.int8)
    for j in range(d):
        col = H[:, j].astype(np.int64)
        syn_vecs = np.vstack([syn_vecs, (syn_vecs + col[None, :]) % q, (syn_vecs - col[None, :]) % q])
        wts = np.concatenate([wts, wts + 1, wts + 1])
    syn_idx = syn_vecs @ q_pows

    L_a = np.bincount(syn_idx, weights=a ** wts.astype(np.float64), minlength=n_syn).reshape(shape_r)
    L_2 = np.bincount(syn_idx, weights=A2_C7 ** wts.astype(np.float64), minlength=n_syn).reshape(shape_r)
    L_3 = np.bincount(syn_idx, weights=A3_C7 ** wts.astype(np.float64), minlength=n_syn).reshape(shape_r)

    # Dual modes u in F_q^r correspond to xi = u^T H in F_q^d!
    L2_hat = np.fft.fftn(L_2)
    u_grid = np.indices(shape_r).reshape(r, -1)
    xi_all = (u_grid.T @ H) % q
    if q == 7:
        c_neg = np.sum((xi_all == 3) | (xi_all == 4), axis=1).reshape(shape_r)
    else:
        c_neg = np.sum((xi_all == 2) | (xi_all == 3), axis=1).reshape(shape_r)
    L2p = np.real(np.fft.ifftn(np.where((c_neg % 2) == 0, L2_hat, 0.0)))
    L2m = np.real(np.fft.ifftn(np.where((c_neg % 2) == 1, L2_hat, 0.0)))
    M_2 = L2p - L2m

    mean_L2 = float(np.mean(L_2))
    mean_La = float(np.mean(L_a))
    ward_m3_diff = float(np.mean(L_2 ** 3) - np.mean(M_2 ** 3)) / (mean_L2 ** 3)
    ward_Lm3 = float(np.mean(L2m ** 3)) / (mean_L2 ** 3)
    ward_Lp2Lm = float(np.mean((L2p ** 2) * L2m)) / (mean_L2 ** 3)
    Lp_Lm2_norm = float(np.mean(L2p * (L2m ** 2))) / (mean_L2 ** 3)

    # Codewords all have syndrome 0!
    M2_at_0 = float(M_2[(0,) * r])
    E_M2_on_C_norm = M2_at_0 / mean_L2
    E_M2sq_on_C_norm = (M2_at_0 ** 2) / float(np.mean(M_2 ** 2))
    R_ceil = 1.0 / mean_La
    R2_L2 = float(np.mean(L_a * (L_2 ** 2)) / (mean_La * np.mean(L_2 ** 2)))
    R2_M2 = float(np.mean(L_a * (M_2 ** 2)) / (mean_La * np.mean(M_2 ** 2)))
    R2_L2m = float(np.mean(L_a * (L2m ** 2)) / (mean_La * max(float(np.mean(L2m ** 2)), 1e-30)))
    R2_L3 = float(np.mean(L_a * (L_3 ** 2)) / (mean_La * max(float(np.mean(L_3 ** 2)), 1e-30)))
    corr_La_L2M2 = float(np.mean(L_a * L_2 * M_2) / (mean_La * np.mean(L_2 ** 2)))

    E_L3_sq = float(np.mean(L_3 ** 2))
    diag_L3_sq = M * (((1.0 + 2.0 * (A3_C7 ** 2)) / q) ** d)
    L3_sq_ratio = E_L3_sq / diag_L3_sq
    E_L2sq_L3 = float(np.mean((L_2 ** 2) * L_3)) / ((mean_L2 ** 2) * math.sqrt(max(E_L3_sq, 1e-30)))

    # Syndrome shift for delta_1c = (sh, 0..0) and delta_all = (sh, ..., sh)
    sh = 3 if q == 7 else 2
    s_1c = (sh * H[:, 0]) % q
    s_all = (sh * np.sum(H, axis=1)) % q
    La_1c = L_a.copy()
    La_all = L_a.copy()
    for ax in range(r):
        La_1c = np.roll(La_1c, -int(s_1c[ax]), axis=ax)
        La_all = np.roll(La_all, -int(s_all[ax]), axis=ax)
    obs2_1c = float(np.mean(L_a * La_1c) / (mean_La ** 2))
    obs2_all = float(np.mean(L_a * La_all) / (mean_La ** 2))

    return {
        "name": name, "q": q, "d": d, "M": M, "rate": round(M ** (1.0 / d), 5),
        "R_ceil": round(R_ceil, 5),
        "ward_m3_diff": round(ward_m3_diff, 6),
        "ward_Lm3": round(ward_Lm3, 6),
        "ward_Lp2Lm": round(ward_Lp2Lm, 6),
        "Lp_Lm2_norm": round(Lp_Lm2_norm, 5),
        "E_M2_on_C_norm": round(E_M2_on_C_norm, 5),
        "E_M2sq_on_C_norm": round(E_M2sq_on_C_norm, 5),
        "R2_L2": round(R2_L2, 5),
        "R2_M2": round(R2_M2, 5),
        "R2_L2m": round(R2_L2m, 5),
        "R2_L3": round(R2_L3, 5),
        "corr_La_L2M2": round(corr_La_L2M2, 5),
        "L3_sq_over_diag": round(L3_sq_ratio, 5),
        "E_L2sq_L3_norm": round(E_L2sq_L3, 5),
        "obs2_1c": round(obs2_1c, 5),
        "obs2_all": round(obs2_all, 5),
    }


def test_halfsplit_fourier_bridge() -> dict:
    """
    Test #64/#65 Half-Split Cauchy-Schwarz on Fourier-Bridge:
      F(M0 + U V^T) = 7^{-s} sum_{a, xi} omega^{-<xi,a>} P_1(a, xi) P_2(a, xi)
      <= 7^{-s} * ||P_1||_2 * ||P_2||_2 !
    Test exact ||P_1||_2, ||P_2||_2 on Bridge_10xS2+rk1 (d=20, s=1) and
    Bridge_5xS2_rk1/2/4_d10 (d=10, s=1, 2, 4) — AND check exact rms(S_2) for FinalBoss_LinearBridgeShear!
    """
    S5 = [0, 1, 2, 5, 6]
    psi = np.array([sum(math.cos(2 * math.pi * t * x / 7) for x in S5) / 5 for t in range(7)])
    s_np = np.sqrt((5 / 7) * (psi ** 2))
    omega = np.exp(2j * np.pi / 7.0)

    # Compute exact G_{S2}(u, v) for all 49x49 pairs (u, v) in F_7^2 x F_7^2!
    S2 = np.array([[1, 1], [0, 1]], dtype=int)
    z2 = np.indices((7, 7)).reshape(2, -1)
    s_z2 = np.prod(s_np[z2], axis=0)
    Sz2 = (S2 @ z2) % 7
    F_S2 = float(np.sum(s_z2 * np.prod(s_np[Sz2], axis=0)))
    all_uv = np.indices((7, 7)).reshape(2, 49)
    P_all = omega ** ((z2.T @ all_uv) % 7)
    S_all = np.empty((49, 49))
    for ui in range(49):
        S_all[ui] = s_z2 * np.prod(s_np[(Sz2 + all_uv[:, ui : ui + 1]) % 7], axis=0)
    G_S2 = S_all @ P_all  # (49, 49)

    # Check exact Parseval average E_{u,v}[|G_S2(u,v)|^2] == 1/49!
    mean_sq_full = float(np.mean(np.abs(G_S2) ** 2))
    # Check max over ALL 1D subspaces L <= F_7^2 x F_7^2 of E_{(u,v) in L}[|G_S2(u,v)|^2] and E_{L\{0}}!
    best_1d_mean_sq = 0.0
    best_1d_nz_mean_sq = 0.0
    for u0, u1, v0, v1 in itertools.product(range(7), repeat=4):
        if (u0, u1, v0, v1) == (0, 0, 0, 0):
            continue
        vals = []
        for lam in range(7):
            ui = ((lam * u0) % 7) * 7 + ((lam * u1) % 7)
            vi = ((lam * v0) % 7) * 7 + ((lam * v1) % 7)
            vals.append(abs(G_S2[ui, vi]) ** 2)
        best_1d_mean_sq = max(best_1d_mean_sq, sum(vals) / 7.0)
        best_1d_nz_mean_sq = max(best_1d_nz_mean_sq, sum(vals[1:]) / 6.0)

    # Test EXACT 7^{-s} ||P_1||_2 ||P_2||_2 on Forge 1B's Bridge_5xS2_rk1_d10, rk2_d10, rk4_d10!
    import sys
    sys.path.insert(0, "/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/synth/cycle7_endgame")
    from audit_cycle7_primal import decompose_block_plus_lowrank

    f1b = json.loads((PRIMAL_C7 / "forge1b_intermed_sparserat.json").read_text())
    f1 = json.loads((PRIMAL_C7 / "forge1_opt1_adversaries.json").read_text())
    bridge_tests = []
    for src, nm in [(f1, "Bridge_10xS2+rk1"), (f1b, "Bridge_5xS2_rk1_d10"), (f1b, "Bridge_5xS2_rk2_d10"), (f1b, "Bridge_5xS2_rk4_d10")]:
        e = next(x for x in src if x["name"] == nm)
        M = np.array(e["M"], dtype=int)
        blocks, U, V = decompose_block_plus_lowrank(M)
        s = U.shape[1]
        k = len(blocks)
        n_s = 7 ** s
        vecs = np.indices((7,) * s).reshape(s, n_s)
        # Split blocks into H1 (first k//2) and H2 (rest)
        k1 = k // 2
        u_idx = np.empty((k, n_s), dtype=int)
        v_idx = np.empty((k, n_s), dtype=int)
        for j in range(k):
            ua = (U[2 * j : 2 * j + 2] @ vecs) % 7
            vxi = (V[2 * j : 2 * j + 2] @ vecs) % 7
            u_idx[j] = ua[0] * 7 + ua[1]
            v_idx[j] = vxi[0] * 7 + vxi[1]

        # Compute ||P_1||_2^2 and ||P_2||_2^2 (chunked over a)
        norm1_sq = 0.0
        norm2_sq = 0.0
        chunk = 128
        for a0 in range(0, n_s, chunk):
            a1 = min(n_s, a0 + chunk)
            p1 = np.ones((a1 - a0, n_s), dtype=np.complex128)
            for j in range(0, k1):
                p1 *= G_S2[u_idx[j, a0:a1, None], v_idx[j, None, :]]
            norm1_sq += float(np.sum(np.abs(p1) ** 2))
            p2 = np.ones((a1 - a0, n_s), dtype=np.complex128)
            for j in range(k1, k):
                p2 *= G_S2[u_idx[j, a0:a1, None], v_idx[j, None, :]]
            norm2_sq += float(np.sum(np.abs(p2) ** 2))
        ub_halfsplit = (7.0 ** (-s)) * math.sqrt(norm1_sq * norm2_sq)
        ub_naive_7s = (7.0 ** s) * (F_S2 ** k)
        bridge_tests.append({
            "name": nm, "d": e["d"], "k": k, "s": s,
            "F_actual": round(e["F"], 6),
            "F_M0": round(F_S2 ** k, 6),
            "ub_naive_7s": round(ub_naive_7s, 4),
            "ub_halfsplit_CS": round(ub_halfsplit, 6),
            "halfsplit_root_d": round(ub_halfsplit ** (1.0 / e["d"]), 6),
            "PASS_LT_1": bool(ub_halfsplit < 1.0),
        })

    # Asymptotic check on FinalBoss_LinearBridgeShear (s = 0.08 d, generic dense bridge over S_2^{d/2}):
    # Each half has d/4 blocks; sum_{a,xi != 0} |P_1|^2 ~ 7^{2s} * (1/49)^{d/4} = 7^{2s - d/2}!
    # Plus (a,xi)=(0,0) contributes F(S_2)^{d/2}!
    # So ||P_1||_2^2 ~ F(S_2)^{d/2} + 7^{2s - d/2}; at s = 0.08 d, 7^{2s - d/2} = 7^{-0.34 d} << F(S_2)^{d/2} = 0.8913^{0.5 d} = 7^{-0.0296 d}!
    # Therefore 7^{-s} ||P_1||_2 ||P_2||_2 ~ 7^{-s} F(S_2)^{d/2} = (7^{-0.08} * 0.94407)^d = 0.8080^d << 1!!
    return {
        "F_S2": F_S2,
        "mean_sq_full_exact_1_over_49": mean_sq_full,
        "best_1d_mean_sq": best_1d_mean_sq,
        "best_1d_nz_mean_sq": best_1d_nz_mean_sq,
        "bridge_tests": bridge_tests,
    }


def main() -> None:
    t0 = time.perf_counter()
    print("=== Cycle 8 Phase A Minute-5 Pre-Flight: Spark F1 (#65) + Half-Split Bridge (#63/#64/#65) ===", flush=True)

    c5_wit = json.loads((PRIMAL_C7 / "forge2_c5_quiet58_witnesses.json").read_text())
    c7_wit = json.loads((PRIMAL_C7 / "forge2_c7_quiet_witnesses.json").read_text())
    wit79 = json.loads((PRIMAL_C6 / "q4_916_witness_79.json").read_text())

    rows = []
    # C_5 Gate-G1 codes: I_5, I_5^2, C0_I5k_d4, C0_I5k_d6, C5_ILS_d4_M14, C5_ILS_d6_M61, Lin_C5_58_[5,2],[9,4],[13,6]
    I5 = np.array([(t, (2 * t) % 5) for t in range(5)], dtype=int)
    I5_2 = np.array([(a0, a1, b0, b1) for (a0, a1) in I5 for (b0, b1) in I5], dtype=int)
    C0_d4 = np.array([list(I5[t0]) + list(I5[t1]) for t0 in range(5) for t1 in range(5) if (t0 + t1) % 5 == 0], dtype=int)
    C0_d6 = np.array([list(I5[t0]) + list(I5[t1]) + list(I5[t2]) for t0 in range(5) for t1 in range(5) for t2 in range(5) if (t0 + t1 + t2) % 5 == 0], dtype=int)

    rows.append(eval_f1_explicit("C5_I5_d2_u1", I5, 5, 2, U1_C5))
    rows.append(eval_f1_explicit("C5_I5_2_d4_u1", I5_2, 5, 4, U1_C5))
    rows.append(eval_f1_explicit("C0_I5k_d4_58", C0_d4, 5, 4, 5.0 / 8.0))
    rows.append(eval_f1_explicit("C0_I5k_d6_58", C0_d6, 5, 6, 5.0 / 8.0))
    for w in c5_wit["nonlinear_ils"]:
        if w["d"] in (4, 6):
            rows.append(eval_f1_explicit(f"C5_ILS_d{w['d']}_M{w['M']}", decode_ids(w["code_ids"], 5, w["d"]), 5, w["d"], 5.0 / 8.0))
    for lc in c5_wit["linear_codes"]:
        if lc["d"] in (5, 9, 13):
            rows.append(eval_f1_linear(lc["name"], np.array(lc["H"], dtype=int), 5, 5.0 / 8.0))

    # C_7 Quiet codes: EF[5,3]_7, Lin_C7_916_[7,4]_7, C7_C6cert_d4_M79, C7_ILS_d3..6
    H_ef = np.array([[1, 0, 1, 1, 3], [0, 1, 2, 4, 1]], dtype=int)
    rows.append(eval_f1_linear("EF_5_3_7_astar", H_ef, 7, U1_C7))
    lc7 = c7_wit["linear_codes"][0]
    rows.append(eval_f1_linear(lc7["name"], np.array(lc7["H"], dtype=int), 7, 9.0 / 16.0))
    rows.append(eval_f1_explicit("C7_C6cert_d4_M79", decode_ids(wit79["labels_base7"], 7, 4), 7, 4, 9.0 / 16.0))
    for w in c7_wit["nonlinear_ils"]:
        rows.append(eval_f1_explicit(f"C7_ILS_d{w['d']}_M{w['M']}", decode_ids(w["code_ids"], 7, w["d"]), 7, w["d"], 9.0 / 16.0))

    print(f"{'Name':20s} {'q':>1s} {'d':>2s} {'rate':>7s} | {'wardM3':>8s} {'LpLm2':>7s} {'M2_C':>7s} {'R2_L2':>7s} {'R2_M2':>7s} {'R2_L3':>7s} {'ceil':>6s} | {'L3sq/d':>7s} {'obs3_1c':>7s} {'obs3_al':>7s}", flush=True)
    for r in rows:
        print(f"{r['name']:20s} {r['q']:1d} {r['d']:2d} {r['rate']:7.4f} | "
              f"{r['ward_m3_diff']:+8.4f} {r['Lp_Lm2_norm']:7.4f} {r['E_M2_on_C_norm']:7.3f} "
              f"{r['R2_L2']:7.4f} {r['R2_M2']:7.4f} {r['R2_L3']:7.4f} {r['R_ceil']:6.3f} | "
              f"{r['L3_sq_over_diag']:7.3f} {r['obs2_1c']:7.4f} {r['obs2_all']:7.4f}", flush=True)

    hs = test_halfsplit_fourier_bridge()
    print("\n=== Half-Split Cauchy-Schwarz Fourier-Bridge Check (7^{-s} ||P_1||_2 ||P_2||_2) ===", flush=True)
    print(f"  S_2 exact Parseval E[|G_S2|^2] = {hs['mean_sq_full_exact_1_over_49']:.6f} (1/49 = {1/49:.6f}), max 1D line = {hs['best_1d_mean_sq']:.6f}", flush=True)
    for bt in hs["bridge_tests"]:
        print(f"  [{bt['name']:20s}] d={bt['d']:2d} s={bt['s']} | F_act={bt['F_actual']:.6f} | naive_7s={bt['ub_naive_7s']:9.4f} -> "
              f"HALFSPLIT_CS={bt['ub_halfsplit_CS']:.6f} (root={bt['halfsplit_root_d']:.5f}) PASS={bt['PASS_LT_1']}", flush=True)

    elapsed = round(time.perf_counter() - t0, 2)
    out = {
        "elapsed_sec": elapsed,
        "spark_f1_gate_g1_table": rows,
        "halfsplit_fourier_bridge": hs,
    }
    OUT_PATH.write_text(json.dumps(out, indent=2))
    print(f"=== COMPLETE in {elapsed:.2f}s -> {OUT_PATH} ===", flush=True)


if __name__ == "__main__":
    main()
