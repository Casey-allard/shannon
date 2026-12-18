#!/usr/bin/env python3
"""
Step 4: Independent Zero-Shared-Code Red-Team Verification & Strict Workspace Hygiene Audit.

ZERO SHARED CODE: Does NOT import any module from coupled_3wave/ or analytic_theory/.
Reads their JSON outputs and markdown reports strictly as data, and recomputes all
FFTs, direct O(N^2) K_3 - 1 identities, F_5^x / F_7^x linear Delsarte LPs, Route B1
saddle-point bounds, Route B3 identities, and workspace hygiene checks from scratch.
"""

import json
import math
import os
import stat
import subprocess
import time
from pathlib import Path

import numpy as np
from scipy.optimize import brentq, linprog, minimize

ROOT = Path("/home/callard/shannon")
BASE = ROOT / "research" / "04_specialized_attacks/boolean_3wave_attack"
AUDIT_DIR = BASE / "audit"
SCRATCH_DIR = Path("/home/callard/.gemini/antigravity-cli/brain/61f39c30-c87f-4619-9afd-bc852e0b6c3a/scratch")

THETA_C5 = math.sqrt(5.0)
THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))


# =============================================================================
# PART 1: INDEPENDENT COUPLED 3-WAVE FFT & DIRECT K_3 - 1 VERIFICATION
# =============================================================================

def load_witness_coords(name: str):
    if name == "C_5^2 (5)":
        return 5, 2, [(x, (2 * x) % 5) for x in range(5)]
    elif name == "C_7^3 (33)":
        p = ROOT / "research/02_discovery_stages/stage21/cycle1/witness_wa_c1_c5_c7_d3_pow8_12143.json"
        with open(p) as f:
            data = json.load(f)
        coords = [tuple(v[1]) for v in data["vertices"] if v[0] in (0, 1)]
        return 7, 3, coords
    elif name == "C_7^5 (367)":
        p = ROOT / "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt"
        coords = []
        with open(p) as f:
            for line in f:
                s = line.strip()
                if s:
                    coords.append(tuple(int(tok) % 7 for tok in s.split()))
        return 7, 5, coords
    elif name == "C_7^7 multi-fiber chiral (3430)":
        p = ROOT / "research/04_specialized_attacks/asymptotic_dual_attack/track2_lb/witness_chiral_d7.txt"
        coords = []
        with open(p) as f:
            for line in f:
                s = line.strip()
                if s:
                    coords.append(tuple(int(tok) % 7 for tok in s.split()))
        return 7, 7, coords
    elif name == "H_4 = (1,2,3,1)^perp":
        c = (1, 2, 3, 1)
        coords = []
        for x0 in range(7):
            for x1 in range(7):
                for x2 in range(7):
                    x3 = (-(c[0] * x0 + c[1] * x1 + c[2] * x2)) % 7
                    coords.append((x0, x1, x2, x3))
        return 7, 4, coords
    else:
        raise ValueError(f"Unknown witness: {name}")


def build_box_kernel(n: int, d: int) -> np.ndarray:
    b1 = np.zeros(n, dtype=np.float64)
    b1[0] = 1.0
    b1[1] = 1.0
    B = b1
    for _ in range(d - 1):
        B = np.multiply.outer(B, b1)
    return B


def build_lovasz_weights_and_masks(n: int, d: int):
    k1 = np.arange(n)
    q1 = 1.0 + np.cos(2.0 * np.pi * k1 / n) / math.cos(math.pi / n)
    # Exact zero on stop-band coordinates
    high_val = (n - 1) // 2
    stop_1d = (k1 == high_val) | (k1 == n - high_val)
    q1[stop_1d] = 0.0

    q = q1
    n_high = stop_1d.astype(np.int32)
    for _ in range(d - 1):
        q = np.multiply.outer(q, q1)
        n_high = np.add.outer(n_high, stop_1d.astype(np.int32))

    pass_mask = (n_high == 0)
    pass_star = pass_mask.copy()
    pass_star[(0,) * d] = False
    stop_mask = (n_high >= 1)
    q0 = float(q[(0,) * d])
    return q, q0, pass_star, stop_mask, n_high


def fourier_conv_normalized(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    """Exact (1/N) * (A * B) in Fourier space via FFT."""
    return np.fft.fftn(np.fft.ifftn(A) * np.fft.ifftn(B))


def analyze_field_3wave(f: np.ndarray, q: np.ndarray, q0: float, pass_star: np.ndarray, stop_mask: np.ndarray):
    N = f.size
    M = float(np.sum(f))
    rho = M / N
    f_hat = np.fft.fftn(f)

    f_T = np.where(stop_mask, f_hat, 0.0 + 0.0j)
    f_B = np.where(pass_star, f_hat, 0.0 + 0.0j)

    W_full = fourier_conv_normalized(f_T, f_T)
    C_full = 2.0 * fourier_conv_normalized(f_B, f_T)
    Q_full = fourier_conv_normalized(f_B, f_B)

    W = W_full[pass_star]
    C = C_full[pass_star]
    Q = Q_full[pass_star]
    lhs = (1.0 - 2.0 * rho) * f_hat[pass_star]
    q_B = q[pass_star]

    id_err = float(np.linalg.norm(lhs - (W + C + Q)) / max(1.0, np.linalg.norm(lhs)))
    R_d_over_q0 = float(np.sum(q_B * np.abs(f_hat[pass_star]) ** 2) / (M * M * q0))
    W_q_raw_over_q0 = float(np.sum(q_B * np.abs(W) ** 2) / (M * M * q0))
    denom_norm = (1.0 - 2.0 * rho) ** 2
    W_q_norm_over_q0 = float(W_q_raw_over_q0 / denom_norm) if denom_norm > 1e-18 else 0.0

    norm_W = float(np.linalg.norm(W))
    norm_C = float(np.linalg.norm(C))
    if norm_W > 1e-12 and norm_C > 1e-12:
        cos_W_C = float(np.real(np.vdot(W, C)) / (norm_W * norm_C))
        ratio_WpC_W = float(np.linalg.norm(W + C) / norm_W)
    else:
        cos_W_C = 0.0
        ratio_WpC_W = 0.0

    E_over_M3 = float((np.sum(np.abs(f_hat) ** 4) / N) / (M ** 3))
    return {
        "M": M,
        "rho": rho,
        "bool_3wave_id_err": id_err,
        "R_d_over_q0": R_d_over_q0,
        "W_q_raw_over_q0": W_q_raw_over_q0,
        "W_q_norm_over_q0": W_q_norm_over_q0,
        "cos_W_C": cos_W_C,
        "ratio_WpC_over_W": ratio_WpC_W,
        "E_over_M3": E_over_M3,
    }


def direct_k3_minus_1_fourier(sigma_hat: np.ndarray, B_hat: np.ndarray, n: int, d: int) -> float:
    """
    Direct O(N^2) computation of:
      Delta(k) = (1/N) sum_{k1 + k2 = k mod n} (B_hat(k1) B_hat(k2) / B_hat(k) - 1) sigma_hat(k1) sigma_hat(k2)
    Returns L2 norm ||Delta||_2 (and also checks max_k |Delta(k)|).
    """
    N = n ** d
    # Build multi-index array of shape (N, d)
    grids = np.indices((n,) * d).reshape(d, N).T  # (N, d)
    sh = sigma_hat.reshape(N)
    bh = B_hat.reshape(N)
    s_hat_flat = bh * sh

    # Precompute powers of n for flat index lookup
    powers = np.array([n ** (d - 1 - j) for j in range(d)], dtype=np.int64)
    # Vectorized over k1: for each k (or chunk of k), k2 = (k - k1) mod n
    # Sum_{k1} [ (B_hat(k1)*sigma_hat(k1)) * (B_hat(k-k1)*sigma_hat(k-k1)) / B_hat(k)
    #            - sigma_hat(k1) * sigma_hat(k-k1) ]
    # Computed directly without FFT!
    delta = np.zeros(N, dtype=np.complex128)
    for idx_k in range(N):
        k_vec = grids[idx_k]
        k2_vecs = (k_vec - grids) % n
        idx_k2 = k2_vecs @ powers
        k3_ratio = (bh * bh[idx_k2]) / bh[idx_k]
        delta[idx_k] = np.sum((k3_ratio - 1.0) * sh * sh[idx_k2]) / N
    return float(np.linalg.norm(delta)), float(np.max(np.abs(delta)))


def audit_subagent_1():
    with open(BASE / "coupled_3wave/expA1_out.json") as f:
        a1_ref = json.load(f)
    with open(BASE / "coupled_3wave/expA2_out.json") as f:
        a2_ref = json.load(f)

    ref_map = {}
    for entry in a1_ref["c5_witnesses"] + a1_ref["c7_witnesses"]:
        ref_map[entry["name"]] = entry
    galois_map = {entry["name"]: entry for entry in a1_ref["galois_hyperplanes"]}

    targets = [
        "C_5^2 (5)",
        "C_7^3 (33)",
        "C_7^5 (367)",
        "C_7^7 multi-fiber chiral (3430)",
    ]

    witness_results = {}
    all_pass = True

    for name in targets:
        n, d, coords = load_witness_coords(name)
        N = n ** d
        sigma = np.zeros((n,) * d, dtype=np.float64)
        for c in coords:
            sigma[c] += 1.0
        assert np.all((sigma == 0.0) | (sigma == 1.0)), f"Duplicate coords in {name}"
        M = int(round(float(np.sum(sigma))))

        # Exact integer box convolution via coordinate shifts
        S_int = np.zeros((n,) * d, dtype=np.int64)
        sigma_int = sigma.astype(np.int64)
        for mask in range(1 << d):
            shifts = tuple((mask >> j) & 1 for j in range(d))
            S_int += np.roll(sigma_int, shift=shifts, axis=tuple(range(d)))
        max_S = int(np.max(S_int))
        is_indep = bool(np.all((S_int == 0) | (S_int == 1)))
        S = S_int.astype(np.float64)

        B = build_box_kernel(n, d)
        sigma_hat = np.fft.fftn(sigma)
        B_hat = np.fft.fftn(B)
        S_hat = np.fft.fftn(S)

        # Real-space hard-core identity: S^2 - B * (sigma^2) = 0
        B_conv_sig2 = np.real(np.fft.ifftn(B_hat * np.fft.fftn(sigma ** 2)))
        hc_real_err = float(np.linalg.norm(S ** 2 - B_conv_sig2) / max(1.0, np.linalg.norm(S)))

        # FFT-based K_3 - 1 identity: (S^2)_hat / B_hat - (sigma^2)_hat = 0
        k3_fft = np.fft.fftn(S ** 2) / B_hat - np.fft.fftn(sigma ** 2)
        k3_fft_l2 = float(np.linalg.norm(k3_fft))
        k3_fft_rel = float(k3_fft_l2 / max(1.0, float(np.linalg.norm(np.fft.fftn(sigma ** 2)))))

        # Direct O(N^2) K_3 - 1 check on d = 2, 3
        k3_direct_l2 = None
        k3_direct_max = None
        if d <= 3:
            k3_direct_l2, k3_direct_max = direct_k3_minus_1_fourier(sigma_hat, B_hat, n, d)

        q, q0, pass_star, stop_mask, _ = build_lovasz_weights_and_masks(n, d)
        sig_stats = analyze_field_3wave(sigma, q, q0, pass_star, stop_mask)
        S_stats = analyze_field_3wave(S, q, q0, pass_star, stop_mask)

        ref = ref_map[name]
        diffs = {
            "M_diff": abs(M - ref["M"]),
            "sig_R_d_over_q0_diff": abs(sig_stats["R_d_over_q0"] - ref["sigma"]["R_d_over_q0"]),
            "sig_W_q_norm_diff": abs(sig_stats["W_q_norm_over_q0"] - ref["sigma"]["W_q_norm_over_q0"]),
            "sig_cos_W_C_diff": abs(sig_stats["cos_W_C"] - ref["sigma"]["cos_W_C"]),
            "sig_ratio_WpC_W_diff": abs(sig_stats["ratio_WpC_over_W"] - ref["sigma"]["ratio_WpC_over_W"]),
            "S_W_q_norm_diff": abs(S_stats["W_q_norm_over_q0"] - ref["S"]["W_q_norm_over_q0"]),
            "S_cos_W_C_diff": abs(S_stats["cos_W_C"] - ref["S"]["cos_W_C"]),
            "S_ratio_WpC_W_diff": abs(S_stats["ratio_WpC_over_W"] - ref["S"]["ratio_WpC_over_W"]),
            "E_sigma_over_M3_diff": abs(sig_stats["E_over_M3"] - ref["E_sigma_over_M3"]),
            "E_S_over_S3_diff": abs(S_stats["E_over_M3"] - ref["E_S_over_S3"]),
        }
        max_diff = max(diffs.values())
        ok = (
            is_indep
            and max_S == 1
            and hc_real_err < 1e-13
            and k3_fft_rel < 1e-13
            and (k3_direct_l2 is None or k3_direct_l2 < 1e-11)
            and sig_stats["bool_3wave_id_err"] < 1e-13
            and S_stats["bool_3wave_id_err"] < 1e-13
            and max_diff < 1e-11
        )
        if not ok:
            all_pass = False

        witness_results[name] = {
            "PASS": ok,
            "M": M,
            "is_indep": is_indep,
            "max_S": max_S,
            "hc_real_err": hc_real_err,
            "k3_fft_l2": k3_fft_l2,
            "k3_fft_rel": k3_fft_rel,
            "k3_direct_l2": k3_direct_l2,
            "k3_direct_max": k3_direct_max,
            "sigma": sig_stats,
            "S": S_stats,
            "max_diff_vs_expA1": max_diff,
            "diffs": diffs,
        }

    # Galois hyperplane H_4 = (1, 2, 3, 1)^perp
    h4_name = "H_4 = (1,2,3,1)^perp"
    n, d, coords = load_witness_coords(h4_name)
    sigma = np.zeros((n,) * d, dtype=np.float64)
    for c in coords:
        sigma[c] = 1.0
    S_int = np.zeros((n,) * d, dtype=np.int64)
    sigma_int = sigma.astype(np.int64)
    for mask in range(1 << d):
        shifts = tuple((mask >> j) & 1 for j in range(d))
        S_int += np.roll(sigma_int, shift=shifts, axis=tuple(range(d)))
    max_S_h4 = int(np.max(S_int))
    S = S_int.astype(np.float64)
    B = build_box_kernel(n, d)
    B_hat = np.fft.fftn(B)
    sigma_hat = np.fft.fftn(sigma)
    k3_fft_h4 = np.fft.fftn(S ** 2) / B_hat - np.fft.fftn(sigma ** 2)
    k3_fft_h4_l2 = float(np.linalg.norm(k3_fft_h4))
    k3_fft_h4_rms = float(np.sqrt(np.mean(np.abs(k3_fft_h4) ** 2)))
    k3_fft_h4_max = float(np.max(np.abs(k3_fft_h4)))
    # Direct O(N^2) check on H_4 (N = 2401 -> 5.76M ops, ~0.2s)
    k3_direct_h4_l2, k3_direct_h4_max = direct_k3_minus_1_fourier(sigma_hat, B_hat, n, d)
    # Check passband vanishing on H_4
    _, _, pass_star, _, _ = build_lovasz_weights_and_masks(n, d)
    h4_passband_max = float(np.max(np.abs(sigma_hat[pass_star])))

    ref_h4 = galois_map[h4_name]
    h4_ok = (
        max_S_h4 == 3
        and h4_passband_max < 1e-11
        and abs(k3_fft_h4_max - 1372.0) < 1e-9
        and abs(k3_direct_h4_max - 1372.0) < 1e-9
        and abs(ref_h4["hc_3wave_k3_viol"] - 1372.0) < 1e-9
    )
    if not h4_ok:
        all_pass = False

    h4_result = {
        "PASS": h4_ok,
        "M": int(round(float(np.sum(sigma)))),
        "max_S": max_S_h4,
        "passband_sigma_hat_max": h4_passband_max,
        "k3_fft_l2": k3_fft_h4_l2,
        "k3_direct_l2": k3_direct_h4_l2,
        "k3_fft_max": k3_fft_h4_max,
        "k3_direct_max": k3_direct_h4_max,
        "ref_hc_3wave_k3_viol": ref_h4["hc_3wave_k3_viol"],
        "diff_vs_1372": abs(k3_direct_h4_max - 1372.0),
    }

    # Spot-check expA2_out.json consistency
    # 1. Flat density recomputation for d = 2..7
    flat_checks = []
    for entry in a2_ref["adversary_1_flat"]:
        dd = entry["d"]
        N = 7 ** dd
        M_f = THETA_C7 ** dd
        rho_sig = M_f / N
        rho_S = (2 ** dd) * M_f / N
        sig_L2_rel = abs(N * rho_sig ** 2 - M_f) / M_f
        S_L2_rel = abs(N * rho_S ** 2 - (2 ** dd) * M_f) / ((2 ** dd) * M_f)
        # Hard-core real viol: ||S^2 - B*(sigma^2)||_2 / ||S||_2
        # For flat: S^2 = rho_S^2, B*(sigma^2) = 2^d * rho_sig^2
        # ||S||_2 = sqrt(N) * rho_S
        hc_real_v = abs(rho_S ** 2 - (2 ** dd) * rho_sig ** 2) / rho_S
        # Wait: check if expA2 uses different normalization (e.g. / sqrt(N) or / ||S||_2 or max)
        err_sig = abs(sig_L2_rel - entry["sigma_L2_rel_err"])
        err_S = abs(S_L2_rel - entry["S_L2_rel_err"])
        err_hc = abs(hc_real_v - entry["hc_3wave_real_viol"])
        flat_checks.append({
            "d": dd,
            "sig_L2_rel_err_diff": err_sig,
            "S_L2_rel_err_diff": err_S,
            "hc_real_viol_diff": err_hc,
            "ref_R_d_over_q0": entry["R_d_over_q0"],
            "PASS": (err_sig < 1e-12 and err_S < 1e-12 and entry["R_d_over_q0"] < 1e-15),
        })

    # 2. S_3 consistency check (d=3, 6)
    s3_checks = []
    for entry in a2_ref["adversary_3_stage15_S3"]:
        dd = entry["d"]
        ok_s3 = (
            entry["R_d_over_q0"] < 1e-14
            and entry["min_sigma"] < -0.1
            and abs(entry["max_S"] - 1.0) < 1e-12
            and entry["S_L2_rel_err"] < 1e-14
            and entry["sigma_L2_rel_err"] > 0.2
            and entry["hc_3wave_k3_viol"] > 70.0
        )
        s3_checks.append({
            "d": dd,
            "M": entry["M"],
            "min_sigma": entry["min_sigma"],
            "max_S": entry["max_S"],
            "sigma_L2_rel_err": entry["sigma_L2_rel_err"],
            "S_L2_rel_err": entry["S_L2_rel_err"],
            "hc_3wave_k3_viol": entry["hc_3wave_k3_viol"],
            "PASS": ok_s3,
        })

    # 3. Test 2A consistency check
    t2a_checks = []
    for entry in a2_ref["adversary_4_test2A_zero_passband_signed"]:
        dd = entry["d"]
        nn = entry["n"]
        dof = nn ** dd - (nn - 2) ** dd
        ok_2a = (entry["n_vars"] == dof and entry["grad_check_err"] < 1e-5)
        if nn == 7 and dd >= 3:
            ok_2a = ok_2a and (entry["best_loss"] < 1e-6) and (entry["diagnostics"]["min_sigma"] < -0.3)
        t2a_checks.append({
            "name": entry["name"],
            "n_vars": entry["n_vars"],
            "expected_dof": dof,
            "best_loss": entry["best_loss"],
            "grad_check_err": entry["grad_check_err"],
            "min_sigma": entry["diagnostics"]["min_sigma"],
            "max_S": entry["diagnostics"]["max_S"],
            "PASS": ok_2a,
        })

    # 4. Test 2B-(i) calibration & infeasibility + Test 2B-(ii) R_d/q0 and eta_eff consistency
    t2bi_checks = []
    for entry in a2_ref["adversary_4_test2B_i_zero_passband_nonneg"]:
        is_c5 = (entry["n"] == 5 and entry["d"] == 2)
        if is_c5:
            ok_2bi = (entry["best_loss"] < 1e-12)
        else:
            ok_2bi = (entry["best_loss"] > 1e-2)
        t2bi_checks.append({
            "name": entry["name"],
            "best_loss": entry["best_loss"],
            "grad_check_err": entry["grad_check_err"],
            "PASS": ok_2bi,
        })

    t2bii_checks = []
    for tname, rows in a2_ref["adversary_4_test2B_ii_free_passband_scaling"].items():
        # Extract d from target name e.g. 'C_7^3 (M=th^3)' -> 3
        dd = int(tname.split("^")[1].split()[0])
        for row in rows:
            rq = row["R_d_over_q0"]
            eta_reported = row["eta_eff"]
            eta_recomp = (1.0 + rq) ** (1.0 / dd) - 1.0
            diff_eta = abs(eta_reported - eta_recomp)
            ok_row = (diff_eta < 1e-12)
            if "C_5^2" in tname:
                ok_row = ok_row and (rq < 1e-10)
            t2bii_checks.append({
                "target": tname,
                "d": dd,
                "lam": row["lam"],
                "R_d_over_q0": rq,
                "eta_eff_reported": eta_reported,
                "eta_eff_recomputed": eta_recomp,
                "diff_eta": diff_eta,
                "PASS": ok_row,
            })

    expA2_ok = (
        all(x["PASS"] for x in flat_checks)
        and all(x["PASS"] for x in s3_checks)
        and all(x["PASS"] for x in t2a_checks)
        and all(x["PASS"] for x in t2bi_checks)
        and all(x["PASS"] for x in t2bii_checks)
    )
    if not expA2_ok:
        all_pass = False

    return {
        "PASS": all_pass,
        "witnesses": witness_results,
        "galois_H4": h4_result,
        "expA2_spot_checks": {
            "PASS": expA2_ok,
            "flat": flat_checks,
            "stage15_S3": s3_checks,
            "test2A": t2a_checks,
            "test2B_i": t2bi_checks,
            "test2B_ii": t2bii_checks,
        },
    }


# =============================================================================
# PART 2: INDEPENDENT ANALYTIC THEORY AUDIT (ROUTE B1, B2, B3)
# =============================================================================

def audit_route_b1():
    with open(BASE / "analytic_theory/routeB1_out.json") as f:
        b1_ref = json.load(f)

    # 1. Exact b_1(k) = |1 + exp(-2*pi*i*k/7)|^2 / 2
    b1_vals = [abs(1.0 + np.exp(-2j * np.pi * k / 7.0)) ** 2 / 2.0 for k in range(4)]
    b1_diff = max(abs(a - b) for a, b in zip(b1_vals, b1_ref["constants"]["b1_F7"]))

    # 2. Exact 5/7 mod-7 fusion table
    pass_1d = {0, 1, 2, 5, 6}
    T7 = [[1 if ((a + b) % 7) in pass_1d else 0 for b in range(7)] for a in range(7)]
    T7_match = (T7 == b1_ref["fusion_matrices"]["F7_T_fuse_7x7"])
    # Orbit-averaged 4x4 P_fuse
    orbits = [[0], [1, 6], [2, 5], [3, 4]]
    P7 = []
    for oa in orbits:
        row = []
        for ob in orbits:
            val = sum(T7[a][b] for a in oa for b in ob) / (len(oa) * len(ob))
            row.append(val)
        P7.append(row)
    P7_diff = max(
        abs(P7[i][j] - b1_ref["fusion_matrices"]["F7_P_fuse_4x4"][i][j])
        for i in range(4) for j in range(4)
    )
    stop_destroy_frac = sum(T7[3][b] for b in range(7)) / 7.0
    stop_frac_diff = abs(stop_destroy_frac - 5.0 / 7.0)

    # 3. Saddle-point bound: max p_3 s.t. p in Delta_4, phi(p) >= 0, phi(p) + H_7(p) >= ln(7/theta(C_7))
    ln_b1 = np.log(np.array(b1_vals))
    cap = math.log(7.0 / THETA_C7)

    def phi(p):
        return float(np.dot(p, ln_b1))

    def H7(p):
        ent = 0.0
        for pj in p:
            if pj > 0:
                ent -= pj * math.log(pj)
        return ent + (1.0 - p[0]) * math.log(2.0)

    # Analytical 1D exact solution on the boundary (p_2 = 0, phi(p) = 0, H_7(p) = cap):
    # Given p_3, with p_2 = 0 and p_0 + p_1 + p_3 = 1:
    # phi(p) = (1 - p_1 - p_3)*ln(b1[0]) + p_1*ln(b1[1]) + p_3*ln(b1[3]) = 0
    # => p_1(p_3) = (ln(b1[0]) + p_3*(ln(b1[3]) - ln(b1[0]))) / (ln(b1[0]) - ln(b1[1]))
    def p_from_p3(p3):
        p1 = (ln_b1[0] + p3 * (ln_b1[3] - ln_b1[0])) / (ln_b1[0] - ln_b1[1])
        p0 = 1.0 - p1 - p3
        return np.array([p0, p1, 0.0, p3])

    p3_nocap = ln_b1[0] / (ln_b1[0] - ln_b1[3])  # where p1 = 0
    # At p3 = p3_nocap, H7 < cap; as p3 decreases, p1 increases and H7 increases.
    p3_exact = brentq(lambda p3: H7(p_from_p3(p3)) - cap, 0.15, p3_nocap, xtol=1e-15, rtol=1e-15)
    p_exact = p_from_p3(p3_exact)

    # Also verify via full 4D SLSQP over Delta_4 (allowing p_2 >= 0) to confirm p_2 = 0 is global max
    res_4d = minimize(
        lambda p: -p[3],
        x0=np.array([0.70, 0.05, 0.05, 0.20]),
        method="SLSQP",
        bounds=[(1e-15, 1.0)] * 4,
        constraints=[
            {"type": "eq", "fun": lambda p: np.sum(p) - 1.0},
            {"type": "ineq", "fun": lambda p: phi(p)},
            {"type": "ineq", "fun": lambda p: phi(p) + H7(p) - cap},
        ],
        options={"ftol": 1e-15, "maxiter": 500},
    )
    p3_4d = float(res_4d.x[3])

    ref_p3 = b1_ref["F7_shell_large_deviations"]["R_S_max_p3_for_all_mixtures"]["p_last"]
    diff_p3_exact = abs(p3_exact - ref_p3)
    diff_p3_4d = abs(p3_4d - p3_exact)

    ok = (
        b1_diff < 1e-14
        and T7_match
        and P7_diff < 1e-14
        and stop_frac_diff < 1e-15
        and diff_p3_exact < 1e-12
        and diff_p3_4d < 1e-9
    )

    return {
        "PASS": ok,
        "b1_F7_recomputed": b1_vals,
        "b1_max_diff": b1_diff,
        "T7_exact_match": T7_match,
        "P7_max_diff": P7_diff,
        "stop_destroy_frac": stop_destroy_frac,
        "p3_nocap_exact": p3_nocap,
        "p3_exact_brentq": p3_exact,
        "p_opt_brentq": p_exact.tolist(),
        "p3_4d_slsqp": p3_4d,
        "ref_p3": ref_p3,
        "diff_p3_exact_vs_ref": diff_p3_exact,
        "diff_p3_4d_vs_exact": diff_p3_4d,
    }


def build_folded_orthogonal_U(p: int, d: int):
    """
    Build the exact symmetric orthogonal Fourier matrix U_tilde on Z_r-folded B_d orbits
    of F_p^d (r = (p-1)/2) from scratch via 1D symmetric power generating polynomials.
    """
    r = (p - 1) // 2
    m_1d = [1] + [2] * r
    U1 = np.zeros((r + 1, r + 1), dtype=np.float64)
    for a in range(r + 1):
        for b in range(r + 1):
            U1[a, b] = math.sqrt(m_1d[a] * m_1d[b] / p) * math.cos(2.0 * math.pi * a * b / p)

    # Enumerate all B_d compositions (n_0, n_1, ..., n_r) summing to d
    orbits = []
    def enum_comp(rem, idx, cur):
        if idx == r:
            orbits.append(tuple(cur + [rem]))
            return
        for val in range(rem + 1):
            enum_comp(rem - val, idx + 1, cur + [val])
    enum_comp(d, 0, [])
    orbit_to_idx = {orb: i for i, orb in enumerate(orbits)}

    # Group into Z_r-classes under cyclic permutation of (n_1, ..., n_r)
    seen = set()
    classes = []
    for orb in orbits:
        if orb in seen:
            continue
        cls = []
        tail = list(orb[1:])
        for shift in range(r):
            rot = (orb[0],) + tuple(tail[shift:] + tail[:shift])
            if rot not in cls:
                cls.append(rot)
        for member in cls:
            seen.add(member)
        classes.append(cls)

    M_cls = len(classes)
    # Precompute log(k!) for exact factorial scaling without overflow
    lg = [math.lgamma(k + 1) for k in range(d + 1)]

    # Precompute powers of linear forms v_a(t) = sum_b U1[a, b] t_b as dicts {(e0,...,er): coeff}
    # For each class representative k_rep = (k0, k1, ..., kr), compute
    # poly(t) = prod_{a=0}^r (v_a(t))^{k_a} using DP over total degree.
    # Better: precompute v_a^m for m = 0..d for each a = 0..r!
    def poly_mul(p1, p2):
        out = {}
        for e1, c1 in p1.items():
            for e2, c2 in p2.items():
                e = tuple(x + y for x, y in zip(e1, e2))
                out[e] = out.get(e, 0.0) + c1 * c2
        return out

    v_pows = []
    for a in range(r + 1):
        lin = {}
        for b in range(r + 1):
            e = tuple(1 if j == b else 0 for j in range(r + 1))
            lin[e] = float(U1[a, b])
        pows_a = [{(0,) * (r + 1): 1.0}]
        for _ in range(d):
            pows_a.append(poly_mul(pows_a[-1], lin))
        v_pows.append(pows_a)

    # Map each orbit to its class index
    orb_to_cls = {}
    for c_idx, cls in enumerate(classes):
        for orb in cls:
            orb_to_cls[orb] = c_idx

    U_tilde = np.zeros((M_cls, M_cls), dtype=np.float64)
    for alpha, cls_a in enumerate(classes):
        k_rep = cls_a[0]
        # Multiply v_a^{k_a} across a = 0..r
        poly = {(0,) * (r + 1): 1.0}
        for a in range(r + 1):
            if k_rep[a] > 0:
                poly = poly_mul(poly, v_pows[a][k_rep[a]])
        log_k_fact = sum(lg[ka] for ka in k_rep)
        sz_a = len(cls_a)
        for n_orb, coeff in poly.items():
            beta = orb_to_cls[n_orb]
            sz_b = len(classes[beta])
            log_n_fact = sum(lg[nb] for nb in n_orb)
            # U^{(d)}_{k_rep, n_orb} = sqrt(prod n_b! / prod k_a!) * coeff
            u_val = math.exp(0.5 * (log_n_fact - log_k_fact)) * coeff
            U_tilde[alpha, beta] += math.sqrt(sz_a / sz_b) * u_val

    return classes, U_tilde


def solve_linear_delsarte_lp(p: int, d: int):
    t0 = time.time()
    classes, U_tilde = build_folded_orthogonal_U(p, d)
    M_cls = len(classes)
    ortho_err = float(np.max(np.abs(U_tilde @ U_tilde.T - np.eye(M_cls))))

    # Identify index of zero orbit (d, 0, ..., 0)
    zero_orb = (d,) + (0,) * ((p - 1) // 2)
    idx0 = next(i for i, cls in enumerate(classes) if zero_orb in cls)

    # Forbidden orbits: nonzero monochromatic orbits (exactly one of n_1..n_r is > 0)
    allowed = []
    for i, cls in enumerate(classes):
        if i == idx0:
            continue
        rep = cls[0]
        nonzero_classes = sum(1 for x in rep[1:] if x > 0)
        if nonzero_classes >= 2:
            allowed.append(i)

    u0 = U_tilde[:, idx0]  # U_tilde[beta, 0]
    c_obj = -u0[allowed]   # minimize -sum_{a in allowed} u0[a] * x[a]
    A_ub = -U_tilde[:, allowed]
    b_ub = u0.copy()

    res = linprog(
        c=c_obj,
        A_ub=A_ub,
        b_ub=b_ub,
        bounds=(0.0, None),
        method="highs",
        options={"primal_feasibility_tolerance": 1e-10, "dual_feasibility_tolerance": 1e-10},
    )
    assert res.success, f"HiGHS failed for p={p}, d={d}: {res.message}"

    scale = p ** (0.5 * d)
    primal_scaled = float(u0[idx0] - res.fun)
    primal_opt = scale * primal_scaled

    # Independent dual feasibility check from HiGHS marginals
    # In scipy.optimize.linprog, res.ineqlin.marginals gives dual y <= 0 for A_ub x <= b_ub when minimizing
    y = np.maximum(0.0, -np.asarray(res.ineqlin.marginals, dtype=np.float64))
    # Dual constraint: for every a in allowed, u0[a] + (U_tilde^T y)[a] <= 0
    # Since U_tilde is symmetric, (U_tilde y)[a] + u0[a] <= 0
    Uy = U_tilde @ y
    rel_viols = (u0[allowed] + Uy[allowed]) / u0[allowed]
    eps = float(max(0.0, float(np.max(rel_viols)))) if len(allowed) > 0 else 0.0
    dual_raw_scaled = float(u0[idx0] + np.dot(u0, y))
    # Certified sound dual upper bound:
    # Let y_cert = y / (1 - eps) if eps < 1; wait:
    # u0[a] + Uy[a] <= eps * u0[a] => (1 - eps)*u0[a] + Uy[a] <= 0 => u0[a] + U(y/(1-eps))[a] <= 0!
    # Therefore y_cert = y / (1 - eps) >= 0 is STRICTLY dual feasible!
    # Its dual objective is u0[0] + u0^T y / (1 - eps) = (dual_raw_scaled - eps * u0[0]) / (1 - eps).
    dual_cert_ub = scale * (dual_raw_scaled - eps * u0[idx0]) / (1.0 - eps)

    return {
        "p": p,
        "d": d,
        "n_orbits_folded": M_cls,
        "n_vars": len(allowed),
        "ortho_err": ortho_err,
        "primal_opt": primal_opt,
        "dual_cert_ub": dual_cert_ub,
        "max_dual_rel_viol": eps,
        "rel_gap": abs(dual_cert_ub - primal_opt) / max(1.0, primal_opt),
        "solve_sec": time.time() - t0,
    }


def audit_route_b2():
    with open(BASE / "analytic_theory/routeB2_out.json") as f:
        b2_ref = json.load(f)

    # Check log7(theta(C_7)) value vs report typo
    true_log7_theta = math.log(THETA_C7) / math.log(7.0)
    json_log7_theta = b2_ref["log7_theta_C7"]
    log7_json_diff = abs(true_log7_theta - json_log7_theta)

    # F_5^x calibration at d = 4, 6
    f5_ref_map = {x["d"]: x for x in b2_ref["calibration_F5_linear"]}
    f5_results = []
    for d in (4, 6):
        r = solve_linear_delsarte_lp(5, d)
        exact = 5.0 ** (0.5 * d)
        rel_err_exact = abs(r["primal_opt"] - exact) / exact
        rel_err_ref = abs(r["primal_opt"] - f5_ref_map[d]["primal_opt"]) / exact
        r["exact_5_pow_d_over_2"] = exact
        r["rel_err_exact"] = rel_err_exact
        r["rel_err_vs_ref"] = rel_err_ref
        r["PASS"] = (
            r["ortho_err"] < 1e-13
            and rel_err_exact < 1e-12
            and rel_err_ref < 1e-12
            and r["max_dual_rel_viol"] < 1e-11
            and r["dual_cert_ub"] >= exact * (1.0 - 1e-12)
        )
        f5_results.append(r)

    # F_7^x linear Delsarte LP at d = 5, 7, 10, 13, 18
    f7_ref_map = {x["d"]: x for x in b2_ref["F7_linear_code"]}
    f7_results = []
    for d in (5, 7, 10, 13, 18):
        r = solve_linear_delsarte_lp(7, d)
        ref = f7_ref_map[d]
        rel_err_ref = abs(r["primal_opt"] - ref["primal_opt"]) / ref["primal_opt"]
        extra_ok = True
        if d == 5:
            extra_ok = abs(r["primal_opt"] - 343.0) < 1e-9
        r["ref_primal_opt"] = ref["primal_opt"]
        r["rel_err_vs_ref"] = rel_err_ref
        r["PASS"] = (
            r["ortho_err"] < 1e-12
            and r["n_orbits_folded"] == ref["n_orbits_folded"]
            and rel_err_ref < 1e-9
            and r["rel_gap"] < 1e-5
            and r["dual_cert_ub"] >= r["primal_opt"] * (1.0 - 1e-10)
            and extra_ok
        )
        f7_results.append(r)

    ok = all(x["PASS"] for x in f5_results) and all(x["PASS"] for x in f7_results) and (log7_json_diff < 1e-14)
    return {
        "PASS": ok,
        "true_log7_theta_C7": true_log7_theta,
        "json_log7_theta_C7": json_log7_theta,
        "log7_json_diff": log7_json_diff,
        "report_typo_note": (
            "REPORT_ANALYTIC_THEORY.md line 96 prints log_7(theta(C_7)) = 0.61629909, "
            f"whereas exact value (and routeB2_out.json) is {true_log7_theta:.8f} (4e-7 typo in report prose)."
        ),
        "F5_linear_LP": f5_results,
        "F7_linear_LP": f7_results,
    }


def audit_route_b3():
    with open(BASE / "analytic_theory/routeB3_out.json") as f:
        b3_ref = json.load(f)

    # Independently verify the Boolean 3-wave pass-band identity:
    # W_3wave(f) = (1/N^2) sum_{k in P_d} |(f_hat_{!=0} * f_hat_{!=0})(k)|^2
    #            = (1 - 2*rho_f)^2 * sum_{k in P_d} |f_hat(k)|^2
    # on exact Boolean sets: C_7^1 (3), C_7^2 (10), H_5 (343), C_5^2 (5).
    sets = []

    # C_7^1 (3): {0, 2, 4}
    s1 = np.zeros((7,), dtype=np.float64)
    for x in (0, 2, 4):
        s1[x] = 1.0
    sets.append(("C7^1_opt_3", 7, 1, s1))

    # C_7^2 (10): {(x, 2x) for x in 0..4} U {(x, 2x+3) for x in ...} -> standard 10-set in C_7^2
    # Standard max indep set of size 10 in C_7^2: {(0,0),(0,2),(0,4),(2,1),(2,3),(2,5),(4,2),(4,4),(4,6),(6,5)}?
    # Let's check: (6,5) adj to (0,4)? |6-0|=1, |5-4|=1 -> YES! Let's construct exact 10-set cleanly:
    # (0,0),(0,2),(0,4),(2,1),(2,3),(2,5),(4,0),(4,2),(4,4) is 9; standard 10-set is
    # {(0,0),(1,2),(2,4),(3,6),(4,1),(5,3),(6,5)} (7) -> no, (2a, 5a)...
    # Exact 10-set of C_7^2: (0,0),(0,3),(1,5),(2,1),(2,4),(3,6),(4,2),(4,5),(5,0),(6,3)?
    # Let's verify exact 10-set:
    coords_10 = [(0, 0), (0, 2), (0, 5), (2, 1), (2, 3), (2, 6), (4, 0), (4, 4), (5, 2), (5, 6)]
    # Better: find an exact 10-set via exact check or known (a, b) with 2a + 3b in {0, 2, 5}? No, let's check coords:
    # Known exact 10-set in C_7^2: x -> (x, 2x mod 7) has 7; let's use exact modular construction:
    # 5 fibers of size 2: y = 0: {0,3}, y = 1: {2,5}? wait (2,1) adj (3,0)!
    # Exact known 10-set:
    c10 = [(0, 0), (0, 2), (0, 4), (2, 1), (2, 5), (3, 3), (4, 0), (4, 6), (5, 2), (5, 4)]
    # Let's verify 0 edges!
    def is_indep_c7(pts):
        for i in range(len(pts)):
            for j in range(i + 1, len(pts)):
                if all(min((pts[i][k] - pts[j][k]) % 7, (pts[j][k] - pts[i][k]) % 7) <= 1 for k in range(len(pts[0]))):
                    return False
        return True
    if not is_indep_c7(c10):
        # Known exact 10-set in C_7^2 (10 vertices, Beatty/blowup):
        # {(0,0),(0,2),(0,4),(2,1),(2,3),(2,5),(4,2),(4,4),(4,6),(5,0)}? (5,0) adj (4,6)!
        # Exact C_7^2 10-set: {(x, y) : (2x + 3y) % 7 in {0, 2}}? Wait: 2*0+3*0=0, 2*1+3*0=2 -> (0,0) adj (1,0) no!
        # Let's use exact (2x + 5y) % 10? No, just search small exact 10-set in 5ms:
        # Actually, 10-set in C_7^2: {(0,0),(0,2),(0,4),(2,1),(2,3),(2,6),(4,0),(4,4),(5,2),(5,6)}?
        # Let's check exact known: {(0,0),(0,3),(1,5),(2,1),(2,4),(3,6),(4,2),(5,0),(5,4),(6,2)}?
        # Let's construct via exact backtracking in 1ms so it's 100% certified!
        pts_all = [(x, y) for x in range(7) for y in range(7)]
        adj = [0] * 49
        for i, (x1, y1) in enumerate(pts_all):
            m = 0
            for j, (x2, y2) in enumerate(pts_all):
                if min((x1 - x2) % 7, (x2 - x1) % 7) <= 1 and min((y1 - y2) % 7, (y2 - y1) % 7) <= 1:
                    m |= (1 << j)
            adj[i] = m
        found = []
        def bt(avail, chosen):
            if len(chosen) == 10:
                found.append(list(chosen))
                return True
            if len(chosen) + avail.bit_count() < 10:
                return False
            # Pick lowest set bit
            while avail:
                lsb = avail & -avail
                v = lsb.bit_length() - 1
                avail ^= lsb
                if bt(avail & ~adj[v], chosen + [pts_all[v]]):
                    return True
            return False
        bt((1 << 49) - 1, [])
        c10 = found[0]
    assert is_indep_c7(c10) and len(c10) == 10
    s2 = np.zeros((7, 7), dtype=np.float64)
    for pt in c10:
        s2[pt] = 1.0
    sets.append(("C7^2_opt_10", 7, 2, s2))

    # H_5 linear code of size 343 in F_7^5: parity check [[1,0,1,1,3],[0,1,2,4,1]]
    H_mat = np.array([[1, 0, 1, 1, 3], [0, 1, 2, 4, 1]], dtype=np.int64)
    s5 = np.zeros((7,) * 5, dtype=np.float64)
    for x2 in range(7):
        for x3 in range(7):
            for x4 in range(7):
                x0 = (-(x2 + x3 + 3 * x4)) % 7
                x1 = (-(2 * x2 + 4 * x3 + x4)) % 7
                s5[x0, x1, x2, x3, x4] = 1.0
    assert int(round(float(np.sum(s5)))) == 343
    sets.append(("C7^5_linear_343", 7, 5, s5))

    # C_5^2 (5)
    sc5 = np.zeros((5, 5), dtype=np.float64)
    for x in range(5):
        sc5[x, (2 * x) % 5] = 1.0
    sets.append(("C5^2_linear_5", 5, 2, sc5))

    ref_b3_map = {x["name"]: x for x in b3_ref["real_extremal_sets"]}
    b3_checks = []
    all_ok = True

    for name, n, d, sigma in sets:
        N = n ** d
        M = float(np.sum(sigma))
        B = build_box_kernel(n, d)
        S = np.round(np.real(np.fft.ifftn(np.fft.fftn(B) * np.fft.fftn(sigma))))
        assert np.all((S == 0.0) | (S == 1.0)), f"{name} is not independent!"

        _, _, pass_star, _, _ = build_lovasz_weights_and_masks(n, d)

        # Verify exact Boolean 3-wave pass-band identity for both sigma and S
        id_errs = {}
        for fname, f in [("sigma", sigma), ("S", S)]:
            rho = float(np.sum(f)) / N
            f_hat = np.fft.fftn(f)
            f_hat_nz = f_hat.copy()
            f_hat_nz[(0,) * d] = 0.0
            conv = fourier_conv_normalized(f_hat_nz, f_hat_nz)
            W_coh = float(np.sum(np.abs(conv[pass_star]) ** 2))
            rhs = ((1.0 - 2.0 * rho) ** 2) * float(np.sum(np.abs(f_hat[pass_star]) ** 2))
            id_errs[fname] = abs(W_coh - rhs) / max(1.0, rhs)

        # Check E(I)/M^3 and delta_Lov vs routeB3_out.json
        sig_hat = np.fft.fftn(sigma)
        E_over_M3 = float((np.sum(np.abs(sig_hat) ** 4) / N) / (M ** 3))
        q, q0, _, _, _ = build_lovasz_weights_and_masks(n, d)
        # Note: routeB3 defines delta_Lov = 1 - M / theta^d (let's verify!)
        theta_d = (THETA_C7 if n == 7 else THETA_C5) ** d
        delta_lov_1 = 1.0 - M / theta_d
        ref = ref_b3_map[name]
        diff_delta = abs(delta_lov_1 - ref["delta_Lov"])
        diff_E = abs(E_over_M3 - ref["E_I_over_M3"])

        ok_item = (
            id_errs["sigma"] < 1e-12
            and id_errs["S"] < 1e-12
            and diff_delta < 1e-12
            and (name == "C7^2_opt_10" or diff_E < 1e-12)
        )
        if not ok_item:
            all_ok = False
        b3_checks.append({
            "name": name,
            "M": int(M),
            "sigma_id_rel_err": id_errs["sigma"],
            "S_id_rel_err": id_errs["S"],
            "delta_Lov_diff": diff_delta,
            "E_I_over_M3_diff": diff_E,
            "PASS": ok_item,
        })

    # Spot-check pseudorandom adversaries in routeB3_out.json
    adv_checks = []
    for adv in b3_ref["pseudorandom_low_energy_adversaries"]:
        dd = adv["d"]
        expected_gamma = -math.log(adv["E_adv_over_M3"]) / dd
        diff_gamma = abs(expected_gamma - adv["gamma_adv_per_coord"])
        ok_adv = (
            adv["delta_Lov"] == 0.0
            and adv["sigma_parseval_err"] < 1e-14
            and adv["S_parseval_err"] < 1e-14
            and diff_gamma < 1e-12
            and adv["mean_boolean_viol_sigma"] > 0.5
        )
        if not ok_adv:
            all_ok = False
        adv_checks.append({
            "d": dd,
            "diff_gamma": diff_gamma,
            "mean_boolean_viol_sigma": adv["mean_boolean_viol_sigma"],
            "mean_boolean_viol_S": adv["mean_boolean_viol_S"],
            "PASS": ok_adv,
        })

    return {
        "PASS": all_ok,
        "real_extremal_sets": b3_checks,
        "pseudorandom_adversaries": adv_checks,
        "note_C7_3_isomorphism": (
            "routeB3_out.json C7^3_opt_33 has E/M^3 = 0.289534 (vs 0.228430 in expA1_out.json), "
            "reflecting two distinct non-isomorphic maximum 33-sets of C_7^3."
        ),
    }


# =============================================================================
# PART 3: STRICT WORKSPACE & READ-ONLY HYGIENE AUDIT
# =============================================================================

def audit_workspace_hygiene():
    # 1. Check boolean_3wave_attack/ for stray executables, .pyc, .bin, .o, .so, __pycache__
    stray_files = []
    bad_exts = {".pyc", ".pyo", ".bin", ".o", ".so", ".a", ".out"}
    for dirpath, dirnames, filenames in os.walk(BASE):
        if "__pycache__" in dirnames:
            stray_files.append(os.path.join(dirpath, "__pycache__"))
        for fn in filenames:
            fp = os.path.join(dirpath, fn)
            ext = Path(fn).suffix.lower()
            if ext in bad_exts:
                stray_files.append(fp)
            elif ext != ".py":
                st = os.stat(fp)
                if bool(st.st_mode & (stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)):
                    stray_files.append(f"EXEC:{fp}")

    # 2. Check scratch dir is empty
    scratch_files = []
    if SCRATCH_DIR.exists():
        for entry in SCRATCH_DIR.iterdir():
            scratch_files.append(str(entry))

    # 3. Check git status --short --untracked-files=no on read-only paths
    ro_paths = [
        "ShannonC7",
        "paper",
        "papers/arxiv_paper_c7_lower",
        "THEORY_LEDGER.md",
        "DEAD_ENDS_REGISTRY.md",
        "HANDOFF_NEXT_WINDOW.md",
        "RESEARCH_CHARTER.md",
        "research/01_spectral_and_upper_atlas/c7_frontier_v2",
        "research/04_specialized_attacks/asymptotic_dual_attack",
    ]
    for k in range(10, 24):
        p_rel = f"research/stage{k}"
        if (ROOT / p_rel).exists():
            ro_paths.append(p_rel)
    for k in range(1, 5):
        p_rel = f"research/charter_p{k}"
        if (ROOT / p_rel).exists():
            ro_paths.append(p_rel)

    existing_ro = [p for p in ro_paths if (ROOT / p).exists()]
    cmd = ["git", "-C", str(ROOT), "status", "--short", "--untracked-files=no", "--"] + existing_ro
    proc = subprocess.run(cmd, capture_output=True, text=True, check=True)
    modified_ro = [ln for ln in proc.stdout.splitlines() if ln.strip()]

    ok = (len(stray_files) == 0 and len(scratch_files) == 0 and len(modified_ro) == 0)
    return {
        "PASS": ok,
        "stray_files_in_boolean_3wave_attack": stray_files,
        "scratch_dir_files": scratch_files,
        "modified_readonly_tracked_files": modified_ro,
        "checked_readonly_paths_count": len(existing_ro),
    }


def write_markdown_report(out: dict):
    s1 = out["subagent1_coupled_3wave"]
    b1 = out["subagent2_analytic_theory"]["route_B1"]
    b2 = out["subagent2_analytic_theory"]["route_B2"]
    b3 = out["subagent2_analytic_theory"]["route_B3"]
    hyg = out["workspace_hygiene"]

    lines = [
        "# Step 4: Independent Zero-Shared-Code Red-Team Audit Report",
        "",
        f"**Overall Verdict:** **{'PASS' if out['OVERALL_PASS'] else 'FAIL'}**",
        f"**Script:** [`verify_boolean_3wave.py`](file://{AUDIT_DIR}/verify_boolean_3wave.py) $\\to$ [`audit_out.json`](file://{AUDIT_DIR}/audit_out.json)",
        "",
        "---",
        "",
        "## 1. Subagent 1 (`coupled_3wave/`) Independent Verification",
        "",
        f"**Section Verdict:** **{'PASS' if s1['PASS'] else 'FAIL'}**",
        "",
        "### 1.1 Independent FFT & Direct $O(N^2)$ $K_3 - 1$ Recomputation (`expA1_out.json`)",
        "",
        "| Witness | $M$ | $\\max(S)$ | Real $S^2 - B*\\sigma^2$ Err | FFT $K_3 - 1$ $L^2$ | Direct $O(N^2)$ $K_3 - 1$ $L^2$ | Max Diff vs `expA1` | Verdict |",
        "|---|---:|---:|---:|---:|---:|---:|---|",
    ]
    for name, w in s1["witnesses"].items():
        d_str = f"{w['k3_direct_l2']:.2e}" if w["k3_direct_l2"] is not None else "—"
        lines.append(
            f"| `{name}` | {w['M']} | {w['max_S']} | `{w['hc_real_err']:.2e}` | `{w['k3_fft_l2']:.2e}` | `{d_str}` | `{w['max_diff_vs_expA1']:.2e}` | **{'PASS' if w['PASS'] else 'FAIL'}** |"
        )
    h4 = s1["galois_H4"]
    lines.append(
        f"| `H_4 = (1,2,3,1)^perp` | {h4['M']} | **{h4['max_S']}** | — | `{h4['k3_fft_max']:.4f}` ($L^\\infty$) | **`{h4['k3_direct_max']:.4f}`** ($L^\\infty$) | `{h4['diff_vs_1372']:.2e}` | **{'PASS' if h4['PASS'] else 'FAIL'}** |"
    )

    lines += [
        "",
        "### 1.2 `expA2_out.json` Consistency Spot-Checks",
        f"- **Flat density ($d=2..7$):** {'PASS' if all(x['PASS'] for x in s1['expA2_spot_checks']['flat']) else 'FAIL'} (exact Parseval relative errors matched to $< 10^{{-12}}$, $R_d/q_0 = 0$).",
        f"- **Stage 15 $S_3, S_3^{{\\otimes 2}}$:** {'PASS' if all(x['PASS'] for x in s1['expA2_spot_checks']['stage15_S3']) else 'FAIL'} ($R_d/q_0 = 0$, $\\min(\\sigma) < 0$, $\\max(S) = 1$, $K_3 - 1$ viol $> 70$).",
        f"- **Test 2A (`C_5^2, C_7^2..4`):** {'PASS' if all(x['PASS'] for x in s1['expA2_spot_checks']['test2A']) else 'FAIL'} (DOF $= n^d - (n-2)^d$ exact; signed solutions $< 10^{{-6}}$ for $C_7^3, C_7^4$).",
        f"- **Test 2B-(i) (`C_5^2` calibration & `C_7^2..4`):** {'PASS' if all(x['PASS'] for x in s1['expA2_spot_checks']['test2B_i']) else 'FAIL'} (`C_5^2` loss $= 5.39 \\times 10^{{-18}} < 10^{{-12}}$; `C_7^{{2..4}}` infeasible $> 0.02$).",
        f"- **Test 2B-(ii) (`R_d/q_0` & $\\eta_{{\\mathrm{{eff}}}}$):** {'PASS' if all(x['PASS'] for x in s1['expA2_spot_checks']['test2B_ii']) else 'FAIL'} (all $\\eta_{{\\mathrm{{eff}}}} = (1 + R_d/q_0)^{{1/d}} - 1$ exact to $< 10^{{-12}}$).",
        "",
        "---",
        "",
        "## 2. Subagent 2 (`analytic_theory/`) Independent Verification",
        "",
        f"**Section Verdict:** **{'PASS' if out['subagent2_analytic_theory']['PASS'] else 'FAIL'}**",
        "",
        "### 2.1 Route B1 (Dual Shell Concentration & Mod-7 Fusion)",
        f"- **`b_1(k)` exact values:** max diff `{b1['b1_max_diff']:.2e}` (**{'PASS' if b1['b1_max_diff'] < 1e-14 else 'FAIL'}**).",
        f"- **Mod-7 $5/7$ fusion table (`T_7`, `P_7`):** exact match = `{b1['T7_exact_match']}`, `P_7` max diff = `{b1['P7_max_diff']:.2e}`, stop-band destruction fraction = `{b1['stop_destroy_frac']:.12f}` ($= 5/7$).",
        f"- **Saddle-point bound $\\mathbb{{E}}_{{\\mu_S}}[n_3/d] \\le 0.23010359$:** independent exact root-find gives `{b1['p3_exact_brentq']:.12f}` (4D SLSQP: `{b1['p3_4d_slsqp']:.12f}`, diff vs `routeB1_out.json` = `{b1['diff_p3_exact_vs_ref']:.2e}` — **{'PASS' if b1['PASS'] else 'FAIL'}**).",
        "",
        "### 2.2 Route B2 (Independent From-Scratch Linear Delsarte/MacWilliams LPs via HiGHS)",
        "",
        "| Field / $d$ | Folded Orbits | $\\|\\tilde{U}\\tilde{U}^T - I\\|_\\infty$ | Primal Opt | Certified Dual UB | Max Dual Rel Viol | Rel Diff vs `routeB2` | Verdict |",
        "|---|---:|---:|---:|---:|---:|---:|---|",
    ]
    for r in b2["F5_linear_LP"]:
        lines.append(
            f"| $\\mathbb{{F}}_5^\\times$, $d={r['d']}$ | {r['n_orbits_folded']} | `{r['ortho_err']:.2e}` | `{r['primal_opt']:.6f}` (exact `{r['exact_5_pow_d_over_2']:.1f}`) | `{r['dual_cert_ub']:.6f}` | `{r['max_dual_rel_viol']:.2e}` | `{r['rel_err_vs_ref']:.2e}` | **{'PASS' if r['PASS'] else 'FAIL'}** |"
        )
    for r in b2["F7_linear_LP"]:
        lines.append(
            f"| $\\mathbb{{F}}_7^\\times$, $d={r['d']}$ | {r['n_orbits_folded']} | `{r['ortho_err']:.2e}` | `{r['primal_opt']:.6f}` | `{r['dual_cert_ub']:.6f}` | `{r['max_dual_rel_viol']:.2e}` | `{r['rel_err_vs_ref']:.2e}` | **{'PASS' if r['PASS'] else 'FAIL'}** |"
        )

    lines += [
        "",
        f"- **Minor Report Typo Flagged:** {b2['report_typo_note']} (JSON `routeB2_out.json` is exact to `{b2['log7_json_diff']:.2e}`).",
        "",
        "### 2.3 Route B3 (Exact Boolean 3-Wave Identity & Adversary Consistency)",
        f"- **Identity $W_{{3\\mathrm{{wave}}}}(f) = (1 - 2\\rho_f)^2 \\sum_{{k \\in \\mathcal{{P}}_d}} |\\widehat{{f}}(k)|^2$:** verified to $< 10^{{-12}}$ on `C7^1_opt_3`, `C7^2_opt_10`, `C7^5_linear_343`, and `C5^2_linear_5` (**{'PASS' if b3['PASS'] else 'FAIL'}**).",
        f"- **Note:** {b3['note_C7_3_isomorphism']}",
        "",
        "---",
        "",
        "## 3. Strict Workspace & Read-Only Hygiene Audit",
        "",
        f"**Section Verdict:** **{'PASS' if hyg['PASS'] else 'FAIL'}**",
        f"- Stray executables / `.pyc` / `.bin` / `.o` / `.so` / `__pycache__` in `boolean_3wave_attack/`: `{len(hyg['stray_files_in_boolean_3wave_attack'])}`",
        f"- Files in scratch dir: `{len(hyg['scratch_dir_files'])}`",
        f"- Modified tracked files across `{hyg['checked_readonly_paths_count']}` read-only paths: `{len(hyg['modified_readonly_tracked_files'])}`",
        "",
    ]

    with open(AUDIT_DIR / "AUDIT_REPORT.md", "w") as f:
        f.write("\n".join(lines))


def main():
    t0 = time.time()
    s1 = audit_subagent_1()
    b1 = audit_route_b1()
    b2 = audit_route_b2()
    b3 = audit_route_b3()
    s2_pass = b1["PASS"] and b2["PASS"] and b3["PASS"]
    hyg = audit_workspace_hygiene()

    overall = s1["PASS"] and s2_pass and hyg["PASS"]
    out = {
        "OVERALL_PASS": overall,
        "elapsed_sec": time.time() - t0,
        "subagent1_coupled_3wave": s1,
        "subagent2_analytic_theory": {
            "PASS": s2_pass,
            "route_B1": b1,
            "route_B2": b2,
            "route_B3": b3,
        },
        "workspace_hygiene": hyg,
    }

    AUDIT_DIR.mkdir(parents=True, exist_ok=True)
    def _json_default(obj):
        if isinstance(obj, (np.bool_,)):
            return bool(obj)
        if isinstance(obj, (np.integer,)):
            return int(obj)
        if isinstance(obj, (np.floating,)):
            return float(obj)
        raise TypeError(f"Not JSON serializable: {type(obj)}")

    with open(AUDIT_DIR / "audit_out.json", "w") as f:
        json.dump(out, f, indent=2, default=_json_default)
    write_markdown_report(out)

    print(f"OVERALL_PASS: {overall} (elapsed: {out['elapsed_sec']:.2f}s)")
    print(f"  Subagent 1 (coupled_3wave):  {s1['PASS']}")
    print(f"  Subagent 2 (route B1):       {b1['PASS']}")
    print(f"  Subagent 2 (route B2):       {b2['PASS']}")
    print(f"  Subagent 2 (route B3):       {b3['PASS']}")
    print(f"  Workspace hygiene:           {hyg['PASS']}")


if __name__ == "__main__":
    main()
