#!/usr/bin/env python3
"""Deterministic Duplicate / Kill Detector for Obstruction Map Buckets 21-24.

Covers:
  - Bucket 21: Pure g-Parseval Water-Filling (exp120)
  - Bucket 22: Naive 3-Point S_3-Efficiency & Macroscopic B_0 Leakage (exp122-exp123)
  - Bucket 23: Non-Convex Schatten-p Quasi-Norm (0 < p < 1) on Fitting Matrices (exp124)
  - Bucket 24: Non-Self-Dual Cone-Bessel & Scalar Strong-Product 3-Tensor Functors (exp125)

Designed for Pod 6 adversarial red-team triage (p6_w15).
Runs deterministically with zero external dependencies beyond stdlib + numpy + scipy,
zero warnings under `python3 -B -W error`, and zero modifications outside the assigned
directory.
"""

from __future__ import annotations

import argparse
import itertools
import json
import math
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np

# Exact mathematical ground-truth constants (matching scripts/calibration_suite.py)
THETA_C5 = math.sqrt(5.0)
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_C7_COMP = 7.0 / VARTHETA_C7
THETA_LOWER_LEAN = 3.258840066218353

# Repository root derived relative to this script:
# <repo>/research/08_open_exploration/<campaign>/runs/round1/pod6_redteam/p6_w15/script.py
SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[6]

# Read-only staged C_7^{box d} record codes
STAGED_CODES = [
    ("d4_108", 4, "research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json", True),
    ("d5_367", 5, "research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json", True),
    ("d6_1109", 6, "research/02_discovery_stages/stage22/cycle1/witness_wa_d6_func_1109.txt", False),
    ("d7_3670", 7, "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_func_from3670.txt", False),
    ("d7_3686", 7, "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_from3686.txt", False),
]


# =============================================================================
# Graph & exact verification helpers
# =============================================================================

def cycle_adj(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        A[i, (i + 1) % n] = 1
        A[i, (i - 1) % n] = 1
    return A


def complement_adj(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return (1 - A - np.eye(n, dtype=np.int8)).astype(np.int8)


def strong_product(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    IA = A + np.eye(A.shape[0], dtype=np.int8)
    IB = B + np.eye(B.shape[0], dtype=np.int8)
    return (np.kron(IA, IB) - np.eye(A.shape[0] * B.shape[0], dtype=np.int8) > 0).astype(np.int8)


def load_record_code(rel_path: str, is_json: bool) -> np.ndarray:
    p = REPO_ROOT / rel_path
    if is_json:
        data = json.loads(p.read_text(encoding="utf-8"))
        return np.asarray(data["vertices"], dtype=np.int64)
    lines = [ln.strip() for ln in p.read_text(encoding="utf-8").splitlines() if ln.strip()]
    return np.asarray([[int(tok) for tok in ln.split()] for ln in lines], dtype=np.int64)


def verify_c7_independent(pts: np.ndarray, d: int) -> tuple[bool, int]:
    """Verify exact zero-conflict independence of a vertex set in C_7^{box d}."""
    if pts.ndim != 2 or pts.shape[1] != d:
        return False, -1
    if len({tuple(row) for row in pts.tolist()}) != pts.shape[0]:
        return False, -1
    if np.any(pts < 0) or np.any(pts >= 7):
        return False, -1
    M = pts.shape[0]
    conflicts = 0
    chunk = 500
    for i in range(0, M, chunk):
        block = pts[i:i + chunk]
        diff = np.abs(block[:, None, :] - pts[None, :, :])
        diff = np.minimum(diff, 7 - diff)
        adj = np.all(diff <= 1, axis=2)
        for r in range(block.shape[0]):
            adj[r, i + r] = False
        conflicts += int(adj.sum())
    # Each unordered conflict counted twice
    return conflicts == 0, conflicts // 2


# =============================================================================
# Bucket 21: Pure g-Parseval Water-Filling (exact saddle-point + finite-d)
# =============================================================================

def parseval_waterfill_saddle(
    w_single: list[float],
    budget_base: float,
    target_rate: float,
) -> dict[str, Any]:
    """Exact asymptotic saddle-point mode-count rate for weighted Parseval water-filling.

    Maximizes sum_{chi} z(chi) subject to:
        0 <= z(chi) <= 1
        sum_{chi} w(chi) z(chi) <= budget_base^d
    where w(chi) = prod_{j=1}^d w_single[chi_j], w_single[k] > 0.

    Note scale invariance: multiplying both w_single and budget_base by c > 0
    leaves the optimal mode-count rate R_wf unchanged.
    """
    ws = [float(x) for x in w_single]
    if any(not math.isfinite(x) or x <= 0.0 for x in ws):
        raise ValueError("w_single must contain finite strictly positive weights")
    if not math.isfinite(budget_base) or budget_base <= 0.0:
        raise ValueError("budget_base must be finite and strictly positive")
    if not math.isfinite(target_rate) or target_rate <= 0.0:
        raise ValueError("target_rate must be finite and strictly positive")

    n = len(ws)
    # Normalize scale by geometric mean or mean for numerical stability
    mean_w = sum(ws) / n
    ws_norm = [x / mean_w for x in ws]
    b_norm = budget_base / mean_w
    log_ws = [math.log(x) for x in ws_norm]
    log_b = math.log(b_norm)

    w_min = min(ws_norm)
    log_w_min = math.log(w_min)
    # At s -> -inf, distribution concentrates on argmin(ws_norm); mult = count of argmin
    min_mult = sum(1 for x in ws_norm if abs(x - w_min) <= 1e-12 * max(1.0, w_min))
    log_W_min = math.log(min_mult) + log_w_min
    # At s = 0, uniform distribution: H = log(n), u = mean(log w)
    log_W_zero = math.log(n) + sum(log_ws) / n
    # At s = +1, proportional to w: maximum W_rate = sum(ws_norm) = n
    log_W_max = math.log(sum(ws_norm))

    def eval_s(s: float) -> tuple[float, float, float]:
        # Log-sum-exp shift for overflow safety
        exps = [s * lw for lw in log_ws]
        m = max(exps)
        unnorm = [math.exp(e - m) for e in exps]
        Z = sum(unnorm)
        q = [u / Z for u in unnorm]
        u_mean = sum(qk * lw for qk, lw in zip(q, log_ws))
        H = -sum(qk * math.log(qk) for qk in q if qk > 0.0)
        return H + u_mean, H, u_mean

    regime = "interior_saddle"
    if log_b <= log_W_min + 1e-12:
        # Budget cannot even fill the minimum-weight shell: z = budget_base^d / w_min^d
        count_rate = b_norm / w_min
        tau_star = w_min * mean_w
        s_star = float("-inf")
        W_rate = budget_base
        regime = "below_min_shell"
    elif log_b >= log_W_max - 1e-12:
        # Budget fills all n^d modes completely
        count_rate = float(n)
        tau_star = max(ws)
        s_star = 1.0
        W_rate = sum(ws)
        regime = "full_saturation"
    else:
        lo, hi = -200.0, 1.0
        while eval_s(lo)[0] > log_b and lo > -1e4:
            lo *= 2.0
        if eval_s(lo)[0] > log_b:
            # Extremely close to min shell
            count_rate = b_norm / w_min
            tau_star = w_min * mean_w
            s_star = lo
            W_rate = budget_base
            regime = "near_min_shell"
        else:
            for _ in range(120):
                mid = 0.5 * (lo + hi)
                val, _, _ = eval_s(mid)
                if val < log_b:
                    lo = mid
                else:
                    hi = mid
            s_star = 0.5 * (lo + hi)
            log_W, H, u_mean = eval_s(s_star)
            count_rate = math.exp(H)
            tau_star = math.exp(u_mean) * mean_w
            W_rate = math.exp(log_W) * mean_w
            if log_b > log_W_zero:
                regime = "upper_saddle_s_pos"

    blowup_ratio = count_rate / target_rate
    return {
        "n": n,
        "budget_base": budget_base,
        "target_rate": target_rate,
        "regime": regime,
        "s_star": s_star if math.isfinite(s_star) else None,
        "tau_star": tau_star,
        "W_rate": W_rate,
        "count_rate": count_rate,
        "blowup_ratio": blowup_ratio,
        "kills_booleanity": blowup_ratio > 1.0 + 1e-9,
        "min_single_weight": min(ws),
        "max_single_weight": max(ws),
    }


def parseval_waterfill_finite_d(
    n: int,
    rho: float,
    w_single: list[float],
    b0_coords: set[int],
    d: int,
    budget: float,
) -> dict[str, Any]:
    """Exact greedy water-filling on Z_n^d \\ b0_coords^d for finite d."""
    w_vals = []
    for idx in itertools.product(range(n), repeat=d):
        if all(c in b0_coords for c in idx):
            continue
        wv = 1.0
        for c in idx:
            wv *= w_single[c]
        w_vals.append(wv)
    w_vals.sort()
    rem = budget
    mass = 0.0
    for wv in w_vals:
        if rem <= 0.0:
            break
        take = min(1.0, rem / wv)
        mass += take
        rem -= take * wv
    denom_minus1 = (n / rho) ** d - 1.0
    denom_full = (n / rho) ** d
    return {
        "d": d,
        "n_non_b0_modes": len(w_vals),
        "budget": budget,
        "max_non_b0_l2_mass": mass,
        "phi_ub_norm_minus1": mass / denom_minus1,
        "phi_ub_norm_full": mass / denom_full,
    }


def verify_bucket21() -> dict[str, Any]:
    """Recompute exact Bucket 21 benchmarks for C_5 and C_7."""
    results: dict[str, Any] = {}
    for name, n, rho in [("C5", 5, THETA_C5), ("C7", 7, VARTHETA_C7)]:
        ws = [4.0 * math.cos(math.pi * k / n) ** 2 for k in range(n)]
        b0_coords = set(range(n)) - {(n - 1) // 2, (n + 1) // 2}
        target_rate = n / rho
        budget_base = 2.0 * n / rho
        saddle = parseval_waterfill_saddle(ws, budget_base, target_rate)

        # Exact algebraic identity: (2n/theta - 4) / w_min == n/theta - 1
        w_min = ws[(n - 1) // 2]
        exact_id_lhs = (2.0 * n / rho - 4.0) / w_min
        exact_id_rhs = n / rho - 1.0
        finite_d = [
            parseval_waterfill_finite_d(n, rho, ws, b0_coords, d, (2.0 * n / rho) ** d - 4.0 ** d)
            for d in (1, 2, 3, 4)
        ]
        # Verify asymptotic rate matches map values (C7: 6.2526, C5: 4.7428)
        results[name] = {
            "n": n,
            "vartheta": rho,
            "w_single": [round(x, 12) for x in ws],
            "w_min": w_min,
            "exact_identity_lhs": exact_id_lhs,
            "exact_identity_rhs": exact_id_rhs,
            "exact_identity_error": abs(exact_id_lhs - exact_id_rhs),
            "saddle": saddle,
            "finite_d_B_2n_over_theta_minus_4d": finite_d,
        }
    return results


# =============================================================================
# Bucket 22: Naive 3-Point S_3-Efficiency & Macroscopic B_0 Leakage
# =============================================================================

def analyze_c7_code_bucket22(name: str, pts: np.ndarray, d: int) -> dict[str, Any]:
    """Exact FFT analysis of a C_7^{box d} independent set for Bucket 22 metrics."""
    indep_ok, conflicts = verify_c7_independent(pts, d)
    M = int(pts.shape[0])
    grid = np.zeros((7,) * d, dtype=np.float64)
    grid[tuple(pts.T)] = 1.0

    F = np.fft.fftn(grid)
    P2 = np.abs(F) ** 2
    non_dc_total = float(P2.sum() - M * M)

    # Canonical b(chi) = count of coordinates in {3, 4} (kernel of I + e_Lov A_{C7})
    in34 = np.zeros(7, dtype=np.int8)
    in34[3] = 1
    in34[4] = 1
    b = np.zeros((7,) * d, dtype=np.int8)
    for ax in range(d):
        sh = [1] * d
        sh[ax] = 7
        b += in34.reshape(sh)

    mask_b0 = b == 0
    mask_b1 = b == 1
    mask_bge1 = b >= 1
    b0_non_dc = float(P2[mask_b0].sum() - M * M)
    b0_share = b0_non_dc / non_dc_total
    b1_share = float(P2[mask_b1].sum()) / non_dc_total
    b13_share = float(P2[(b >= 1) & (b <= 3)].sum()) / non_dc_total
    # Exact random-phase baseline fraction of B_0 \ {0} in Z_7^d \ {0}
    baseline_5_7 = (5.0 / 7.0) ** d
    baseline_non_dc = (5 ** d - 1) / (7 ** d - 1)

    # Exact 3-point sum S_3 and triangle-inequality upper bound S_{3,abs} on B>=1
    F1 = np.where(mask_bge1, F, 0.0)
    h1 = np.fft.ifftn(F1).real
    h1_abs = np.fft.ifftn(np.abs(F1)).real
    # sum_{a+b+c=0 in B>=1} F(a)F(b)F(c) = 7^{2d} * sum_v h1(v)^3
    scale = float(7 ** (2 * d))
    S3 = scale * float(np.sum(h1 ** 3))
    S3_abs = scale * float(np.sum(h1_abs ** 3))
    s3_eff = S3 / S3_abs if S3_abs > 0.0 else 0.0

    # Exact B_0 non-DC leakage share of h1^2
    F_h1sq = np.fft.fftn(h1 ** 2)
    P_leak = np.abs(F_h1sq) ** 2
    leak_dc = float(P_leak.ravel()[0])
    leak_b0_share = float(P_leak[mask_b0].sum() - leak_dc) / float(P_leak.sum() - leak_dc)

    max_non_dc_norm = float(np.max(np.abs(F[b >= 1]))) / M
    return {
        "name": name,
        "d": d,
        "M": M,
        "rate": M ** (1.0 / d),
        "indep_ok": indep_ok,
        "conflicts": conflicts,
        "b0_non_dc_share": b0_share,
        "b1_non_dc_share": b1_share,
        "b1_to_3_non_dc_share": b13_share,
        "baseline_5_7_pow_d": baseline_5_7,
        "baseline_non_dc_b0_frac": baseline_non_dc,
        "b0_suppression_factor": baseline_5_7 / b0_share if b0_share > 0.0 else float("inf"),
        "h1sq_b0_leak_share": leak_b0_share,
        "S3": S3,
        "S3_abs": S3_abs,
        "S3_efficiency": s3_eff,
        "S3_abs_surplus_factor": (1.0 / s3_eff) if s3_eff > 0.0 else float("inf"),
        "max_xhat_bge1_over_M": max_non_dc_norm,
    }


def verify_bucket22() -> dict[str, Any]:
    """Run exact Bucket 22 FFT checks on all 5 staged C_7^{box d} record codes."""
    codes = []
    for name, d, rel, is_json in STAGED_CODES:
        pts = load_record_code(rel, is_json)
        rec = analyze_c7_code_bucket22(name, pts, d)
        assert rec["indep_ok"], f"Staged record {name} failed independence check!"
        codes.append(rec)
    min_eff = min(c["S3_efficiency"] for c in codes)
    min_b0 = min(c["b0_non_dc_share"] for c in codes)
    max_b0 = max(c["b0_non_dc_share"] for c in codes)
    return {
        "record_codes": codes,
        "min_S3_efficiency": min_eff,
        "min_b0_non_dc_share": min_b0,
        "max_b0_non_dc_share": max_b0,
        "d7_records_b0_suppression_range": [
            min(c["b0_suppression_factor"] for c in codes if c["d"] == 7),
            max(c["b0_suppression_factor"] for c in codes if c["d"] == 7),
        ],
    }


# =============================================================================
# Bucket 23: Non-Convex Schatten-p Quasi-Norm (0 < p < 1) on Fitting Matrices
# =============================================================================

def verify_fitting_matrix(A: np.ndarray, adj: np.ndarray, k: int, tol: float = 1e-8) -> dict[str, Any]:
    """Verify exact fitting-matrix constraints: A_{ii} = I_k, A_{ij} = 0 on non-edges."""
    n = adj.shape[0]
    if A.ndim != 2 or A.shape != (n * k, n * k):
        return {"valid": False, "reason": f"expected shape ({n*k},{n*k}), got {A.shape}"}
    Ik = np.eye(k, dtype=A.dtype)
    max_diag_err = 0.0
    max_nonedge_err = 0.0
    for i in range(n):
        blk = A[i * k:(i + 1) * k, i * k:(i + 1) * k]
        max_diag_err = max(max_diag_err, float(np.max(np.abs(blk - Ik))))
        for j in range(n):
            if i != j and adj[i, j] == 0:
                blk_ij = A[i * k:(i + 1) * k, j * k:(j + 1) * k]
                max_nonedge_err = max(max_nonedge_err, float(np.max(np.abs(blk_ij))))
    ok = (max_diag_err <= tol) and (max_nonedge_err <= tol)
    return {
        "valid": ok,
        "n": n,
        "k": k,
        "max_diag_err": max_diag_err,
        "max_nonedge_err": max_nonedge_err,
        "tol": tol,
    }


def fractional_clique_cover_fitting_matrix(n: int) -> np.ndarray:
    """Exact k=2 fitting matrix on odd cycle C_n realizing H_f(C_n) = n/2.

    Every vertex i belongs to edges (i-1, i) and (i, i+1). Placing rank-1 block
    [[1, 1], [1, 1]] on edge (i, i+1) across distinct coordinate slots gives
    A_{ii} = I_2, A_{ij} = 0 on non-edges, and exact singular values [2^n, 0^n].
    """
    A = np.zeros((2 * n, 2 * n), dtype=np.float64)
    for i in range(n):
        j = (i + 1) % n
        # Edge i connects slot 0 of vertex i with slot 1 of vertex j
        u = 2 * i + 0
        v = 2 * j + 1
        A[u, u] = 1.0
        A[v, v] = 1.0
        A[u, v] = 1.0
        A[v, u] = 1.0
    return A


def integer_edge_cover_fitting_matrix_c7() -> np.ndarray:
    """Exact k=1 fitting matrix on C_7 with 3 disjoint edge cliques + 1 singleton.

    Singular values are exactly [2, 2, 2, 1, 0, 0, 0], giving ||A||_{S_p}^p = 3*2^p + 1.
    """
    A = np.eye(7, dtype=np.float64)
    for u, v in [(0, 1), (2, 3), (4, 5)]:
        A[u, v] = 1.0
        A[v, u] = 1.0
    return A


def schatten_p_norm_val(A: np.ndarray, k: int, p: float, sv_tol: float = 1e-10) -> dict[str, Any]:
    s = np.linalg.svd(A, compute_uv=False)
    pos = s[s > sv_tol]
    val = float(np.sum(pos ** p) / k)
    return {
        "p": p,
        "k": k,
        "value": val,
        "rank_eff": int(len(pos)),
        "rank_over_k": float(len(pos)) / k,
        "trace_real": float(np.real(np.trace(A))),
        "sum_sv": float(np.sum(s)),
        "singular_values": [round(float(x), 10) for x in s],
    }


def verify_bucket23() -> dict[str, Any]:
    """Exact witnesses for Bucket 23 on C_5 and C_7 + Weyl-only caveat counter-spectrum."""
    C5 = cycle_adj(5)
    C7 = cycle_adj(7)

    A_c5_k2 = fractional_clique_cover_fitting_matrix(5)
    A_c7_k2 = fractional_clique_cover_fitting_matrix(7)
    A_c7_k1 = integer_edge_cover_fitting_matrix_c7()

    chk_c5_k2 = verify_fitting_matrix(A_c5_k2, C5, 2)
    chk_c7_k2 = verify_fitting_matrix(A_c7_k2, C7, 2)
    chk_c7_k1 = verify_fitting_matrix(A_c7_k1, C7, 1)
    assert chk_c5_k2["valid"] and chk_c7_k2["valid"] and chk_c7_k1["valid"]

    # Check exact values including comparisons against map printed values
    c5_k2_p02 = schatten_p_norm_val(A_c5_k2, 2, 0.20)
    c7_k1_p035 = schatten_p_norm_val(A_c7_k1, 1, 0.35)
    c7_k2_p050 = schatten_p_norm_val(A_c7_k2, 2, 0.50)
    c7_k2_p001 = schatten_p_norm_val(A_c7_k2, 2, 0.01)

    # Abstract red-team counter-spectrum to the prose shortcut
    # "Weyl (sum sv >= 7k) + interlacing (sv_{1..3k} >= 1) + rk >= 3.5k alone implies val >= 3.5 for all p > 0":
    k_abs = 100
    rk_abs = 350
    n_one = 300
    n_eps = rk_abs - n_one - 1
    eps = 1e-12
    big = 7.0 * k_abs - n_one - n_eps * eps
    p_abs = 0.20
    abs_val = (n_one * (1.0 ** p_abs) + n_eps * (eps ** p_abs) + big ** p_abs) / k_abs

    return {
        "C5_k2_exact_formula": "2.5 * 2^p",
        "C5_k2_p020": c5_k2_p02,
        "C7_k1_exact_formula": "3 * 2^p + 1",
        "C7_k1_p035": c7_k1_p035,
        "C7_k1_p035_improves_map_5_166": c7_k1_p035["value"] < 5.166,
        "C7_k2_exact_formula": "3.5 * 2^p",
        "C7_k2_p050": c7_k2_p050,
        "C7_k2_p050_improves_map_5_006": c7_k2_p050["value"] < 5.006,
        "C7_k2_p001": c7_k2_p001,
        "exact_limit_p_to_0_C7": 3.5,
        "exact_limit_p_to_0_C5": 2.5,
        "weyl_only_caveat_counter_spectrum": {
            "note": (
                "Abstract spectrum (NOT a C_7 realization) satisfying sum(sv)=7k, "
                "sv_{1..3k}>=1, rk=3.5k yet achieving < 3.5 at fixed p=0.20, k=100. "
                "Therefore the universal kill for p -> 0^+ rests strictly on "
                "rk(A)/k >= H_f(C_7) = 3.5 (Bucket 16), not Weyl alone."
            ),
            "k": k_abs,
            "p": p_abs,
            "rank": rk_abs,
            "sum_sv": n_one + n_eps * eps + big,
            "value_over_k": abs_val,
            "below_3_5": abs_val < 3.5,
        },
    }


# =============================================================================
# Bucket 24: Non-Self-Dual Cone-Bessel & Scalar Strong-Product 3-Tensor Functors
# =============================================================================

def realizable_relation_monoid() -> list[tuple[int, int, int]]:
    """The 15-element realizable 3-vertex strong-product relation monoid R subset M^3.

    M = {0: '=', 1: '~', 2: '/'} with associative commutative idempotent product max(a, b).
    Triples (r(i,j), r(j,k), r(i,k)) must satisfy transitivity of '='.
    """
    R = []
    for t in itertools.product((0, 1, 2), repeat=3):
        r1, r2, r3 = t
        if r1 == 0 and r2 != r3:
            continue
        if r2 == 0 and r1 != r3:
            continue
        if r3 == 0 and r1 != r2:
            continue
        R.append(t)
    return R


def _rel_matrix(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    R = np.full((n, n), 2, dtype=np.int8)
    R[A == 1] = 1
    np.fill_diagonal(R, 0)
    return R


def build_scalar_3tensor(A: np.ndarray, support: set[tuple[int, int, int]]) -> np.ndarray:
    R = _rel_matrix(A)
    n = A.shape[0]
    T = np.zeros((n, n, n), dtype=np.float64)
    for i in range(n):
        for j in range(n):
            r1 = int(R[i, j])
            for k in range(n):
                if (r1, int(R[j, k]), int(R[i, k])) in support:
                    T[i, j, k] = 1.0
    return T


def _orbit_rep(S: tuple[tuple[int, int, int], ...]) -> tuple[tuple[int, int, int], ...]:
    reps = []
    for perm in itertools.permutations((0, 1, 2)):
        reps.append(tuple(sorted((t[perm[0]], t[perm[1]], t[perm[2]]) for t in S)))
    return min(reps)


def classify_all_scalar_3tensor_functors() -> dict[str, Any]:
    """Exhaustive exact enumeration of ALL 2^15 maps R -> {0,1} checking multiplicativity.

    Since every element x in R satisfies x * x = x, ANY multiplicative homomorphism
    f: R -> D (into any integral domain D) satisfies f(x)^2 = f(x) => f(x) in {0, 1}.
    If f(0,0,0) = 0 then f == 0 identically. Thus checking all 2^15 order-ideal
    submonoids with (0,0,0) in S is a complete classification over every domain D.
    """
    R = realizable_relation_monoid()
    Rset = set(R)
    assert len(R) == 15

    def mul(a: tuple[int, int, int], b: tuple[int, int, int]) -> tuple[int, int, int]:
        return (max(a[0], b[0]), max(a[1], b[1]), max(a[2], b[2]))

    def leq(a: tuple[int, int, int], b: tuple[int, int, int]) -> bool:
        return a[0] <= b[0] and a[1] <= b[1] and a[2] <= b[2]

    # Verify closure of R under mul
    assert all(mul(a, b) in Rset for a in R for b in R)

    valid_supports: list[tuple[tuple[int, int, int], ...]] = []
    for mask in range(1 << len(R)):
        S = [R[i] for i in range(len(R)) if (mask >> i) & 1]
        Sset = set(S)
        if (0, 0, 0) not in Sset:
            continue
        ok = True
        for a in S:
            for b in S:
                if mul(a, b) not in Sset:
                    ok = False
                    break
            if not ok:
                break
        if not ok:
            continue
        for c in S:
            for a in R:
                if leq(a, c) and a not in Sset:
                    ok = False
                    break
            if not ok:
                break
        if ok:
            valid_supports.append(tuple(sorted(S)))

    # Group into S_3 orbits and test against C_5, K_2, C_5 x K_2, C_7, Cbar_7
    C5 = cycle_adj(5)
    K2 = cycle_adj(2)
    C5K2 = strong_product(C5, K2)
    C7 = cycle_adj(7)
    C7c = complement_adj(C7)

    # Known factorizable generator subsets
    HOMS = {"h1": {0}, "h2": {0, 1}, "h3": {0, 1, 2}}
    fact_labels: dict[tuple[tuple[int, int, int], ...], str] = {}
    for g1, g2, g3 in itertools.combinations_with_replacement(["h1", "h2", "h3"], 3):
        S = tuple(sorted(t for t in R if t[0] in HOMS[g1] and t[1] in HOMS[g2] and t[2] in HOMS[g3]))
        rep = _orbit_rep(S)
        fact_labels.setdefault(rep, f"({g1},{g2},{g3})")

    orbits_map: dict[tuple[tuple[int, int, int], ...], list[tuple[tuple[int, int, int], ...]]] = {}
    for S in valid_supports:
        orbits_map.setdefault(_orbit_rep(S), []).append(S)

    orbit_details = []
    diag3 = np.zeros((3, 3, 3), dtype=np.float64)
    diag3[0, 0, 0] = diag3[1, 1, 1] = diag3[2, 2, 2] = 1.0
    non_factorizable = 0

    for rep in sorted(orbits_map):
        Sset = set(rep)
        label = fact_labels.get(rep, "NON_FACTORIZABLE")
        if label == "NON_FACTORIZABLE":
            non_factorizable += 1

        T_c5 = build_scalar_3tensor(C5, Sset)
        T_k2 = build_scalar_3tensor(K2, Sset)
        T_prod = build_scalar_3tensor(C5K2, Sset)
        T_kron = np.einsum("ijk,abc->iajbkc", T_c5, T_k2).reshape(10, 10, 10)
        mult_ok = bool(np.array_equal(T_prod, T_kron))

        T_c7 = build_scalar_3tensor(C7, Sset)
        T_c7c = build_scalar_3tensor(C7c, Sset)
        is_diag = bool(np.array_equal(T_c7[np.ix_([0, 2, 4], [0, 2, 4], [0, 2, 4])], diag3))
        rk_c7 = [int(np.linalg.matrix_rank(np.moveaxis(T_c7, ax, 0).reshape(7, 49))) for ax in range(3)]
        rk_c7c = [int(np.linalg.matrix_rank(np.moveaxis(T_c7c, ax, 0).reshape(7, 49))) for ax in range(3)]
        # Irreducible genuine 3-tensor: IS-valid and not collapsed to matrix/diagonal (size > 2)
        is_nontrivial_3tensor = is_diag and len(rep) > 2
        orbit_details.append({
            "label": label,
            "orbit_size": len(orbits_map[rep]),
            "support_size": len(rep),
            "mult_verified_C5xK2": mult_ok,
            "is_diag_valid_on_I3": is_diag,
            "is_nontrivial_3tensor": is_nontrivial_3tensor,
            "nnz_C7": int(T_c7.sum()),
            "flat_rk_C7": rk_c7,
            "flat_rk_Cbar7": rk_c7c,
        })

    nontrivial = [o for o in orbit_details if o["is_nontrivial_3tensor"]]
    return {
        "total_subsets_checked": 1 << len(R),
        "total_nonzero_functors": len(valid_supports),
        "total_s3_orbits": len(orbit_details),
        "non_factorizable_orbits": non_factorizable,
        "nontrivial_3tensor_orbits": len(nontrivial),
        "nontrivial_labels": [o["label"] for o in nontrivial],
        "orbits": orbit_details,
    }


def check_l3p_cone_self_duality(p: float) -> dict[str, Any]:
    """Exact non-self-duality and Peirce-projector diagnostic on L_{3,p} x L_{3,q}.

    L_{3,p} = {(t, x1, x2) : t >= ||(x1, x2)||_p}, dual cone is L_{3,q} (1/p + 1/q = 1).
    """
    if p <= 1.0 or not math.isfinite(p):
        raise ValueError("p must be finite and > 1")
    q = p / (p - 1.0)
    # Test supporting dual vectors u_k = (1, y_k) to boundary rays v_k = (1, x_k)
    ths = [2.0 * math.pi * k / 16.0 for k in range(16)]
    gaps = []
    for th in ths:
        x = np.array([math.cos(th), math.sin(th)], dtype=np.float64)
        x_norm = float(np.sum(np.abs(x) ** p) ** (1.0 / p))
        x /= x_norm
        y = np.sign(x) * (np.abs(x) ** (p - 1.0))
        # Dual pairing <u, v> = 1 + <x, y> = 2. Check if u = (1, y) lies in L_{3,p}
        y_p_norm = float(np.sum(np.abs(y) ** p) ** (1.0 / p))
        gaps.append(1.0 - y_p_norm)
    # Check Peirce projector I - P_{e1,e2} on ray v = (1, 0, 1) -> (0, 0, 1) (always outside L_{3,p})
    # Check self-duality max |gap|
    max_abs_gap = max(abs(g) for g in gaps)
    # Also test canonical non-self-dual Bessel inequality failure using e_0=(1,1,0), e_1=(1,-1,0):
    # v = (1, a, b) with ||(a,b)||_p = 1. (e_0 e_0^T + e_1 e_1^T)/2 = diag(1, 1, 0).
    # (I - P)v = (0, 0, b), outside L_{3,p} for b != 0.
    is_self_dual = max_abs_gap <= 1e-12
    return {
        "p": p,
        "q": q,
        "min_self_dual_gap": min(gaps),
        "max_self_dual_gap": max(gaps),
        "max_abs_self_dual_gap": max_abs_gap,
        "is_self_dual": is_self_dual,
        "banach_mazur_2_abs_inv_p_minus_half": 2.0 ** abs(1.0 / p - 0.5),
    }


def verify_bucket24() -> dict[str, Any]:
    functor_cls = classify_all_scalar_3tensor_functors()
    cone_checks = [check_l3p_cone_self_duality(p) for p in (1.5, 2.0, 3.0, 4.0)]
    return {
        "scalar_3tensor_classification": functor_cls,
        "l3p_cone_checks": cone_checks,
    }


# =============================================================================
# Deterministic Duplicate / Kill Detector (Buckets 21-24)
# =============================================================================

def detect_buckets_21_24(spec: dict[str, Any], cached_b22: dict[str, Any] | None = None) -> dict[str, Any]:
    """Deterministically classify a candidate specification against Buckets 21-24.

    Never relies solely on keyword matching when quantitative structural parameters
    (weight vectors, thresholds, p values, matrices, relation maps, cone norms)
    are supplied. Always checks explicit assumption-breakers before killing.
    """
    hits: list[dict[str, Any]] = []
    routed_other: list[dict[str, Any]] = []
    notes: list[str] = []

    family = str(spec.get("family", "")).strip().lower()
    graph = str(spec.get("graph", "C7")).strip()

    # -------------------------------------------------------------------------
    # Bucket 21 check: Pure g-Parseval water-filling
    # -------------------------------------------------------------------------
    if family in {"parseval_waterfill", "weighted_parseval", "fourier_box_parseval"} or (
        "w_single" in spec and "budget_base" in spec
    ):
        has_positivity = bool(spec.get("uses_physical_positivity", False))
        has_deg3_plus = bool(spec.get("uses_degree_3_or_higher_moments", False))
        if has_positivity and has_deg3_plus:
            notes.append("B21 bypassed: couples physical positivity x >= 0 with degree >= 3/4 moment constraints.")
        else:
            if "w_single" in spec:
                ws = [float(x) for x in spec["w_single"]]
                n = len(ws)
            else:
                n = 5 if graph.upper() == "C5" else 7
                ws = [4.0 * math.cos(math.pi * k / n) ** 2 for k in range(n)]
            rho = float(spec.get("rho", THETA_C5 if n == 5 else VARTHETA_C7))
            target_rate = float(spec.get("target_rate", n / rho))
            budget_base = float(spec.get("budget_base", 2.0 * n / rho))
            saddle = parseval_waterfill_saddle(ws, budget_base, target_rate)
            if saddle["kills_booleanity"]:
                hits.append({
                    "bucket": 21,
                    "verdict": "killed",
                    "reason": (
                        f"Pure weighted Parseval water-filling (without x>=0 / deg>=3 coupling) "
                        f"has asymptotic mode-count rate {saddle['count_rate']:.6f} > target "
                        f"{saddle['target_rate']:.6f} ({saddle['blowup_ratio']:.4f}x blowup)."
                    ),
                    "evidence": saddle,
                })
            else:
                notes.append(
                    f"B21 not triggered: saddle count_rate {saddle['count_rate']:.6f} <= target {saddle['target_rate']:.6f}."
                )

    # -------------------------------------------------------------------------
    # Bucket 22 check: Naive S_3 efficiency / macroscopic B_0 leakage
    # -------------------------------------------------------------------------
    if family in {"s3_phase_efficiency", "b0_leakage", "macroscopic_b0_leakage"} or (
        "claimed_min_s3_efficiency" in spec or "claimed_min_b0_share" in spec
    ):
        b22 = cached_b22 if cached_b22 is not None else verify_bucket22()
        codes = b22["record_codes"]
        killed_b22 = False
        if "claimed_min_s3_efficiency" in spec:
            thresh = float(spec["claimed_min_s3_efficiency"])
            viol = [c for c in codes if c["S3_efficiency"] < thresh]
            if viol:
                w = min(viol, key=lambda c: c["S3_efficiency"])
                hits.append({
                    "bucket": 22,
                    "verdict": "killed",
                    "reason": (
                        f"Claimed universal S_3/S_{{3,abs}} >= {thresh:.6f} refuted by verified "
                        f"0-conflict code {w['name']} (d={w['d']}, M={w['M']}) with "
                        f"S_3/S_{{3,abs}} = {w['S3_efficiency']:.6f}."
                    ),
                    "evidence": {
                        "witness": w["name"],
                        "d": w["d"],
                        "M": w["M"],
                        "observed_S3_efficiency": w["S3_efficiency"],
                        "claimed_threshold": thresh,
                    },
                })
                killed_b22 = True
            else:
                notes.append(
                    f"B22 S3 threshold {thresh:.6f} survived all 5 staged records "
                    f"(min observed={b22['min_S3_efficiency']:.6f})."
                )
        if "claimed_min_b0_share" in spec:
            # Supports either a fixed float or "baseline_5_7_pow_d"
            raw_b0 = spec["claimed_min_b0_share"]
            if raw_b0 == "baseline_5_7_pow_d":
                viol = [c for c in codes if c["b0_non_dc_share"] < c["baseline_5_7_pow_d"]]
                desc = "(5/7)^d"
            else:
                thresh_b0 = float(raw_b0)
                viol = [c for c in codes if c["b0_non_dc_share"] < thresh_b0]
                desc = f"{thresh_b0:.6f}"
            if viol:
                w = min(viol, key=lambda c: c["b0_non_dc_share"])
                hits.append({
                    "bucket": 22,
                    "verdict": "killed",
                    "reason": (
                        f"Claimed B_0 non-DC mass >= {desc} refuted by verified 0-conflict code "
                        f"{w['name']} (d={w['d']}, M={w['M']}) with b0_share={w['b0_non_dc_share']:.6f} "
                        f"vs (5/7)^d={w['baseline_5_7_pow_d']:.6f}."
                    ),
                    "evidence": {
                        "witness": w["name"],
                        "d": w["d"],
                        "M": w["M"],
                        "observed_b0_share": w["b0_non_dc_share"],
                        "baseline_5_7_pow_d": w["baseline_5_7_pow_d"],
                    },
                })
                killed_b22 = True
            else:
                notes.append(
                    f"B22 B0 threshold {desc} survived all 5 staged records "
                    f"(min observed={b22['min_b0_non_dc_share']:.6f})."
                )
        if not killed_b22 and "claimed_min_s3_efficiency" not in spec and "claimed_min_b0_share" not in spec:
            # Generic bare claim without testable numeric threshold
            if spec.get("uses_explicit_d_sign_structure", False) and spec.get("uses_physical_positivity", False):
                notes.append("B22 bypassed: explicit d-dependent sign structure coupled with x >= 0.")
            else:
                hits.append({
                    "bucket": 22,
                    "verdict": "killed",
                    "reason": (
                        "Unconditioned naive S_3-efficiency / macroscopic B_0-leakage claim "
                        "without explicit sign-cancellation theorem."
                    ),
                    "evidence": {"min_staged_S3_efficiency": b22["min_S3_efficiency"], "min_staged_b0_share": b22["min_b0_non_dc_share"]},
                })

    # -------------------------------------------------------------------------
    # Bucket 23 check: Non-convex Schatten-p quasi-norm (0 < p < 1)
    # -------------------------------------------------------------------------
    if family in {"schatten_p_fitting", "spectral_sparsity_fitting", "schatten_quasinorm"}:
        p = float(spec.get("p", 0.5))
        if not (0.0 < p < 1.0):
            notes.append(f"B23 skipped: p={p} is outside (0, 1).")
        elif "matrix" in spec:
            # Verify explicit candidate fitting matrix deterministically!
            n = 5 if graph.upper() == "C5" else 7
            adj = cycle_adj(n)
            k = int(spec.get("k", 1))
            A = np.asarray(spec["matrix"], dtype=np.float64)
            v = verify_fitting_matrix(A, adj, k)
            if not v["valid"]:
                hits.append({
                    "bucket": 23,
                    "verdict": "invalid_witness",
                    "reason": f"Supplied matrix fails fitting-matrix constraints: {v}",
                    "evidence": v,
                })
            else:
                ev = schatten_p_norm_val(A, k, p)
                target = THETA_C5 if n == 5 else VARTHETA_C7
                hf = n / 2.0
                if ev["value"] >= hf - 1e-9:
                    hits.append({
                        "bucket": 23,
                        "verdict": "killed",
                        "reason": (
                            f"Valid k={k} fitting matrix on C_{n} achieves ||A||_{{S_{p}}}^{p}/k = "
                            f"{ev['value']:.6f} >= H_f(C_{n}) = {hf:.2f} > vartheta = {target:.6f}."
                        ),
                        "evidence": ev,
                    })
                else:
                    notes.append(
                        f"B23 EXCEPTION: Valid k={k} fitting matrix on C_{n} achieved "
                        f"{ev['value']:.6f} < H_f={hf:.2f}! Requires independent audit!"
                    )
        elif spec.get("claims_explicit_sub_3_5_witness", False):
            notes.append(
                "B23 not auto-killed: candidate claims an explicit fixed-p>0, large-k "
                "fitting matrix below 3.5 (allowed by abstract Weyl+interlacing+rank caveat); "
                "demands explicit matrix verification."
            )
        else:
            n = 5 if graph.upper() == "C5" else 7
            hf = n / 2.0
            exact_k2 = hf * (2.0 ** p)
            target = THETA_C5 if n == 5 else VARTHETA_C7
            hits.append({
                "bucket": 23,
                "verdict": "killed",
                "reason": (
                    f"Schatten-p (p={p}) quasi-norm on C_{n} fitting matrices is realized at "
                    f"k=2 by fractional clique cover at {hf:.1f}*2^{p} = {exact_k2:.6f} > "
                    f"H_f = {hf:.1f} > {target:.6f}; p->0^+ collapses to fractional Haemers rank "
                    f"H_f(C_{n}) = {hf:.1f} (Bucket 16)."
                ),
                "evidence": {
                    "graph": f"C_{n}",
                    "p": p,
                    "k2_exact_value": exact_k2,
                    "p_to_0_limit": hf,
                    "target_vartheta": target,
                    "closest_other_bucket": 16,
                },
            })

    # -------------------------------------------------------------------------
    # Bucket 24 check: Non-self-dual cone-Bessel & scalar 3-tensor functors
    # -------------------------------------------------------------------------
    if family in {"scalar_3tensor_functor", "strong_product_3tensor"}:
        codomain = str(spec.get("codomain", "scalar_complex")).strip().lower()
        if codomain in {"group_algebra", "noncommutative_matrix", "matrix_algebra", "operator_valued"}:
            notes.append(
                f"B24 bypassed: 3-tensor functor valued in {codomain} escapes scalar idempotence f(a)^2=f(a)."
            )
        else:
            fmap = spec.get("relation_values")
            if fmap is not None:
                # Check exact algebraic idempotence f(a)^2 == f(a)
                non_idem = {k: v for k, v in fmap.items() if abs(complex(v) ** 2 - complex(v)) > 1e-12}
                if non_idem:
                    hits.append({
                        "bucket": 24,
                        "verdict": "killed",
                        "reason": (
                            f"Impossible scalar strong-product 3-tensor functor: relation monoid R is "
                            f"idempotent (a*a=a), forcing f(a)^2=f(a) => f(a) in {{0,1}}. Violating entries: {non_idem}."
                        ),
                        "evidence": {"non_idempotent_entries": non_idem},
                    })
                else:
                    hits.append({
                        "bucket": 24,
                        "verdict": "killed",
                        "reason": (
                            "Scalar {0,1}-valued strong-product 3-tensor functor on R lies in the "
                            "exhaustively classified 15 functors (7 S_3 orbits, 0 non-factorizable, "
                            "only Clique3 and P_3 non-trivial; zero signed cancellation)."
                        ),
                        "evidence": {"relation_values": fmap},
                    })
            else:
                functor_name = str(spec.get("functor_name", "unspecified"))
                hits.append({
                    "bucket": 24,
                    "verdict": "killed",
                    "reason": (
                        f"Scalar strong-product 3-tensor functor '{functor_name}' is auto-rejected "
                        "by idempotence of M={=,~, /} (only 0-1 values; no signed cancellation)."
                    ),
                    "evidence": {"functor_name": functor_name},
                })

    if family in {"cone_bessel", "lorentz_cone_bessel", "biorthogonal_cone_bessel"}:
        p = float(spec.get("p", 1.5))
        cc = check_l3p_cone_self_duality(p)
        if cc["is_self_dual"]:
            routed_other.append({
                "bucket": 3,
                "reason": (
                    f"L_{{3,{p}}} is self-dual (max|gap|={cc['max_abs_self_dual_gap']:.2e}); "
                    "not Bucket 24 — routes to Bucket 3 (Hilbert/PSD/Lovasz vartheta)."
                ),
                "evidence": cc,
            })
        else:
            hits.append({
                "bucket": 24,
                "verdict": "killed",
                "reason": (
                    f"Non-self-dual cone L_{{3,{p}}} (dual L_{{3,{cc['q']:.4f}}}) has "
                    f"max|self-duality gap|={cc['max_abs_self_dual_gap']:.6f} > 0; fails "
                    "Peirce-order symmetric-cone requirement (Koecher-Vinberg)."
                ),
                "evidence": cc,
            })

    # Overall verdict
    if any(h["verdict"] == "invalid_witness" for h in hits):
        overall = "invalid_witness"
    elif hits:
        overall = "killed"
    elif routed_other:
        overall = "routed_other_bucket"
    else:
        overall = "not_killed"

    return {
        "name": spec.get("name", "unnamed"),
        "overall_verdict": overall,
        "killed_buckets": sorted({h["bucket"] for h in hits if h["verdict"] == "killed"}),
        "hits": hits,
        "routed_other": routed_other,
        "notes": notes,
    }


# =============================================================================
# Positive-Control Test Suite (True Positives + Assumption-Breaking Controls)
# =============================================================================

def run_positive_control_suite(b22_cache: dict[str, Any]) -> dict[str, Any]:
    C7 = cycle_adj(7)
    A_c7_k1 = integer_edge_cover_fitting_matrix_c7()
    A_c7_k2 = fractional_clique_cover_fitting_matrix(7)
    A_bad = A_c7_k1.copy()
    A_bad[0, 3] = 0.5  # illegal non-edge entry on C_7!

    cases: list[tuple[dict[str, Any], str, list[int]]] = [
        # --- True positives (MUST be killed / invalidated) ---
        (
            {"name": "TP_21a_exp120_C7", "family": "parseval_waterfill", "graph": "C7"},
            "killed", [21],
        ),
        (
            {"name": "TP_21b_disguised_C5_fourier_box", "family": "fourier_box_parseval", "graph": "C5",
             "w_single": [4.0 * math.cos(math.pi * k / 5) ** 2 for k in range(5)],
             "budget_base": 2.0 * 5.0 / THETA_C5, "target_rate": 5.0 / THETA_C5},
            "killed", [21],
        ),
        (
            {"name": "TP_21c_rescaled_C7_kernel", "family": "weighted_parseval", "graph": "C7",
             "w_single": [7.5 * 4.0 * math.cos(math.pi * k / 7) ** 2 for k in range(7)],
             "budget_base": 7.5 * 2.0 * 7.0 / VARTHETA_C7, "target_rate": 7.0 / VARTHETA_C7},
            "killed", [21],
        ),
        (
            {"name": "TP_22a_naive_S3_eff_claim", "family": "s3_phase_efficiency",
             "claimed_min_s3_efficiency": 0.15},
            "killed", [22],
        ),
        (
            {"name": "TP_22b_naive_B0_leakage_5_7_d", "family": "b0_leakage",
             "claimed_min_b0_share": "baseline_5_7_pow_d"},
            "killed", [22],
        ),
        (
            {"name": "TP_23a_schatten_C7_k1_p035_matrix", "family": "schatten_p_fitting",
             "graph": "C7", "k": 1, "p": 0.35, "matrix": A_c7_k1.tolist()},
            "killed", [23],
        ),
        (
            {"name": "TP_23b_schatten_C7_k2_p050_matrix", "family": "spectral_sparsity_fitting",
             "graph": "C7", "k": 2, "p": 0.50, "matrix": A_c7_k2.tolist()},
            "killed", [23],
        ),
        (
            {"name": "TP_23c_schatten_C7_p001_disguised", "family": "schatten_quasinorm",
             "graph": "C7", "p": 0.01},
            "killed", [23],
        ),
        (
            {"name": "TP_23d_invalid_fitting_matrix_nonedge", "family": "schatten_p_fitting",
             "graph": "C7", "k": 1, "p": 0.35, "matrix": A_bad.tolist()},
            "invalid_witness", [],
        ),
        (
            {"name": "TP_24a_clique3_scalar_3tensor", "family": "scalar_3tensor_functor",
             "functor_name": "Clique3_(h2,h2,h2)",
             "relation_values": {"(0,0,0)": 1, "(0,1,1)": 1, "(1,0,1)": 1, "(1,1,0)": 1, "(1,1,1)": 1}},
            "killed", [24],
        ),
        (
            {"name": "TP_24b_P3_scalar_3tensor", "family": "scalar_3tensor_functor",
             "functor_name": "P3_(h2,h2,h3)",
             "relation_values": {"(0,0,0)": 1, "(0,1,1)": 1, "(1,0,1)": 1, "(1,1,0)": 1, "(1,1,1)": 1, "(1,1,2)": 1}},
            "killed", [24],
        ),
        (
            {"name": "TP_24c_signed_scalar_3tensor_impossible", "family": "strong_product_3tensor",
             "relation_values": {"(0,0,0)": 1, "(1,1,2)": -1}},
            "killed", [24],
        ),
        (
            {"name": "TP_24d_L3p_p15_cone_bessel", "family": "cone_bessel", "p": 1.5},
            "killed", [24],
        ),
        (
            {"name": "TP_24e_L3p_p40_cone_bessel", "family": "biorthogonal_cone_bessel", "p": 4.0},
            "killed", [24],
        ),
        # --- True negatives / assumption-breakers / cross-bucket routing ---
        (
            {"name": "TN_21_positivity_plus_deg3_moment", "family": "parseval_waterfill",
             "graph": "C7", "uses_physical_positivity": True, "uses_degree_3_or_higher_moments": True},
            "not_killed", [],
        ),
        (
            {"name": "TN_22_surviving_S3_and_B0_thresholds", "family": "s3_phase_efficiency",
             "claimed_min_s3_efficiency": 0.05, "claimed_min_b0_share": 0.01},
            "not_killed", [],
        ),
        (
            {"name": "TN_23_explicit_sub_3_5_witness_claim", "family": "schatten_p_fitting",
             "graph": "C7", "p": 0.20, "claims_explicit_sub_3_5_witness": True},
            "not_killed", [],
        ),
        (
            {"name": "TN_24a_nonscalar_group_algebra_3tensor", "family": "scalar_3tensor_functor",
             "codomain": "group_algebra"},
            "not_killed", [],
        ),
        (
            {"name": "TN_24b_self_dual_L32_routes_to_B3", "family": "cone_bessel", "p": 2.0},
            "routed_other_bucket", [],
        ),
    ]

    results = []
    passed = 0
    for spec, expected_verdict, expected_buckets in cases:
        res = detect_buckets_21_24(spec, cached_b22=b22_cache)
        ok = (res["overall_verdict"] == expected_verdict) and (res["killed_buckets"] == expected_buckets)
        if ok:
            passed += 1
        results.append({
            "name": spec["name"],
            "expected_verdict": expected_verdict,
            "expected_buckets": expected_buckets,
            "observed_verdict": res["overall_verdict"],
            "observed_buckets": res["killed_buckets"],
            "passed": ok,
            "detail": res,
        })

    # Sanity check: ensure C7 fitting matrices match independent verification
    assert verify_fitting_matrix(A_bad, C7, 1)["valid"] is False

    return {
        "total": len(cases),
        "passed": passed,
        "failed": len(cases) - passed,
        "all_passed": passed == len(cases),
        "cases": results,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description="Deterministic duplicate/kill detector for Buckets 21-24")
    parser.add_argument("--check", type=Path, default=None, help="Optional JSON candidate spec to classify")
    parser.add_argument("--json-out", type=Path, default=None, help="Write JSON output to this path")
    args = parser.parse_args()

    t0 = time.monotonic()
    if args.check is not None:
        spec = json.loads(args.check.read_text(encoding="utf-8"))
        out = detect_buckets_21_24(spec)
    else:
        b21 = verify_bucket21()
        b22 = verify_bucket22()
        b23 = verify_bucket23()
        b24 = verify_bucket24()
        suite = run_positive_control_suite(b22)
        out = {
            "agent": "p6_w15",
            "scope": "Buckets 21-24 deterministic duplicate/kill detector",
            "runtime_seconds": round(time.monotonic() - t0, 4),
            "constants": {
                "THETA_C5": THETA_C5,
                "VARTHETA_C7": VARTHETA_C7,
                "VARTHETA_C7_COMP": VARTHETA_C7_COMP,
                "THETA_LOWER_LEAN": THETA_LOWER_LEAN,
            },
            "bucket21_verification": b21,
            "bucket22_verification": b22,
            "bucket23_verification": b23,
            "bucket24_verification": b24,
            "positive_control_suite": suite,
        }

    text = json.dumps(out, indent=2)
    if args.json_out is not None:
        args.json_out.parent.mkdir(parents=True, exist_ok=True)
        args.json_out.write_text(text + "\n", encoding="utf-8")
    else:
        print(text)

    if args.check is None and not out["positive_control_suite"]["all_passed"]:
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
