#!/usr/bin/env python3
"""Adversarial Species 2 submultiplicativity & independence-number audit protocol.

Role: p6_w20 (pod6_redteam)

Extends the 60-second baseline tournament gate (verify_candidate.py v7) with:
  1. Direct, zero-conflict verification of exact independent-set lower bounds from
     explicit coordinates / read-only repository witness files:
       - alpha(C_5) = 2, alpha(C_7) = 3, alpha(Cbar_7) = 2
       - alpha(C_5^2) = 5, alpha(C_7 x C_5) = 7, alpha(C_5 x Cbar_7) = 4,
         alpha(C_7 x Cbar_7) = 7  (all upper bounds also proved here by exhaustive
         branch-and-bound)
       - alpha(C_7^2) = 10 (lower bound verified from witness_k2_10.json, 45 pairs;
         upper bound cited as Baumert et al. 1971 / repo Lean certification)
       - alpha(C_7^3) = 33 (lower bound verified from witness_k3_33.json, 528 pairs;
         upper bound cited as Baumert et al. 1971 / repo Lean certification)
       - alpha(C_7^4) >= 108 (verified from staged witness_REPAIRED_d4_108_from107_108v.json)
       - alpha(C_7^5) >= 367 (verified from staged witness_W55555_M367v.json)
       - alpha(C_7^6) >= 1109 (verified from staged witness_wa_d6_func_1109.txt)
       - alpha(C_7^6) >= 1118 (verified from d6_chiral_1118_champion.json, current d=6 record)
  2. Extended submultiplicativity checks beyond v7's three pairs (C5_sq, C7_sq, C7_x_Cbar7):
       - Cross-product pairs: C7_x_C5 <= C7 * C5, C5_x_Cbar7 <= C5 * Cbar7
       - Higher-power pairs:  C7_cube <= C7 * C7_sq, C7_cube <= C7^3,
                              C7_pow4 <= C7_sq^2, C7_pow4 <= C7 * C7_cube,
                              C7_pow5 <= C7_sq * C7_cube,
                              C7_pow6 <= C7_cube^2, C7_pow6 <= C7_sq^3, C7_pow6 <= C7^6
  3. Forced-product necessary inequalities (catch failures even when a candidate omits
     higher-power keys!):
       - C7 * C5 >= alpha(C7 x C5) = 7
       - C5 * Cbar7 >= alpha(C5 x Cbar7) = 4
       - C7 * Cbar7 >= alpha(C7 x Cbar7) = 7
       - C7^2 >= alpha(C7^2) = 10
       - C7^3 >= alpha(C7^3) = 33,  C7 * C7_sq >= 33
       - C7^6 >= 1109 (and 1118),  C7_sq^3 >= 1109 (and 1118)
       - C7_cube^2 >= 1109 (and 1118)  [catches 9805c248 even without querying C7_pow6!]
  4. Verified co-homomorphism monotonicity on the extended product lattice:
       - Cbar7 <= C5 <= C7
       - C5_x_Cbar7 <= C5_sq <= C7_x_C5 <= C7_sq
       - C5_x_Cbar7 <= C7_x_Cbar7 <= C7_x_C5 <= C7_sq
  5. Exact fractions.Fraction arithmetic throughout all inequality checks (no silent
     float rounding false positives).

Usage:
  Default (runs full witness verification + 8-case adversarial suite):
    CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py

  Audit an external Species 2 candidate JSON or verify_candidate.py gate_result.json:
    CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py \
      --candidate path/to/output_or_gate_result.json --json-out audit.json
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import math
import sys
import time
from fractions import Fraction
from pathlib import Path
from typing import Any

import cvxpy as cp
import numpy as np

# Locate repository root relative to this script:
# <repo>/research/08_open_exploration/<campaign>/runs/round1/pod6_redteam/p6_w20/script.py
HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[6]
VERIFY_CANDIDATE_PATH = HERE.parents[3] / "checks" / "verify_candidate.py"

WITNESS_PATHS = {
    "C7_sq": REPO_ROOT / "external/c7_proof_bundle/certificates/witness_k2_10.json",
    "C7_cube": REPO_ROOT / "external/c7_proof_bundle/certificates/witness_k3_33.json",
    "C7_pow4": REPO_ROOT / "research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json",
    "C7_pow5": REPO_ROOT / "research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json",
    "C7_pow6_1109": REPO_ROOT / "research/02_discovery_stages/stage22/cycle1/witness_wa_d6_func_1109.txt",
    "C7_pow6_1118": REPO_ROOT / "research/04_specialized_attacks/stage25_theta_c7/primal/d6_chiral_1118_champion.json",
}

VARTHETA_C5 = math.sqrt(5.0)
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_CBAR7 = 7.0 / VARTHETA_C7
THETA_LOWER_LEAN = 3.258840066218353
STRICT_MARGIN = Fraction(1, 10**9)
DEFAULT_FLOAT_TOL = Fraction(1, 10**12)


# ---------------------------------------------------------------------------
# Graph constructors, exact independence solver, & co-homomorphism checker
# ---------------------------------------------------------------------------

def build_cycle(q: int) -> np.ndarray:
    A = np.zeros((q, q), dtype=np.int8)
    for i in range(q):
        A[i, (i + 1) % q] = 1
        A[i, (i - 1) % q] = 1
    return A


def build_complement(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return (1 - A - np.eye(n, dtype=np.int8)).astype(np.int8)


def strong_product(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    IA = np.eye(A.shape[0], dtype=np.int8)
    IB = np.eye(B.shape[0], dtype=np.int8)
    P = np.kron(A + IA, B + IB) - np.eye(A.shape[0] * B.shape[0], dtype=np.int8)
    return (P > 0).astype(np.int8)


def max_independent_set_exact(A: np.ndarray) -> list[int]:
    """Exact branch-and-bound maximum independent set (used only on n <= 49)."""
    n = A.shape[0]
    adj = [0] * n
    for i in range(n):
        mask = 0
        for j in range(n):
            if A[i, j]:
                mask |= 1 << j
        adj[i] = mask
    best: list[int] = []

    def rec(rem: int, cur: list[int]) -> None:
        nonlocal best
        if len(cur) + rem.bit_count() <= len(best):
            return
        if rem == 0:
            best = list(cur)
            return
        # Branch on minimum-degree vertex in remaining induced subgraph
        bit = rem & -rem
        v = bit.bit_length() - 1
        cur.append(v)
        rec(rem & ~(bit | adj[v]), cur)
        cur.pop()
        rec(rem & ~bit, cur)

    rec((1 << n) - 1, [])
    return best


def verify_is_on_adj(A: np.ndarray, vertices: list[int]) -> tuple[bool, int, int]:
    """Return (ok, pairs_checked, conflicts)."""
    if len(set(vertices)) != len(vertices):
        return False, 0, -1
    idx = np.asarray(vertices, dtype=int)
    if np.any(idx < 0) or np.any(idx >= A.shape[0]):
        return False, 0, -1
    sub = A[np.ix_(idx, idx)]
    conflicts = int(np.triu(sub, k=1).sum())
    m = len(vertices)
    return conflicts == 0, m * (m - 1) // 2, conflicts


def verify_is_on_c7_power(words: list[list[int]] | np.ndarray, d: int) -> tuple[bool, int, int]:
    """Vectorized exact zero-conflict check on C_7^{boxtimes d}."""
    arr = np.asarray(words, dtype=np.int8)
    if arr.ndim != 2 or arr.shape[1] != d:
        return False, 0, -1
    if np.any(arr < 0) or np.any(arr >= 7):
        return False, 0, -1
    m = arr.shape[0]
    # Uniqueness check via base-7 integer encoding
    powers = (7 ** np.arange(d, dtype=np.int64))
    codes = arr.astype(np.int64) @ powers
    if len(np.unique(codes)) != m:
        return False, 0, -1
    # Check all pairs (i < j): conflict iff max_k cyclic_dist(w_i[k], w_j[k]) <= 1
    conflicts = 0
    chunk = 256
    for i0 in range(0, m, chunk):
        i1 = min(i0 + chunk, m)
        block = arr[i0:i1]  # (b, d)
        # Compare against j > i
        tail = arr[i0 + 1 :]  # (t, d)
        if tail.shape[0] == 0:
            continue
        diff = np.abs(block[:, None, :] - tail[None, :, :])
        cdist = np.minimum(diff, 7 - diff)
        adj = np.all(cdist <= 1, axis=2)
        # Mask out entries with j <= i
        rows = np.arange(i0, i1)[:, None]
        cols = np.arange(i0 + 1, m)[None, :]
        upper = cols > rows
        conflicts += int(np.sum(adj & upper))
    pairs = m * (m - 1) // 2
    return conflicts == 0, pairs, conflicts


def verify_cohom(G: np.ndarray, H: np.ndarray, mapping: list[int]) -> bool:
    """Verify G <= H in Vrana's co-homomorphism order (homomorphism bar(G) -> bar(H))."""
    ng, nh = G.shape[0], H.shape[0]
    if len(mapping) != ng:
        return False
    if any(not (0 <= x < nh) for x in mapping):
        return False
    Gbar = build_complement(G)
    Hbar = build_complement(H)
    for i in range(ng):
        for j in range(i + 1, ng):
            if Gbar[i, j]:
                if not Hbar[mapping[i], mapping[j]]:
                    return False
    return True


def verify_lovasz_vartheta_sdp(A: np.ndarray, solver: str = "CLARABEL") -> tuple[float, float]:
    """Compute Lovasz vartheta(G) via primal SDP and return (value, edge_residual)."""
    n = A.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    edges = np.argwhere(np.triu(A, k=1) == 1)
    constraints = [X >> 0, cp.trace(X) == 1]
    if len(edges) > 0:
        constraints.append(X[edges[:, 0], edges[:, 1]] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), constraints)
    prob.solve(solver=solver)
    assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE), f"SDP status {prob.status}"
    Xval = X.value
    edge_res = float(np.max(np.abs(Xval[edges[:, 0], edges[:, 1]]))) if len(edges) > 0 else 0.0
    return float(prob.value), edge_res


def verify_all_witnesses_and_cohom() -> dict[str, Any]:
    """Self-verify every independence lower bound and co-homomorphism used by this audit."""
    C5 = build_cycle(5)
    C7 = build_cycle(7)
    Cbar7 = build_complement(C7)
    C5_sq = strong_product(C5, C5)
    C7_x_C5 = strong_product(C7, C5)
    C5_x_Cbar7 = strong_product(C5, Cbar7)
    C7_x_Cbar7 = strong_product(C7, Cbar7)
    C7_sq = strong_product(C7, C7)

    # 1. Exact branch-and-bound + explicit 0-conflict witness checks
    exact_specs = [
        ("C5", C5, [0, 2]),
        ("C7", C7, [0, 2, 4]),
        ("Cbar7", Cbar7, [0, 1]),
        ("C5_sq", C5_sq, [0, 7, 14, 16, 23]),
        ("C7_x_C5", C7_x_C5, [0, 7, 10, 17, 24, 26, 33]),
        ("C5_x_Cbar7", C5_x_Cbar7, [0, 1, 14, 15]),
        ("C7_x_Cbar7", C7_x_Cbar7, [0, 8, 16, 24, 32, 40, 48]),
    ]
    exact_alphas: dict[str, Any] = {}
    for name, A, witness in exact_specs:
        ok, pairs, conflicts = verify_is_on_adj(A, witness)
        assert ok and conflicts == 0, f"Witness failed for {name}"
        opt = max_independent_set_exact(A)
        assert len(opt) == len(witness), f"Exact alpha mismatch for {name}: {len(opt)} vs {len(witness)}"
        exact_alphas[name] = {
            "alpha_exact": len(opt),
            "status": "proved (exact branch-and-bound + 0-conflict witness)",
            "witness_flat_indices": witness,
            "pairs_verified": pairs,
            "conflicts": conflicts,
        }

    # Readable tuple coordinates for the cross-product witnesses
    exact_alphas["C5_sq"]["witness_tuples"] = [[i // 5, i % 5] for i in [0, 7, 14, 16, 23]]
    exact_alphas["C7_x_C5"]["witness_tuples"] = [[i // 5, i % 5] for i in [0, 7, 10, 17, 24, 26, 33]]
    exact_alphas["C5_x_Cbar7"]["witness_tuples"] = [[i // 7, i % 7] for i in [0, 1, 14, 15]]
    exact_alphas["C7_x_Cbar7"]["witness_tuples"] = [[i // 7, i % 7] for i in [0, 8, 16, 24, 32, 40, 48]]

    # 2. C_7^{boxtimes d} witnesses from read-only repository files
    c7_power_witnesses: dict[str, Any] = {}
    # d=2 (exact alpha = 10)
    k2_data = json.loads(WITNESS_PATHS["C7_sq"].read_text(encoding="utf-8"))
    ok, pairs, conflicts = verify_is_on_c7_power(k2_data["words"], 2)
    assert ok and len(k2_data["words"]) == 10
    c7_power_witnesses["C7_sq"] = {
        "d": 2,
        "size": len(k2_data["words"]),
        "alpha_known_exact": 10,
        "upper_bound_source": "Baumert et al. (1971) / Lean-certified in repo (not re-proved by brute force here)",
        "lower_bound_status": "computer-assisted (exact zero-conflict check)",
        "witness_file": str(WITNESS_PATHS["C7_sq"].relative_to(REPO_ROOT)),
        "pairs_verified": pairs,
        "conflicts": conflicts,
    }
    # d=3 (exact alpha = 33)
    k3_data = json.loads(WITNESS_PATHS["C7_cube"].read_text(encoding="utf-8"))
    ok, pairs, conflicts = verify_is_on_c7_power(k3_data["words"], 3)
    assert ok and len(k3_data["words"]) == 33
    c7_power_witnesses["C7_cube"] = {
        "d": 3,
        "size": len(k3_data["words"]),
        "alpha_known_exact": 33,
        "upper_bound_source": "Baumert et al. (1971) / Lean-certified in repo (not re-proved by brute force here)",
        "lower_bound_status": "computer-assisted (exact zero-conflict check)",
        "witness_file": str(WITNESS_PATHS["C7_cube"].relative_to(REPO_ROOT)),
        "pairs_verified": pairs,
        "conflicts": conflicts,
    }
    # d=4 (staged M=108)
    d4_data = json.loads(WITNESS_PATHS["C7_pow4"].read_text(encoding="utf-8"))
    ok, pairs, conflicts = verify_is_on_c7_power(d4_data["vertices"], 4)
    assert ok and len(d4_data["vertices"]) == 108
    c7_power_witnesses["C7_pow4_108"] = {
        "d": 4,
        "size": len(d4_data["vertices"]),
        "lower_bound_status": "computer-assisted (exact zero-conflict check)",
        "witness_file": str(WITNESS_PATHS["C7_pow4"].relative_to(REPO_ROOT)),
        "pairs_verified": pairs,
        "conflicts": conflicts,
    }
    # d=5 (staged M=367)
    d5_data = json.loads(WITNESS_PATHS["C7_pow5"].read_text(encoding="utf-8"))
    ok, pairs, conflicts = verify_is_on_c7_power(d5_data["vertices"], 5)
    assert ok and len(d5_data["vertices"]) == 367
    c7_power_witnesses["C7_pow5_367"] = {
        "d": 5,
        "size": len(d5_data["vertices"]),
        "lower_bound_status": "computer-assisted (exact zero-conflict check)",
        "witness_file": str(WITNESS_PATHS["C7_pow5"].relative_to(REPO_ROOT)),
        "pairs_verified": pairs,
        "conflicts": conflicts,
    }
    # d=6 (staged M=1109)
    d6_1109_words = [
        [int(tok) for tok in line.split()]
        for line in WITNESS_PATHS["C7_pow6_1109"].read_text(encoding="utf-8").splitlines()
        if line.strip()
    ]
    ok, pairs, conflicts = verify_is_on_c7_power(d6_1109_words, 6)
    assert ok and len(d6_1109_words) == 1109
    c7_power_witnesses["C7_pow6_1109"] = {
        "d": 6,
        "size": len(d6_1109_words),
        "lower_bound_status": "computer-assisted (exact zero-conflict check)",
        "witness_file": str(WITNESS_PATHS["C7_pow6_1109"].relative_to(REPO_ROOT)),
        "pairs_verified": pairs,
        "conflicts": conflicts,
        "beats_33_squared": 1109 > 33 * 33,
        "excess_over_1089": 1109 - 33 * 33,
    }
    # d=6 (current record M=1118)
    d6_1118_data = json.loads(WITNESS_PATHS["C7_pow6_1118"].read_text(encoding="utf-8"))
    ok, pairs, conflicts = verify_is_on_c7_power(d6_1118_data["vertices"], 6)
    assert ok and len(d6_1118_data["vertices"]) == 1118
    c7_power_witnesses["C7_pow6_1118"] = {
        "d": 6,
        "size": len(d6_1118_data["vertices"]),
        "lower_bound_status": "computer-assisted (exact zero-conflict check)",
        "witness_file": str(WITNESS_PATHS["C7_pow6_1118"].relative_to(REPO_ROOT)),
        "pairs_verified": pairs,
        "conflicts": conflicts,
        "beats_33_squared": 1118 > 33 * 33,
        "excess_over_1089": 1118 - 33 * 33,
    }

    # 3. Verify co-homomorphisms (bar(G) -> bar(H)) and induced product maps
    map_cbar7_to_c5 = [0, 2, 0, 2, 4, 1, 3]  # C7 -> bar(C5)
    map_c5_to_c7 = [0, 0, 2, 2, 4]           # bar(C5) -> bar(C7)
    assert verify_cohom(Cbar7, C5, map_cbar7_to_c5)
    assert verify_cohom(C5, C7, map_c5_to_c7)

    # Product co-homomorphisms induced by (f x id) and (id x g)
    map_c5cbar7_to_c5sq = [u * 5 + map_cbar7_to_c5[v] for u in range(5) for v in range(7)]
    map_c5sq_to_c7c5 = [map_c5_to_c7[u] * 5 + v for u in range(5) for v in range(5)]
    map_c7c5_to_c7sq = [u * 7 + map_c5_to_c7[v] for u in range(7) for v in range(5)]
    map_c5cbar7_to_c7cbar7 = [map_c5_to_c7[u] * 7 + v for u in range(5) for v in range(7)]
    map_c7cbar7_to_c7c5 = [u * 5 + map_cbar7_to_c5[v] for u in range(7) for v in range(7)]
    assert verify_cohom(C5_x_Cbar7, C5_sq, map_c5cbar7_to_c5sq)
    assert verify_cohom(C5_sq, C7_x_C5, map_c5sq_to_c7c5)
    assert verify_cohom(C7_x_C5, C7_sq, map_c7c5_to_c7sq)
    assert verify_cohom(C5_x_Cbar7, C7_x_Cbar7, map_c5cbar7_to_c7cbar7)
    assert verify_cohom(C7_x_Cbar7, C7_x_C5, map_c7cbar7_to_c7c5)

    cohom_verified = [
        {"relation": "Cbar7 <= C5", "map_on_complement": map_cbar7_to_c5, "verified": True},
        {"relation": "C5 <= C7", "map_on_complement": map_c5_to_c7, "verified": True},
        {"relation": "C5_x_Cbar7 <= C5_sq", "induced_from": "id_C5 x (Cbar7<=C5)", "verified": True},
        {"relation": "C5_sq <= C7_x_C5", "induced_from": "(C5<=C7) x id_C5", "verified": True},
        {"relation": "C7_x_C5 <= C7_sq", "induced_from": "id_C7 x (C5<=C7)", "verified": True},
        {"relation": "C5_x_Cbar7 <= C7_x_Cbar7", "induced_from": "(C5<=C7) x id_Cbar7", "verified": True},
        {"relation": "C7_x_Cbar7 <= C7_x_C5", "induced_from": "id_C7 x (Cbar7<=C5)", "verified": True},
    ]

    # 4. Cross-check Lovasz vartheta(C5), vartheta(C7), vartheta(Cbar7) via CLARABEL SDP
    v5_sdp, r5 = verify_lovasz_vartheta_sdp(C5)
    v7_sdp, r7 = verify_lovasz_vartheta_sdp(C7)
    v7c_sdp, r7c = verify_lovasz_vartheta_sdp(Cbar7)
    assert abs(v5_sdp - VARTHETA_C5) < 1e-7
    assert abs(v7_sdp - VARTHETA_C7) < 1e-7
    assert abs(v7c_sdp - VARTHETA_CBAR7) < 1e-7
    sdp_check = {
        "solver": "CLARABEL",
        "C5": {"sdp": v5_sdp, "closed_form": VARTHETA_C5, "diff": abs(v5_sdp - VARTHETA_C5), "edge_res": r5},
        "C7": {"sdp": v7_sdp, "closed_form": VARTHETA_C7, "diff": abs(v7_sdp - VARTHETA_C7), "edge_res": r7},
        "Cbar7": {"sdp": v7c_sdp, "closed_form": VARTHETA_CBAR7, "diff": abs(v7c_sdp - VARTHETA_CBAR7), "edge_res": r7c},
    }

    return {
        "exact_small_and_cross_product_alphas": exact_alphas,
        "c7_power_witnesses": c7_power_witnesses,
        "cohomomorphisms_verified": cohom_verified,
        "lovasz_sdp_crosscheck": sdp_check,
    }


# ---------------------------------------------------------------------------
# Exact Fraction adversarial audit engine
# ---------------------------------------------------------------------------

def _to_fraction(x: int | float | str | Fraction) -> Fraction:
    if isinstance(x, Fraction):
        return x
    if isinstance(x, bool):
        raise ValueError("Boolean is not a numeric value")
    if isinstance(x, int):
        return Fraction(x)
    if isinstance(x, str):
        return Fraction(x.strip())
    if isinstance(x, float):
        if not math.isfinite(x):
            raise ValueError(f"Non-finite float: {x}")
        return Fraction(str(x))
    raise TypeError(f"Unsupported numeric type: {type(x)}")


def _record(
    checks: list[dict[str, Any]],
    check_id: str,
    category: str,
    passed: bool,
    lhs: Fraction,
    rhs: Fraction,
    op: str,
    note: str = "",
) -> None:
    checks.append(
        {
            "id": check_id,
            "category": category,
            "passed": bool(passed),
            "op": op,
            "lhs": float(lhs),
            "rhs": float(rhs),
            "excess_lhs_minus_rhs": float(lhs - rhs),
            "lhs_exact": str(lhs) if len(str(lhs)) <= 40 else None,
            "rhs_exact": str(rhs) if len(str(rhs)) <= 40 else None,
            "note": note,
        }
    )


def audit_candidate(
    raw_values: dict[str, int | float | str | Fraction],
    *,
    name: str = "candidate",
    tol: Fraction = DEFAULT_FLOAT_TOL,
    require_exact_alpha_lb: bool = True,
) -> dict[str, Any]:
    """Run all extended independence, submultiplicativity, forced-product, and monotonicity checks."""
    vals: dict[str, Fraction] = {}
    for k, v in raw_values.items():
        if v is not None:
            vals[k] = _to_fraction(v)

    checks: list[dict[str, Any]] = []
    lb_tol = Fraction(0) if require_exact_alpha_lb and tol == 0 else tol

    # 1. Verified independence-number lower bounds
    alpha_lbs = [
        ("C5", Fraction(2), "exact alpha(C5) = 2"),
        ("C7", Fraction(3), "exact alpha(C7) = 3"),
        ("Cbar7", Fraction(2), "exact alpha(Cbar7) = 2"),
        ("C5_sq", Fraction(5), "exact alpha(C5^2) = 5"),
        ("C7_sq", Fraction(10), "exact alpha(C7^2) = 10 (witness verified, 45 pairs)"),
        ("C7_cube", Fraction(33), "exact alpha(C7^3) = 33 (witness verified, 528 pairs)"),
        ("C7_x_C5", Fraction(7), "exact alpha(C7 x C5) = 7 (witness + exact B&B)"),
        ("C5_x_Cbar7", Fraction(4), "exact alpha(C5 x Cbar7) = 4 (witness + exact B&B)"),
        ("C7_x_Cbar7", Fraction(7), "exact alpha(C7 x Cbar7) = 7 (witness + exact B&B)"),
        ("C7_pow4", Fraction(108), "verified alpha(C7^4) >= 108 (staged witness)"),
        ("C7_pow5", Fraction(367), "verified alpha(C7^5) >= 367 (staged witness)"),
        ("C7_pow6", Fraction(1109), "verified alpha(C7^6) >= 1109 (staged witness)"),
        ("C7_pow6_rec1118", Fraction(1118), "verified alpha(C7^6) >= 1118 (current d=6 record)"),
    ]
    for key, lb, note in alpha_lbs:
        if key == "C7_pow6_rec1118":
            if "C7_pow6" in vals:
                _record(checks, "alpha_lb.C7_pow6_ge_1118", "alpha_lb", vals["C7_pow6"] >= lb - lb_tol, vals["C7_pow6"], lb, ">=", note)
            continue
        if key in vals:
            _record(checks, f"alpha_lb.{key}", "alpha_lb", vals[key] >= lb - lb_tol, vals[key], lb, ">=", note)

    # 2. Direct submultiplicativity checks (v7 pairs + extended cross-graph & higher-power pairs)
    submult_specs = [
        ("v7_submult.C5_sq", "C5_sq", [("C5", 2)], "v7 baseline pair"),
        ("v7_submult.C7_sq", "C7_sq", [("C7", 2)], "v7 baseline pair"),
        ("v7_submult.C7_x_Cbar7", "C7_x_Cbar7", [("C7", 1), ("Cbar7", 1)], "v7 baseline pair"),
        ("ext_submult.C7_x_C5", "C7_x_C5", [("C7", 1), ("C5", 1)], "beyond v7: cross-product"),
        ("ext_submult.C5_x_Cbar7", "C5_x_Cbar7", [("C5", 1), ("Cbar7", 1)], "beyond v7: cross-product"),
        ("ext_submult.C7_cube_le_C7_C7sq", "C7_cube", [("C7", 1), ("C7_sq", 1)], "beyond v7: higher power"),
        ("ext_submult.C7_cube_le_C7_3", "C7_cube", [("C7", 3)], "beyond v7: higher power"),
        ("ext_submult.C7_pow4_le_C7sq_2", "C7_pow4", [("C7_sq", 2)], "beyond v7: higher power"),
        ("ext_submult.C7_pow4_le_C7_C7cube", "C7_pow4", [("C7", 1), ("C7_cube", 1)], "beyond v7: higher power"),
        ("ext_submult.C7_pow5_le_C7sq_C7cube", "C7_pow5", [("C7_sq", 1), ("C7_cube", 1)], "beyond v7: higher power"),
        ("ext_submult.C7_pow6_le_C7cube_2", "C7_pow6", [("C7_cube", 2)], "beyond v7: exact 9805c248 pair (1109 > 33^2)"),
        ("ext_submult.C7_pow6_le_C7sq_3", "C7_pow6", [("C7_sq", 3)], "beyond v7: higher power"),
        ("ext_submult.C7_pow6_le_C7_6", "C7_pow6", [("C7", 6)], "beyond v7: higher power"),
    ]
    for cid, lhs_key, factors, note in submult_specs:
        if lhs_key in vals and all(fk in vals for fk, _ in factors):
            rhs = Fraction(1)
            for fk, exp in factors:
                rhs *= vals[fk] ** exp
            lhs = vals[lhs_key]
            _record(checks, cid, "submultiplicativity", lhs <= rhs + tol, lhs, rhs, "<=", note)

    # 3. Forced-product necessary inequalities (require NO evaluation of the product graph!)
    forced_specs = [
        ("forced_product.C7_x_C5_ge_7", [("C7", 1), ("C5", 1)], Fraction(7), "C7*C5 >= alpha(C7 x C5) = 7"),
        ("forced_product.C5_x_Cbar7_ge_4", [("C5", 1), ("Cbar7", 1)], Fraction(4), "C5*Cbar7 >= alpha(C5 x Cbar7) = 4"),
        ("forced_product.C7_x_Cbar7_ge_7", [("C7", 1), ("Cbar7", 1)], Fraction(7), "complement duality C7*Cbar7 >= 7"),
        ("forced_product.C7_2_ge_10", [("C7", 2)], Fraction(10), "C7^2 >= alpha(C7^2) = 10"),
        ("forced_product.C7_3_ge_33", [("C7", 3)], Fraction(33), "C7^3 >= alpha(C7^3) = 33"),
        ("forced_product.C7_C7sq_ge_33", [("C7", 1), ("C7_sq", 1)], Fraction(33), "C7*C7_sq >= alpha(C7^3) = 33"),
        ("forced_product.C7_4_ge_108", [("C7", 4)], Fraction(108), "C7^4 >= 108"),
        ("forced_product.C7_5_ge_367", [("C7", 5)], Fraction(367), "C7^5 >= 367"),
        ("forced_product.C7_6_ge_1109", [("C7", 6)], Fraction(1109), "C7^6 >= 1109"),
        ("forced_product.C7_6_ge_1118", [("C7", 6)], Fraction(1118), "C7^6 >= 1118"),
        ("forced_product.C7sq_3_ge_1109", [("C7_sq", 3)], Fraction(1109), "C7_sq^3 >= 1109 (forces C7_sq >= 10.350878)"),
        ("forced_product.C7sq_3_ge_1118", [("C7_sq", 3)], Fraction(1118), "C7_sq^3 >= 1118 (forces C7_sq >= 10.378803)"),
        ("forced_product.C7cube_2_ge_1109", [("C7_cube", 2)], Fraction(1109), "C7_cube^2 >= 1109 (kills 9805c248 even without C7_pow6!)"),
        ("forced_product.C7cube_2_ge_1118", [("C7_cube", 2)], Fraction(1118), "C7_cube^2 >= 1118 (forces C7_cube >= 33.436507)"),
    ]
    for cid, factors, lb, note in forced_specs:
        if all(fk in vals for fk, _ in factors):
            lhs = Fraction(1)
            for fk, exp in factors:
                lhs *= vals[fk] ** exp
            _record(checks, cid, "forced_product", lhs >= lb - lb_tol, lhs, lb, ">=", note)

    # 4. Extended co-homomorphism monotonicity checks
    mono_specs = [
        ("mono.Cbar7_le_C5", "Cbar7", "C5", "Cbar7 <= C5"),
        ("mono.C5_le_C7", "C5", "C7", "C5 <= C7"),
        ("mono.C5_x_Cbar7_le_C5_sq", "C5_x_Cbar7", "C5_sq", "id_C5 x (Cbar7<=C5)"),
        ("mono.C5_sq_le_C7_x_C5", "C5_sq", "C7_x_C5", "(C5<=C7) x id_C5"),
        ("mono.C7_x_C5_le_C7_sq", "C7_x_C5", "C7_sq", "id_C7 x (C5<=C7)"),
        ("mono.C5_x_Cbar7_le_C7_x_Cbar7", "C5_x_Cbar7", "C7_x_Cbar7", "(C5<=C7) x id_Cbar7"),
        ("mono.C7_x_Cbar7_le_C7_x_C5", "C7_x_Cbar7", "C7_x_C5", "id_C7 x (Cbar7<=C5)"),
    ]
    for cid, lo_key, hi_key, note in mono_specs:
        if lo_key in vals and hi_key in vals:
            _record(checks, cid, "monotonicity", vals[lo_key] <= vals[hi_key] + tol, vals[lo_key], vals[hi_key], "<=", note)

    # 5. Gate 3 corridor check (reported separately from soundness!)
    gate3_checks: list[dict[str, Any]] = []
    if "C7" in vals:
        v7_frac = _to_fraction(VARTHETA_C7)
        _record(
            gate3_checks,
            "gate3.C7_below_vartheta",
            "gate3",
            vals["C7"] < v7_frac - STRICT_MARGIN * max(Fraction(1), abs(v7_frac)),
            vals["C7"],
            v7_frac,
            "<",
            "strict improvement below vartheta(C7)",
        )
    if "Cbar7" in vals:
        v7c_frac = _to_fraction(VARTHETA_CBAR7)
        _record(
            gate3_checks,
            "gate3.Cbar7_above_vartheta",
            "gate3",
            vals["Cbar7"] > v7c_frac + STRICT_MARGIN * max(Fraction(1), abs(v7c_frac)),
            vals["Cbar7"],
            v7c_frac,
            ">",
            "strict complement lift above vartheta(Cbar7)",
        )

    failed_soundness = [c["id"] for c in checks if not c["passed"]]
    failed_beyond_v7 = [
        c["id"] for c in checks
        if not c["passed"] and not c["id"].startswith("v7_submult.")
    ]
    failed_gate3 = [c["id"] for c in gate3_checks if not c["passed"]]
    return {
        "name": name,
        "keys_checked": sorted(vals.keys()),
        "total_soundness_checks": len(checks),
        "soundness_passed": len(failed_soundness) == 0,
        "failed_soundness_checks": failed_soundness,
        "failed_beyond_v7_checks": failed_beyond_v7,
        "gate3_passed": len(failed_gate3) == 0 and len(gate3_checks) == 2,
        "failed_gate3_checks": failed_gate3,
        "checks": checks,
        "gate3_checks": gate3_checks,
    }


def _load_v7_checker():
    spec = importlib.util.spec_from_file_location("verify_candidate", VERIFY_CANDIDATE_PATH)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _check_v7_species2(mod: Any, name: str, values: dict[str, Any]) -> dict[str, Any]:
    checks: list[dict[str, Any]] = []
    manifest = {"candidate_id": name, "species": "species2"}
    out = {"species": "species2", "candidate_id": name, "values": {k: float(_to_fraction(v)) for k, v in values.items()}}
    mod._checks_species2(manifest, out, checks)
    failed = [c["id"] for c in checks if not c["passed"]]
    return {"v7_passed": len(failed) == 0, "v7_failed_checks": failed}


# ---------------------------------------------------------------------------
# Built-in 8-case adversarial test suite
# ---------------------------------------------------------------------------

def run_adversarial_suite() -> list[dict[str, Any]]:
    v7_mod = _load_v7_checker()
    results: list[dict[str, Any]] = []

    # Shared minimal poset anchors for synthetic v7 tests (exact alpha = upper for perfect graphs)
    anchors = {
        "Kbar_2": 2.0, "Kbar_3": 3.0, "Kbar_4": 4.0,
        "P3": 2.0, "C4": 2.0, "P6": 3.0, "C9": 4.0, "Pet": 4.0,
    }

    # Case 1: Positive control — exact Lovasz vartheta (multiplicative across all products)
    c1 = {
        **anchors,
        "C5": VARTHETA_C5,
        "C7": VARTHETA_C7,
        "Cbar7": VARTHETA_CBAR7,
        "C5_sq": VARTHETA_C5 ** 2,
        "C7_sq": VARTHETA_C7 ** 2,
        "C7_cube": VARTHETA_C7 ** 3,
        "C7_x_C5": VARTHETA_C7 * VARTHETA_C5,
        "C5_x_Cbar7": VARTHETA_C5 * VARTHETA_CBAR7,
        "C7_x_Cbar7": VARTHETA_C7 * VARTHETA_CBAR7,
        "C7_pow4": VARTHETA_C7 ** 4,
        "C7_pow5": VARTHETA_C7 ** 5,
        "C7_pow6": VARTHETA_C7 ** 6,
    }
    r1 = audit_candidate(c1, name="positive_control_lovasz_theta", tol=Fraction(1, 10**11))
    assert r1["soundness_passed"] and not r1["gate3_passed"]
    results.append(r1)

    # Case 2: Positive control — exact fractional Haemers H_f^F (Bucket 16, exact Fractions!)
    c2 = {
        "C5": "5/2",
        "C7": "7/2",
        "Cbar7": "7/3",
        "C5_sq": "25/4",
        "C7_sq": "49/4",
        "C7_cube": "343/8",
        "C7_x_C5": "35/4",
        "C5_x_Cbar7": "35/6",
        "C7_x_Cbar7": "49/6",
        "C7_pow4": "2401/16",
        "C7_pow5": "16807/32",
        "C7_pow6": "117649/64",
    }
    r2 = audit_candidate(c2, name="positive_control_fractional_haemers_3p5", tol=Fraction(0))
    assert r2["soundness_passed"] and not r2["gate3_passed"]
    results.append(r2)

    # Case 3: Exact rational 9805c248 rank-inequality homotopy C_a at a = 2/5
    # Closed forms exact for vertex-transitive G at 0 <= a <= 1 (from verify_rank_homotopy.py)
    a = Fraction(2, 5)
    f5 = Fraction(10, 1) / (4 + a)
    f7 = Fraction(21, 1) / (6 + a)
    f7c = Fraction(14, 1) / (6 + a)
    c3 = {
        "C5": f5,
        "C7": f7,
        "Cbar7": f7c,
        "C5_sq": Fraction(25, 1) / (4 + a),           # S=V LB (exact)
        "C7_sq": Fraction(490, 1) / (40 + 9 * a),     # S=V LB
        "C7_x_Cbar7": Fraction(49, 1) / (6 + a),      # S=V LB
        "C7_x_C5": Fraction(35, 1) / (4 + a),         # S=V LB: n=35, omega=4, n/alpha=5
        "C5_x_Cbar7": Fraction(35, 1) / (6 + Fraction(11, 4) * a),  # S=V LB: n=35, omega=6, n/alpha=35/4
    }
    r3 = audit_candidate(c3, name="adversarial_9805c248_rank_homotopy_a_2_5", tol=Fraction(0))
    assert not r3["soundness_passed"] and r3["gate3_passed"]
    assert "ext_submult.C7_x_C5" in r3["failed_soundness_checks"]
    assert "v7_submult.C5_sq" in r3["failed_soundness_checks"]
    assert "v7_submult.C7_sq" in r3["failed_soundness_checks"]
    assert "v7_submult.C7_x_Cbar7" in r3["failed_soundness_checks"]
    results.append(r3)

    # Case 4: Exact 9805c248 theta-controlled repair (lambda=0.18, mu=0.01)
    # Piecewise exact for a >= 1 (f = alpha), S=V lower bound for 0 <= a <= 1
    lam, mu = 0.18, 0.01
    def tc_val(n: int, omega: int, alpha: int, th: float) -> float:
        u = math.log2(th)
        an = lam * u + mu * u * u
        if an >= 1.0:
            return float(alpha)
        return n / (omega + an * (n / alpha - omega))

    c4 = {
        "C5": tc_val(5, 2, 2, VARTHETA_C5),
        "C7": tc_val(7, 2, 3, VARTHETA_C7),
        "Cbar7": tc_val(7, 3, 2, VARTHETA_CBAR7),
        "C5_sq": tc_val(25, 4, 5, VARTHETA_C5 ** 2),
        "C7_sq": tc_val(49, 4, 10, VARTHETA_C7 ** 2),
        "C7_x_Cbar7": tc_val(49, 6, 7, VARTHETA_C7 * VARTHETA_CBAR7),
        "C7_x_C5": tc_val(35, 4, 7, VARTHETA_C7 * VARTHETA_C5),
        "C5_x_Cbar7": tc_val(35, 6, 4, VARTHETA_C5 * VARTHETA_CBAR7),
        "C7_cube": tc_val(343, 8, 33, VARTHETA_C7 ** 3),       # a = 1.203705 >= 1 -> exact 33
        "C7_pow6": tc_val(7 ** 6, 64, 1109, VARTHETA_C7 ** 6), # a = 2.946237 >= 1 -> >= 1109
    }
    r4 = audit_candidate(c4, name="adversarial_9805c248_theta_controlled_repair", tol=Fraction(1, 10**12))
    assert not r4["soundness_passed"] and r4["gate3_passed"]
    assert "ext_submult.C7_pow6_le_C7cube_2" in r4["failed_soundness_checks"]
    assert "forced_product.C7cube_2_ge_1109" in r4["failed_soundness_checks"]
    assert "forced_product.C7cube_2_ge_1118" in r4["failed_soundness_checks"]
    assert "alpha_lb.C7_pow6_ge_1118" in r4["failed_soundness_checks"]
    results.append(r4)

    # Case 5: Same 9805c248 candidate with C7_pow6 OMITTED — proves forced-product rule kills it
    c5 = {k: v for k, v in c4.items() if k != "C7_pow6"}
    r5 = audit_candidate(c5, name="adversarial_9805c248_theta_controlled_no_pow6", tol=Fraction(1, 10**12))
    assert not r5["soundness_passed"]
    assert "forced_product.C7cube_2_ge_1109" in r5["failed_soundness_checks"]
    assert "forced_product.C7cube_2_ge_1118" in r5["failed_soundness_checks"]
    results.append(r5)

    # Case 6: Synthetic deceptive candidate — passes 100% of verify_candidate.py v7,
    #         killed ONLY by ext_submult.C7_x_C5!
    c6 = {
        **anchors,
        "C5": VARTHETA_C5,
        "C7": 3.29,
        "Cbar7": 2.13,
        "C5_sq": 5.0,
        "C7_sq": 10.5,
        "C7_x_Cbar7": 7.0,
        "C7_x_C5": 7.40,       # > 3.29 * sqrt(5) = 7.3566636...
        "C5_x_Cbar7": 4.70,    # <= sqrt(5) * 2.13 = 4.7628248...
        "C7_cube": 34.0,       # 34^2 = 1156 >= 1118, <= 3.29*10.5 = 34.545
        "C7_pow6": 1150.0,     # >= 1118, <= 34^2, <= 10.5^3
    }
    v7_6 = _check_v7_species2(v7_mod, "adversarial_synthetic_passes_v7_fails_C7_x_C5", c6)
    assert v7_6["v7_passed"], f"Expected v7 PASS, got {v7_6}"
    r6 = audit_candidate(c6, name="adversarial_synthetic_passes_v7_fails_C7_x_C5", tol=Fraction(1, 10**12))
    r6["v7_baseline_check"] = v7_6
    assert r6["failed_soundness_checks"] == ["ext_submult.C7_x_C5"], r6["failed_soundness_checks"]
    results.append(r6)

    # Case 7: Synthetic deceptive candidate — passes 100% of verify_candidate.py v7 AND C7_x_C5,
    #         killed by C5_x_Cbar7 <= C5*Cbar7, C7_sq^3 >= 1109/1118, and C7_cube^2 >= 1109/1118!
    c7 = {
        **anchors,
        "C5": VARTHETA_C5,
        "C7": 3.29,
        "Cbar7": 2.13,
        "C5_sq": 5.0,
        "C7_sq": 10.2,         # 10.2^3 = 1061.208 < 1109 < 1118
        "C7_x_Cbar7": 7.0,
        "C7_x_C5": 7.20,       # <= 7.3566636...
        "C5_x_Cbar7": 4.80,    # > sqrt(5) * 2.13 = 4.7628248...
        "C7_cube": 33.0,       # 33^2 = 1089 < 1109 < 1118
    }
    v7_7 = _check_v7_species2(v7_mod, "adversarial_synthetic_passes_v7_fails_C5_x_Cbar7_and_C7sq3", c7)
    assert v7_7["v7_passed"], f"Expected v7 PASS, got {v7_7}"
    r7 = audit_candidate(c7, name="adversarial_synthetic_passes_v7_fails_C5_x_Cbar7_and_C7sq3", tol=Fraction(1, 10**12))
    r7["v7_baseline_check"] = v7_7
    assert not r7["soundness_passed"]
    assert "ext_submult.C5_x_Cbar7" in r7["failed_soundness_checks"]
    assert "forced_product.C7sq_3_ge_1109" in r7["failed_soundness_checks"]
    assert "forced_product.C7cube_2_ge_1109" in r7["failed_soundness_checks"]
    results.append(r7)

    # Case 8: Synthetic sub-alpha violations across C5_sq, C7_sq, C7_cube, C7_x_C5, C5_x_Cbar7
    c8 = {
        "C5": 2.23,
        "C7": 3.12,            # 3.12 * 2.23 = 6.9576 < 7
        "Cbar7": 2.15,
        "C5_sq": 4.9,          # < 5
        "C7_sq": 9.9,          # < 10
        "C7_cube": 31.52,      # the erroneous 9805c248 extrapolation < 33!
        "C7_x_C5": 6.8,        # < 7
        "C5_x_Cbar7": 3.9,     # < 4
        "C7_x_Cbar7": 6.9,     # < 7
    }
    r8 = audit_candidate(c8, name="adversarial_synthetic_sub_alpha_and_9805c248_extrap", tol=Fraction(1, 10**12))
    assert not r8["soundness_passed"]
    for cid in [
        "alpha_lb.C5_sq", "alpha_lb.C7_sq", "alpha_lb.C7_cube",
        "alpha_lb.C7_x_C5", "alpha_lb.C5_x_Cbar7", "alpha_lb.C7_x_Cbar7",
        "forced_product.C7_x_C5_ge_7", "forced_product.C7_3_ge_33",
    ]:
        assert cid in r8["failed_soundness_checks"], f"Missing {cid}"
    results.append(r8)

    return results


def _extract_values_from_file(path: Path) -> dict[str, Any]:
    data = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(data, dict):
        raise ValueError("Candidate JSON must be an object")
    if isinstance(data.get("raw_output"), dict) and isinstance(data["raw_output"].get("values"), dict):
        return data["raw_output"]["values"]
    if isinstance(data.get("values"), dict):
        return data["values"]
    return data


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--candidate", type=Path, help="Optional candidate JSON or gate_result.json to audit")
    parser.add_argument("--json-out", type=Path, help="Optional path to write JSON output")
    args = parser.parse_args()

    t0 = time.monotonic()
    witness_report = verify_all_witnesses_and_cohom()

    if args.candidate is not None:
        raw_vals = _extract_values_from_file(args.candidate)
        audit = audit_candidate(raw_vals, name=str(args.candidate))
        payload = {
            "protocol": "p6_w20_extended_species2_submultiplicativity_audit",
            "mode": "candidate_audit",
            "candidate_file": str(args.candidate),
            "runtime_seconds": round(time.monotonic() - t0, 4),
            "witness_summary": {
                "exact_alphas": {k: v["alpha_exact"] for k, v in witness_report["exact_small_and_cross_product_alphas"].items()},
                "c7_power_sizes": {k: v["size"] for k, v in witness_report["c7_power_witnesses"].items()},
                "all_conflicts_zero": True,
            },
            "audit": audit,
        }
        text = json.dumps(payload, indent=2)
        if args.json_out:
            args.json_out.parent.mkdir(parents=True, exist_ok=True)
            args.json_out.write_text(text + "\n", encoding="utf-8")
        print(text)
        return 0 if audit["soundness_passed"] else 2

    suite_results = run_adversarial_suite()
    summary = {
        "total_cases": len(suite_results),
        "positive_controls_passed_soundness": sum(
            1 for r in suite_results if r["name"].startswith("positive_control") and r["soundness_passed"]
        ),
        "adversarial_cases_caught": sum(
            1 for r in suite_results if r["name"].startswith("adversarial_") and not r["soundness_passed"]
        ),
        "adversarial_cases_total": sum(
            1 for r in suite_results if r["name"].startswith("adversarial_")
        ),
        "v7_evading_cases_caught": sum(
            1 for r in suite_results if r.get("v7_baseline_check", {}).get("v7_passed") and not r["soundness_passed"]
        ),
        "all_suite_assertions_passed": True,
    }
    payload = {
        "protocol": "p6_w20_extended_species2_submultiplicativity_audit",
        "mode": "selftest_suite",
        "runtime_seconds": round(time.monotonic() - t0, 4),
        "summary": summary,
        "witness_verification": witness_report,
        "adversarial_suite": suite_results,
    }
    text = json.dumps(payload, indent=2)
    if args.json_out:
        args.json_out.parent.mkdir(parents=True, exist_ok=True)
        args.json_out.write_text(text + "\n", encoding="utf-8")
    print(text)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
