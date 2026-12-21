#!/usr/bin/env python3
"""Exact strong-product verification harness for Pod 6 red-team controls.

Constructs exact 0-1 integer adjacency matrices for:
  - C5^2       (25 vertices, 8-regular, 100 edges)
  - C7^2       (49 vertices, 8-regular, 196 edges)
  - C7 x Cbar7 (49 vertices, 14-regular, 343 edges)
  - C7^3       (343 vertices, 26-regular, 4459 edges)
  - C5^4       (625 vertices, 80-regular, 25000 edges)

and verifies exact zero-conflict independence (and maximality, plus negative
controls) for:
  - C5^2 optimal independent set (size 5)
  - c5_nonlinear_keyed_flat_4d in C5^4 (size 25, non-affine nonlinear control)
  - C7^2 optimal independent set (size 10, Baumert et al. 1971)
  - C7 x Cbar7 canonical diagonal independent set (size 7)
  - C7^3 optimal independent set (size 33, Baumert et al. 1971)

All graph constructions, structural checks, independence checks, maximality
checks, and F_5 affine-span checks use exact integer arithmetic.
"""
from __future__ import annotations

import argparse
import json
import math
import time
from pathlib import Path
from typing import Sequence

import numpy as np

# Exact Baumert et al. (1971) optimal independent set in C_7^{box 2} (alpha = 10)
WITNESS_C7_SQ_10: list[tuple[int, int]] = [
    (0, 2),
    (1, 0),
    (1, 5),
    (2, 3),
    (3, 1),
    (3, 5),
    (4, 3),
    (5, 1),
    (5, 6),
    (6, 4),
]

# Exact Baumert et al. (1971) optimal independent set in C_7^{box 3} (alpha = 33)
WITNESS_C7_CUBE_33: list[tuple[int, int, int]] = [
    (0, 2, 6),
    (0, 3, 1),
    (0, 6, 2),
    (0, 6, 4),
    (1, 0, 0),
    (1, 1, 2),
    (1, 1, 4),
    (1, 3, 4),
    (1, 4, 6),
    (2, 2, 0),
    (2, 3, 2),
    (2, 5, 1),
    (2, 5, 3),
    (2, 6, 5),
    (3, 0, 1),
    (3, 0, 3),
    (3, 1, 5),
    (3, 3, 5),
    (4, 2, 1),
    (4, 2, 3),
    (4, 4, 0),
    (4, 4, 2),
    (4, 5, 4),
    (4, 6, 6),
    (5, 0, 4),
    (5, 2, 6),
    (5, 6, 2),
    (6, 0, 0),
    (6, 1, 2),
    (6, 2, 4),
    (6, 4, 3),
    (6, 4, 5),
    (6, 5, 0),
]


def build_cycle(q: int) -> np.ndarray:
    """Exact 0-1 int8 adjacency matrix of cycle C_q."""
    assert q >= 3
    A = np.zeros((q, q), dtype=np.int8)
    for i in range(q):
        A[i, (i + 1) % q] = 1
        A[i, (i - 1) % q] = 1
    return A


def build_complement(A: np.ndarray) -> np.ndarray:
    """Exact 0-1 int8 adjacency matrix of the complement graph."""
    n = A.shape[0]
    C = (1 - A - np.eye(n, dtype=np.int8)).astype(np.int8)
    return C


def strong_product(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    """Exact 0-1 int8 adjacency matrix of the strong product G ⊠ H."""
    na, nb = A.shape[0], B.shape[0]
    IA = np.eye(na, dtype=np.int8)
    IB = np.eye(nb, dtype=np.int8)
    P = np.kron(A + IA, B + IB) - np.eye(na * nb, dtype=np.int8)
    return (P > 0).astype(np.int8)


def strong_power(A: np.ndarray, d: int) -> np.ndarray:
    """Exact 0-1 int8 adjacency matrix of G^{⊠ d}."""
    assert d >= 1
    out = A.copy()
    for _ in range(d - 1):
        out = strong_product(out, A)
    return out


def verify_graph_structure(
    A: np.ndarray,
    expected_n: int,
    expected_deg: int,
    expected_edges: int,
    factor_adjs: Sequence[np.ndarray],
) -> dict:
    """Verify exact matrix invariants and agreement with direct factor product rule."""
    n = int(A.shape[0])
    assert A.shape == (n, n)
    is_binary = bool(np.all((A == 0) | (A == 1)))
    zero_diag = bool(np.all(np.diag(A) == 0))
    symmetric = bool(np.array_equal(A, A.T))
    degrees = A.astype(np.int64).sum(axis=1)
    is_regular = bool(np.all(degrees == expected_deg))
    edge_count = int(degrees.sum()) // 2

    # Direct coordinate-by-coordinate strong-product check using integer arithmetic.
    # For G_0 ⊠ ... ⊠ G_{d-1}, closed adjacencies are (A_k + I_k).
    dims = [int(F.shape[0]) for F in factor_adjs]
    prod_dim = 1
    for d in dims:
        prod_dim *= d
    assert prod_dim == n

    # Exact closed-neighborhood check via row-wise Kronecker identity:
    # A[i, j] + I[i, j] == prod_k (F_k[i_k, j_k] + I_k[i_k, j_k])
    closed_ok = True
    idx = np.arange(n, dtype=np.int64)
    coords = []
    rem = idx.copy()
    for d in reversed(dims):
        coords.append(rem % d)
        rem //= d
    coords.reverse()

    closed_prod = np.ones((n, n), dtype=np.int8)
    for F, c in zip(factor_adjs, coords):
        Fc = (F + np.eye(F.shape[0], dtype=np.int8)).astype(np.int8)
        closed_prod &= Fc[np.ix_(c, c)]
    expected_A = closed_prod - np.eye(n, dtype=np.int8)
    closed_ok = bool(np.array_equal(A, expected_A))

    ok = (
        n == expected_n
        and is_binary
        and zero_diag
        and symmetric
        and is_regular
        and edge_count == expected_edges
        and closed_ok
    )
    return {
        "ok": ok,
        "vertices": n,
        "expected_vertices": expected_n,
        "degree_regular": is_regular,
        "degree": expected_deg if is_regular else None,
        "min_degree": int(degrees.min()),
        "max_degree": int(degrees.max()),
        "edges": edge_count,
        "expected_edges": expected_edges,
        "binary_01": is_binary,
        "zero_diagonal": zero_diag,
        "symmetric": symmetric,
        "matches_factor_product_rule": closed_ok,
    }


def tuples_to_indices(words: Sequence[Sequence[int]], bases: Sequence[int]) -> list[int]:
    """Encode mixed-radix vertex tuples into canonical Kronecker row indices."""
    indices: list[int] = []
    for w in words:
        assert len(w) == len(bases)
        idx = 0
        for coord, base in zip(w, bases):
            assert 0 <= int(coord) < base
            idx = idx * base + int(coord)
        indices.append(idx)
    return indices


def verify_independent_set_matrix(A: np.ndarray, indices: Sequence[int]) -> dict:
    """Verify exact zero-conflict independence and maximality from adjacency matrix A."""
    n = int(A.shape[0])
    m = len(indices)
    in_range = all(0 <= i < n for i in indices)
    distinct = len(set(indices)) == m
    if not (in_range and distinct):
        return {
            "ok": False,
            "size": m,
            "distinct": distinct,
            "in_range": in_range,
            "conflicts": -1,
            "pairs_checked": m * (m - 1) // 2,
            "is_maximal": False,
            "uncovered_vertices": -1,
        }
    idx = np.asarray(indices, dtype=np.int64)
    sub = A[np.ix_(idx, idx)].astype(np.int64)
    conflicts = int(np.triu(sub, k=1).sum())
    # Exact maximality check: every vertex outside I is adjacent to at least one vertex in I.
    adj_counts = A[:, idx].astype(np.int64).sum(axis=1)
    mask_outside = np.ones(n, dtype=bool)
    mask_outside[idx] = False
    uncovered = int(np.sum(adj_counts[mask_outside] == 0))
    return {
        "ok": conflicts == 0,
        "size": m,
        "distinct": True,
        "in_range": True,
        "conflicts": conflicts,
        "pairs_checked": m * (m - 1) // 2,
        "is_maximal": conflicts == 0 and uncovered == 0,
        "uncovered_vertices": uncovered,
    }


def verify_independent_set_direct_factors(
    words: Sequence[Sequence[int]],
    factor_adjs: Sequence[np.ndarray],
) -> tuple[bool, int]:
    """Independent zero-conflict check directly on factor adjacency matrices."""
    m = len(words)
    if len({tuple(int(x) for x in w) for w in words}) != m:
        return False, -1
    conflicts = 0
    for i in range(m):
        wi = words[i]
        for j in range(i + 1, m):
            wj = words[j]
            adj_all = True
            for F, a, b in zip(factor_adjs, wi, wj):
                if a != b and F[a, b] == 0:
                    adj_all = False
                    break
            if adj_all:
                conflicts += 1
    return conflicts == 0, conflicts


def build_c5_sq_optimal_5() -> list[tuple[int, int]]:
    """Standard optimal independent set {(t, 2t mod 5)} in C_5^{⊠ 2} (size 5)."""
    return [(t, (2 * t) % 5) for t in range(5)]


def build_c5_nonlinear_keyed_flat_4d() -> list[tuple[int, int, int, int]]:
    """Exact 25-vertex nonlinear keyed-flat optimal set in C_5^{⊠ 4}.

    Matches scripts/calibration_suite.py:
      {(u, 2u mod 5, (v + u^2) mod 5, 2v mod 5) : u, v in Z_5}.
    """
    pts: list[tuple[int, int, int, int]] = []
    for u in range(5):
        shift = (u * u) % 5
        for v in range(5):
            pts.append((u, (2 * u) % 5, (v + shift) % 5, (2 * v) % 5))
    return pts


def gf_rank_mod_p(rows: Sequence[Sequence[int]], p: int) -> int:
    """Exact rank over GF(p) via modular Gaussian elimination."""
    if not rows:
        return 0
    mat = [[int(x) % p for x in r] for r in rows]
    nrows = len(mat)
    ncols = len(mat[0])
    rank = 0
    for col in range(ncols):
        pivot = None
        for r in range(rank, nrows):
            if mat[r][col] % p != 0:
                pivot = r
                break
        if pivot is None:
            continue
        mat[rank], mat[pivot] = mat[pivot], mat[rank]
        inv = pow(mat[rank][col], p - 2, p)
        mat[rank] = [(x * inv) % p for x in mat[rank]]
        for r in range(nrows):
            if r != rank and mat[r][col] != 0:
                factor = mat[r][col]
                mat[r] = [(mat[r][c] - factor * mat[rank][c]) % p for c in range(ncols)]
        rank += 1
    return rank


def check_c5_4d_nonlinearity(words: Sequence[tuple[int, int, int, int]]) -> dict:
    """Verify exact F_5 non-linearity (not an affine subspace, not a direct product)."""
    pts = set(words)
    p0 = words[0]
    assert p0 == (0, 0, 0, 0)
    # Check closure under F_5 addition (since (0,0,0,0) in pts, affine <=> linear)
    add_failures = 0
    for a in words:
        for b in words:
            s = tuple((a[k] + b[k]) % 5 for k in range(4))
            if s not in pts:
                add_failures += 1
    shifted = [[(w[k] - p0[k]) % 5 for k in range(4)] for w in words]
    affine_rank_f5 = gf_rank_mod_p(shifted, 5)

    # Check whether the set splits as a Cartesian product S_12 x S_34 over Z_5^2 x Z_5^2
    s12 = {(w[0], w[1]) for w in words}
    s34 = {(w[2], w[3]) for w in words}
    is_block_cartesian_product = (len(s12) * len(s34) == len(pts)) and (
        {(a[0], a[1], b[0], b[1]) for a in s12 for b in s34} == pts
    )

    # Compare against the linear product code {(u, 2u, v, 2v)}
    # Verify distinct (x_2, x_3) fiber sizes and exact non-flatness in x_3 vs (x_1, x_4).
    # In {(u, 2u, v+u^2, 2v)}, x_3 - 3*x_4 = u^2 mod 5 (quadratic!).
    key_values = sorted({((w[2] - 3 * w[3]) % 5) for w in words})
    expected_squares = sorted({(u * u) % 5 for u in range(5)})
    # Wait: 2v * 3 = 6v = v (mod 5), so (v + u^2) - 3*(2v) = u^2 mod 5 exactly!
    exact_quadratic_key = (key_values == expected_squares) and all(
        ((w[2] - 3 * w[3]) % 5) == ((w[0] * w[0]) % 5) for w in words
    )
    return {
        "is_affine_subspace_f5": add_failures == 0,
        "f5_addition_closure_failures": add_failures,
        "f5_affine_rank": affine_rank_f5,
        "is_block_cartesian_product_2x2": is_block_cartesian_product,
        "block1_size": len(s12),
        "block2_size": len(s34),
        "exact_quadratic_key_relation": exact_quadratic_key,
        "key_residues_mod_5": key_values,
    }


def negative_control_mutate(
    A: np.ndarray,
    indices: Sequence[int],
) -> dict:
    """Replace one vertex by a neighbor of another to confirm the verifier rejects conflicts."""
    idx_set = set(indices)
    u = indices[0]
    neighbors = np.flatnonzero(A[u] == 1)
    replacement = None
    for cand in neighbors:
        c = int(cand)
        if c not in idx_set:
            replacement = c
            break
    assert replacement is not None, "Expected at least one outside neighbor for mutation"
    mutated = list(indices[:-1]) + [replacement]
    # If u was the last vertex (impossible for m >= 2), pick indices[1] instead
    if u not in mutated:
        mutated = [u] + list(indices[1:-1]) + [replacement]
    res = verify_independent_set_matrix(A, mutated)
    return {
        "rejected": (not res["ok"]) and (res["conflicts"] >= 1),
        "conflicts_detected": res["conflicts"],
        "mutated_size": res["size"],
    }


def run_harness() -> dict:
    t0 = time.perf_counter()

    # 1. Exact base graphs
    A_C5 = build_cycle(5)
    A_C7 = build_cycle(7)
    A_Cbar7 = build_complement(A_C7)

    # 2. Exact strong products
    A_C5_sq = strong_product(A_C5, A_C5)
    A_C7_sq = strong_product(A_C7, A_C7)
    A_C7_x_Cbar7 = strong_product(A_C7, A_Cbar7)
    A_C7_cube_left = strong_product(A_C7_sq, A_C7)
    A_C7_cube_right = strong_product(A_C7, A_C7_sq)
    associativity_c7_cube = bool(np.array_equal(A_C7_cube_left, A_C7_cube_right))
    A_C7_cube = A_C7_cube_left
    A_C5_4 = strong_product(A_C5_sq, A_C5_sq)

    graphs = {
        "C5_sq": verify_graph_structure(A_C5_sq, 25, 8, 100, (A_C5, A_C5)),
        "C7_sq": verify_graph_structure(A_C7_sq, 49, 8, 196, (A_C7, A_C7)),
        "C7_x_Cbar7": verify_graph_structure(A_C7_x_Cbar7, 49, 14, 343, (A_C7, A_Cbar7)),
        "C7_cube": verify_graph_structure(A_C7_cube, 343, 26, 4459, (A_C7, A_C7, A_C7)),
        "C5_pow4": verify_graph_structure(A_C5_4, 625, 80, 25000, (A_C5, A_C5, A_C5, A_C5)),
    }
    graphs["C7_cube"]["associativity_left_eq_right"] = associativity_c7_cube
    graphs["C7_cube"]["ok"] = graphs["C7_cube"]["ok"] and associativity_c7_cube

    # 3. Exact independent-set witnesses
    w_c5_sq = build_c5_sq_optimal_5()
    w_c5_4 = build_c5_nonlinear_keyed_flat_4d()
    w_c7_sq = WITNESS_C7_SQ_10
    w_c7_x_cbar7 = [(i, i) for i in range(7)]
    w_c7_cube = WITNESS_C7_CUBE_33

    specs = [
        ("C5_sq_5", A_C5_sq, w_c5_sq, (5, 5), (A_C5, A_C5), 5),
        ("c5_nonlinear_keyed_flat_4d_25", A_C5_4, w_c5_4, (5, 5, 5, 5), (A_C5, A_C5, A_C5, A_C5), 25),
        ("C7_sq_10", A_C7_sq, w_c7_sq, (7, 7), (A_C7, A_C7), 10),
        ("C7_x_Cbar7_diag_7", A_C7_x_Cbar7, w_c7_x_cbar7, (7, 7), (A_C7, A_Cbar7), 7),
        ("C7_cube_33", A_C7_cube, w_c7_cube, (7, 7, 7), (A_C7, A_C7, A_C7), 33),
    ]

    witnesses: dict[str, dict] = {}
    neg_controls: dict[str, dict] = {}
    for name, A, words, bases, factors, expected_size in specs:
        idx = tuples_to_indices(words, bases)
        mat_res = verify_independent_set_matrix(A, idx)
        dir_ok, dir_conflicts = verify_independent_set_direct_factors(words, factors)
        ok = (
            mat_res["ok"]
            and mat_res["size"] == expected_size
            and dir_ok
            and dir_conflicts == 0
        )
        entry = {
            **mat_res,
            "expected_size": expected_size,
            "direct_factor_ok": dir_ok,
            "direct_factor_conflicts": dir_conflicts,
            "ok": ok,
        }
        witnesses[name] = entry
        neg_controls[name] = negative_control_mutate(A, idx)

    # 4. Exact nonlinearity verification for c5_nonlinear_keyed_flat_4d
    nonlin = check_c5_4d_nonlinearity(w_c5_4)
    witnesses["c5_nonlinear_keyed_flat_4d_25"]["nonlinearity"] = nonlin
    witnesses["c5_nonlinear_keyed_flat_4d_25"]["ok"] = (
        witnesses["c5_nonlinear_keyed_flat_4d_25"]["ok"]
        and (not nonlin["is_affine_subspace_f5"])
        and (not nonlin["is_block_cartesian_product_2x2"])
        and nonlin["exact_quadratic_key_relation"]
    )

    elapsed_ms = (time.perf_counter() - t0) * 1000.0

    # 5. Summary checks
    all_graphs_ok = all(g["ok"] for g in graphs.values())
    all_witnesses_ok = all(w["ok"] for w in witnesses.values())
    all_neg_ok = all(c["rejected"] for c in neg_controls.values())
    all_ok = all_graphs_ok and all_witnesses_ok and all_neg_ok

    # Reference float metrics (informational only; NOT used for pass/fail)
    theta_c7_val = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    rates_reference = {
        "C5_sq_5_root2": 5.0 ** 0.5,
        "c5_4d_25_root4": 25.0 ** 0.25,
        "C7_sq_10_root2": 10.0 ** 0.5,
        "C7_cube_33_root3": 33.0 ** (1.0 / 3.0),
        "vartheta_C7_ref": theta_c7_val,
        "vartheta_Cbar7_ref": 7.0 / theta_c7_val,
        "vartheta_C7_x_Cbar7_ref": 7.0,
    }

    return {
        "harness": "products_harness",
        "agent": "p6_w07",
        "pod": "pod6_redteam",
        "status": "PASS" if all_ok else "FAIL",
        "all_graphs_ok": all_graphs_ok,
        "all_witnesses_ok": all_witnesses_ok,
        "all_negative_controls_rejected": all_neg_ok,
        "runtime_ms": round(elapsed_ms, 3),
        "arithmetic": "exact integer (int8/int64) for all graph, product, independence, maximality, and GF(5) checks",
        "graphs": graphs,
        "witnesses": witnesses,
        "negative_controls": neg_controls,
        "reference_rates_float": rates_reference,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--json-out", help="optional path to write JSON verification report")
    args = parser.parse_args()

    result = run_harness()
    text = json.dumps(result, indent=2)
    if args.json_out:
        out_path = Path(args.json_out)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(text + "\n", encoding="utf-8")
    print(text)
    return 0 if result["status"] == "PASS" else 1


if __name__ == "__main__":
    raise SystemExit(main())
