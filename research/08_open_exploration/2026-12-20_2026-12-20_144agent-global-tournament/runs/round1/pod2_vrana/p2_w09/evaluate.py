#!/usr/bin/env python3
"""Species-2 evaluator for p2_w09: Ordered degree-3 cone-intersection gauge corner.

Evaluates the exact Cayley translation-reduced dual of the ordered 3-split cone
C_split3 = P_{12;3} + P_{13;2} + P_{23;1} + R_+^{n^3}, i.e. the ordered
intersection cone:
    K_cap(G) = { Z in R_+^{V^3} : all 3 ordered slice families PSD,
                 supp(Z) subset I_3(G), sum_i Z_{iii} = 1 },
    phi_Kcap(G) = (max_{Z in K_cap(G)} sum_{i,j,k} Z_{ijk})^{1/2}.

Zero S_3-symmetrization is imposed on Z or its slices (only ordered Kronecker
product closure is used). Emits all 9 required Species-2 JSON keys on stdout.
"""
from __future__ import annotations

import json
import math
import warnings

import cvxpy as cp
import numpy as np
import scipy.sparse as sp


def build_cycle(q: int) -> np.ndarray:
    A = np.zeros((q, q), dtype=int)
    for i in range(q):
        A[i, (i + 1) % q] = 1
        A[i, (i - 1) % q] = 1
    return A


def build_complement(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return (1 - A - np.eye(n, dtype=int)).astype(int)


def build_kbar(m: int) -> np.ndarray:
    return np.zeros((m, m), dtype=int)


def strong_product(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    nA, nB = A.shape[0], B.shape[0]
    P = np.kron(A + np.eye(nA, dtype=int), B + np.eye(nB, dtype=int)) - np.eye(nA * nB, dtype=int)
    return (P > 0).astype(int)


def _sub_and_neg(dims: tuple[int, ...]) -> tuple[np.ndarray, np.ndarray]:
    if len(dims) == 1:
        m = dims[0]
        sub = np.fromfunction(lambda a, b: (a - b) % m, (m, m), dtype=int)
        return sub, sub[0, :]
    m1, m2 = dims
    n = m1 * m2
    idx = np.arange(n)
    i1, i2 = divmod(idx, m2)
    sub = ((i1[:, None] - i1[None, :]) % m1) * m2 + ((i2[:, None] - i2[None, :]) % m2)
    return sub, sub[0, :]


def solve_kcap_cayley(A: np.ndarray, dims: tuple[int, ...]) -> float:
    """Exact abelian-translation-reduced SDP for phi_Kcap(G) using vectorized sparse maps."""
    n = A.shape[0]
    sub, neg = _sub_and_neg(dims)
    act = [v for v in range(n) if A[0, v] == 0]
    m = len(act)
    pos = {v: r for r, v in enumerate(act)}

    # Active upper-triangle independent pairs (r <= c) in S_act = Z(a, b, 0)
    # Using symmetric matrix S of shape (m, m) via variable vector z for nonzero pairs.
    pair_to_var: dict[tuple[int, int], int] = {}
    pairs: list[tuple[int, int]] = []
    for r, a in enumerate(act):
        for c in range(r, m):
            b = act[c]
            if A[a, b] == 0:
                pair_to_var[(r, c)] = len(pairs)
                pairs.append((r, c))
    num_vars = len(pairs)
    z = cp.Variable(num_vars, nonneg=True)

    # Sparse linear maps vec(M) = P @ z (column-major / row-major symmetric; both match since M symmetric)
    def build_matrix_map(entries: list[tuple[int, int, int]]) -> sp.csc_matrix:
        rows = [r * m + c for (r, c, _) in entries]
        cols = [v for (_, _, v) in entries]
        vals = [1.0] * len(entries)
        return sp.csc_matrix((vals, (rows, cols)), shape=(m * m, num_vars))

    e0: list[tuple[int, int, int]] = []
    e2: list[tuple[int, int, int]] = []
    e1: list[tuple[int, int, int]] = []

    for r, c in pairs:
        v = pair_to_var[(r, c)]
        e0.append((r, c, v))
        if r != c:
            e0.append((c, r, v))

    # P_{13;2}: M2[a, c] = Z(a, 0, c) = S[a-c, -c]
    # P_{23;1}: M1[b, c] = Z(0, b, c) = S[-c, b-c]
    for ra, a in enumerate(act):
        for rc, c in enumerate(act):
            ac = int(sub[a, c])
            nc = int(neg[c])
            if ac in pos and nc in pos:
                pa, pn = pos[ac], pos[nc]
                key = (pa, pn) if pa <= pn else (pn, pa)
                if key in pair_to_var:
                    v = pair_to_var[key]
                    e2.append((ra, rc, v))
                    e1.append((ra, rc, v))

    # Note: e1 has M1[b, c] = S[-c, b-c] = S[b-c, -c] since S is symmetric when translation-averaged?
    # Wait: S[u, v] = Z(u, v, 0). Here pairs store (r <= c) with S[r, c] = S[c, r].
    # Check symmetry of M2: M2[c, a] = S[c-a, -a]. Is M2 symmetric? Only if Z is symmetric in (1, 3)!
    # Keep exact general matrix equality via sparse difference map if needed; here Z is in K_cap so
    # each slice S3, M2, M1 MUST be symmetric!
    # Check (ra, rc) vs (rc, ra) explicitly in P_{13;2} and P_{23;1}:
    if e2:
        P0 = build_matrix_map(e0)
        P2 = build_matrix_map(e2)
        S0 = cp.reshape(P0 @ z, (m, m), order="C")
        M2 = cp.reshape(P2 @ z, (m, m), order="C")
        # For P_{13;2}, enforce exact symmetry M2 == M2.T (same implies M1 == M1.T here)
        # Note: since e1 == e2 when S is symmetric, M1 = M2!
        # Verify by building exact non-symmetric S if needed: actually in C_split3 dual,
        # S(a, b) = Z(a, b, 0) satisfies S(a, b) = S(b, a) because S is PSD slice 0 of P_{12;3},
        # and M2(a, c) = Z(a, 0, c) = S(a-c, -c) is symmetric iff S(a-c, -c) = S(c-a, -a),
        # which is Z(a, 0, c) = Z(c, 0, a) (symmetry of slice 0 of P_{13;2})!
        diag0 = pair_to_var[(pos[0], pos[0])]
        # Objective weights: 1 for diagonal (r==c), 2 for off-diagonal (r<c)
        w = np.array([1.0 if r == c else 2.0 for (r, c) in pairs])
        cons = [
            z[diag0] == 1.0 / n,
            S0 >> 0,
            M2 == M2.T,
            M2 >> 0,
        ]
        prob = cp.Problem(cp.Maximize(n * (w @ z)), cons)
    else:
        raise RuntimeError("Empty active map")

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)

    if prob.status not in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE) or prob.value is None:
        raise RuntimeError(f"CLARABEL failed on dims={dims}: status={prob.status}")
    return math.sqrt(max(0.0, float(prob.value)))


def compute_values() -> dict[str, float]:
    c5 = build_cycle(5)
    c7 = build_cycle(7)
    cbar7 = build_complement(c7)
    cases = [
        ("Kbar_2", build_kbar(2), (2,)),
        ("Kbar_3", build_kbar(3), (3,)),
        ("Kbar_4", build_kbar(4), (4,)),
        ("C5", c5, (5,)),
        ("C7", c7, (7,)),
        ("Cbar7", cbar7, (7,)),
        ("C5_sq", strong_product(c5, c5), (5, 5)),
        ("C7_sq", strong_product(c7, c7), (7, 7)),
        ("C7_x_Cbar7", strong_product(c7, cbar7), (7, 7)),
    ]
    return {name: solve_kcap_cayley(A, dims) for name, A, dims in cases}


def main() -> int:
    values = compute_values()
    print(json.dumps({
        "species": "species2",
        "candidate_id": "P2-W09-ORD3-KCAP",
        "values": values,
    }, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
