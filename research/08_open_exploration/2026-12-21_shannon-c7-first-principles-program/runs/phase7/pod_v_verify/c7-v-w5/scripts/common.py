#!/usr/bin/env python3
"""Standalone audit primitives for Pod V / c7-v-w5.

No imports from any pod or from scripts/calibration_suite.py.  Graph builders,
exact independent-set sanity checks, an exact integer rank routine, and a MILP
maximum-independent-set helper (scipy HiGHS) used only for tiny graphs.
"""
from __future__ import annotations

import itertools
import math
from fractions import Fraction

import numpy as np


# ---------------------------------------------------------------- graph basics
def build_cycle(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int64)
    for i in range(n):
        A[i, (i + 1) % n] = 1
        A[i, (i - 1) % n] = 1
    return A


def build_complement(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return (1 - A - np.eye(n, dtype=np.int64)).astype(np.int64)


def build_g27() -> np.ndarray:
    """Haemers/Schlafli-complement SRG(27,10,1,5) built independently from the
    27 lines of PG(2,4) encoded as the standard 6-symbol Steiner model:
      a_i, b_i (i=0..5), c_ij (0<=i<j<=5); adjacency = lines intersect.
    """
    verts = (
        [("a", i) for i in range(6)]
        + [("b", i) for i in range(6)]
        + [("c", i, j) for i in range(6) for j in range(i + 1, 6)]
    )
    assert len(verts) == 27

    def inter(u, v):
        if u == v:
            return False
        tu, tv = u[0], v[0]
        if tu == "a" and tv == "a":
            return False
        if tu == "b" and tv == "b":
            return False
        if tu == "a" and tv == "b":
            return u[1] != v[1]
        if tu == "b" and tv == "a":
            return u[1] != v[1]
        if tu == "a" and tv == "c":
            return u[1] in (v[1], v[2])
        if tu == "c" and tv == "a":
            return v[1] in (u[1], u[2])
        if tu == "b" and tv == "c":
            return u[1] in (v[1], v[2])
        if tu == "c" and tv == "b":
            return v[1] in (u[1], u[2])
        # c vs c: lines disjoint iff index pairs share no point
        return len({u[1], u[2]} & {v[1], v[2]}) == 0

    A = np.zeros((27, 27), dtype=np.int64)
    for i in range(27):
        for j in range(27):
            if inter(verts[i], verts[j]):
                A[i, j] = 1
    return A


def strong_product(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    n, m = A.shape[0], B.shape[0]
    P = np.kron(A + np.eye(n, dtype=np.int64), B + np.eye(m, dtype=np.int64)) - np.eye(
        n * m, dtype=np.int64
    )
    return (P > 0).astype(np.int64)


def strong_power(A: np.ndarray, k: int) -> np.ndarray:
    assert k >= 1
    out = A.copy()
    for _ in range(k - 1):
        out = strong_product(out, A)
    return out


def is_independent(A: np.ndarray, vertices) -> tuple[bool, int]:
    v = list(vertices)
    if v and isinstance(v[0], tuple):
        # product-graph tuples -> row-major linear index of the strong product
        n = A.shape[0]
        dim = len(v[0])
        base = int(round(n ** (1.0 / dim)))
        assert base ** dim == n
        v = [int(np.ravel_multi_index(t, (base,) * dim)) for t in v]
    if len(set(v)) != len(v):
        return False, -1
    sub = A[np.ix_(v, v)]
    conflicts = int(np.triu(sub, k=1).sum())
    return conflicts == 0, conflicts


# ------------------------------------------------------------- exact routines
def exact_rank_Q(M) -> int:
    """Exact rank over Q by fraction Gaussian elimination."""
    M = [[Fraction(int(x)) for x in row] for row in M]
    rows, cols = len(M), len(M[0])
    r = 0
    for c in range(cols):
        piv = None
        for i in range(r, rows):
            if M[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        pv = M[r][c]
        M[r] = [x / pv for x in M[r]]
        for i in range(rows):
            if i != r and M[i][c] != 0:
                f = M[i][c]
                M[i] = [a - f * b for a, b in zip(M[i], M[r])]
        r += 1
        if r == rows:
            break
    return r


def alpha_milp(A: np.ndarray, time_limit: float = 120.0):
    """Exact alpha(G) and one optimal independent set via scipy HiGHS MILP."""
    from scipy.optimize import Bounds, LinearConstraint, milp
    from scipy.sparse import lil_matrix

    n = A.shape[0]
    edges = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j]]
    if not edges:
        return n, list(range(n)), "optimal"
    C = lil_matrix((len(edges), n), dtype=float)
    for e, (i, j) in enumerate(edges):
        C[e, i] = 1.0
        C[e, j] = 1.0
    C = C.tocsr()
    res = milp(
        c=-np.ones(n),
        integrality=np.ones(n),
        bounds=Bounds(0, 1),
        constraints=LinearConstraint(C, -np.inf, np.ones(len(edges))),
        options={"time_limit": time_limit, "mip_rel_gap": 0.0},
    )
    if res.x is None:
        return None, None, f"failed:{res.message}"
    sol = [i for i, x in enumerate(res.x) if x > 0.5]
    ok, conf = is_independent(A, sol)
    status = "optimal" if res.status == 0 else f"status{res.status}"
    return (int(round(-res.fun)) if ok else None), sol, status if ok else f"invalid:{conf}"


def theta_sdp(A: np.ndarray, solver: str = "CLARABEL"):
    """Lovasz theta: max <J,X> s.t. X psd, tr X = 1, X_ij = 0 on edges."""
    import cvxpy as cp

    n = A.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j]:
                cons.append(X[i, j] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    kwargs = {}
    if solver == "CLARABEL":
        kwargs = {"tol_gap_abs": 1e-11, "tol_gap_rel": 1e-11, "tol_feas": 1e-11, "max_iter": 500}
    prob.solve(solver=solver, **kwargs)
    return float(prob.value), prob.status


def theta_formula_odd_cycle(n: int) -> float:
    c = math.cos(math.pi / n)
    return n * c / (1.0 + c)


if __name__ == "__main__":
    A5, A7 = build_cycle(5), build_cycle(7)
    print("C5 edges", int(A5.sum() // 2), "C7 edges", int(A7.sum() // 2))
    G27 = build_g27()
    print("G27 edges", int(G27.sum() // 2), "deg", sorted(set(G27.sum(1).tolist())))
    print("theta5 sdp", theta_sdp(A5), "formula", math.sqrt(5))
    print("theta7 sdp", theta_sdp(A7), "formula", theta_formula_odd_cycle(7))
    print("theta27 sdp", theta_sdp(G27))
