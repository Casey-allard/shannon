#!/usr/bin/env python3
"""Exact rational KKT-support toolkit for q(G) = min_{x in Delta} x^T (I + (4/7) A_G) x.

All arithmetic is exact (fractions.Fraction / Python integers).  No floating
point is used to decide a value, a support, feasibility, or optimality.

Mathematical basis (proof recorded in README.md):
  Let Q = I + t A_G with t = 4/7 and let x* be a global minimiser over the
  simplex Delta = {x >= 0, sum x = 1}, with support S = { i : x*_i > 0 }.
  KKT gives Q_S x* = c 1_S and sum_{i in S} x*_i = 1 for some c in Q (since
  Q_S and the constraint are rational, the unique solution is rational).
  Second-order necessary optimality gives y^T Q_S y >= 0 for all y with
  support in S and sum y = 0, i.e. Q_S is PSD on the tangent space 1_S^perp.

Conversely, if a support S admits a strictly positive solution x_S of the KKT
system and Q_S is PSD on 1_S^perp, then for every z in the affine hull
{z : sum z = 1, supp z subseteq S} = x_S + T u,
      z^T Q_S z = x_S^T Q_S x_S + u^T (T^T Q_S T) u >= x_S^T Q_S x_S,
so x_S is the exact minimum over that affine hull, hence over the face Delta_S.

Therefore: enumerate all nonempty supports S; keep the strictly positive KKT
solutions with tangent-PSD Hessian; the minimum of their exact rational values
x_S^T Q_S x_S is q(G).  Every such candidate is certified by (i) exact
rational x_S feasible, (ii) exact stationarity Q_S x_S = c 1_S, (iii) exact
PSD of T^T Q_S T by rational symmetric Gaussian elimination (Schur-complement
criterion).  Supports without a strictly positive tangent-PSD KKT point cannot
host a global minimiser in their relative interior, so their minimum lies on
the boundary, which is covered by smaller supports.

Run `python3 -B -W error exact_q.py` for an embedded exact self-test.
"""
from __future__ import annotations

import itertools
from fractions import Fraction
from typing import Iterable

T = Fraction(4, 7)


# --------------------------------------------------------------------------- #
# Basic rational linear algebra
# --------------------------------------------------------------------------- #
def rref_solve(A: list[list[Fraction]], b: list[Fraction]):
    """Solve A z = b over Q.  Returns (status, particular, nullspace_basis).

    status in {"unique", "family", "none"}.  Uses exact Gauss-Jordan (RREF).
    """
    nrows = len(A)
    ncols = len(A[0]) if nrows else 0
    M = [list(A[i]) + [b[i]] for i in range(nrows)]
    pivots: list[int] = []
    r = 0
    for c in range(ncols):
        p = None
        for i in range(r, nrows):
            if M[i][c] != 0:
                p = i
                break
        if p is None:
            continue
        M[r], M[p] = M[p], M[r]
        pv = M[r][c]
        M[r] = [v / pv for v in M[r]]
        for i in range(nrows):
            if i != r and M[i][c] != 0:
                f = M[i][c]
                M[i] = [M[i][j] - f * M[r][j] for j in range(ncols + 1)]
        pivots.append(c)
        r += 1
        if r == nrows:
            break
    for i in range(r, nrows):
        if all(M[i][j] == 0 for j in range(ncols)) and M[i][ncols] != 0:
            return "none", None, None
    particular = [Fraction(0)] * ncols
    for row, c in enumerate(pivots):
        particular[c] = M[row][ncols]
    free = [c for c in range(ncols) if c not in pivots]
    basis = []
    for f in free:
        v = [Fraction(0)] * ncols
        v[f] = Fraction(1)
        for row, c in enumerate(pivots):
            v[c] = -M[row][f]
        basis.append(v)
    if not basis:
        return "unique", particular, []
    return "family", particular, basis


def psd_exact(B: list[list[Fraction]]) -> bool:
    """Exact PSD test for a symmetric rational matrix (Schur complements).

    For a symmetric matrix B: B is PSD iff every diagonal pivot is >= 0 and a
    zero diagonal entry has an all-zero row; positive pivots are eliminated by
    exact Schur complement (which preserves PSD exactly).  No pivoting needed.
    """
    n = len(B)
    if n == 0:
        return True
    A = [list(row) for row in B]
    for i in range(n):
        if any(A[i][j] != A[j][i] for j in range(n)):
            raise ValueError("psd_exact requires a symmetric matrix")
    for i in range(n):
        d = A[i][i]
        if d < 0:
            return False
        if d == 0:
            if any(A[i][j] != 0 for j in range(i + 1, n)):
                return False
            continue
        for j in range(i + 1, n):
            if A[j][i] == 0:
                continue
            f = A[j][i] / d
            for l in range(j, n):
                A[j][l] -= f * A[i][l]
                A[l][j] = A[j][l]
    return True


def tangent_matrix(Q: list[list[Fraction]]) -> list[list[Fraction]]:
    """Return B = T^T Q T in a basis T of the sum-zero subspace 1^perp.

    T has columns e_i - e_{k-1} for i = 0..k-2 (k = size of Q):
        y = (u_0, ..., u_{k-2}, -sum u).
    """
    k = len(Q)
    if k <= 1:
        return []
    B = [[Fraction(0)] * (k - 1) for _ in range(k - 1)]
    for a in range(k - 1):
        for b in range(a, k - 1):
            # (e_a - e_{k-1})^T Q (e_b - e_{k-1})
            val = Q[a][b] - Q[a][k - 1] - Q[k - 1][b] + Q[k - 1][k - 1]
            B[a][b] = val
            B[b][a] = val
    return B


# --------------------------------------------------------------------------- #
# Graph / matrix constructors
# --------------------------------------------------------------------------- #
def adj_matrix(n: int, edges: Iterable[tuple[int, int]]) -> list[list[int]]:
    A = [[0] * n for _ in range(n)]
    for a, b in edges:
        if a == b:
            raise ValueError("loops not allowed in simple graphs")
        A[a][b] = 1
        A[b][a] = 1
    return A


def q_matrix(A: list[list[int]]) -> list[list[Fraction]]:
    n = len(A)
    return [
        [Fraction(1) if i == j else (T if A[i][j] else Fraction(0)) for j in range(n)]
        for i in range(n)
    ]


def eval_q_rational(n: int, edges: Iterable[tuple[int, int]], x: list[Fraction]) -> Fraction:
    """Exact value x^T (I + (4/7) A) x for a rational vector x."""
    if len(x) != n:
        raise ValueError("vector length mismatch")
    if sum(x) != 1:
        raise ValueError(f"sum(x) = {sum(x)} != 1")
    if any(v < 0 for v in x):
        raise ValueError("x not in the simplex")
    A = adj_matrix(n, edges)
    total = Fraction(0)
    for i in range(n):
        total += x[i] * x[i]
        for j in range(i + 1, n):
            if A[i][j]:
                total += 2 * T * x[i] * x[j]
    return total


def complement_edges(n: int, edges: Iterable[tuple[int, int]]) -> list[tuple[int, int]]:
    E = {tuple(sorted(e)) for e in edges}
    return [(i, j) for i in range(n) for j in range(i + 1, n) if (i, j) not in E]


def cycle_edges(n: int) -> list[tuple[int, int]]:
    return [(min(i, (i + 1) % n), max(i, (i + 1) % n)) for i in range(n)]


def path_edges(n: int) -> list[tuple[int, int]]:
    return [(i, i + 1) for i in range(n - 1)]


def complete_edges(n: int) -> list[tuple[int, int]]:
    return [(i, j) for i in range(n) for j in range(i + 1, n)]


def petersen_edges() -> list[tuple[int, int]]:
    E = set()
    for i in range(5):
        E.add(tuple(sorted((i, (i + 1) % 5))))
        E.add(tuple(sorted((5 + i, 5 + (i + 2) % 5))))
        E.add(tuple(sorted((i, 5 + i))))
    return sorted(E)


def strong_product_edges(
    n: int, E1: Iterable[tuple[int, int]], m: int, E2: Iterable[tuple[int, int]]
) -> tuple[int, list[tuple[int, int]]]:
    """Vertices are (i, a) indexed i*m + a.  (i,a) ~ (j,b) iff
    (i == j or i~_G j) and (a == b or a~_H b), distinct vertices."""
    E1s = {tuple(sorted(e)) for e in E1}
    E2s = {tuple(sorted(e)) for e in E2}
    edges: list[tuple[int, int]] = []
    N = n * m
    for i in range(n):
        for j in range(n):
            if i > j:
                continue
            gadj = (i == j) or ((i, j) in E1s)
            if not gadj:
                continue
            for a in range(m):
                for b in range(m):
                    if i == j and a >= b:
                        continue
                    hadj = (a == b) or (tuple(sorted((a, b))) in E2s)
                    if not hadj:
                        continue
                    u = i * m + a
                    v = j * m + b
                    edges.append((min(u, v), max(u, v)))
    edges.sort()
    return N, edges


# --------------------------------------------------------------------------- #
# Exact q(G) by support enumeration
# --------------------------------------------------------------------------- #
def q_exact(
    n: int,
    edges: Iterable[tuple[int, int]],
    collect_candidates: bool = False,
) -> dict:
    """Exact rational q(G) via enumeration of all nonempty supports S.

    Returns a dict containing:
      q (Fraction), minimizer_x (list[Fraction]), support (tuple[int,...]),
      n_supports, n_certified_candidates, best_candidate_details,
      candidates (optional), singular_supports (list), elapsed note not included.
    Raises if a support has a non-unique KKT system (family) that is strictly
    positive & tangent-PSD; the caller can then inspect it explicitly.
    """
    edges = list(edges)
    Qfull = q_matrix(adj_matrix(n, edges))
    best_val: Fraction | None = None
    best_x: list[Fraction] | None = None
    best_S: tuple[int, ...] | None = None
    best_c: Fraction | None = None
    candidates = []
    n_cert = 0
    family_supports = []
    for mask in range(1, 1 << n):
        S = tuple(i for i in range(n) if (mask >> i) & 1)
        k = len(S)
        Q = [[Qfull[S[a]][S[b]] for b in range(k)] for a in range(k)]
        # KKT system:  Q x - c 1 = 0 ;  1^T x = 1   (unknowns x_0..x_{k-1}, c)
        K = []
        for a in range(k):
            K.append(Q[a] + [Fraction(-1)])
        K.append([Fraction(1)] * k + [Fraction(0)])
        rhs = [Fraction(0)] * k + [Fraction(1)]
        status, sol, basis = rref_solve(K, rhs)
        if status == "none":
            continue
        if status == "family":
            # Check whether the affine KKT family contains a strictly positive
            # tangent-PSD point; if so record it for manual/extra handling.
            family_supports.append(
                {"support": S, "particular": sol, "basis": basis}
            )
            continue
        x = sol[:k]
        c = sol[k]
        if any(v <= 0 for v in x):
            continue  # stationary point not in relative interior of face
        if not psd_exact(tangent_matrix(Q)):
            continue  # saddle/maximum on the face; minimum on its boundary
        # Exact cross-checks of stationarity and value.
        for a in range(k):
            lhs = sum(Q[a][b] * x[b] for b in range(k))
            if lhs != c:
                raise AssertionError("exact stationarity check failed")
        val = sum(x[a] * Q[a][b] * x[b] for a in range(k) for b in range(k))
        if val != c:
            raise AssertionError("exact value != multiplier c")
        n_cert += 1
        x_full = [Fraction(0)] * n
        for a, i in enumerate(S):
            x_full[i] = x[a]
        cand = {
            "support": list(S),
            "x_full": [str(v) for v in x_full],
            "q": str(val),
            "q_float": float(val),
        }
        if collect_candidates:
            candidates.append(cand)
        if best_val is None or val < best_val:
            best_val = val
            best_x = x
            best_S = S
            best_c = c
    if family_supports:
        # Conservative fallback: report them so a caller can decide.
        # (For the graphs in this study no such support occurs; see README.)
        raise RuntimeError(
            f"non-unique KKT family supports encountered: {family_supports[:3]}"
        )
    if best_val is None:
        raise RuntimeError("no certified KKT candidate (should be impossible: every face has a minimiser)")
    # Final exact verification that the embedded full vector is feasible and attains q.
    full_x = [Fraction(0)] * n
    for a, i in enumerate(best_S):
        full_x[i] = best_x[a]
    assert sum(full_x) == 1 and all(v >= 0 for v in full_x) and all(best_x)
    assert eval_q_rational(n, edges, full_x) == best_val
    out = {
        "n": n,
        "edges": [list(e) for e in edges],
        "q": str(best_val),
        "q_float": float(best_val),
        "phi": str(1 / best_val),
        "phi_float": float(1 / best_val),
        "minimizer_x": [str(v) for v in full_x],
        "minimizer_x_float": [float(v) for v in full_x],
        "support": list(best_S),
        "n_supports": (1 << n) - 1,
        "n_certified_candidates": n_cert,
    }
    if collect_candidates:
        out["candidates"] = candidates
    return out


def q_upper_bound_from_vector(n: int, edges: Iterable[tuple[int, int]], x: list[Fraction]) -> Fraction:
    """Exact feasible value q(x); since q(G) <= q(x), phi(G) >= 1/q(x)."""
    return eval_q_rational(n, edges, x)


# --------------------------------------------------------------------------- #
# Self-test
# --------------------------------------------------------------------------- #
def _selftest() -> None:
    cases = [
        ("Kbar_3", 3, [], Fraction(1, 3)),
        ("K3", 3, complete_edges(3), Fraction(5, 7)),
        ("C4", 4, cycle_edges(4), Fraction(1, 2)),
        ("C5", 5, cycle_edges(5), Fraction(3, 7)),
        ("C7", 7, cycle_edges(7), Fraction(61, 201)),
        ("Cbar7", 7, complement_edges(7, cycle_edges(7)), Fraction(61, 140)),
    ]
    for name, n, E, expected in cases:
        res = q_exact(n, E)
        got = Fraction(res["q"])
        assert got == expected, f"{name}: got {got}, expected {expected}"
        print(f"selftest {name}: q={got} phi={1/got} support={res['support']} OK")


if __name__ == "__main__":
    _selftest()
