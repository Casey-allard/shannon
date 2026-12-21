#!/usr/bin/env python3
"""qcore — exact / numerical core for q(G) = min_{x in Delta} x^T (I + (4/7) A_G) x.

Graphs are given as symmetric 0/1 integer adjacency matrices (numpy int arrays).

Exact arithmetic: Q := 7 M = 7 I + 4 A (integer).  q(G) = q_Q(G) / 7 with
q_Q(G) = min_{x in Delta} x^T Q x.  By KKT, a minimizer supported on S with
Q_SS nonsingular satisfies Q_SS y = 1, x_S = y / (1^T y), mu = 1/(1^T y),
and q_Q = mu, with x_S > 0 and (Q x)_j >= mu for j outside S.  Enumerating all
subsets S gives the exact global minimum for small n.

Numerical: batched projected gradient from many deterministic starts followed
by exact active-set (KKT) refinement on the discovered support.
"""
from __future__ import annotations

import itertools
from fractions import Fraction

import numpy as np

TILT = Fraction(4, 7)
TILT_F = 4.0 / 7.0


# ----------------------------------------------------------------------------
# graph constructors
# ----------------------------------------------------------------------------
def cycle(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=int)
    for i in range(n):
        A[i, (i + 1) % n] = 1
        A[(i + 1) % n, i] = 1
    return A


def path(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=int)
    for i in range(n - 1):
        A[i, i + 1] = A[i + 1, i] = 1
    return A


def complement(A: np.ndarray) -> np.ndarray:
    C = 1 - A
    np.fill_diagonal(C, 0)
    return C


def complete(n: int) -> np.ndarray:
    A = np.ones((n, n), dtype=int)
    np.fill_diagonal(A, 0)
    return A


def empty(n: int) -> np.ndarray:
    return np.zeros((n, n), dtype=int)


def circulant(n: int, gens) -> np.ndarray:
    """Undirected circulant on Z_n with connection set +-gens (gens positive)."""
    A = np.zeros((n, n), dtype=int)
    for i in range(n):
        for g in gens:
            A[i, (i + g) % n] = 1
            A[(i + g) % n, i] = 1
    return A


def cir_generators(n: int):
    """All nonempty undirected step-generator subsets of Z_n (steps 1..floor(n/2))."""
    gens = list(range(1, n // 2 + 1))
    out = []
    for r in range(1, len(gens) + 1):
        for S in itertools.combinations(gens, r):
            out.append(S)
    return out


def strong(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    """Strong product adjacency: (I+A) kron (I+B) - I."""
    n, m = A.shape[0], B.shape[0]
    NA = A + np.eye(n, dtype=int)
    NB = B + np.eye(m, dtype=int)
    return np.kron(NA, NB) - np.eye(n * m, dtype=int)


def Qmat(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return 7 * np.eye(n, dtype=int) + 4 * A.astype(int)


# ----------------------------------------------------------------------------
# exact small-graph solver by support enumeration
# ----------------------------------------------------------------------------
def frac_solve(A, b):
    """Exact Gaussian elimination for square A x = b. Returns list[Fraction] or None."""
    n = len(A)
    M = [[Fraction(int(A[i][j])) for j in range(n)] + [Fraction(int(b[i]))] for i in range(n)]
    for col in range(n):
        piv = None
        for r in range(col, n):
            if M[r][col] != 0:
                piv = r
                break
        if piv is None:
            return None
        M[col], M[piv] = M[piv], M[col]
        pv = M[col][col]
        row = M[col]
        for j in range(col, n + 1):
            row[j] /= pv
        for r in range(n):
            if r != col and M[r][col] != 0:
                f = M[r][col]
                Mr = M[r]
                for j in range(col, n + 1):
                    Mr[j] -= f * row[j]
    return [M[i][n] for i in range(n)]


def exact_q(A: np.ndarray, return_candidates: bool = False) -> dict:
    """Exact global min of x^T (I + (4/7) A) x over the simplex by support enumeration."""
    Q = Qmat(A)
    n = Q.shape[0]
    best = None
    best_info = None
    cands = []
    singular = 0
    sy_zero = 0
    for r in range(1, n + 1):
        for S in itertools.combinations(range(n), r):
            Sl = list(S)
            QS = [[int(Q[i, j]) for j in Sl] for i in Sl]
            y = frac_solve(QS, [1] * r)
            if y is None:
                singular += 1
                continue
            sy = sum(y)
            if sy == 0:
                sy_zero += 1
                continue
            mu = Fraction(1, 1) / sy
            x = [yi / sy for yi in y]
            if any(xi <= 0 for xi in x):
                continue
            ok = True
            for j in range(n):
                if j in Sl:
                    continue
                v = sum(Fraction(int(Q[j, i])) * x[k] for k, i in enumerate(Sl))
                if v < mu:
                    ok = False
                    break
            if not ok:
                continue
            cands.append({"mu_Q": mu, "support": Sl, "x_support": [str(v) for v in x]})
            if best is None or mu < best:
                best = mu
                best_info = (Sl, x)
    if best is None:
        raise ValueError("no feasible KKT point found (should not happen: singleton supports are always KKT at vertices)")
    out = {
        "n": n,
        "q": str(best / 7),
        "q_float": float(best / 7),
        "phi": float(7 / best),
        "support": best_info[0],
        "x_support_exact": [str(v) for v in best_info[1]],
        "n_subsets": 2 ** n - 1,
        "n_singular_subsets": singular,
        "n_sy_zero": sy_zero,
        "n_kkt_candidates": len(cands),
    }
    if return_candidates:
        out["candidates"] = cands
    return out


# ----------------------------------------------------------------------------
# numerical solver + exact active-set refinement
# ----------------------------------------------------------------------------
def project_simplex_batch(Y: np.ndarray) -> np.ndarray:
    U = np.sort(Y, axis=0)[::-1]
    css = np.cumsum(U, axis=0)
    r = np.arange(1, Y.shape[0] + 1)[:, None]
    cond = U > (css - 1.0) / r
    rho = np.maximum(cond.sum(axis=0) - 1, 0)
    theta = (css[rho, np.arange(Y.shape[1])] - 1.0) / (rho + 1.0)
    return np.maximum(Y - theta[None, :], 0.0)


def numeric_minimizers(A: np.ndarray, n_starts: int = 64, iters: int = 6000,
                       seed: int = 20261220, top: int = 8) -> list[dict]:
    """Batched projected gradient; returns the `top` best starts (value, x)."""
    n = A.shape[0]
    M = np.eye(n) + TILT_F * A.astype(float)
    rng = np.random.default_rng(seed)
    cols = [np.ones(n) / n]
    for i in range(n):
        v = np.zeros(n)
        v[i] = 1.0
        cols.append(v)
    # deterministic sparse starts on edges / paths
    for i in range(min(n, 8)):
        v = np.zeros(n)
        v[i] = 0.5
        v[(i + 1) % n] = 0.5
        cols.append(v)
    while len(cols) < n_starts:
        cols.append(rng.dirichlet(np.ones(n) * 0.5))
    X = np.stack(cols[:n_starts], axis=1)
    L = float(np.linalg.eigvalsh(M)[-1]) + 1e-12
    for _ in range(iters):
        X = project_simplex_batch(X - (M @ X) / L)
    vals = np.einsum("ij,ij->j", X, M @ X)
    order = np.argsort(vals)
    return [{"value": float(vals[j]), "x": X[:, j].copy()} for j in order[:top]]


def kkt_from_support(Q: np.ndarray, S):
    """Exact KKT point supported on S (assuming nonsingular Q_SS)."""
    Sl = sorted(S)
    r = len(Sl)
    QS = [[int(Q[i, j]) for j in Sl] for i in Sl]
    y = frac_solve(QS, [1] * r)
    if y is None:
        return None
    sy = sum(y)
    if sy == 0:
        return None
    mu = Fraction(1, 1) / sy
    x = [yi / sy for yi in y]
    return mu, Sl, x


def active_set_refine(A: np.ndarray, support0, max_iter: int = 400) -> dict | None:
    """Exact active-set KKT refinement starting from a support guess.

    Returns exact rational KKT candidate if converged, else None.
    """
    Q = Qmat(A)
    n = Q.shape[0]
    S = set(int(i) for i in support0)
    if not S:
        return None
    seen = set()
    for _ in range(max_iter):
        key = tuple(sorted(S))
        if not S or key in seen:
            return None
        seen.add(key)
        res = kkt_from_support(Q, S)
        if res is None:
            return None
        mu, Sl, x = res
        # If any x_i <= 0, drop the most negative (or zero) coordinate
        neg = [(x[k], Sl[k]) for k in range(len(Sl)) if x[k] <= 0]
        if neg:
            neg.sort()
            S.discard(neg[0][1])
            continue
        # check outside KKT inequalities
        best_viol = None
        for j in range(n):
            if j in S:
                continue
            v = sum(Fraction(int(Q[j, i])) * x[k] for k, i in enumerate(Sl))
            if v < mu:
                gap = mu - v
                if best_viol is None or gap > best_viol[0]:
                    best_viol = (gap, j)
        if best_viol is None:
            xfull = [Fraction(0)] * n
            for k, i in enumerate(Sl):
                xfull[i] = x[k]
            return {
                "q": str(mu / 7),
                "q_float": float(mu / 7),
                "mu_Q": mu,
                "support": Sl,
                "x_exact": [str(v) for v in xfull],
                "x_float": [float(v) for v in xfull],
            }
        S.add(best_viol[1])
    return None


def solve_q(A: np.ndarray, n_starts: int = 32, iters: int = 3500, seed: int = 20261220,
            exact: bool = False) -> dict:
    """Compute q(G).  If exact=True (small n) use exact support enumeration;
    otherwise numeric projected gradient over starts + exact active-set
    refinement of each distinct candidate support."""
    n = A.shape[0]
    if exact:
        r = exact_q(A)
        r["method"] = "exact_support_enumeration"
        return r
    mins = numeric_minimizers(A, n_starts=n_starts, iters=iters, seed=seed,
                              top=min(12, n_starts))
    refined = []
    seen_supp = set()
    for m in mins:
        x = m["x"]
        # try several thresholds to extract supports
        for tol in (1e-3, 1e-6, 1e-9, 1e-12):
            S = [i for i in range(n) if x[i] > tol]
            key = tuple(S)
            if not S or key in seen_supp:
                continue
            seen_supp.add(key)
            r = active_set_refine(A, S)
            if r is not None:
                refined.append(r)
                break
    if refined:
        refined.sort(key=lambda r: r["q_float"])
        best = refined[0]
        out = dict(best)
        out["method"] = "numeric_pg_plus_exact_active_set"
        out["numeric_best"] = mins[0]["value"]
        out["n_distinct_kkt_candidates"] = len(refined)
        out["all_candidate_q"] = sorted(set(r["q"] for r in refined), key=lambda s: float(Fraction(s)))
        return out
    # fallback: numeric only
    return {"method": "numeric_only", "q": None, "q_float": mins[0]["value"],
            "phi": 1.0 / mins[0]["value"], "x_float": [float(v) for v in mins[0]["x"]],
            "numeric_best": mins[0]["value"]}
