"""Exact rational quadratic minimization on the probability simplex.

Used for:
  * MS-QUAD-47 / phi_t refutation: q_t(G) = min_{x in Delta} x^T (I + t A_G) x.
  * Pod E entropy calibration: m_n(s) = min_{p in Delta(V_n)} p^T W_s^{\\otimes n} p.
  * exact m_1(3/5) for C7.

All arithmetic is Fraction; support enumeration over KKT systems gives an exact
global optimum whenever every KKT support matrix is nonsingular (reported).
"""
from __future__ import annotations

from fractions import Fraction
from itertools import combinations

F = Fraction


def solve_linear_q(A, b):
    """Exact Gaussian elimination over Q. Returns x or None if singular."""
    n = len(A)
    M = [[F(v) for v in row] + [F(b[i])] for i, row in enumerate(A)]
    r = 0
    pivots = []
    for c in range(n):
        p = None
        for i in range(r, n):
            if M[i][c] != 0:
                p = i
                break
        if p is None:
            continue
        M[r], M[p] = M[p], M[r]
        pv = M[r][c]
        M[r] = [v / pv for v in M[r]]
        for i in range(n):
            if i != r and M[i][c] != 0:
                fac = M[i][c]
                M[i] = [a - fac * bb for a, bb in zip(M[i], M[r])]
        pivots.append(c)
        r += 1
        if r == n:
            break
    if r < n:
        return None
    x = [F(0)] * n
    for i, c in enumerate(pivots):
        x[c] = M[i][n]
    return x


def quadratic_form_q(W, x):
    n = len(x)
    total = F(0)
    for i in range(n):
        xi = x[i]
        if xi == 0:
            continue
        row = W[i]
        for j in range(n):
            if x[j] != 0:
                total += xi * row[j] * x[j]
    return total


def min_quadratic_simplex_q(W, max_n_for_enumeration: int = 12):
    """Exact minimizer of x^T W x over the simplex, by enumerating KKT supports.

    W must be a symmetric rational matrix.  For each nonempty support S the
    KKT system  W_SS x - lam 1 = 0,  sum x = 1  is solved exactly; feasible
    strictly-positive solutions are candidate minimizers, and every face is a
    support in the enumeration.  Returns best value, witness and counts.
    """
    n = len(W)
    if n > max_n_for_enumeration:
        raise ValueError(f"support enumeration limited to n<= {max_n_for_enumeration}")
    # symmetry check
    for i in range(n):
        for j in range(i + 1, n):
            if F(W[i][j]) != F(W[j][i]):
                raise ValueError("W must be symmetric")
    best = None
    best_info = None
    counts = {"nonsingular_stationary": 0, "interior_feasible": 0, "singular": 0,
              "supports_enumerated": 0}
    for k in range(1, n + 1):
        for S in combinations(range(n), k):
            counts["supports_enumerated"] += 1
            M = []
            for i in S:
                M.append([F(W[i][j]) for j in S] + [F(-1)])
            M.append([F(1)] * k + [F(0)])
            rhs = [F(0)] * k + [F(1)]
            sol = solve_linear_q(M, rhs)
            if sol is None:
                counts["singular"] += 1
                continue
            counts["nonsingular_stationary"] += 1
            xs = sol[:k]
            if all(v > 0 for v in xs):
                counts["interior_feasible"] += 1
                xfull = [F(0)] * n
                for ii, i in enumerate(S):
                    xfull[i] = xs[ii]
                val = quadratic_form_q(W, xfull)
                if best is None or val < best:
                    best = val
                    best_info = {"support": [int(i) for i in S],
                                 "x": [str(v) for v in xs],
                                 "value": str(val)}
    return {"value": best, "witness": best_info, "counts": counts}


def phi_t_matrix(G, t):
    """W = I + t A(G) as a Fraction matrix for Graph G."""
    t = F(t)
    n = G.n
    return [[(F(1) if i == j else F(0)) + t * (F(1) if G.has_edge(i, j) else F(0))
             for j in range(n)] for i in range(n)]
