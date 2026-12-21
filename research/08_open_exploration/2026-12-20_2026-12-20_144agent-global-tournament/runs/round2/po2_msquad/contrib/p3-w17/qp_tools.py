#!/usr/bin/env python3
"""Tools for q(G) = min_{x in Delta} x^T (I + (4/7) A_G) x and phi(G)=1/q(G).

Exact rational arithmetic uses the standard-library fractions.Fraction
(sympy is not installed in this environment); numerical search uses numpy.

Graphs are adjacency bitmasks: adj[i] is an int whose j-th bit is 1 iff i~j.
"""
from __future__ import annotations

from fractions import Fraction
import numpy as np

TILT = Fraction(4, 7)
TILT_F = 4.0 / 7.0


# --------------------------------------------------------------------------
# graph constructors
# --------------------------------------------------------------------------
def cycle(n: int) -> list[int]:
    adj = [0] * n
    for i in range(n):
        j = (i + 1) % n
        adj[i] |= 1 << j
        adj[j] |= 1 << i
    return adj


def complement(adj: list[int]) -> list[int]:
    n = len(adj)
    full = ((1 << n) - 1)
    return [full ^ adj[i] ^ (1 << i) for i in range(n)]


def empty_graph(n: int) -> list[int]:
    return [0] * n


def complete_graph(n: int) -> list[int]:
    full = (1 << n) - 1
    return [full ^ (1 << i) for i in range(n)]


def path(n: int) -> list[int]:
    adj = [0] * n
    for i in range(n - 1):
        adj[i] |= 1 << (i + 1)
        adj[i + 1] |= 1 << i
    return adj


def petersen() -> list[int]:
    adj = [0] * 10
    def add(i, j):
        adj[i] |= 1 << j
        adj[j] |= 1 << i
    for i in range(5):
        add(i, (i + 1) % 5)
        add(5 + i, 5 + (i + 2) % 5)
        add(i, 5 + i)
    return adj


def strong(adjG: list[int], adjH: list[int]) -> list[int]:
    """Strong product G boxtimes H; vertex (i,j) -> i*m + j."""
    n, m = len(adjG), len(adjH)
    N = n * m
    out = [0] * N
    for i in range(n):
        for j in range(m):
            v = i * m + j
            bits = 0
            for i2 in range(n):
                g_adj = ((adjG[i] >> i2) & 1) or (i2 == i)
                if not g_adj:
                    continue
                for j2 in range(m):
                    h_adj = ((adjH[j] >> j2) & 1) or (j2 == j)
                    if not h_adj:
                        continue
                    w = i2 * m + j2
                    if w != v:
                        bits |= 1 << w
            out[v] = bits
    return out


def adj_matrix(adj: list[int]) -> np.ndarray:
    n = len(adj)
    A = np.zeros((n, n), dtype=np.float64)
    for i in range(n):
        for j in range(n):
            if (adj[i] >> j) & 1:
                A[i, j] = 1.0
    return A


def edge_list(adj: list[int]) -> list[tuple[int, int]]:
    out = []
    n = len(adj)
    for i in range(n):
        for j in range(i + 1, n):
            if (adj[i] >> j) & 1:
                out.append((i, j))
    return out


def degrees(adj: list[int]) -> list[int]:
    return [bin(a).count("1") for a in adj]


# --------------------------------------------------------------------------
# numerical QP: min over simplex of x^T M x, M = I + t A
# --------------------------------------------------------------------------
def _project_simplex_batch(Y: np.ndarray) -> np.ndarray:
    U = np.sort(Y, axis=0)[::-1]
    css = np.cumsum(U, axis=0)
    r = np.arange(1, Y.shape[0] + 1)[:, None]
    cond = U > (css - 1.0) / r
    rho = np.maximum(cond.sum(axis=0) - 1, 0)
    cols = np.arange(Y.shape[1])
    theta = (css[rho, cols] - 1.0) / (rho + 1.0)
    return np.maximum(Y - theta[None, :], 0.0)


def q_numeric(adj: list[int], n_starts: int = 64, iters: int = 8000,
              seed: int = 12345, extra_starts: list[np.ndarray] | None = None):
    """Deterministic multi-start projected gradient. Returns (q, x, all_vals)."""
    n = len(adj)
    A = adj_matrix(adj)
    M = np.eye(n) + TILT_F * A
    rng = np.random.default_rng(seed)
    cols = [np.ones(n) / n]
    for i in range(n):
        v = np.zeros(n)
        v[i] = 1.0
        cols.append(v)
    if extra_starts:
        for v in extra_starts:
            cols.append(np.asarray(v, dtype=np.float64))
    while len(cols) < n_starts:
        cols.append(rng.dirichlet(np.ones(n)))
    X = np.stack(cols, axis=1).astype(np.float64)
    L = float(np.linalg.eigvalsh(M)[-1]) + 1e-12
    for it in range(iters):
        X = _project_simplex_batch(X - (M @ X) / L)
        if it % 100 == 99:
            vals = np.einsum("ij,ij->j", X, M @ X)
            if np.max(np.abs(M @ X - vals[None, :])) < 1e-12:
                break
    vals = np.einsum("ij,ij->j", X, M @ X)
    k = int(np.argmin(vals))
    return float(vals[k]), X[:, k], vals


def kkt_refine_float(adj: list[int], x: np.ndarray, tol: float = 1e-7):
    """Take support of approximate x, solve stationary equations in float64."""
    n = len(adj)
    A = adj_matrix(adj)
    M = np.eye(n) + TILT_F * A
    S = [i for i in range(n) if x[i] > tol]
    if not S:
        return None
    Ms = M[np.ix_(S, S)]
    try:
        y = np.linalg.solve(Ms, np.ones(len(S)))
    except np.linalg.LinAlgError:
        return None
    tot = float(y.sum())
    if abs(tot) < 1e-15:
        return None
    nu = 1.0 / tot
    xs = nu * y
    if np.min(xs) <= 0:
        return None
    xf = np.zeros(n)
    xf[S] = xs
    mx = M @ xf
    outside_ok = bool(np.all(mx[[i for i in range(n) if i not in S]] >= nu - 1e-9))
    return {"nu": float(nu), "x": xf, "support": S,
            "outside_ok": outside_ok, "min_weight": float(np.min(xs)),
            "f_value": float(xf @ M @ xf)}


# --------------------------------------------------------------------------
# exact rational KKT support enumeration
# --------------------------------------------------------------------------
def solve_linear_fraction(mat: list[list[Fraction]], rhs: list[Fraction]):
    """Gauss-Jordan over Fraction. Returns solution list or None if singular."""
    k = len(mat)
    aug = [list(mat[i]) + [rhs[i]] for i in range(k)]
    for col in range(k):
        piv = None
        for r in range(col, k):
            if aug[r][col] != 0:
                piv = r
                break
        if piv is None:
            return None
        aug[col], aug[piv] = aug[piv], aug[col]
        pv = aug[col][col]
        aug[col] = [v / pv for v in aug[col]]
        for r in range(k):
            if r != col and aug[r][col] != 0:
                f = aug[r][col]
                aug[r] = [aug[r][c] - f * aug[col][c] for c in range(k + 1)]
    return [aug[i][k] for i in range(k)]


def M_entry(adj: list[int], i: int, j: int, t: Fraction = TILT) -> Fraction:
    if i == j:
        return Fraction(1)
    return t if ((adj[i] >> j) & 1) else Fraction(0)


def kkt_candidate_exact(adj: list[int], support: list[int], t: Fraction = TILT):
    """Solve M_SS y = 1 exactly. Return (nu, x_full) if strictly positive
    interior stationary point, else None. Does NOT check outside KKT."""
    n = len(adj)
    k = len(support)
    mat = [[M_entry(adj, support[a], support[b], t) for b in range(k)] for a in range(k)]
    rhs = [Fraction(1)] * k
    y = solve_linear_fraction(mat, rhs)
    if y is None:
        return None
    tot = sum(y)
    if tot == 0:
        return None
    nu = Fraction(1, 1) / tot
    xs = [nu * v for v in y]
    if any(v <= 0 for v in xs):
        return None
    x = [Fraction(0)] * n
    for a, i in enumerate(support):
        x[i] = xs[a]
    return nu, x


def kkt_check_exact(adj: list[int], nu: Fraction, x: list[Fraction], t: Fraction = TILT):
    """Full KKT: Mx >= nu on all coordinates (equality on support)."""
    n = len(adj)
    for i in range(n):
        mx = Fraction(0)
        for j in range(n):
            if x[j] != 0:
                mx += M_entry(adj, i, j, t) * x[j]
        if mx < nu:
            return False
    return True


def q_exact_enum(adj: list[int], t: Fraction = TILT, max_n: int = 14,
                 verbose: bool = False):
    """Exact global q by KKT support enumeration over ALL nonempty supports.

    Every global minimizer of the quadratic over the simplex is a KKT point;
    on its support S (with strictly positive entries) it satisfies
    M_SS x = nu 1, sum x = 1.  Conversely every feasible KKT point has
    f(x)=nu >= q.  Hence q = min over all feasible KKT candidates.
    Returns dict with q, support, x, num_subsets, num_candidates.
    """
    n = len(adj)
    if n > max_n:
        raise ValueError(f"q_exact_enum: n={n} > max_n={max_n}")
    best_nu = None
    best = None
    num_cand = 0
    for mask in range(1, 1 << n):
        support = [i for i in range(n) if (mask >> i) & 1]
        cand = kkt_candidate_exact(adj, support, t)
        if cand is None:
            continue
        nu, x = cand
        if not kkt_check_exact(adj, nu, x, t):
            continue
        num_cand += 1
        if best_nu is None or nu < best_nu:
            best_nu = nu
            best = (support, x)
        if verbose and (best_nu is None or nu == best_nu):
            pass
    if best_nu is None:
        raise RuntimeError("no KKT candidate found")
    support, x = best
    return {
        "q": best_nu,
        "support": support,
        "x": x,
        "num_subsets": (1 << n) - 1,
        "num_candidates": num_cand,
        "all_x_positive": all(v > 0 for v in x),
    }


def exact_frac_str(v: Fraction) -> str:
    return str(v.numerator) if v.denominator == 1 else f"{v.numerator}/{v.denominator}"
