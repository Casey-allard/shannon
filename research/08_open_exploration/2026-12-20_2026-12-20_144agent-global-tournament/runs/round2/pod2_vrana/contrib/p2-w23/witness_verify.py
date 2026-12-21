#!/usr/bin/env python3
"""Exact/near-exact witness verification helpers for Round-2 audit (agent p2-w23).

Covers:
  * small-graph construction / strong product / cliques / independent sets;
  * PO-2 object phi(G)=1/q(G), q(G)=min_{x in Delta} x^T(I+t A_G)x, t=4/7,
    with exact rational support-enumeration KKT solver for small graphs and
    exact rational evaluation of x^T M x for explicit rational x;
  * PO-1 object C(G)=D_w QSTAB(G)^o cap STAB(G)^o with
    w_v=c4(v)^3*c5(v)^(-2.23), c_j(v)=((I+A)^j)_{vv}; exact rational c4,c5
    and 80-digit Decimal weights; exact rational independent-set checks;
    clique-cover certificate check for QSTAB^o membership.

Only the Python standard library is used here (scipy optional for LP helper).
"""
from __future__ import annotations

from decimal import Decimal, getcontext
from fractions import Fraction
from itertools import combinations

getcontext().prec = 80

TILT = Fraction(4, 7)


# ---------------------------------------------------------------------------
# rational parsing
# ---------------------------------------------------------------------------
def frac(x):
    if isinstance(x, Fraction):
        return x
    if isinstance(x, Decimal):
        return Fraction(x)
    if isinstance(x, bool):
        raise ValueError("bool is not a rational")
    if isinstance(x, int):
        return Fraction(x)
    if isinstance(x, str):
        return Fraction(x)
    if isinstance(x, float):
        return Fraction(x)
    if isinstance(x, (list, tuple)) and len(x) == 2:
        return Fraction(int(x[0]), int(x[1]))
    raise ValueError(f"cannot parse rational: {x!r}")


def frac_to_dec(x):
    x = frac(x)
    return Decimal(x.numerator) / Decimal(x.denominator)


# ---------------------------------------------------------------------------
# graphs
# ---------------------------------------------------------------------------
def cycle(n):
    A = [[False] * n for _ in range(n)]
    for i in range(n):
        A[i][(i + 1) % n] = True
        A[i][(i - 1) % n] = True
    return A


def path(n):
    A = [[False] * n for _ in range(n)]
    for i in range(n - 1):
        A[i][i + 1] = True
        A[i + 1][i] = True
    return A


def complete(n):
    A = [[i != j for j in range(n)] for i in range(n)]
    return A


def empty(n):
    return [[False] * n for _ in range(n)]


def complement(A):
    n = len(A)
    return [[bool(i != j and not A[i][j]) for j in range(n)] for i in range(n)]


def petersen():
    A = [[False] * 10 for _ in range(10)]
    for i in range(5):
        A[i][(i + 1) % 5] = A[(i + 1) % 5][i] = True
        A[5 + i][5 + (i + 2) % 5] = A[5 + (i + 2) % 5][5 + i] = True
        A[i][5 + i] = A[5 + i][i] = True
    return A


def disjoint_union(A, B):
    n, m = len(A), len(B)
    C = [[False] * (n + m) for _ in range(n + m)]
    for i in range(n):
        for j in range(n):
            C[i][j] = A[i][j]
    for i in range(m):
        for j in range(m):
            C[n + i][n + j] = B[i][j]
    return C


def join(A, B):
    n, m = len(A), len(B)
    C = [[True] * (n + m) for _ in range(n + m)]
    for i in range(n + m):
        C[i][i] = False
    for i in range(n):
        for j in range(n):
            C[i][j] = A[i][j]
    for i in range(m):
        for j in range(m):
            C[n + i][n + j] = B[i][j]
    return C


def strong_product(A, B):
    n, m = len(A), len(B)
    C = [[False] * (n * m) for _ in range(n * m)]
    for i in range(n):
        for j in range(m):
            u = i * m + j
            for i2 in range(n):
                for j2 in range(m):
                    v = i2 * m + j2
                    if u == v:
                        continue
                    same_i = i == i2
                    same_j = j == j2
                    if (same_i or A[i][i2]) and (same_j or B[j][j2]):
                        C[u][v] = True
    return C


KNOWN_GRAPHS = {
    "Kbar_2": lambda: empty(2),
    "Kbar_3": lambda: empty(3),
    "Kbar_4": lambda: empty(4),
    "P3": lambda: path(3),
    "C4": lambda: cycle(4),
    "P6": lambda: path(6),
    "C9": lambda: cycle(9),
    "Pet": petersen,
    "Petersen": petersen,
    "C5": lambda: cycle(5),
    "C7": lambda: cycle(7),
    "Cbar7": lambda: complement(cycle(7)),
    "C5_sq": lambda: strong_product(cycle(5), cycle(5)),
    "C7_sq": lambda: strong_product(cycle(7), cycle(7)),
    "C7_x_Cbar7": lambda: strong_product(cycle(7), complement(cycle(7))),
    "K2": lambda: complete(2),
    "K3": lambda: complete(3),
    "K4": lambda: complete(4),
    "2K1": lambda: empty(2),
    "C6": lambda: cycle(6),
    "C13": lambda: cycle(13),
}


def graph_from_obj(obj):
    """Accept: name string, adjacency list, or dict with edges/n/adjacency."""
    if isinstance(obj, str):
        if obj not in KNOWN_GRAPHS:
            raise ValueError(f"unknown graph name {obj!r}")
        return KNOWN_GRAPHS[obj]()
    if isinstance(obj, dict):
        if "adjacency" in obj:
            return [[bool(x) for x in row] for row in obj["adjacency"]]
        if "edges" in obj:
            n = int(obj.get("n", 0))
            edges = obj["edges"]
            if n == 0:
                n = 1 + max((int(v) for e in edges for v in e), default=-1)
            A = [[False] * n for _ in range(n)]
            for e in edges:
                i, j = int(e[0]), int(e[1])
                if i != j:
                    A[i][j] = A[j][i] = True
            return A
        if "A" in obj:
            return graph_from_obj(obj["A"])
    if isinstance(obj, (list, tuple)):
        if obj and isinstance(obj[0], (list, tuple)):
            return [[bool(x) for x in row] for row in obj]
        # edge list
        edges = obj
        n = 1 + max((int(v) for e in edges for v in e), default=-1)
        A = [[False] * n for _ in range(n)]
        for e in edges:
            i, j = int(e[0]), int(e[1])
            if i != j:
                A[i][j] = A[j][i] = True
        return A
    raise ValueError(f"cannot parse graph: {obj!r}")


# ---------------------------------------------------------------------------
# cliques / independent sets (small graphs; bitmask Bron-Kerbosch)
# ---------------------------------------------------------------------------
def maximal_cliques(A):
    n = len(A)
    nbr = [0] * n
    for i in range(n):
        for j in range(n):
            if A[i][j]:
                nbr[i] |= 1 << j
    out = []

    def bk(R, P, X):
        if not P and not X:
            out.append(tuple(i for i in range(n) if R >> i & 1))
            return
        ux = P | X
        best_u, best_cnt = -1, -1
        u = ux
        while u:
            b = u & -u
            v = b.bit_length() - 1
            cnt = (P & nbr[v]).bit_count()
            if cnt > best_cnt:
                best_cnt, best_u = cnt, v
            u &= ~b
        cand = P & ~nbr[best_u] if best_u >= 0 else P
        while cand:
            b = cand & -cand
            v = b.bit_length() - 1
            bk(R | b, P & nbr[v], X & nbr[v])
            P &= ~b
            X |= b
            cand &= ~b

    bk(0, (1 << n) - 1, 0)
    return out


def maximal_independent_sets(A):
    return maximal_cliques(complement(A))


def is_clique(A, S):
    S = list(S)
    return all(A[u][v] for u, v in combinations(S, 2))


def is_independent_set(A, S):
    S = list(S)
    return all(not A[u][v] for u, v in combinations(S, 2))


# ---------------------------------------------------------------------------
# PO-2 exact q(G) for small graphs
# ---------------------------------------------------------------------------
def _solve_linear(M, rhs):
    """Exact Fraction Gaussian elimination; returns solution or None if singular."""
    n = len(M)
    a = [[frac(M[i][j]) for j in range(n)] + [frac(rhs[i])] for i in range(n)]
    for col in range(n):
        piv = None
        for r in range(col, n):
            if a[r][col] != 0:
                piv = r
                break
        if piv is None:
            return None
        a[col], a[piv] = a[piv], a[col]
        pv = a[col][col]
        a[col] = [x / pv for x in a[col]]
        for r in range(n):
            if r != col and a[r][col] != 0:
                f = a[r][col]
                a[r] = [a[r][k] - f * a[col][k] for k in range(n + 1)]
    return [a[i][n] for i in range(n)]


def po2_M(A, t=TILT):
    n = len(A)
    return [[(Fraction(1) if i == j else Fraction(0)) + (frac(t) if A[i][j] else Fraction(0)) for j in range(n)] for i in range(n)]


def po2_q(A, t=TILT, n_limit=12):
    """Exact global q_t(G) by support enumeration + KKT (M_t positive definite for 0<=t<1).

    Returns dict with q (Fraction), x (list[Fraction] length n), support.
    """
    n = len(A)
    if n > n_limit:
        raise ValueError(f"exact_q only for n<={n_limit}, got {n}")
    M = po2_M(A, t)
    t = frac(t)
    assert 0 <= t < 1
    best = None
    for k in range(1, n + 1):
        for S in combinations(range(n), k):
            S = list(S)
            # solve [M_SS, -1; 1^T, 0] [x_S; lam] = [0; 1]
            mk = [[M[i][j] for j in S] + [Fraction(-1)] for i in S]
            mk.append([Fraction(1)] * k + [Fraction(0)])
            rhs = [Fraction(0)] * k + [Fraction(1)]
            sol = _solve_linear(mk, rhs)
            if sol is None:
                continue
            xs = sol[:k]
            lam = sol[k]
            if any(v <= 0 for v in xs):
                continue
            x = [Fraction(0)] * n
            for idx, v in zip(S, xs):
                x[idx] = v
            # KKT for omitted coordinates: (M x)_j >= lam
            ok = True
            for j in range(n):
                if j in S:
                    continue
                g = sum(M[j][i] * x[i] for i in range(n))
                if g < lam:
                    ok = False
                    break
            if not ok:
                continue
            # objective equals lam
            q = lam
            if best is None or q < best[0]:
                best = (q, x, S)
        if best is not None and k >= len(best[2]):
            # supports are enumerated by increasing size; a KKT point is the
            # unique global minimiser (strict convexity), so first found is global
            break
    if best is None:
        raise RuntimeError("no KKT minimiser found")
    return {"q": best[0], "x": best[1], "support": best[2]}


def po2_eval_quad(A, x, t=TILT):
    """Exact x^T (I+tA) x for rational x (must be length n; nonnegative sum 1 not required here)."""
    n = len(A)
    x = [frac(v) for v in x]
    if len(x) != n:
        raise ValueError(f"x length {len(x)} != n {n}")
    q = sum(v * v for v in x)
    for i in range(n):
        for j in range(n):
            if A[i][j]:
                q += frac(t) * x[i] * x[j]
    return q


def po2_check_x(A, x):
    x = [frac(v) for v in x]
    return {
        "length_ok": len(x) == len(A),
        "nonneg": all(v >= 0 for v in x),
        "sum": sum(x, Fraction(0)),
        "simplex": all(v >= 0 for v in x) and sum(x, Fraction(0)) == 1,
    }


# ---------------------------------------------------------------------------
# PO-1 weights and membership
# ---------------------------------------------------------------------------
def _matmul_int(A, B):
    n, m, p = len(A), len(B[0]), len(B)
    return [[sum(A[i][k] * B[k][j] for k in range(p)) for j in range(m)] for i in range(n)]


def _matpow_int(A, k):
    n = len(A)
    R = [[1 if i == j else 0 for j in range(n)] for i in range(n)]
    for _ in range(k):
        R = _matmul_int(R, A)
    return R


def po1_closed_walk_weights(A):
    """Exact integer c4,c5 and high-precision Decimal w_v=c4^3*c5^(-2.23)."""
    n = len(A)
    N = [[(1 if i == j else 0) + (1 if A[i][j] else 0) for j in range(n)] for i in range(n)]
    N4 = _matpow_int(N, 4)
    N5 = _matpow_int(N, 5)
    c4 = [N4[i][i] for i in range(n)]
    c5 = [N5[i][i] for i in range(n)]
    exponent = Decimal(223) / Decimal(100)
    w = []
    for a, b in zip(c4, c5):
        # c4^3 / c5^(223/100), 80-digit Decimal
        val = (Decimal(a) ** 3) / (Decimal(b) ** exponent)
        w.append(val)
    return {"c4": c4, "c5": c5, "w_dec": w}


def po1_stab_violation(A, b):
    """Return (max_sum, maximising independent set) of sum_{v in I} b_v over maximal independent sets."""
    b = [frac(v) for v in b]
    best = (Fraction(0), ())
    for I in maximal_independent_sets(A):
        s = sum((b[v] for v in I), Fraction(0))
        if s > best[0]:
            best = (s, I)
    return best


def po1_clique_cover_lower_bound_weight(A, b_over_w, clique_cover_y=None):
    """Check b_over_w in QSTAB(G)^o.

    If clique_cover_y is supplied as dict clique->Fraction, verify the exact
    fractional clique-cover certificate: y>=0, sum_{K ni v} y_K >= b_v, sum y <=1.
    Otherwise solve the LP min sum y s.t. A_C^T y >= b_over_w, y>=0 with scipy
    (float) and return the optimum/margin.
    """
    n = len(A)
    cliques = [c for c in maximal_cliques(A) if c]
    if clique_cover_y is not None:
        y = {tuple(K): frac(v) for K, v in clique_cover_y.items()}
        nonneg = all(v >= 0 for v in y.values())
        cover = []
        for v in range(n):
            cover.append(sum((val for K, val in y.items() if v in K), Fraction(0)))
        covered = all(cover[v] >= b_over_w[v] for v in range(n))
        total = sum(y.values(), Fraction(0))
        return {
            "exact_certificate": True,
            "y_nonneg": nonneg,
            "cover_slack": [str(cover[v] - b_over_w[v]) for v in range(n)],
            "covered": covered,
            "total": str(total),
            "valid_membership": bool(nonneg and covered and total <= 1),
        }
    # float LP fallback
    try:
        import numpy as np
        from scipy.optimize import linprog
    except Exception as exc:  # noqa: BLE001
        return {"exact_certificate": False, "error": f"scipy unavailable: {exc}"}
    m = len(cliques)
    M = np.zeros((n, m))
    for k, K in enumerate(cliques):
        for v in K:
            M[v, k] = 1.0
    bv = np.array([float(v) for v in b_over_w])
    res = linprog(np.ones(m), A_ub=-M, b_ub=-bv, bounds=(0, None), method="highs")
    if not res.success:
        return {"exact_certificate": False, "lp_success": False, "message": res.message}
    return {
        "exact_certificate": False,
        "lp_success": True,
        "lp_opt_total": float(res.fun),
        "margin_1_minus_opt": float(1.0 - res.fun),
        "in_qstab_o_float": bool(res.fun <= 1.0 + 1e-9),
        "cliques": cliques,
    }


def po1_membership(A, b, clique_cover_y=None):
    """Membership b in C(G)=D_w QSTAB(G)^o cap STAB(G)^o (high-precision on weights)."""
    n = len(A)
    b = [frac(v) for v in b]
    if len(b) != n:
        raise ValueError(f"b length {len(b)} != n {n}")
    nonneg = all(v >= 0 for v in b)
    stab_sum, stab_set = po1_stab_violation(A, b)
    stab_ok = stab_sum <= 1
    wd = po1_closed_walk_weights(A)["w_dec"]
    bw = [frac_to_dec(b[v]) / wd[v] for v in range(n)]
    # exact rational if all w_v rational? check by whether c4^3 / c5^2.23 is approximated; use Decimal bound
    # upper bound on b_v/w_v with Decimal 80 digits: add tiny relative slack 1e-50
    bw_upper = [x * (Decimal(1) + Decimal("1e-50")) for x in bw]
    q = po1_clique_cover_lower_bound_weight(A, bw, clique_cover_y=clique_cover_y)
    if q.get("exact_certificate"):
        qs_ok = q["valid_membership"]
    else:
        qs_ok = bool(q.get("in_qstab_o_float", False))
    return {
        "nonneg": nonneg,
        "stab_max_sum": str(stab_sum),
        "stab_max_set": list(stab_set),
        "stab_float": float(stab_sum),
        "stab_ok": bool(stab_ok),
        "qstab_certificate": q,
        "qstab_ok": qs_ok,
        "in_C": bool(nonneg and stab_ok and qs_ok),
        "weights_dec": [str(x) for x in wd],
    }


def po1_product_stab_max(A, b, B, c):
    """Max of sum b_u c_v over independent sets of A boxtimes B (small products).

    Returns (max_weight Fraction, argmax list of (u,v)).  Enumerates maximal
    independent sets of the product; positive weights => max attained on maximal.
    """
    P = strong_product(A, B)
    m = len(B)
    b = [frac(v) for v in b]
    c = [frac(v) for v in c]
    w = [b[i] * c[j] for i in range(len(A)) for j in range(m)]
    best = (Fraction(0), ())
    for I in maximal_independent_sets(P):
        s = sum((w[v] for v in I), Fraction(0))
        if s > best[0]:
            best = (s, I)
    pairs = [(v // m, v % m) for v in best[1]]
    return {"max_sum": best[0], "argmax": pairs, "n_product": len(P)}


def po1_product_clique_max_after_Dw(A, b, B, c):
    """Max of sum b_u c_v/(w_u w_v) over cliques of A boxtimes B (Decimal)."""
    wA = po1_closed_walk_weights(A)["w_dec"]
    wB = po1_closed_walk_weights(B)["w_dec"]
    bd = [frac_to_dec(x) for x in b]
    cd = [frac_to_dec(x) for x in c]
    best = Decimal(0)
    best_pair = None
    for K in maximal_cliques(A):
        sA = sum((bd[u] / wA[u] for u in K), Decimal(0))
        for L in maximal_cliques(B):
            sB = sum((cd[v] / wB[v] for v in L), Decimal(0))
            val = sA * sB
            if val > best:
                best = val
                best_pair = (K, L)
    return {"max_sum_dec": str(best), "max_sum_float": float(best), "argmax": best_pair}
