#!/usr/bin/env python3
"""Exact independent check of the prior MS-QUAD-47 submultiplicativity refutation
(phi(G)=1/min_{x in Delta} x^T(I+(4/7)A_G)x), relevant to Pod S S8 (phi_t probe).

G = C5[Kbar_2] (blow-up: each C5 vertex replaced by an independent pair).
Claims checked EXACTLY with Fraction arithmetic:
  1. q_{4/7}(G) = 1/4  (exhaustive KKT / support enumeration on 10 vertices)
     hence phi(G)=4.
  2. The 20-point set {((t,f),(2t,g)) : t in Z5, f,g in {0,1}} is an independent
     set in G boxtimes G.
  3. x uniform on that set gives x^T(I+(4/7)A_{G boxtimes G})x = 1/20 < 1/16=q(G)^2,
     so q(G boxtimes G) <= 1/20 and phi(G boxtimes G) >= 20 > 16 = phi(G)^2:
     submultiplicativity FAILS for MS-QUAD-47 at t=4/7.
Run pinned python -B -W error.
"""
from fractions import Fraction as F
import json, hashlib
from itertools import combinations

T = F(4, 7)


def solve(A, b):
    """Exact Gaussian solve of A x = b over Fraction; returns None if singular."""
    n = len(A)
    M = [list(map(F, row)) + [F(b[i])] for i, row in enumerate(A)]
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
                M[i] = [a - fac * b2 for a, b2 in zip(M[i], M[r])]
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


def q_exact(A, t=T):
    """Exact global min of x^T(I+tA)x over simplex by exhaustive support KKT enumeration."""
    n = len(A)
    W = [[(F(1) if i == j else F(0)) + t * F(A[i][j]) for j in range(n)] for i in range(n)]
    best = None
    best_info = None
    counts = {"nonsingular_stationary": 0, "interior_feasible": 0, "singular": 0}
    for k in range(1, n + 1):
        for S in combinations(range(n), k):
            # KKT system: W_SS x - lam*1 = 0 ; sum x = 1
            M = []
            for ii, i in enumerate(S):
                row = [W[i][j] for j in S] + [F(-1)]
                M.append(row)
            M.append([F(1)] * k + [F(0)])
            rhs = [F(0)] * k + [F(1)]
            sol = solve(M, rhs)
            if sol is None:
                counts["singular"] += 1
                continue
            counts["nonsingular_stationary"] += 1
            xs = sol[:k]
            if all(v > 0 for v in xs):
                counts["interior_feasible"] += 1
                val = F(0)
                for ii, i in enumerate(S):
                    for jj, j in enumerate(S):
                        val += xs[ii] * W[i][j] * xs[jj]
                if best is None or val < best:
                    best = val
                    best_info = {"support": [int(i) for i in S],
                                 "x": [str(v) for v in xs], "value": str(val)}
    # singletons (k=1) already included; if all singular fall back to vertices
    return best, best_info, counts


def main():
    out = {}
    # G = C5[Kbar_2]: vertices (t,f), t in Z5, f in {0,1}
    verts = [(t, f) for t in range(5) for f in range(2)]
    idx = {v: i for i, v in enumerate(verts)}
    n = 10
    A = [[0] * n for _ in range(n)]
    for i, (t, f) in enumerate(verts):
        for j, (u, g) in enumerate(verts):
            if i != j and ((t - u) % 5 in (1, 4)):
                A[i][j] = 1
    out["G"] = {"name": "C5[Kbar_2]", "n": n, "edges": sum(sum(r) for r in A) // 2,
                "adjacency": A}
    q, info, counts = q_exact(A)
    out["q_G_exact"] = {"value": str(q), "equals_1_over_4": q == F(1, 4),
                        "witness": info, "kkt_counts": counts}
    assert q == F(1, 4), q
    # independent set of size 20 in G boxtimes G
    pts = []
    for t in range(5):
        for f in range(2):
            for g in range(2):
                pts.append(((t, f), (2 * t % 5, g)))
    assert len(set(pts)) == 20
    # strong product adjacency: (a,b) ~ (a',b') iff a~a' or a=a' (in G with loops for equality)
    # and b~b' or b=b', distinct
    def adjG(v, w):
        (t, f), (u, g) = v, w
        if t == u:
            return False  # different fibres inside same C5 vertex are non-adjacent; equal vertex not distinct
        return (t - u) % 5 in (1, 4)

    def adjS(v, w):
        (a, b), (a2, b2) = v, w
        if v == w:
            return False
        closed1 = (a == a2) or adjG(a, a2)
        closed2 = (b == b2) or adjG(b, b2)
        return closed1 and closed2

    assert len(set(pts)) == 20
    conflicts = 0
    for i in range(20):
        for j in range(i + 1, 20):
            if adjS(pts[i], pts[j]):
                conflicts += 1
    out["independent_set_GxG"] = {"size": 20, "conflicts": conflicts,
                                  "zero_conflict": conflicts == 0,
                                  "points": pts}
    assert conflicts == 0
    # uniform distribution on the independent set gives objective 1/20 exactly
    q_upper = F(1, 20)
    out["q_product_upper_bound"] = {"value": str(q_upper), "less_than_qG_squared": q_upper < q * q}
    out["phi"] = {"phi_G": str(1 / q), "phi_GxG_lower": str(1 / q_upper),
                  "phi_G_squared": str(1 / (q * q)),
                  "submultiplicativity_fails": (1 / q_upper) > (1 / q) * (1 / q),
                  "violation_factor_lower": str((1 / q_upper) / ((1 / q) * (1 / q)))}
    assert out["phi"]["submultiplicativity_fails"]
    # exact values on the calibration graphs (independent of Pod S / prior)
    def cyc(q):
        A = [[0] * q for _ in range(q)]
        for i in range(q):
            A[i][(i + 1) % q] = 1
            A[i][(i - 1) % q] = 1
        return A
    c7 = cyc(7)
    c7bar = [[1 - c7[i][j] if i != j else 0 for j in range(7)] for i in range(7)]
    cal = {}
    for name, AA, expect in [("C5", cyc(5), F(7, 3)), ("C7", c7, F(201, 61)), ("C7bar", c7bar, F(140, 61))]:
        qq, ii, cc = q_exact(AA)
        cal[name] = {"q": str(qq), "phi": str(1 / qq), "support": ii["support"], "matches_expected": (1 / qq == expect)}
        assert 1 / qq == expect, (name, qq)
    out["calibration_phi_4_7"] = cal
    out["conclusion"] = ("MS-QUAD-47 at t=4/7 is refuted on normalization-preserving law L3 "
                         "(strong-product submultiplicativity) by an exact rational counterexample "
                         "(independent of the co-homomorphism-monotonicity refutation): "
                         "phi(G)=4, phi(G boxtimes G)>=20>16=phi(G)^2.")
    with open(__file__, "rb") as fh:
        out["script_sha256"] = hashlib.sha256(fh.read()).hexdigest()
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
