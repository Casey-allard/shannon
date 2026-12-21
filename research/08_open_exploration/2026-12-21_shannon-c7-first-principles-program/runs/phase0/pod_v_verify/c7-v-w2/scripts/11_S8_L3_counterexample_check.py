#!/usr/bin/env python3
"""c7-v-w2 independent exact-Fraction verification of the Pod V lead's S8 L3
refutation at t=4/7 (runs/phase0/pod_v_verify/lead/scripts/check_msquad47.py ->
lead/outputs/msquad47_counterexample.json; prior p1a-w1 partial_counterexample).

G = C5[Kbar_2] (10 vertices, 20 edges).  Exact exhaustive support/KKT enumeration:
q_{4/7}(G)=1/4 => phi(G)=4.  The 20-point set {((t,f),(2t,g)): t in Z5, f,g in{0,1}}
is independent in G boxtimes G, so uniform x gives q(G boxtimes G)<=1/20 and
phi(G boxtimes G)>=20>16=phi(G)^2.  Hence phi_t fails L3 at t=4/7.
"""
from fractions import Fraction as F
from itertools import combinations

T = F(4, 7)
n = 10
A = [[0] * n for _ in range(n)]
for i in range(5):
    for f in range(2):
        for j in ((i + 1) % 5, (i - 1) % 5):
            for g in range(2):
                A[i * 2 + f][j * 2 + g] = 1
print("G vertices 10 edges", sum(map(sum, A)) // 2, "(expect 20)")


def solve(M, rhs):
    m = len(M)
    Mx = [list(map(F, M[i])) + [F(rhs[i])] for i in range(m)]
    r = 0
    piv = []
    for c in range(m):
        p = None
        for i in range(r, m):
            if Mx[i][c] != 0:
                p = i
                break
        if p is None:
            continue
        Mx[r], Mx[p] = Mx[p], Mx[r]
        pv = Mx[r][c]
        Mx[r] = [v / pv for v in Mx[r]]
        for i in range(m):
            if i != r and Mx[i][c] != 0:
                fac = Mx[i][c]
                Mx[i] = [a - fac * b for a, b in zip(Mx[i], Mx[r])]
        piv.append(c)
        r += 1
        if r == m:
            break
    if r < m:
        return None
    x = [F(0)] * m
    for i, c in enumerate(piv):
        x[c] = Mx[i][m]
    return x


W = [[(F(1) if i == j else F(0)) + T * A[i][j] for j in range(n)] for i in range(n)]
best = None
bestx = None
bestS = None
counts = {"interior": 0, "singular": 0, "other": 0}
for k in range(1, n + 1):
    for S in combinations(range(n), k):
        M = []
        for i in S:
            M.append([W[i][j] for j in S] + [F(-1)])
        M.append([F(1)] * k + [F(0)])
        rhs = [F(0)] * k + [F(1)]
        sol = solve(M, rhs)
        if sol is None:
            counts["singular"] += 1
            continue
        xs = sol[:k]
        if all(v > 0 for v in xs):
            counts["interior"] += 1
            val = sum(xs[a] * W[S[a]][S[b]] * xs[b] for a in range(k) for b in range(k))
            if best is None or val < best:
                best, bestx, bestS = val, xs, S
        else:
            counts["other"] += 1
print("support-enumeration counts:", counts)
print("q_{4/7}(G) =", best, "=", float(best), " phi(G) =", 1 / best)
print("witness support:", bestS, " x:", [str(v) for v in bestx])
assert best == F(1, 4)

S20 = []
for t in range(5):
    for f in range(2):
        for g in range(2):
            S20.append((t * 2 + f, (2 * t % 5) * 2 + g))
assert len(set(S20)) == 20


def adjG(v, w):
    i, f = divmod(v, 2)
    j, g = divmod(w, 2)
    return (i - j) % 5 in (1, 4)


def adjG2(p, q):
    (a, b), (c, d) = p, q
    if p == q:
        return False
    return (a == c or adjG(a, c)) and (b == d or adjG(b, d))


bad = [(a, b) for a, b in combinations(range(20), 2) if adjG2(S20[a], S20[b])]
print("independent 20-set in G boxtimes G:", len(bad) == 0, "edges among it:", len(bad))
assert len(bad) == 0
qG2_val = F(1, 20) + (F(8, 7) * len(bad)) / F(400)
print("explicit candidate q(G boxtimes G) <= uniform-on-20 value =", qG2_val, "=", float(qG2_val))
print("phi(G boxtimes G) >= 20 > 16 = phi(G)^2 ; violation factor >= 20/16 = 5/4")
assert qG2_val < F(1, 16)
print("RESULT: L3 FAILS EXACTLY AT t=4/7 for phi_t (independent of L2).")
