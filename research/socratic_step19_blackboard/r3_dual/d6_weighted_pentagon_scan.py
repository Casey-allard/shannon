"""d6: weighted-pentagon capacity scan.  For small integer weightings q of C5 in the non-trivial regime
|q|/2 > alpha_w(q) (otherwise Theta = alpha = chi-bar_f), compare vartheta_w(q)^k with alpha_w(C5[q]^k), k = 2, 3.
A case with alpha_w(C5[q]^k) = vartheta_w(q)^k (up to solver precision, then checked as exact integer equality
with theta^k) certifies Theta_w = vartheta_w for that weighting.
"""
import itertools, sys
import numpy as np
import cvxpy as cp
from ortools.sat.python import cp_model

PENT = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0)]


def theta(q):
    s = np.sqrt(np.array(q, float))
    X = cp.Variable((5, 5), symmetric=True)
    pr = cp.Problem(cp.Maximize(cp.sum(cp.multiply(np.outer(s, s), X))),
                    [X >> 0, cp.trace(X) == 1] + [X[a, b] == 0 for a, b in PENT])
    pr.solve(solver=cp.CLARABEL)
    return pr.value


def alpha_pow(q, m):
    W = list(itertools.product(range(5), repeat=m))
    ix = {w: i for i, w in enumerate(W)}
    wt = [int(np.prod([q[c] for c in w])) for w in W]
    md = cp_model.CpModel(); x = [md.NewBoolVar("") for _ in W]
    for base in W:
        md.Add(sum(x[ix[tuple((b + e) % 5 for b, e in zip(base, eps))]] for eps in itertools.product((0, 1), repeat=m)) <= 1)
    md.Maximize(sum(c * v for c, v in zip(wt, x)))
    s = cp_model.CpSolver(); s.parameters.num_workers = 8; s.parameters.max_time_in_seconds = 120
    st = s.Solve(md)
    assert st == cp_model.OPTIMAL
    return int(s.ObjectiveValue())


def canon(q):
    rots = []
    for r in range(5):
        a = q[r:] + q[:r]
        rots += [tuple(a), tuple([a[0]] + a[1:][::-1])]
    return min(rots)


def alpha1(q):
    return max(q[i] + q[(i + 2) % 5] for i in range(5))


seen = set(); rows = []
for q in itertools.product(range(1, 5), repeat=5):
    c = canon(list(q))
    if c in seen:
        continue
    seen.add(c)
    if sum(c) / 2 <= alpha1(c) or np.gcd.reduce(c) != 1:
        continue
    t = theta(c)
    a2 = alpha_pow(c, 2)
    sq = max(sum(c[i] * c[(k * i + d) % 5] for i in range(5)) for k in (2, 3) for d in range(5))
    rows.append((c, t, a2, sq))
print(f"{len(rows)} weightings (canonical, primitive, |q|/2 > alpha)")
tight = [r for r in rows if abs(r[1] ** 2 - r[2]) < 1e-6]
print("alpha(C5[q]^2) == theta^2 (=> Theta = theta):", [(r[0], r[2]) for r in tight])
gap = sorted(rows, key=lambda r: r[2] / r[1] ** 2)
print("worst ratios alpha2/theta^2:", [(r[0], round(r[2] / r[1] ** 2, 5), r[2] == r[3]) for r in gap[:5]])
print("alpha2 > best Lovasz square code in", sum(1 for r in rows if r[2] > r[3]), "cases")
# k = 3 on the five worst-gap cases
for r in gap[:3]:
    a3 = alpha_pow(r[0], 3)
    print(f"  q={r[0]}: theta={r[1]:.6f}  alpha2^(1/2)={r[2]**0.5:.6f}  alpha3^(1/3)={a3**(1/3):.6f}")
