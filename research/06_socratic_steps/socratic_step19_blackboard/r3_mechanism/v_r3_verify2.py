"""r3 independent verifier #2 (no code shared with m4/m9): HiGHS edge-MILP for
 (a) pendant-peeling family H = C5(k+n,k,k,k,k) + N(n)~B  (vertex 0 = B, 5 = N), m = 2, 3, vs Z_m;
 (b) light-pendant family (B weight k), m = 2;  (c) one-shot C5 catalysis alpha_w(C5[w] x C5 x C5)."""
import itertools, numpy as np
from math import comb
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix
def solve(nverts, adjfun, weights_per_coord):
    m = len(weights_per_coord)
    V = list(itertools.product(range(nverts), repeat=m)); n = len(V)
    c = -np.array([np.prod([weights_per_coord[k][v[k]] for k in range(m)]) for v in V], float)
    rows = []
    for i in range(n):
        for j in range(i + 1, n):
            if all(a == b or adjfun(a, b) for a, b in zip(V[i], V[j])): rows.append((i, j))
    A = lil_matrix((len(rows), n))
    for r, (i, j) in enumerate(rows): A[r, i] = 1; A[r, j] = 1
    res = milp(c, constraints=LinearConstraint(A.tocsr(), -np.inf, 1), integrality=np.ones(n), bounds=Bounds(0, 1),
               options={"mip_rel_gap": 0, "time_limit": 3000})
    return round(-res.fun), res.status
def adjH(a, b):
    s = {a, b}; return (len(s) == 2 and ((max(s) < 5 and (a - b) % 5 in (1, 4)) or s == {0, 5}))
def adjC5(a, b): return (a - b) % 5 in (1, 4)
aC5 = [1, 2, 5, 10]
for k in (1, 2, 3):
    for n in (3, 10, 40):
        w = [k + n, k, k, k, k, n]
        for m in (2, 3):
            Z = sum(comb(m, j) * k ** j * aC5[j] * n ** (m - j) for j in range(m + 1))
            a, st = solve(6, adjH, [w] * m)
            print(f"PP family k={k} n={n} m={m}: alpha={a} Z={Z} deficit={Z - a} status={st}", flush=True)
        wl = [k, k, k, k, k, n]; a, st = solve(6, adjH, [wl] * 2)
        print(f"light-pendant k={k} n={n} m=2: alpha={a} (n+2k)^2={(n + 2 * k) ** 2} status={st}", flush=True)
for w in [(60, 50, 50, 50, 50), (37, 19, 8, 8, 26), (4, 4, 4, 4, 3), (20, 10, 10, 10, 20)]:
    a, st = solve(5, adjC5, [w, (1,) * 5, (1,) * 5]); a1, _ = solve(5, adjC5, [w])
    print(f"catalysis w={w}: alpha(C5[w] x C5^2)={a}  5*alpha_w={5 * a1} status={st}", flush=True)
