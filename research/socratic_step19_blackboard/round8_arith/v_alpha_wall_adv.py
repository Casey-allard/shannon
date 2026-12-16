"""Adversarial test of W(j): hill-climb to minimise
   rho(A) = min_{j>k} sum_i (j-e_i)_+ / ((j-k)(m+1/2))   on C_5 and C_7 (claimed >= 1)."""
import random, math, sys
from padic_schatten import smith_vals, cycle_edges
from search_small import randentry
random.seed(11)
res = {}
for nv, c in ((5, 2.5), (7, 3.5)):
    E = sorted(cycle_edges(nv)); m = 14
    best = 9.0; bestev = None
    for p in (2, 3):
        for k in (1, 2, 3):
            def fresh():
                A = [[0] * nv for _ in range(nv)]
                for a in range(nv): A[a][a] = p ** k * random.choice([u for u in range(1, 3 * p) if u % p])
                for (a, b) in E: A[a][b] = randentry(p, m, 5) if random.random() < 0.8 else 0
                return A
            def rho(A):
                ev = smith_vals(A, p, m)
                return min(sum(max(j - e, 0) for e in ev) / ((j - k) * c) for j in range(k + 1, m + 1)), ev
            A = fresh(); s, ev = rho(A)
            for it in range(12000):
                B = [r[:] for r in A]
                a, b = random.choice(E)
                B[a][b] = randentry(p, m, 5) if random.random() < 0.85 else 0
                s2, ev2 = rho(B)
                if s2 <= s or random.random() < math.exp((s - s2) / 0.05):
                    A, s, ev = B, s2, ev2
                    if s < best: best, bestev = s, (p, k, ev)
                if it % 3000 == 2999: A = fresh(); s, ev = rho(A)
    res[nv] = (best, bestev)
    print(f"C_{nv}: smallest rho found = {best:.4f} at (p,k,e) = {bestev}")
assert all(v[0] >= 1 - 1e-9 for v in res.values())
print("NO VIOLATION FOUND")
