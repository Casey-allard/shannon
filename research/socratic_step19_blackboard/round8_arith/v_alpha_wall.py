"""Seat alpha verification 2: the wall for NON-INTEGRAL p-adic fitting matrices.
For A = (diag of valuation exactly k) + (arbitrary integer entries on edges) on C_{2m+1}^n:
  W(j):  sum_i (j - e_i)_+  >=  (j - k) (m+1/2)^n     for all j > k      [claimed PROVED]
  beta = min_x x^-k sum x^e_i >= (m+1/2)^n                               [follows by hinges]
while the one-copy count #{e_i <= k} may be smaller than (m+1/2)^n.
Also: translation-invariant matrices on C_7^n have #{e_i = e_min} >= 5^n.
"""
import random, itertools, sys
from padic_schatten import smith_vals, beta, cycle_edges

random.seed(7)
def strong_power_edges(n, d):
    verts = list(itertools.product(range(n), repeat=d))
    idx = {v: i for i, v in enumerate(verts)}
    E = set()
    for v in verts:
        for delta in itertools.product((-1, 0, 1), repeat=d):
            if any(delta):
                w = tuple((a + b) % n for a, b in zip(v, delta))
                E.add((idx[v], idx[w]))
    return len(verts), E, verts

def rand_nonint(nv, E, p, k, m, dens):
    A = [[0] * nv for _ in range(nv)]
    for a in range(nv):
        u = random.randrange(1, p ** 4)
        while u % p == 0: u = random.randrange(1, p ** 4)
        A[a][a] = p ** k * u
    for (a, b) in E:
        if random.random() < dens:
            A[a][b] = random.randrange(-p ** 3, p ** 3) * p ** random.choice([0, 0, 0, 1, 2])
    return A

worst = {}
viol = 0
mincount = {}
for (n, d, c, trials) in ((5, 1, 2.5, 3000), (7, 1, 3.5, 3000), (5, 2, 6.25, 150), (7, 2, 12.25, 25)):
    nv, E, _ = strong_power_edges(n, d)
    for t in range(trials):
        p = random.choice([2, 3, 5, 7]); k = random.randint(1, 3); m = 16
        A = rand_nonint(nv, E, p, k, m, random.choice([0.15, 0.4, 0.9]))
        ev = smith_vals(A, p, m)
        for j in range(k + 1, m + 1):
            lhs = sum(max(j - e, 0) for e in ev)
            if lhs < (j - k) * c - 1e-9:
                viol += 1; print("W(j) VIOLATION", n, d, p, k, j, ev)
        b = beta(ev, k, m)[0]
        key = (n, d)
        worst[key] = min(worst.get(key, 1e9), b / c)
        cnt = sum(1 for e in ev if e <= k)
        mincount[key] = min(mincount.get(key, 10 ** 9), cnt)
        if b < c - 1e-7: viol += 1; print("BETA VIOLATION", n, d, p, k, ev, b)
print("hinge-wall violations:", viol)
for key in worst:
    print(f"C_{key[0]}^{key[1]}: min beta/(m+1/2)^n over random non-integral A = {worst[key]:.4f}; "
          f"min one-copy count = {mincount[key]}")

# translation-invariant matrices on C_7 and C_7^2: number of invariants of minimal valuation
bad = 0
for d, need in ((1, 5), (2, 25)):
    nv, E, verts = strong_power_edges(7, d)
    idx = {v: i for i, v in enumerate(verts)}
    for t in range(60 if d == 1 else 12):
        p = random.choice([2, 3, 7]); k = random.randint(0, 3)
        coef = {}
        for delta in itertools.product((-1, 0, 1), repeat=d):
            if any(delta):
                coef[delta] = random.randrange(-40, 40)
        u = random.randrange(1, 50)
        while u % p == 0: u = random.randrange(1, 50)
        coef[tuple([0] * d)] = p ** k * u
        A = [[0] * nv for _ in range(nv)]
        for v in verts:
            for delta, cf in coef.items():
                w = tuple((a + b) % 7 for a, b in zip(v, delta))
                A[idx[w]][idx[v]] = cf
        ev = smith_vals(A, p, 14)
        if all(c % p == 0 for c in coef.values()): continue
        nmin = sum(1 for e in ev if e == ev[0])
        if nmin < need: bad += 1; print("TI VIOLATION", d, p, ev)
print("translation-invariant violations:", bad)
assert viol == 0 and bad == 0
print("ALL CHECKS PASS")
