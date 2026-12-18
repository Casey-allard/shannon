#!/usr/bin/env python3
"""Wedge C C1: structured (coordinate-permutation-symmetric) search for translation-invariant strict
vector colourings of H_d = C_7^{boxtimes d} (edges negative) in dimension exactly 2^d.

Support S = union of S_d-orbits of frequency classes (mod global sign), total #pairs = 2^{d-1}
(no zero frequency).  For each candidate, LP feasibility: c >= 0, f(z) <= -1 on all edges z.
Clique bound: dimension >= 2^d - 1 (2^d pairwise-obtuse vectors), so 2^d is optimal for
translation-invariant colourings.
"""
import itertools, sys, time
import numpy as np
from scipy.optimize import linprog

def setup(n, d):
    pts = list(itertools.product(range(n), repeat=d))
    neg = lambda s: tuple((-a) % n for a in s)
    canon = lambda s: min(s, neg(s))
    orbits = {}
    for s in pts:
        if not any(s): continue
        key = min(canon(tuple(p)) for p in itertools.permutations(s))
        orbits.setdefault(key, set()).add(canon(s))
    E = [z for z in pts if any(z) and all(min(a, n - a) <= 1 for a in z) and z <= neg(z)]
    return [sorted(o) for o in orbits.values()], E

def feasible(S, E, n):
    A = np.array([[np.cos(2*np.pi*np.dot(s, z)/n) for s in S] for z in E])
    r = linprog(np.zeros(len(S)), A_ub=A, b_ub=-np.ones(len(E)), bounds=[(0, None)]*len(S),
                method="highs")
    return r.status == 0, (r.x if r.status == 0 else None)

def search(n, d, maxhits=5, tl=25):
    orbs, E = setup(n, d)
    target = 2**(d-1)
    by = {}
    for o in orbs: by.setdefault(len(o), []).append(o)
    sizes = sorted(by)
    hits, tested, t0 = [], 0, time.time()
    # enumerate multisets of orbit sizes summing to target, then orbit combos
    def parts(rem, mn):
        if rem == 0: yield []; return
        for s in sizes:
            if s >= mn and s <= rem:
                for p in parts(rem - s, s): yield [s] + p
    for p in parts(target, 1):
        from collections import Counter
        cnt = Counter(p)
        pools = [list(itertools.combinations(range(len(by[s])), k)) for s, k in cnt.items()]
        keys = list(cnt.keys())
        for combo in itertools.product(*pools):
            S = []
            for s, ids in zip(keys, combo):
                for i in ids: S += by[s][i]
            tested += 1
            ok, x = feasible(S, E, n)
            if ok:
                hits.append((S, np.round(x / x.max(), 4).tolist()))
                if len(hits) >= maxhits: break
            if time.time() - t0 > tl: break
        if len(hits) >= maxhits or time.time() - t0 > tl: break
    print(f"C_{n}^{d}: target dim {2**d}, tested {tested} S_d-symmetric supports in "
          f"{time.time()-t0:.1f}s, hits {len(hits)}")
    for S, x in hits[:3]:
        print("   S =", S, " c =", x)
    sys.stdout.flush()
    return hits

if __name__ == "__main__":
    for d, tl in [(2, 5), (3, 10), (4, 40)]:
        search(7, d, tl=tl)
