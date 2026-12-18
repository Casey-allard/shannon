"""Simulated annealing over sound finite automata on H_6 letters, maximizing the Perron growth rate
of accepted words (restricted to the trim part: reachable from s0 and co-reachable to F).
usage: p02_auto_search.py K iters seed [accept_all(0/1)]"""
import sys, random, math
import numpy as np
sys.path.insert(0, "/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/track_p")
from auto import sound
from hlib import W, LET

K = int(sys.argv[1]); iters = int(sys.argv[2]); random.seed(int(sys.argv[3]))
acc_all = len(sys.argv) > 4 and sys.argv[4] == "1"
F = list(range(K)) if acc_all else [0]


def growth(edges):
    M = np.zeros((K, K))
    for s, a, t in edges:
        M[s, t] += W[a]
    # trim
    R = {0}; ch = True
    while ch:
        ch = False
        for s, a, t in edges:
            if s in R and t not in R:
                R.add(t); ch = True
    C = set(F); ch = True
    while ch:
        ch = False
        for s, a, t in edges:
            if t in C and s not in C:
                C.add(s); ch = True
    T = sorted(R & C)
    if not T:
        return 0.0
    Ms = M[np.ix_(T, T)]
    return max(abs(np.linalg.eigvals(Ms)))


ALL = [(s, a, t) for s in range(K) for a in range(6) for t in range(K)]
cur = set()
# seed: {B,V} loop at state 0
cur = {(0, 0, 0), (0, 2, 0)}
cg = growth(cur); best = (cg, set(cur))
T0 = 2.0
for it in range(iters):
    T = T0 * (1 - it / iters) + 1e-3
    e = random.choice(ALL)
    new = set(cur)
    if e in new:
        new.remove(e)
    else:
        new.add(e)
        # optionally remove a random other edge
        if random.random() < 0.3 and len(new) > 1:
            new.remove(random.choice(sorted(new)))
    if not sound(K, sorted(new), 0, F):
        continue
    g = growth(new)
    if g >= cg or random.random() < math.exp((g - cg) / T):
        cur, cg = new, g
        if g > best[0] + 1e-9:
            best = (g, set(new))
            print(f"it {it} best {g:.6f} edges {len(new)}", flush=True)
g, E = best
print("BEST", g)
for s, a, t in sorted(E):
    print(s, LET[a], t)
