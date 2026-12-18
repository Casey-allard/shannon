#!/usr/bin/env python3
"""Local search for translation-invariant strict vector colourings of H_d = C_7^{boxtimes d}
with m frequency pairs (dimension 2m).  Score(S) = LP min_t s.t. sum_s c_s cos(2pi s.z/7) <= t on
edges z in {0,+-1}^d\\0 (mod +-), sum c = 1, c>=0.  Feasible <=> t < 0.
Moves: swap a row with the best LP-priced candidate (dual pricing) or a random one."""
import itertools, sys, time
import numpy as np, os
from scipy.optimize import linprog

n = int(os.environ.get('NMOD', '7'))  # NMOD=5: C_5^{boxtimes d} (C_7 -> C_5 hom => svc(C_7^d) <= k^(5)_d)
def setup(d):
    pts = list(itertools.product(range(n), repeat=d))
    neg = lambda s: tuple((-a) % n for a in s)
    reps, seen = [], set()
    for s in pts:
        if not any(s) or s in seen: continue
        seen.add(s); seen.add(neg(s)); reps.append(s)
    E, seen = [], set()
    for z in itertools.product((0, 1, -1), repeat=d):
        if not any(z): continue
        if tuple(-a for a in z) in seen: continue
        seen.add(z); E.append(z)
    R = np.array(reps); Z = np.array(E)
    C = np.cos(2*np.pi*(Z @ R.T % n)/n)      # |E| x |reps|
    return R, Z, C

def lp(Csub):
    e, m = Csub.shape
    # vars c_1..c_m, t ; min t ; Csub c - t <= 0 ; sum c = 1
    A = np.hstack([Csub, -np.ones((e, 1))])
    res = linprog(np.r_[np.zeros(m), 1.0], A_ub=A, b_ub=np.zeros(e),
                  A_eq=np.r_[np.ones(m), 0.0][None, :], b_eq=[1.0],
                  bounds=[(0, None)]*m + [(None, None)], method="highs")
    y = -res.ineqlin.marginals if res.status == 0 else None
    return res.fun, res.x[:m], y

def search(d, m, iters, seed, tlimit):
    rng = np.random.default_rng(seed)
    R, Z, C = setup(d)
    N = len(R)
    S = list(rng.choice(N, m, replace=False))
    t, c, y = lp(C[:, S]); best = (t, list(S)); T = 0.02; t0 = time.time()
    for it in range(iters):
        if time.time()-t0 > tlimit: break
        S2 = list(S)
        i = rng.integers(m)
        if rng.random() < 0.5 and y is not None:
            price = y @ C                     # want small (most negative on weighted edges)
            price[S] = np.inf
            cand = np.argsort(price)[:20]
            S2[i] = cand[rng.integers(len(cand))]
        else:
            j = rng.integers(N)
            while j in S2: j = rng.integers(N)
            S2[i] = j
        t2, c2, y2 = lp(C[:, S2])
        if t2 < t or rng.random() < np.exp(-(t2-t)/T):
            S, t, c, y = S2, t2, c2, y2
            if t < best[0]: best = (t, list(S))
        T *= 0.9995
        if best[0] < -1e-6: break
    return best, R

if __name__ == "__main__":
    d, m, seeds, tl = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4])
    base = int(sys.argv[5]) if len(sys.argv) > 5 else 0
    for sd in range(base, base+seeds):
        (t, S), R = search(d, m, 10**7, sd, tl)
        print(f"d={d} m={m} seed={sd} best t={t:.6f}", [tuple(int(a) for a in R[s]) for s in S]); sys.stdout.flush()
        if t < -1e-6: break
