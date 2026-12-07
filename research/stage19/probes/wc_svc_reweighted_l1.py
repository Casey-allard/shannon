#!/usr/bin/env python3
r"""Wedge C C1: reweighted-L1 sparse search for translation-invariant strict vector colourings of
H_d = C_7^{boxtimes d} (f < 0 on edges {0,+-1}^d \ 0), d = 2..5.  Reports support size in real
dimensions (2 per frequency pair) and verifies max f on edges < 0 after support restriction + LP
re-solve.  Compare: clique bound 2^d - 1; topological threshold (7/vartheta)^d = 2.109916^d;
umbrella 3^d - 1.
"""
import itertools, sys, time
import numpy as np
from scipy.optimize import linprog

def build(n, d):
    pts = list(itertools.product(range(n), repeat=d))
    neg = lambda s: tuple((-a) % n for a in s)
    reps, seen = [], set()
    for s in pts:
        if not any(s) or s in seen: continue
        seen.add(s); seen.add(neg(s)); reps.append(s)
    E = [z for z in pts if any(z) and all(min(a, n - a) <= 1 for a in z) and z <= neg(z)]
    R = np.array(reps); Z = np.array(E)
    A = np.cos(2*np.pi*(Z @ R.T)/n)
    return reps, A

def lp(A, w):
    r = linprog(w, A_ub=A, b_ub=-np.ones(A.shape[0]), bounds=[(0, None)]*A.shape[1], method="highs")
    return r.x if r.status == 0 else None

def run(n, d, iters=30, tl=20, seeds=3):
    reps, A = build(n, d)
    best = None; t0 = time.time()
    rng = np.random.default_rng(0)
    for sd in range(seeds):
        w = 1 + 0.1*rng.random(A.shape[1])
        for it in range(iters):
            x = lp(A, w)
            supp = np.flatnonzero(x > 1e-7)
            # exact re-check on support
            xs = lp(A[:, supp], np.ones(len(supp)))
            if xs is not None:
                k = 2*len(supp)
                if best is None or k < best[0]:
                    fmax = (A[:, supp] @ xs).max()
                    best = (k, [reps[i] for i in supp], fmax)
            w = 1.0/(x + 1e-3) * (1 + 0.05*rng.random(A.shape[1]))
            if time.time() - t0 > tl: break
        if time.time() - t0 > tl: break
    k, S, fmax = best
    print(f"C_{n}^{d}: best dim {k}  (2^d={2**d}, 2.1099^d={2.109916**d:.2f}, 3^d-1={3**d-1})  "
          f"k^(1/d)={k**(1/d):.4f}  max f/|scale| on edges={fmax:.3f}  {time.time()-t0:.1f}s")
    if k <= 32: print("   S =", S)
    sys.stdout.flush()

if __name__ == "__main__":
    for d, tl in [(2, 3), (3, 6), (4, 15), (5, 30)]:
        run(7, d, tl=tl)
