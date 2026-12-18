"""Seat beta b15.  Idea tested: do y-moving edge flows (a_G != 0, the only source of dual excess by Theorem
beta-5) occur at all among small graphs with irrational theta?  Scan G(n,p) samples, n = 8..11, p in {0.5,0.65,0.8}, restricted to supp y."""
import sys, time
import numpy as np
sys.path.insert(0, "/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/round8_pairs")
from b14_flows import base, spaces

t0 = time.time(); tot = 0; hits = 0; alt = 0; smax = 0
for n in (8, 9, 10, 11):
    for p in (0.5, 0.65, 0.8):
        for seed in range(150):
            rng = np.random.default_rng(1000 * n + int(100 * p) * 7 + seed)
            U = np.triu((rng.random((n, n)) < p).astype(int), 1); A = U + U.T
            try:
                th, y, r, N0 = base(A)
            except Exception:
                continue
            if abs(th - round(th)) < 1e-5:
                continue
            if y.min() < 1e-5:
                sup = [i for i in range(n) if y[i] > 1e-5]
                A = A[np.ix_(sup, sup)]
                try:
                    th2, y, r, N0 = base(A)
                except Exception:
                    continue
                if abs(th2 - th) > 1e-7 or y.min() < 1e-5:
                    continue
            o = spaces(A, y, N0)
            tot += 1; alt += o["dimAlt"] > 0; smax = max(smax, o["dim_s"])
            if o["dim_a"] > 0:
                hits += 1
                if hits <= 6:
                    E = [(i, j) for i in range(A.shape[0]) for j in range(i + 1, A.shape[0]) if A[i, j]]
                    print(f"a != 0: n={A.shape[0]} p={p} seed={seed} theta={th:.6f} rank X={r} |E|={len(E)} dim Alt={o['dimAlt']} dim a={o['dim_a']} dim s={o['dim_s']} sv(Ay)={np.round(o['sva'][:3],4)} edges={E}", flush=True)
print(f"graphs with irrational-looking theta and y>0: {tot}; with Alt_E(U) != 0: {alt}; with a_G != 0: {hits}; max dim s: {smax}; {time.time()-t0:.1f}s")
