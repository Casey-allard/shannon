# Seeded LP ascent: start from tensor products of lower-n maximizers (Q is the n-weighted average
# over product blocks, so products give valid lower bounds on max Q), then ascend.
import numpy as np, sys
from slope_probe import setup, Q, grad, lp_max, search

def ascend(S, p, iters=200):
    q = Q(S, p)
    for _ in range(iters):
        p2 = lp_max(S, grad(S, p) + 1e-9*np.random.default_rng(len(_.__class__.__name__) if False else 0).normal(size=S['N']))
        if p2 is None: break
        q2 = Q(S, p2)
        if q2 <= q + 1e-12: break
        p, q = p2, q2
    return p, q

def run(m, nmax, rand_starts):
    best = {}
    for n in range(1, nmax+1):
        S = setup(m, n)
        cands = []
        for a in range(1, n):
            if a in best and (n-a) in best:
                cands.append(np.kron(best[a][1], best[n-a][1]))
        rng = np.random.default_rng(100*m+n)
        for _ in range(rand_starts.get(n, 0)):
            cands.append(lp_max(S, rng.normal(size=S['N'])))
        bq, bp = -1, None
        for p0 in cands:
            # perturb product seed slightly toward a random vertex to escape stationarity
            for t in (0.0, 0.05):
                p = p0 if t == 0 else (1-t)*p0 + t*lp_max(S, rng.normal(size=S['N']))
                p, q = ascend(S, p)
                if q > bq: bq, bp = q, p
        slope = (S['th']/m)*(2*S['u1'] - bq)
        best[n] = (bq, bp)
        print(f"C{m} n={n}: max Q >= {bq:.6f}  => Lambda_n(u1+) <= {slope:.6f}  [feasible point, HEURISTIC max]  supp={int((bp>1e-9).sum())}", flush=True)

run(5, 4, {1: 10, 2: 40})
run(7, 4, {1: 10, 2: 200, 3: 40, 4: 6})
