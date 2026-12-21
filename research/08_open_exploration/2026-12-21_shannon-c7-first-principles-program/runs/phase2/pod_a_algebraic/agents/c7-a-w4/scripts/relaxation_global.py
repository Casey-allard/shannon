#!/usr/bin/env python3
"""Global search of the necessary-constraint spectral relaxation for d=2 and
the d-asymptotic one-large pattern, showing spectral constraints alone are
insufficient for a uniform lower bound G_p(C7)>=theta.

d=2 constraints: six positive top values (rest 0), sum=14, product>=1.
For general d: top 3d values, sum=7d, product=1 (one-large pattern gives
A + (3d-1) eps = 7d, A eps^{3d-1}=1); (1/d)sum sigma^p -> 3 as d->inf.
"""
import json
import sys
import math
import numpy as np
from scipy.optimize import differential_evolution

OUT = sys.argv[1] if len(sys.argv) > 1 else None
PS = [0.02, 0.1, 0.2, 0.35, 0.5]


def d2_relaxed(p):
    def obj(x):
        s = np.concatenate([x, [14.0 - np.sum(x)]])
        if np.any(s < 0):
            return 1e6
        sp = np.sort(s)[::-1]
        prod = np.prod(np.maximum(sp, 1e-300))
        pen = max(0.0, -math.log(prod)) if prod > 0 else 0.0
        return float(np.sum(sp ** p) / 2.0 + 1e4 * pen * pen)
    r = differential_evolution(obj, [(0.0, 14.0)] * 5, seed=11,
                               maxiter=120, popsize=12, tol=1e-9, polish=True)
    s = np.concatenate([r.x, [14.0 - np.sum(r.x)]])
    s = s[s > 1e-9]
    return float(np.sum(s ** p) / 2.0), s


def one_large(d, p):
    """Solve A + (3d-1) A^{-1/(3d-1)} = 7d by bisection."""
    m = 3 * d - 1
    lo, hi = 1e-9, 7.0 * d
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        f = mid + m * mid ** (-1.0 / m) - 7.0 * d
        if f < 0:
            lo = mid
        else:
            hi = mid
    A = 0.5 * (lo + hi)
    eps = A ** (-1.0 / m)
    return float((A ** p + m * eps ** p) / d), A, eps


res = {}
for p in PS:
    v, s = d2_relaxed(p)
    res[str(p)] = dict(d2_relaxed=v, sigma=[float(t) for t in s])
    print(f"p={p}: d=2 global relaxed inf ~ {v:.6f} (theta=3.317667); "
          f"below_theta={v < 3.317667}", flush=True)
print("\nOne-large pattern for general d (necessary constraints only):")
for p in [0.1, 0.5]:
    for d in [2, 4, 10, 50, 200]:
        v, A, eps = one_large(d, p)
        print(f"  p={p} d={d}: relaxed one-large value {v:.6f} (A={A:.3f}, eps={eps:.3f})")
res["asymptotic_note"] = "one-large pattern tends to 3 as d->infinity for every fixed 0<p<1"
if OUT:
    with open(OUT, "w") as f:
        json.dump(res, f, indent=1)
print("DONE")
