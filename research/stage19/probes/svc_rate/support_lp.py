#!/usr/bin/env python3
"""LP test: does a given support at dimension D admit an invariant strict colouring?  Used for product supports
(S_a u 0) x (S_b u 0) \\ 0 (all sign combos), e.g. d=3 x d=3 -> d=6, dim 80 = 9^2-1.
usage: support_lp.py  (edit cases below)"""
import sys, itertools
import numpy as np
from scipy.optimize import linprog

def edges(d):
    E, seen = [], set()
    for z in itertools.product((0, 1, -1), repeat=d):
        if not any(z) or tuple(-a for a in z) in seen: continue
        seen.add(z); E.append(z)
    return np.array(E)

def canon_pairs(S):
    out, seen = [], set()
    for s in S:
        s = tuple(a % 7 for a in s); t = tuple((-a) % 7 for a in s)
        if not any(s) or s in seen or t in seen: continue
        seen.add(s); out.append(s)
    return out

def product_support(Sa, Sb):
    A = [tuple([0]*len(Sa[0]))] + [s for s in Sa] + [tuple(-x for x in s) for s in Sa]
    B = [tuple([0]*len(Sb[0]))] + [s for s in Sb] + [tuple(-x for x in s) for s in Sb]
    return canon_pairs([a + b for a in A for b in B])

def lp(d, S):
    Z = edges(d); R = np.array(S)
    A = np.cos(2*np.pi*(Z @ R.T % 7)/7); e, m = A.shape
    res = linprog(np.r_[np.zeros(m), 1.0], A_ub=np.hstack([A, -np.ones((e, 1))]), b_ub=np.zeros(e),
                  A_eq=np.r_[np.ones(m), 0.0][None, :], b_eq=[1.0], bounds=[(0, None)]*m + [(None, None)], method="highs")
    return res.fun, res.x[:m]

if __name__ == "__main__":
    S1 = [(3,)]; S2 = [(1, 3), (3, 1)]; S3 = [(1, 1, 4), (1, 4, 1), (2, 4, 5), (3, 0, 1)]
    for name, Sa, Sb in [("1x1", S1, S1), ("2x1", S2, S1), ("2x2", S2, S2), ("3x1", S3, S1), ("3x2", S3, S2), ("3x3", S3, S3)]:
        S = product_support(Sa, Sb); d = len(S[0])
        t, c = lp(d, S)
        print(f"{name}: d={d} dim={2*len(S)} LP min max_E f (sum c=1) = {t:.6g}  feasible={t < 0}  rate={(2*len(S)+1)**(1/d):.4f}")
