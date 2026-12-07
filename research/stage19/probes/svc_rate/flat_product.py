#!/usr/bin/env python3
"""Flatness of an invariant strict colouring g (support S) of H_d, and the block-product LP.
(1) For support S, LP: g(0)=1, maximise r=eps/M where -M <= g <= -eps on E (homogenise: max eps s.t. g<=-eps, g>=-1, free scale).
    Actually report the best ratio r = eps/M over c>=0 (LP: fix M=1 by g>=-1 on E, maximise eps, then normalise g(0)).
(2) Block-product: F(z^1..z^j) = sum_{T nonempty} w_{|T|} prod_{i in T} g(z^i), support (S u 0)^j, dim (k+1)^j-1.
    F only evaluated on E_{dj}: each block in E_d u {0}; g(block)=1 or in [-M,-eps].  F multilinear+symmetric ->
    check corners (a nonzero blocks, k of them at -M, a-k at -eps).  LP in w>=0 (j variables)."""
import sys, itertools
import numpy as np
from math import comb
from scipy.optimize import linprog
sys.path.insert(0, '.')
from ls_support import setup

def flatness(d, S):
    R, Z, C = setup(d)
    idx = {tuple(int(a) for a in r): i for i, r in enumerate(R)}
    def canon(s):
        s = tuple(a % 7 for a in s); t = tuple((-a) % 7 for a in s)
        return idx[s] if s in idx else idx[t]
    cols = [canon(s) for s in S]
    A = C[:, cols]; e, m = A.shape
    # vars c (m), eps ; max eps ; A c + eps <= 0 ; -A c <= 1
    res = linprog(np.r_[np.zeros(m), -1.0],
                  A_ub=np.vstack([np.hstack([A, np.ones((e, 1))]), np.hstack([-A, np.zeros((e, 1))])]),
                  b_ub=np.r_[np.zeros(e), np.ones(e)], bounds=[(0, None)]*m + [(0, None)], method="highs")
    c = res.x[:m]; g0 = c.sum(); vals = A @ c
    eps, M = -vals.max()/g0, -vals.min()/g0
    return eps, M, c/g0

def block_lp(eps, M, j, margin=1e-9):
    rows = []
    for a in range(1, j+1):
        for k in range(a+1):
            # value: sum_T w_|T| prod_{T cap A} g ; group by t=|T|, b=|T cap A|, split b into bM (at -M) + be
            coef = np.zeros(j)
            for t in range(1, j+1):
                tot = 0.0
                for bM in range(0, k+1):
                    for be in range(0, a-k+1):
                        rest = t - bM - be
                        if rest < 0 or rest > j - a: continue
                        tot += comb(k, bM)*comb(a-k, be)*comb(j-a, rest)*((-M)**bM)*((-eps)**be)
                coef[t-1] = tot
            rows.append(coef)
    A = np.array(rows)
    # normalise: F(0) = sum_t C(j,t) w_t = 1 ; minimise max corner value
    res = linprog(np.r_[np.zeros(j), 1.0], A_ub=np.hstack([A, -np.ones((len(A), 1))]), b_ub=np.zeros(len(A)),
                  A_eq=np.r_[[comb(j, t) for t in range(1, j+1)], 0.0][None, :], b_eq=[1.0],
                  bounds=[(0, None)]*j + [(None, None)], method="highs")
    return res.fun, res.x[:j]

if __name__ == "__main__":
    sols = {1: [(3,)], 2: [(1, 3), (3, 1)], 3: [(1, 1, 4), (1, 4, 1), (2, 4, 5), (3, 0, 1)],
            4: [(0,2,6,3),(3,0,0,1),(3,5,1,3),(0,3,0,0),(3,5,3,1),(0,1,1,4),(3,6,4,5),(1,3,4,5),(3,4,6,0),(0,0,3,1),(3,2,1,4),(1,3,3,1)]}
    for d, S in sols.items():
        eps, M, c = flatness(d, S)
        print(f"d={d} k={2*len(S)} eps={eps:.6g} M={M:.6g} r={eps/M:.6g} c={np.round(c,5)}")
        for j in [2, 3, 4, 6, 8, 12, 16, 24]:
            t, w = block_lp(eps, M, j)
            print(f"   j={j} D={d*j} dim=(k+1)^j-1 rate={(2*len(S)+1)**(1/d):.4f}  LP max corner={t:.3e}")
