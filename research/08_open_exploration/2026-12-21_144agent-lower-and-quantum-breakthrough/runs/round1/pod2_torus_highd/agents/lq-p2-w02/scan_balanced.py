#!/usr/bin/env python3
"""Balanced-diagonal HNF random sampling + best-rmin stats for d=4 and d=6."""
import sys, time, json
from functools import lru_cache
import numpy as np
from torus_lattice import kernel_elements, rmin_of_R

def divisors(n):
    return [k for k in range(1, n + 1) if n % k == 0]

@lru_cache(maxsize=None)
def factor_tuples(M, d, Bmax):
    """All ordered d-tuples with product M and entries in [1,Bmax]."""
    if d == 1:
        return [(M,)] if 1 <= M <= Bmax else []
    out = []
    for x in divisors(M):
        if x > Bmax: break
        rem = M // x
        if rem < 1: continue
        # remaining d-1 factors each <= Bmax and >=1: need rem <= Bmax**(d-1)
        if rem > Bmax ** (d - 1): continue
        for tail in factor_tuples(rem, d - 1, Bmax):
            out.append((x,) + tail)
    return out

def make_H(t, rng):
    d = len(t)
    H = np.zeros((d, d), dtype=np.int64)
    for i in range(d):
        H[i, i] = t[i]
    for i in range(d):
        for j in range(i + 1, d):
            H[i, j] = int(rng.integers(0, t[j]))
    return H

def main():
    d = int(sys.argv[1]); Ms = [int(x) for x in sys.argv[2].split(",")]; N = int(sys.argv[3]); Bmax = int(sys.argv[4])
    rng = np.random.default_rng(777)
    for M in Ms:
        t0 = time.time()
        ft = factor_tuples(M, d, Bmax)
        if not ft:
            print(f"M={M}: no balanced factorizations with Bmax={Bmax}", flush=True); continue
        best = -1; bestH = None; nvalid = 0; rs = []
        for it in range(N):
            t = ft[int(rng.integers(0, len(ft)))]
            H = make_H(t, rng)
            R = kernel_elements(H)
            r = rmin_of_R(R, M)
            rs.append(r)
            if r > best:
                best = r; bestH = H.copy()
            if 7 * r >= 2 * M:
                nvalid += 1
        rs = np.array(rs)
        print(f"d={d} M={M} nfact={len(ft)} need={2*M/7:.2f} best={best} valid={7*best>=2*M} nvalid={nvalid}/{N} mean={rs.mean():.1f} p95={np.percentile(rs,95):.1f} max={rs.max()} t={time.time()-t0:.1f}s", flush=True)
        if 7 * best >= 2 * M:
            print("BEST_H", bestH.tolist(), flush=True)

if __name__ == "__main__":
    main()
