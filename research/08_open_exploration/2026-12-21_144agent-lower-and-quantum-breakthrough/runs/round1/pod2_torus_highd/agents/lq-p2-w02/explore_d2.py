#!/usr/bin/env python3
"""Exhaustive d=2 lattice-packing scan (HNF parametrization) to find max M."""
import numpy as np

def group_d2(M, a, b):
    """Row HNF B = [[a,0],[b,c]] with a*c=M, 0<=b<a.
    R = ker(B mod M): a r1=0 mod M => r1=c*s, s in Z_a;
    b*c*s + c*r2 = 0 mod M => r2 = (-b*s mod a) + a*t, t in Z_c."""
    c = M // a
    s = np.arange(a)
    r1 = c * s
    base = (-b * s) % a
    t = np.arange(c)
    r2 = (base[:, None] + a * t[None, :]).reshape(-1)
    r1v = np.repeat(r1, c)
    return r1v, r2

def check(M, r1, r2):
    d1 = np.minimum(r1, M - r1)
    d2 = np.minimum(r2, M - r2)
    mm = np.maximum(d1, d2)
    mask = (r1 != 0) | (r2 != 0)
    if not mask.any(): return None
    return int(mm[mask].min())

if __name__ == "__main__":
    for M in range(1, 14):
        best = -1; bestsol = None; nvalid=0
        for a in range(1, M + 1):
            if M % a: continue
            for b in range(a):
                r1, r2 = group_d2(M, a, b)
                assert len(r1) == M
                r = check(M, r1, r2)
                if r is not None and 7*r >= 2*M:
                    nvalid += 1
                if r is not None and r > best:
                    best = r; bestsol = (a, b)
        print(f"M={M:2d} max_rmin={best:2d} need={2*M/7:.4f} valid={7*best>=2*M} nsol={nvalid} best_HNF={bestsol}")
