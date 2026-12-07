#!/usr/bin/env python3
"""Certificate check for invariant strict colourings: LP max delta s.t. f<=-delta on E, 0<=c_s<=1 (engine scaling);
rationalise c to denominator 10^4, recompute max_E f with mpmath (50 digits).  usage: verify_cert.py  (built-in list)"""
import itertools
import numpy as np
from fractions import Fraction
from scipy.optimize import linprog
import mpmath as mp
mp.mp.dps = 50

def edges(d):
    E, seen = [], set()
    for z in itertools.product((0, 1, -1), repeat=d):
        if not any(z) or tuple(-a for a in z) in seen: continue
        seen.add(z); E.append(z)
    return E

def check(d, S):
    E = edges(d); R = np.array(S); Z = np.array(E)
    A = np.cos(2*np.pi*(Z @ R.T % 7)/7); e, m = A.shape
    r = linprog(np.r_[np.zeros(m), -1.0], A_ub=np.hstack([A, np.ones((e, 1))]), b_ub=np.zeros(e),
                bounds=[(0, 1)]*m + [(None, None)], method="highs")
    c = [Fraction(round(x*10**4), 10**4) for x in r.x[:m]]
    cosv = [mp.cos(2*mp.pi*k/7) for k in range(7)]
    worst = max(sum(mp.mpf(c[j].numerator)/c[j].denominator * cosv[int(np.dot(S[j], z)) % 7] for j in range(m)) for z in E)
    f0 = sum(c)
    print(f"d={d} dim={2*len(S)} LP delta={-r.fun:.6f}  rational c (x1e4)={[int(x*10**4) for x in c]}  "
          f"max_E f={mp.nstr(worst, 8)}  f(0)={float(f0):.4f}  max_E f/f(0)={mp.nstr(worst/f0, 6)}  OK={worst <= -1e-3}")

if __name__ == "__main__":
    check(1, [(3,)])
    check(2, [(1, 3), (3, 1)])
    check(3, [(1, 1, 4), (1, 4, 1), (2, 4, 5), (3, 0, 1)])
    import re, glob
    for f in sorted(glob.glob('ls2_d4_m11_*.log')) + ['ls_d4_m12.log']:
        for line in open(f):
            mm = re.match(r"d=4 m=(\d+) seed=\d+ best t=(-?[\d.e-]+) (\[.*\])", line.strip())
            if mm and float(mm.group(2)) < 0:
                print(f, end=': '); check(4, eval(mm.group(3)))
