#!/usr/bin/env python3
"""Invariant support descent: start from a feasible support (product support (S_a u 0)x(S_b u 0) or given),
repeatedly drop the column whose removal leaves the best LP margin; if none keeps feasibility, run SA swaps
(pricing moves) at the reduced size for a while.  usage: ls_descend.py d timelimit seed init
init in {p31 (d=4: S3 x S1), p41 (d=5: S4 x S1), p22x1 ...}"""
import sys, time
import numpy as np
sys.path.insert(0, '.')
from ls_support import setup, lp
from support_lp import product_support

S1 = [(3,)]; S2 = [(1, 3), (3, 1)]; S3 = [(1, 1, 4), (1, 4, 1), (2, 4, 5), (3, 0, 1)]
S4 = None
def load_S4():
    import re
    best = None
    import glob
    for f in glob.glob('ls2_d4_m11_*.log') + glob.glob('ls_d4_m12.log'):
        for line in open(f):
            mm = re.match(r"d=4 m=(\d+) seed=\d+ best t=(-?[\d.e-]+) (\[.*\])", line.strip())
            if mm and float(mm.group(2)) < 0:
                S = eval(mm.group(3))
                if best is None or len(S) < len(best): best = S
    return best

def run(d, tl, seed, init, out=None):
    rng = np.random.default_rng(seed)
    R, Z, C = setup(d); N = len(R)
    idx = {}
    for i, r in enumerate(R):
        t = tuple(int(a) for a in r); idx[t] = i; idx[tuple((-a) % 7 for a in t)] = i
    S = [idx[tuple(a % 7 for a in s)] for s in init]
    t, c, y = lp(C[:, S]); assert t < 0, t
    t0 = time.time(); bestS = list(S)
    print(f"start m={len(S)} t={t:.4g}"); sys.stdout.flush()
    while time.time() - t0 < tl:
        # try removal
        cand = []
        for i in range(len(S)):
            T = S[:i] + S[i+1:]; tt, _, _ = lp(C[:, T]); cand.append((tt, i))
        cand.sort()
        tt, i = cand[0]
        S = S[:i] + S[i+1:]
        t, c, y = lp(C[:, S])
        if t < 0:
            bestS = list(S); print(f"m={len(S)} feasible t={t:.4g} time={time.time()-t0:.1f}"); sys.stdout.flush(); continue
        # SA at this size
        T_ = 0.01; found = False
        while time.time() - t0 < tl:
            S2 = list(S); i = rng.integers(len(S))
            if rng.random() < 0.6 and y is not None:
                price = y @ C; price[S] = np.inf; cnd = np.argsort(price)[:15]; S2[i] = cnd[rng.integers(len(cnd))]
            else:
                j = rng.integers(N)
                while j in S2: j = rng.integers(N)
                S2[i] = j
            t2, c2, y2 = lp(C[:, S2])
            if t2 < t or rng.random() < np.exp(-(t2 - t)/T_):
                S, t, c, y = S2, t2, c2, y2
            T_ *= 0.9993
            if t < 0:
                found = True; bestS = list(S); print(f"m={len(S)} feasible (after SA) t={t:.4g} time={time.time()-t0:.1f}"); sys.stdout.flush(); break
        if not found: break
    if out: open(out, 'w').write(repr([tuple(int(a) for a in R[s]) for s in bestS]))
    print(f"BEST d={d} m={len(bestS)} k={2*len(bestS)} rate={(2*len(bestS))**(1/d):.4f}", [tuple(int(a) for a in R[s]) for s in bestS])

if __name__ == "__main__":
    d, tl, seed, init = int(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    if init == 'p31': I = product_support(S3, S1)
    elif init == 'p21': I = product_support(S2, S1)
    elif init == 'p41': I = product_support(load_S4(), S1)
    else: I = [tuple(x) for x in eval(open(init).read())]      # text file with a python list of tuples
    out = sys.argv[5] if len(sys.argv) > 5 else None
    run(d, tl, seed, I, out)
