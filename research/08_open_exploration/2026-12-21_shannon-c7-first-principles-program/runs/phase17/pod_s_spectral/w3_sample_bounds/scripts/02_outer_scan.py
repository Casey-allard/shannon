#!/usr/bin/env python3
"""Phase 17: priority scan p_t=(1-t) HxH + t p_outer, p_outer uniform on H6=ker(1,2,3,1,2,3)."""
import itertools
import os
import sys
import time
import numpy as np

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(HERE, 'scripts'))
import sparse6_lib as S6
OUT = os.path.join(HERE, 'outputs')
import json
P = 7


def hyperplane3(k, g=(0, 0, 0)):
    p = np.zeros(343)
    for i, x in enumerate(itertools.product(range(P), repeat=3)):
        if sum(k[j] * (x[j] - g[j]) for j in range(3)) % P == 0:
            p[i] = 1.0 / 49.0
    return p


def main():
    H = hyperplane3((1, 2, 3))
    HxH = np.kron(H, H)
    pout = np.zeros(7 ** 6)
    kvec = (1, 2, 3, 1, 2, 3)
    for i, x in enumerate(itertools.product(range(P), repeat=6)):
        if sum(kvec[j] * x[j] for j in range(6)) % P == 0:
            pout[i] = 1.0 / (7 ** 5)
    print('pout support', int(np.sum(pout > 0)), 'sum', pout.sum(), 'HxH subset?', np.all(HxH <= pout + 1e-18), flush=True)
    path = os.path.join(OUT, '02_outer_scan.json')
    res = {}
    if os.path.exists(path):
        res = json.load(open(path))
    for t in [1.0, 0.5, 0.1, 0.01, 0.001]:
        key = f't_{t}'
        if key in res:
            continue
        pm = (1 - t) * HxH + t * pout
        t0 = time.time()
        r = S6.sequential6_sparse(pm)
        r['seconds'] = round(time.time() - t0, 2)
        r['support_size'] = int(np.sum(pm > 1e-14))
        r['t'] = t
        res[key] = r
        with open(path, 'w') as f:
            json.dump(res, f, indent=2)
        print(key, {k: r[k] for k in ['Rphi', 'R2', 'c', 'c2', 'support_size', 'seconds']}, flush=True)


if __name__ == '__main__':
    main()
