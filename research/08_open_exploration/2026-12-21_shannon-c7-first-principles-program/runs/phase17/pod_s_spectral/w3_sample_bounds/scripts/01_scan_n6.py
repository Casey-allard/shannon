#!/usr/bin/env python3
"""Phase 17: evaluate non-product n=6 u1 face candidates with sparse exact evaluator."""
import itertools
import json
import math
import os
import sys
import time
import numpy as np

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(HERE, 'scripts'))
import sparse6_lib as S6
OUT = os.path.join(HERE, 'outputs')
os.makedirs(OUT, exist_ok=True)
P = 7


def hyperplane(k, g=(0, 0, 0)):
    pts = list(itertools.product(range(P), repeat=3))
    p = np.zeros(343)
    for i, x in enumerate(pts):
        if (sum(k[j] * (x[j] - g[j]) for j in range(3))) % P == 0:
            p[i] = 1.0 / 49.0
    return p


def main():
    results = {}
    H = hyperplane((1, 2, 3))
    HxH = np.kron(H, H)
    base = S6.sequential6_sparse(HxH)
    results['HxH_baseline'] = base
    print('baseline HxH', {k: base[k] for k in ['Rphi', 'R2', 'c', 'c2', 'support_size', 'm', 'target']}, flush=True)
    with open(os.path.join(OUT, '01_scan_n6.json'), 'w') as f:
        json.dump(results, f, indent=2)
    # non-product mixtures: HxH with translated product (both factors shifted)
    candidates = [
        ('mix_05_HxH_05_HgHh_g100_h100', 0.5, hyperplane((1, 2, 3), (1, 0, 0)), hyperplane((1, 2, 3), (1, 0, 0))),
        ('mix_05_HxH_05_HgHh_g111_h111', 0.5, hyperplane((1, 2, 3), (1, 1, 1)), hyperplane((1, 2, 3), (1, 1, 1))),
        ('mix_05_HxH_05_H2H2_dir124', 0.5, hyperplane((1, 2, 4)), hyperplane((1, 2, 4))),
    ]
    for name, t, A, B in candidates:
        pm = (1 - t) * HxH + t * np.kron(A, B)
        t0 = time.time()
        r = S6.sequential6_sparse(pm)
        r['seconds'] = round(time.time() - t0, 2)
        r['support_size'] = int(np.sum(pm > 1e-14))
        results[name] = r
        print(name, {k: r[k] for k in ['Rphi', 'R2', 'c', 'c2', 'support_size', 'seconds']}, flush=True)
        with open(os.path.join(OUT, '01_scan_n6.json'), 'w') as f:
            json.dump(results, f, indent=2)
        if time.time() - t0 > 120:
            break


if __name__ == '__main__':
    main()
