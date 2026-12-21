#!/usr/bin/env python3
"""Optional reproduction of invariant rho2(Paley q) used in outputs/01_paley_h3.json.

Usage: python 03_paley_rho2.py q [eps] [max_iters]
Imports the read-only Phase-1 invariant SDP implementation.
"""
import json
import math
import os
import sys
import time
import numpy as np

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(HERE, 'outputs')
PHASE1 = os.path.abspath(os.path.join(HERE, '..', '..', '..', '..', 'phase1',
                                      'pod_s_spectral', 'w2_h3_submultiplicativity', 'scripts'))
sys.path.insert(0, PHASE1)
import rho2_lib as R


def paley(q):
    res = {x * x % q for x in range(1, q)}
    A = np.zeros((q, q), dtype=int)
    for i in range(q):
        for j in range(i + 1, q):
            if (j - i) % q in res:
                A[i, j] = A[j, i] = 1
    return A, res


def main():
    q = int(sys.argv[1]) if len(sys.argv) > 1 else 17
    eps = float(sys.argv[2]) if len(sys.argv) > 2 else 1e-8
    maxit = int(sys.argv[3]) if len(sys.argv) > 3 else 100000
    A, res = paley(q)
    target = (q - 1) // 2
    a = None
    for r in res:
        if r == 1:
            continue
        x = 1; k = 0
        while True:
            x = x * r % q; k += 1
            if x == 1:
                break
        if k == target:
            a = r; break
    gens = [[(i + 1) % q for i in range(q)], [(a * i) % q for i in range(q)]]
    t = time.time()
    r = R.invariant_sdp(A, gens, solver='SCS',
                        solver_opts={'eps_abs': eps, 'eps_rel': eps, 'max_iters': maxit})
    r['q'] = q
    r['wall_seconds'] = round(time.time() - t, 2)
    with open(os.path.join(OUT, f'paley{q}_rho2.json'), 'w') as f:
        json.dump(r, f, indent=2)
    print('Paley', q, 'rho2', r.get('value'), 'status', r.get('status'), 'seconds', r['wall_seconds'])


if __name__ == '__main__':
    main()
