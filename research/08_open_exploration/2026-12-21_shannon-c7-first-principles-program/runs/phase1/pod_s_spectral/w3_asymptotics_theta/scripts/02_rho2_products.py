#!/usr/bin/env python3
"""Task 2: rho_2 on products C5^2, C7^2 via exact symmetry-reduced SDP.

Usage:
  python 02_rho2_products.py c5sq [variant ...]
  python 02_rho2_products.py c7sq plain [solver]
"""
import json
import os
import sys
import time
import numpy as np

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(HERE, 'scripts'))
OUT = os.path.join(HERE, 'outputs')
os.makedirs(OUT, exist_ok=True)
from rho2lib import cycle_power_adj, rho2_cycle_power, exact_alpha_milp


def main():
    target = sys.argv[1] if len(sys.argv) > 1 else 'c5sq'
    if target not in ('c5sq', 'c7sq'):
        raise SystemExit('target must be c5sq or c7sq')
    variants = sys.argv[2:] if len(sys.argv) > 2 else ['plain', 'signed', 'pos']
    if target == 'c5sq':
        p, d, tag = 5, 2, 'c5sq'
    else:
        p, d, tag = 7, 2, 'c7sq'
    solver = 'CLARABEL'
    if variants and variants[-1] in ('CLARABEL', 'SCS'):
        solver = variants[-1]
        variants = variants[:-1]
    A = cycle_power_adj(p, d)
    t0 = time.time()
    alpha, code = exact_alpha_milp(A)
    exact_info = dict(alpha_exact=alpha, code_size=len(code) if code else None,
                      code_vertices=code, seconds=round(time.time() - t0, 3))
    print(tag, 'exact alpha', alpha, 'code', code, flush=True)
    out = dict(target=tag, p=p, d=d, n_vertices=int(A.shape[0]),
               edges=int(A.sum() // 2), solver=solver, exact_alpha=exact_info,
               variants={})
    for var in variants:
        t = time.time()
        r = rho2_cycle_power(p, d, variant=var, solver=solver)
        r['wall_seconds'] = round(time.time() - t, 3)
        out['variants'][var] = r
        print(tag, var, 'value', r['value'], 'status', r['status'],
              'build', r['build_seconds'], 'total', r['wall_seconds'], flush=True)
        with open(os.path.join(OUT, f'02_rho2_{tag}.json'), 'w') as f:
            json.dump(out, f, indent=2)
    with open(os.path.join(OUT, f'02_rho2_{tag}.json'), 'w') as f:
        json.dump(out, f, indent=2)
    print('wrote', os.path.join(OUT, f'02_rho2_{tag}.json'))


if __name__ == '__main__':
    main()
