#!/usr/bin/env python3
"""Spectral seat: is the pointwise budget CSB1 stable under tensor powers?

For a product p = p_1 (x) ... (x) p_k at the state x = (x_1, ..., x_k) (proved by expanding the definitions):
  d = sum_i d_i,  u = sum_i u_i,  g = sum_i g_i + 2 sum_{i<j} v_i v_j  with v_i = h_i - K_i h_i,
so the CSB1 excess  d - u^2 - g  equals  sum_i (d_i - w_i) - (sum_i u_i)^2 - (sum_i v_i)^2,  w_i := g_i - v_i^2 = Var_{K_i(x_i,.)}(h_i).
Hence CSB1 fails for some large tensor power of p iff  L(p) := max { E_mu[d - w] : mu prob. on supp p, E_mu u = 0, E_mu v = 0 } > 0
(if L > 0, take ~k mu_x copies of each state; if L < 0 the excess is <= k L + O(1)... we only use the 'if' direction).
We compute L(p) by an LP (HiGHS via scipy) for p1, p2, p* at s = 3/5, check the product formula against direct values,
and brute-force max excess over all product states for p*^(x)2, p*^(x)3 and p2^(x)3.  Float64.  Usage: csb1_tensor.py out.json
"""
import importlib.util
import itertools
import json
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location('cp', HERE / 'csb1_products.py')
cp = importlib.util.module_from_spec(spec)
spec.loader.exec_module(cp)
s = 0.6


def arrays(p):
    states = sorted(p)
    n = len(states[0])
    idx = {x: i for i, x in enumerate(states)}
    ps = np.array([p[x] for x in states])
    rows, cols, wts, aa = [], [], [], []
    for i, x in enumerate(states):
        for o in itertools.product((-1, 0, 1), repeat=n):
            j = idx.get(tuple((a + b) % 7 for a, b in zip(x, o)))
            if j is not None:
                rows.append(i), cols.append(j), wts.append(s ** sum(1 for v in o if v)), aa.append(sum(1 for v in o if v))
    rows, cols, wts, aa = map(np.array, (rows, cols, wts, aa))
    m = ps @ np.bincount(rows, wts * ps[cols], len(states))
    k = wts * ps[cols] / m
    N = len(states)
    h = np.bincount(rows, k * aa, N)
    d = np.bincount(rows, k * aa ** 2, N) - h ** 2 - h
    E = ps @ h
    Kh = np.bincount(rows, k * h[cols], N)
    g = np.bincount(rows, k * (h[rows] - h[cols]) ** 2, N)
    v = h - Kh
    w = g - v ** 2
    assert w.min() > -1e-12 and abs(ps @ v) < 1e-12
    return {'p': ps, 'd': d, 'u': h - E, 'g': g, 'v': v, 'w': w}


def L_of(a):
    n = len(a['p'])
    res = linprog(-(a['d'] - a['w']), A_eq=np.vstack([a['u'], a['v'], np.ones(n)]), b_eq=[0, 0, 1], bounds=[(0, None)] * n, method='highs')
    assert res.status == 0
    mu = res.x
    return -res.fun, mu


def brute(factors):
    tot_e, tot_u, tot_v, tot_p = np.zeros(1), np.zeros(1), np.zeros(1), np.ones(1)
    for a in factors:
        tot_e = (tot_e[:, None] + (a['d'] - a['w'])[None, :]).ravel()
        tot_u = (tot_u[:, None] + a['u'][None, :]).ravel()
        tot_v = (tot_v[:, None] + a['v'][None, :]).ravel()
        tot_p = (tot_p[:, None] * a['p'][None, :]).ravel()
    exc = tot_e - tot_u ** 2 - tot_v ** 2
    return float(exc.max()), float(tot_p[exc > 1e-12].sum())


if __name__ == '__main__':
    p1, p2, pst = cp.factor_points()
    A = {'p1': arrays(p1), 'p2': arrays(p2), 'p*': arrays(pst)}
    out = {}
    # product formula check against the direct computation for p2 (x) p2 and p* (x) p2
    for (f1, f2), direct in ((('p2', 'p2'), cp.budget(cp.tensor(p2, p2))), (('p*', 'p2'), cp.budget(cp.tensor(pst, p2)))):
        mx, _ = brute([A[f1], A[f2]])
        assert abs(mx - direct['max_CSB1_excess']) < 1e-9, (mx, direct['max_CSB1_excess'])
        print('product formula check %s(x)%s: %.6f = direct %.6f' % (f1, f2, mx, direct['max_CSB1_excess']))
    for name, a in A.items():
        L, mu = L_of(a)
        out[name] = {'L': L, 'max_x (d - w)': float((a['d'] - a['w']).max()), 'support': len(a['p'])}
        print('%-3s: max_x (d - w) = %+.4f ; balanced LP value L = %+.5f  (L > 0 => CSB1 fails for large tensor powers)' % (name, (a['d'] - a['w']).max(), L))
    for combo in (('p*', 'p*'), ('p2', 'p2', 'p2'), ('p*', 'p*', 'p*'), ('p*', 'p2', 'p2'), ('p1', 'p1', 'p1', 'p1')):
        mx, mass = brute([A[c] for c in combo])
        out['(x)'.join(combo)] = {'max_excess': mx, 'violating_mass': mass}
        print('%-16s n=%d: max CSB1 excess %+.4f, violating mass %.4f' % ('(x)'.join(combo), sum({'p1': 1, 'p2': 2, 'p*': 3}[c] for c in combo), mx, mass))
    Path(sys.argv[1]).write_text(json.dumps(out, indent=1) + '\n')
