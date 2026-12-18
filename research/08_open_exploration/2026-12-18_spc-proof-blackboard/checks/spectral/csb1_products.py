#!/usr/bin/env python3
"""Spectral seat: does the pointwise C1 budget CSB1, d(x) <= u(x)^2 + g(x), hold at the lowest known points for n = 1..5?

d(x) = Var_q(a|X=x) - E_q(a|X=x), u = h - E, g(x) = sum_y K_xy (h(x) - h(y))^2; E_p[u^2 + g - d] = C1 exactly.
CSB1 is not preserved by tensor products in general: for p (x) p', d and u add, but g picks up the cross term
2 (h - Kh)(x) (h' - K'h')(x'), which can be negative.  The lowest known points at s = 3/5 are p1, p2, p*, p2 (x) p2, p* (x) p2
(research/08_open_exploration/2026-12-18_c1-at-n5).  Float64 on explicit supports.  Usage: csb1_products.py out.json
"""
import importlib.util
import itertools
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location('sp', HERE / 'spectral_profile.py')
sp = importlib.util.module_from_spec(spec)
spec.loader.exec_module(sp)
s = 0.6


def factor_points():
    prod3, m1, m2 = sp.product_point(sp.Fr(3, 5))
    p1, p2 = {}, {}
    for x, v in prod3.items():
        t = sp.STATES[x]
        p1[(t[0],)] = p1.get((t[0],), 0) + float(v)
        p2[(t[1], t[2])] = p2.get((t[1], t[2]), 0) + float(v)
    pts, _ = sp.load_points('3/5')
    pst = {sp.STATES[x]: float(v) for x, v in sp.kkt_exact(sorted(pts['pstar_S87']), sp.Fr(3, 5)).items()}
    return p1, p2, pst


def tensor(*fs):
    out = {(): 1.0}
    for f in fs:
        out = {a + b: va * vb for a, va in out.items() for b, vb in f.items()}
    return out


def budget(p):
    states = sorted(p)
    n = len(states[0])
    idx = {x: i for i, x in enumerate(states)}
    ps = np.array([p[x] for x in states])
    rows, cols, wts, aa = [], [], [], []
    offs = list(itertools.product((-1, 0, 1), repeat=n))
    for i, x in enumerate(states):
        for o in offs:
            y = tuple((a + b) % 7 for a, b in zip(x, o))
            j = idx.get(y)
            if j is not None:
                a = sum(1 for v in o if v)
                rows.append(i)
                cols.append(j)
                wts.append(s ** a)
                aa.append(a)
    rows, cols, wts, aa = map(np.array, (rows, cols, wts, aa))
    Wp = np.bincount(rows, wts * ps[cols], len(states))
    m = ps @ Wp
    assert np.allclose(Wp, m, rtol=1e-11), 'not KKT on support'
    k = wts * ps[cols] / m
    h = np.bincount(rows, k * aa, len(states))
    var = np.bincount(rows, k * aa ** 2, len(states)) - h ** 2
    d = var - h
    E = ps @ h
    u = h - E
    g = np.bincount(rows, k * (h[rows] - h[cols]) ** 2, len(states))
    exc = d - u ** 2 - g
    C1 = ps @ (u ** 2 + g - d)
    return {'n': n, 'support': len(states), 'm': float(m), 'C1': float(C1), 'max_CSB1_excess': float(exc.max()),
            'CSB1_violating_mass': float(ps[exc > 1e-12].sum()), 'CSB_violating_mass': float(ps[d - u ** 2 > 1e-12].sum())}


if __name__ == '__main__':
    p1, p2, pst = factor_points()
    cases = {'p1 (n=1)': tensor(p1), 'p2 (n=2)': tensor(p2), 'p* (n=3)': tensor(pst), 'p1xp2 (n=3, = T)': tensor(p1, p2),
             'p1^3 (n=3)': tensor(p1, p1, p1), 'p2xp2 (n=4, lowest known)': tensor(p2, p2), 'p*xp1 (n=4)': tensor(pst, p1),
             'p*xp2 (n=5, lowest known)': tensor(pst, p2), 'p2xp2xp1 (n=5)': tensor(p2, p2, p1)}
    out = {}
    for name, p in cases.items():
        r = budget(p)
        out[name] = r
        print('%-26s |S|=%5d m=%.10f C1=%.5f  max_x[d-u^2-g]=%+.4f  CSB1-violating mass %.4f  CSB-violating mass %.4f'
              % (name, r['support'], r['m'], r['C1'], r['max_CSB1_excess'], r['CSB1_violating_mass'], r['CSB_violating_mass']), flush=True)
    Path(sys.argv[1]).write_text(json.dumps(out, indent=1) + '\n')
