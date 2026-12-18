#!/usr/bin/env python3
"""GEOMETRY seat, addendum to Thm 2.6 (pins) for two-dimensional shapes.

The temporal and complex seats of this campaign (checks/temporal_kinks.out.txt, checks/complex_n2_transitions.out.txt)
report an event of the n = 2 lowest branch at s = 0.660992531890 (second-order failure, |S| 16 -> 14) and list the
5-cell king-connected shape F = {(0,0),(1,1),(1,2),(1,3),(2,1)} with Gram threshold at the root of
s^4 - s^3 + s^2 + s - 1 (checks/temporal_shapes2d.out.txt). Thm 2.6 predicts that an in-place degeneration (a pin) at a
shape threshold needs a null vector with zero coordinate sum. Exact check in the number field Q(r):
  * F at r (root of s^4 - s^3 + s^2 + s - 1): W_FF singular, null vector sum exactly 0  -> pin allowed;
  * F' = {(0,0),(0,1),(0,2),(1,3),(1,4)} at the root of s^4 + 2 s^2 - 1 (0.643594): null vector sum nonzero -> no pin
    (and no event of the n = 2 branch occurs there).
"""
import json
from pathlib import Path

import sympy as sp
from sympy.polys.matrices import DomainMatrix

OUT = Path(__file__).with_suffix('.json')
s = sp.symbols('s')
res = {}


def gram(shape, t, K):
    def w(x, y):
        a = 0
        for u, v in zip(x, y):
            d = abs(u - v)
            if d == 1:
                a += 1
            elif d:
                return K.zero
        return t ** a if a else K.one
    return DomainMatrix([[w(x, y) for y in shape] for x in shape], (len(shape), len(shape)), K)


for name, shape, poly in (('F (5-cell, 0.660993)', [(0, 0), (1, 1), (1, 2), (1, 3), (2, 1)], s ** 4 - s ** 3 + s ** 2 + s - 1),
                          ("F' (5-cell, 0.643594)", [(0, 0), (0, 1), (0, 2), (1, 3), (1, 4)], s ** 4 + 2 * s ** 2 - 1)):
    root = [r for r in sp.Poly(poly, s).all_roots() if r.is_real and 0 < r < 1][0]
    K = sp.QQ.algebraic_field(root)
    t = K.from_sympy(root)
    M = gram(shape, t, K)
    det_sym = sp.factor(sp.Matrix(len(shape), len(shape), lambda i, j: (
        lambda x, y: (s ** sum(1 for u, v in zip(x, y) if abs(u - v) == 1)) if all(abs(u - v) <= 1 for u, v in zip(x, y)) else 0)(shape[i], shape[j])).det())
    rows = M.nullspace().to_list()          # rows are basis vectors of the kernel, entries in K
    assert len(rows) == 1, 'expected a one-dimensional kernel'
    g = rows[0]
    total = sum(g, K.zero)
    res[name] = {'threshold': float(root), 'det_factorisation': str(det_sym), 'kernel_dim': len(rows),
                 'null_vector_sum_is_zero_exact': total == K.zero, 'null_vector': [float(K.to_sympy(v)) for v in g]}
    print('%-22s threshold %.12f  det = %s  kernel dim %d  null-vector sum exactly zero: %s' %
          (name, float(root), det_sym, len(rows), total == K.zero))
assert res['F (5-cell, 0.660993)']['null_vector_sum_is_zero_exact']
assert not res["F' (5-cell, 0.643594)"]['null_vector_sum_is_zero_exact']
OUT.write_text(json.dumps(res, indent=1) + '\n')
print('wrote', OUT.name)
