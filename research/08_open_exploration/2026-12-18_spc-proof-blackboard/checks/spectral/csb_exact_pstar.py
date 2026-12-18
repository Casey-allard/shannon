#!/usr/bin/env python3
"""Exact check: FP-1's pointwise conjecture CSB, d(x) = Var_q(a|X=x) - E_q(a|X=x) <= u(x)^2, fails at the exact p*
(n = 3, s = 3/5, support 87, m = 2218112/77998197), while CSB1, d(x) <= u(x)^2 + g(x) with g(x) = sum_y K_xy (h(x) - h(y))^2,
holds at every state of p*.  Exact rational arithmetic (Fractions); p* from its integer certificate (W6_B3), re-solved exactly.
Usage: csb_exact_pstar.py
"""
import importlib.util
from fractions import Fraction as Fr
from pathlib import Path

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location('sp', HERE / 'spectral_profile.py')
sp = importlib.util.module_from_spec(spec)
spec.loader.exec_module(sp)

s = Fr(3, 5)
pts, _ = sp.load_points('3/5')
for name in ('pstar_S87', 'B_S85'):
    p = sp.kkt_exact(sorted(pts[name]), s)
    m = sum(p[x] * sum((p[y] * s ** a for y, a, _ in sp.NB[x] if y in p), Fr(0)) for x in p)
    K = {x: [(y, p[y] * s ** a / m, a) for y, a, _ in sp.NB[x] if y in p] for x in p}
    assert all(sum(k for _, k, _ in K[x]) == 1 for x in p)
    h = {x: sum(k * a for _, k, a in K[x]) for x in p}
    E = sum(p[x] * h[x] for x in p)
    viol_csb, viol_csb1, worst1 = [], [], None
    for x in p:
        var = sum(k * a * a for _, k, a in K[x]) - h[x] ** 2
        d = var - h[x]
        u2 = (h[x] - E) ** 2
        g = sum(k * (h[x] - h[y]) ** 2 for y, k, _ in K[x])
        if d > u2:
            viol_csb.append((x, float(p[x]), float(d - u2)))
        if d > u2 + g:
            viol_csb1.append(x)
        e1 = d - u2 - g
        worst1 = e1 if worst1 is None or e1 > worst1 else worst1
    if name == 'pstar_S87':
        assert m == Fr(2218112, 77998197)
    print('%s: m = %s; CSB violated (exactly) at %d state(s): %s; CSB1 violated at %d states; max_x [d - u^2 - g] = %.6f (exact sign %s)'
          % (name, m, len(viol_csb), [(x, sp.STATES[x], '%.5f' % w, '%+.3e' % e) for x, w, e in viol_csb], len(viol_csb1), float(worst1),
             '-' if worst1 < 0 else '+'))
