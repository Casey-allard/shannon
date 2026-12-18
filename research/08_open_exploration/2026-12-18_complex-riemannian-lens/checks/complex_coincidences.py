#!/usr/bin/env python3
"""COMPLEX seat, item 2 (exact): the complex points where neighbouring branch functions coincide.

For each consecutive pair of supports on the lowest known branches (n = 2: S21, S20, S16, S14, S13 from
complex_n2_transitions.json; n = 3: S87 and S57u from complex_n3_golden57.json) factor numer(m_old - m_new) over Q
(m reduced by gcd(det, N) first) and list every factor with its multiplicity and roots. The factor carrying the real
event point has multiplicity 2 at a C^1 junction and 1 at a kink; the other factors are the remaining (mostly complex)
coincidence points of the two analytic continuations.
Run: PYTHONDONTWRITEBYTECODE=1 python -B -W error complex_coincidences.py > complex_coincidences.out.txt
"""
import json
import sys
from pathlib import Path

import numpy as np
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
import complex_exactlib as L  # noqa: E402

HERE = Path(__file__).resolve().parent
s = sp.symbols('s')
OUT = {}


def reduced(S, n, nprimes):
    E = L.adj_exponent_matrix(S, n)
    k = len(S)
    deg = n * k + 2
    cm = []
    for p in L.PRIMES[:nprimes]:
        xs = np.arange(1, deg + 33, dtype=np.int64) * 7919 % p
        det, N, u, sg, ok = L.eval_branch_modp_safe(E, np.zeros((0, k), dtype=np.int64), xs, p)
        assert ok.all()
        cm.append(L.interp_columns_fast(np.column_stack([det, N]), xs, p, deg))
    C = L.crt_matrix(cm, L.PRIMES[:nprimes])
    assert C == L.crt_matrix(cm[:nprimes - 1], L.PRIMES[:nprimes - 1])
    D, N = (sp.Poly(list(reversed(c)), s) for c in C)
    g = sp.gcd(D, N)
    return sp.quo(D, g), sp.quo(N, g)


ev2 = json.loads((HERE / 'complex_n2_transitions.json').read_text())['events']
seq = [('S21', sorted(7 * a + b for a, b in ev2[0]['old']))] + [('S%d' % len(e['new']), sorted(7 * a + b for a, b in e['new'])) for e in ev2]
pairs = [((seq[i][0], seq[i][1], 2), (seq[i + 1][0], seq[i + 1][1], 2)) for i in range(len(seq) - 1)]
S87 = json.loads((HERE / 'complex_branches_n3_polys.json').read_text())['S87']
S57u = json.loads((HERE / 'complex_n3_golden57.json').read_text())['S57u']
pairs.append((('S87', S87, 3), ('S57u', S57u, 3)))
for (la, Sa, na), (lb, Sb, nb) in pairs:
    a1, b1 = reduced(Sa, na, 3 if na == 2 else 8)
    a2, b2 = reduced(Sb, nb, 3 if nb == 2 else 8)
    diff = sp.Poly(sp.expand(a1.as_expr() * b2.as_expr() - a2.as_expr() * b1.as_expr()), s)
    fl = sp.factor_list(diff.as_expr())[1]
    rec = []
    print('n=%d  m_%s - m_%s: numerator degree %d' % (na, la, lb, diff.degree()))
    for f, e in fl:
        rts = [complex(r) for r in sp.Poly(f, s).nroots(n=20, maxsteps=400)] if sp.degree(f, s) > 0 else []
        txt = ', '.join(('%.6f' % z.real) if abs(z.imag) < 1e-15 else '%.4f%+.4fi' % (z.real, z.imag) for z in rts)
        print('   (%s)^%d   roots: %s' % (f if sp.degree(f, s) <= 6 else 'degree-%d factor' % sp.degree(f, s), e, txt))
        rec.append({'factor': str(f), 'mult': int(e), 'roots': [[z.real, z.imag] for z in rts]})
    OUT['%s-%s' % (la, lb)] = rec
Path(__file__).with_suffix('.json').write_text(json.dumps(OUT, indent=1) + '\n')
print('wrote', Path(__file__).with_suffix('.json').name)
