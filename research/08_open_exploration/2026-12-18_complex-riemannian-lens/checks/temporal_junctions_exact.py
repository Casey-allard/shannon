#!/usr/bin/env python3
"""TEMPORAL seat: exact checks of the three junctions of the lowest known n = 3 branch found by temporal_kinks_n3.py,
at s* = 1/phi (field Q(sqrt5)), s* = alpha = root of s^4 - s^3 + s^2 + s - 1 in (0.66, 0.67) (field Q(alpha)), and
s* = 1/sqrt2 (field Q(sqrt2)).  For each junction (S_before -> S_after):
  a. S_after is a subset of S_before;
  b. det W_{S_before}(s*) = 0 exactly; its nullity at s*;
  c. the binding blocks: king components of the 2D slices (and runs) of S_before whose determinant vanishes at s*;
  d. at s* the exact KKT point on S_after has all weights > 0, zero slack on every state of S_before \\ S_after (so it
     solves the KKT system of S_before: it lies in the minimiser family of the degenerate face, and m is continuous
     across s*), and nonnegative slack everywhere else; m(s*) in the field;
  e. whether S_after contains any block that is degenerate at s* (it must not: S_after is a strict minimiser past s*).
"""
import itertools
import json
from pathlib import Path

import sympy as sp
from sympy.polys.matrices import DomainMatrix

HERE = Path(__file__).resolve().parent
X = list(itertools.product(range(7), repeat=3))
x = sp.symbols('x')
data = json.loads((HERE / 'temporal_kinks_n3.json').read_text())['up']['events']
alpha = [r for r in sp.Poly(x ** 4 - x ** 3 + x ** 2 + x - 1, x).real_roots() if r.is_positive][0]
JUNCTIONS = [('1/phi', (sp.sqrt(5) - 1) / 2), ('alpha (s^4-s^3+s^2+s-1)', alpha), ('1/sqrt2', 1 / sp.sqrt(2))]
out = []


def comps2d(pts):
    res = []
    for fix in range(3):
        for v in range(7):
            cells = [x_ for x_ in pts if x_[fix] == v]
            seen = set()
            for c in cells:
                if c in seen:
                    continue
                comp, stack = [], [c]
                seen.add(c)
                while stack:
                    a = stack.pop()
                    comp.append(a)
                    for d in cells:
                        if d not in seen and all(min((u - w) % 7, (w - u) % 7) <= 1 for u, w in zip(a, d)):
                            seen.add(d)
                            stack.append(d)
                if len(comp) > 1:
                    res.append((fix, v, sorted(comp)))
    return res


for (name, sv), ev in zip(JUNCTIONS, data):
    assert abs(float(sp.N(sv)) - ev['s_event']) < 1e-9, (name, ev['s_event'])
    K = sp.QQ.algebraic_field(sv)
    t = K.from_sympy(sv)
    pw = [K.one, t, t * t, t * t * t]

    def w(i, j):
        a = 0
        for u, v in zip(X[i], X[j]):
            d = (u - v) % 7
            if d in (1, 6):
                a += 1
            elif d:
                return K.zero
        return pw[a]

    def num(e):
        return float(sp.N(K.to_sympy(e), 30))

    Sb, Sa = sorted(ev['S_before']), sorted(ev['S_after'])
    Mb = DomainMatrix([[w(i, j) for j in Sb] for i in Sb], (len(Sb), len(Sb)), K)
    rank = Mb.rank()
    # binding blocks: components of 2D slices whose W vanishes in determinant at s*
    blocks = []
    for fix, v, comp in comps2d([X[i] for i in Sb]):
        idx = [X.index(c) for c in comp]
        Mc = DomainMatrix([[w(i, j) for j in idx] for i in idx], (len(idx), len(idx)), K)
        if Mc.det() == K.zero:
            blocks.append((fix, v, comp))
    # minimal degenerate sub-blocks: runs (1D) vs genuinely 2D
    runs1d = []
    for i in range(3):
        lines = {}
        for st in Sb:
            y = X[st]
            lines.setdefault(y[:i] + y[i + 1:], []).append(y[i])
        for key, syms in lines.items():
            ss = set(syms)
            for a in ss:
                if (a - 1) % 7 in ss:
                    continue
                L = 1
                while (a + L) % 7 in ss and L < 7:
                    L += 1
                if L >= 2:
                    idx = []
                    for j in range(L):
                        y = list(key)
                        y.insert(i, (a + j) % 7)
                        idx.append(X.index(tuple(y)))
                    Mr = DomainMatrix([[w(p, q) for q in idx] for p in idx], (L, L), K)
                    if Mr.det() == K.zero:
                        runs1d.append((i, key, L))
    # KKT on S_after at s*
    Ma = DomainMatrix([[w(i, j) for j in Sa] for i in Sa], (len(Sa), len(Sa)), K)
    z = [r[0] for r in Ma.lu_solve(DomainMatrix([[K.one] for _ in Sa], (len(Sa), 1), K)).to_list()]
    tot = sum(z, K.zero)
    p = {Sa[k]: z[k] / tot for k in range(len(Sa))}
    m = K.one / tot
    slack = {y: sum((w(y, xx) * px for xx, px in p.items()), K.zero) - m for y in range(343) if y not in p}
    zero = set(y for y, v in slack.items() if v == K.zero)
    neg = [y for y, v in slack.items() if v != K.zero and num(v) < 0]
    dropped = set(Sb) - set(Sa)
    after_blocks = [b for b in comps2d([X[i] for i in Sa])
                    if DomainMatrix([[w(X.index(c1), X.index(c2)) for c2 in b[2]] for c1 in b[2]], (len(b[2]), len(b[2])), K).det() == K.zero]
    rec = {'junction': name, 's': float(sp.N(sv, 20)), 'S_after_subset': set(Sa) <= set(Sb), 'size_before': len(Sb),
           'size_after': len(Sa), 'rank_W_Sbefore': rank, 'nullity': len(Sb) - rank,
           'degenerate_runs': [(i, list(k), L) for i, k, L in runs1d], 'degenerate_2D_components': len(blocks),
           'weights_positive': all(num(v) > 0 for v in p.values()), 'dropped_all_tight': dropped <= zero,
           'extra_tight_states': sorted(X[y] for y in zero - dropped), 'negative_slacks': len(neg),
           'm': str(sp.nsimplify(K.to_sympy(m))) if name != 'alpha (s^4-s^3+s^2+s-1)' else 'in Q(alpha)',
           'm_float': num(m), 'degenerate_blocks_after': len(after_blocks)}
    out.append(rec)
    print('junction s* = %s = %.12f: |S| %d -> %d, S_after subset: %s' % (name, rec['s'], len(Sb), len(Sa), rec['S_after_subset']))
    print('   W_{S_before}(s*): rank %d of %d (nullity %d); degenerate runs: %s' % (rank, len(Sb), len(Sb) - rank,
                                                                              [(i, L) for i, k, L in runs1d]))
    print('   2D slice components of S_before singular at s*: %d' % len(blocks))
    for fix, v, comp in blocks[:8]:
        print('      fixed coord %d = %d, %d cells: %s' % (fix, v, len(comp), [tuple(c for j, c in enumerate(cc) if j != fix) for cc in comp]))
    print('   exact KKT on S_after at s*: weights > 0: %s; all dropped states tight: %s; extra tight states: %d; negative '
          'slacks: %d; m = %s (%.15f); singular slice components in S_after: %d' %
          (rec['weights_positive'], rec['dropped_all_tight'], len(rec['extra_tight_states']), len(neg), rec['m'],
           rec['m_float'], len(after_blocks)))
(HERE / 'temporal_junctions_exact.json').write_text(json.dumps(out, indent=1, default=str) + '\n')

# f. the minimal degenerate chains at the three junctions and the sums of their null vectors (Thm 2.6 of seats/geometry.md:
#    a block can pin a KKT branch in place only if its null vector has zero sum)
print('\nminimal degenerate chains (path in the king graph with couplings s = rook step, s^2 = diagonal step):')
for (name, sv), couplings in zip(JUNCTIONS, ((1, 1, 1), (1, 2, 1, 2, 1), (1, 2, 1))):
    K = sp.QQ.algebraic_field(sv)
    t = K.from_sympy(sv)
    k = len(couplings) + 1
    rows = [[K.zero] * k for _ in range(k)]
    for i in range(k):
        rows[i][i] = K.one
    for i, e in enumerate(couplings):
        rows[i][i + 1] = rows[i + 1][i] = t if e == 1 else t * t
    D = DomainMatrix(rows, (k, k), K)
    ns = D.nullspace()
    vec = ns.to_Matrix().row(0)
    ssum = sum((K.from_sympy(e) for e in vec), K.zero)
    print('   %-26s couplings %-16s rank %d of %d, null vector %s, sum exactly zero: %s' %
          (name, ''.join('s' if e == 1 else 'S' for e in couplings).replace('S', '(s^2)'), D.rank(), k,
           [sp.nsimplify(sp.N(e, 30), [sp.sqrt(2), sp.sqrt(5)]) if name != 'alpha (s^4-s^3+s^2+s-1)' else round(float(sp.N(e)), 6) for e in vec],
           ssum == K.zero))
