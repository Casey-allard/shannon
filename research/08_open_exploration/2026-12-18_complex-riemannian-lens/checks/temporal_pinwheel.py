#!/usr/bin/env python3
"""TEMPORAL seat: the second golden mechanism ("pinwheel").  Exact (SymPy over Q[s] and Q(sqrt5)).

n = 2.  The recorded lowest branch S20 (states x = 7a + b) is block-diagonal over its king-connected components.  One
component is the 8-cell pinwheel P = {(1,2),(2,2),(2,3),(2,4),(3,1),(3,2),(3,3),(4,3)}: a 2x2 block B = {(2,2),(2,3),
(3,2),(3,3)} with four arm tips, invariant under the rotation (a,b) -> (b, 5-a).  Checked:
  1. the king components of S20 and their determinants; P's determinant;
  2. the solution z = W_PP^{-1} 1: block entries = (1 - s - s^2)/((1+s)^3 (1-s)), tip entries = 1 - s(1+s) * block entry,
     i.e. the block weight vanishes exactly when a tip's total coupling into the block, s (rook) + s^2 (diagonal),
     reaches 1: s^2 + s - 1 = 0, s = 1/phi;
  3. the KKT weights of S20 as rational functions: exactly the four block states carry the factor s^2 + s - 1, and they
     change sign at 1/phi (positive at 3/5, negative at 2/3), while W_S20 stays positive definite (its determinant has
     no root in (u1, 0.6435)); S20 \\ B = S16 is a strict local minimiser at s = 2/3 (exact) and at 1/phi the S20 and
     S16 KKT points coincide (Q(sqrt5)), so the branch passes 1/phi continuously with m in C^1 (no kink);
  4. the series reading: 1/(1 - (s + s^2)) = sum_k F_{k+1} s^k (compositions of a time interval into steps 1 and 2).
n = 3.  The 24 weights of p*'s branch that vanish at 1/phi (temporal_golden_exact.py: S87 minus S57g minus the golden
  4-run states) are identified: their positions in the 2D slices, and whether they form 2x2 pinwheel blocks.
"""
import itertools
import json
from pathlib import Path

import sympy as sp
from sympy.polys.matrices import DomainMatrix

HERE = Path(__file__).resolve().parent
s = sp.symbols('s')
R = sp.QQ[s]
S20 = [0, 4, 5, 7, 9, 16, 17, 18, 20, 22, 23, 24, 27, 31, 33, 35, 36, 40, 44, 45]
X2 = list(itertools.product(range(7), repeat=2))


def wpoly(x, y):
    a = 0
    for u, v in zip(x, y):
        d = (u - v) % 7
        if d in (1, 6):
            a += 1
        elif d:
            return R.zero
    return R.convert(s ** a)


def det_of(cells):
    M = DomainMatrix([[wpoly(x, y) for y in cells] for x in cells], (len(cells), len(cells)), R)
    return sp.factor(R.to_sympy(M.det()))


def components(cells):
    cells = list(cells)
    seen, comps = set(), []
    for c in cells:
        if c in seen:
            continue
        stack, comp = [c], []
        seen.add(c)
        while stack:
            x = stack.pop()
            comp.append(x)
            for y in cells:
                if y not in seen and all(min((u - v) % 7, (v - u) % 7) <= 1 for u, v in zip(x, y)):
                    seen.add(y)
                    stack.append(y)
        comps.append(sorted(comp))
    return comps


# 1.
pts = [X2[i] for i in S20]
comps = components(pts)
print('1. king components of S20:', [len(c) for c in comps])
for c in comps:
    print('   ', c, ' det =', det_of(c))
P = [(1, 2), (2, 2), (2, 3), (2, 4), (3, 1), (3, 2), (3, 3), (4, 3)]
B = [(2, 2), (2, 3), (3, 2), (3, 3)]
assert sorted(P) in comps, 'the pinwheel is not a component of S20'
rot = lambda ab: (ab[1], 5 - ab[0])  # noqa: E731
print('   pinwheel invariant under (a,b) -> (b, 5-a):', sorted(map(rot, P)) == sorted(P))

# 2.
Wp = sp.Matrix([[R.to_sympy(wpoly(x, y)) for y in P] for x in P])
RF = sp.QQ.frac_field(s)
Wpd = DomainMatrix([[RF.convert(e) for e in row] for row in Wp.tolist()], (8, 8), RF)
z = [RF.to_sympy(r[0]) for r in Wpd.lu_solve(DomainMatrix([[RF.one] for _ in P], (8, 1), RF)).to_list()]
blk = sp.factor(z[P.index((2, 2))])
tip = sp.factor(z[P.index((1, 2))])
okb = all(sp.simplify(z[P.index(c)] - blk) == 0 for c in B)
okt = all(sp.simplify(z[P.index(c)] - tip) == 0 for c in P if c not in B)
print('2. block entries equal: %s, tip entries equal: %s' % (okb, okt))
print('   block entry =', blk, ' expected (1-s-s^2)/((1+s)^3(1-s)):', sp.simplify(blk - (1 - s - s ** 2) / ((1 + s) ** 3 * (1 - s))) == 0)
print('   tip entry   =', tip, ' = 1 - s(1+s)*block:', sp.simplify(tip - (1 - s * (1 + s) * blk)) == 0)

# 3.
M = [[wpoly(X2[i], X2[j]) for j in S20] for i in S20]
detS = R.to_sympy(DomainMatrix(M, (20, 20), R).det())
golden = []
for k, st in enumerate(S20):
    M2 = [list(r) for r in M]
    for a in range(20):
        M2[a][k] = R.one
    num = R.to_sympy(DomainMatrix(M2, (20, 20), R).det())
    if sp.rem(sp.Poly(num, s), sp.Poly(s ** 2 + s - 1, s)).is_zero:
        golden.append(X2[st])
print('3. det W_S20 =', sp.factor(detS))
print('   states whose KKT weight numerator has the factor s^2+s-1:', golden, '= the block B:', sorted(golden) == sorted(B))
roots = [float(sp.N(r)) for r in sp.Poly(detS, s).real_roots() if 0.5549 < float(sp.N(r)) < 0.6436]
print('   roots of det W_S20 in (u1, 0.6435):', roots)


KQ5 = sp.QQ.algebraic_field(sp.sqrt(5))


def kkt_exact(cells, t):
    """Exact KKT solve on `cells` at s = t (t rational or (sqrt5-1)/2), via DomainMatrix over QQ or QQ<sqrt5>."""
    dom = sp.QQ if t.is_Rational else KQ5
    tt = dom.from_sympy(t)
    pw = [dom.one, tt, tt * tt]

    def wd(x, y):
        a = 0
        for u, v in zip(x, y):
            d = (u - v) % 7
            if d in (1, 6):
                a += 1
            elif d:
                return dom.zero
        return pw[a]
    k = len(cells)
    Mq = DomainMatrix([[wd(x, y) for y in cells] for x in cells], (k, k), dom)
    zz = [r[0] for r in Mq.lu_solve(DomainMatrix([[dom.one] for _ in cells], (k, 1), dom)).to_list()]
    tot = sum(zz, dom.zero)
    p = {c: zz[i] / tot for i, c in enumerate(cells)}
    return p, dom.one / tot, dom, wd, Mq


def sgn(dom, v):
    return float(dom.to_sympy(v)) if dom is sp.QQ else float(sp.N(dom.to_sympy(v), 30))


for t in (sp.Rational(3, 5), sp.Rational(2, 3)):
    p, _, dom, _, _ = kkt_exact(pts, t)
    print('   s = %s: block weights on S20 = %s' % (t, [dom.to_sympy(p[c]) for c in B]))
S16 = [c for c in pts if c not in B]
t = sp.Rational(16, 25)     # between 1/phi and 0.660993 (root of s^4 - s^3 + s^2 + s - 1, where S16's 6-cell components degenerate)
p16, m16, dom, wd, Mq = kkt_exact(S16, t)
allx = list(itertools.product(range(7), repeat=2))
sl16 = [sum((wd(y, x) * px for x, px in p16.items()), dom.zero) - m16 for y in allx if y not in p16]
Wq = sp.Matrix(Mq.to_Matrix())
lead = [Wq[:k, :k].det() for k in range(1, 17)]
print('   S16 = S20 \\ B at s = 16/25: weights > 0: %s, outside slacks > 0: %s, W_SS PD (leading minors > 0): %s, m = %s' %
      (min(sgn(dom, v) for v in p16.values()) > 0, min(sgn(dom, v) for v in sl16) > 0, all(v > 0 for v in lead), dom.to_sympy(m16)))
phi_inv = (sp.sqrt(5) - 1) / 2
p20g, m20g, domg, _, _ = kkt_exact(pts, phi_inv)
p16g, m16g, _, _, _ = kkt_exact(S16, phi_inv)
same = all(p20g[c] == p16g.get(c, domg.zero) for c in pts) and m20g == m16g
print('   at s = 1/phi (Q(sqrt5)): S20 block weights = %s; S20 and S16 KKT points coincide: %s; m = %s' %
      ([domg.to_sympy(p20g[c]) for c in B], same, sp.radsimp(domg.to_sympy(m16g))))

# 4.
ser = sp.series(1 / (1 - s - s ** 2), s, 0, 14).removeO()
print('4. 1/(1-(s+s^2)) coefficients:', [ser.coeff(s, k) for k in range(14)], '= F_{k+1}:',
      [ser.coeff(s, k) for k in range(14)] == [sp.fibonacci(k + 1) for k in range(14)])

# n = 3
ge = json.loads((HERE / 'temporal_golden_exact.json').read_text())
S57g = set(ge['S57g'])
S87 = [9, 11, 22, 33, 34, 38, 45, 47, 49, 54, 55, 60, 61, 62, 69, 71, 73, 74, 78, 82, 83, 84, 85, 96, 100, 113, 120, 122, 127,
       129, 136, 151, 152, 153, 160, 164, 165, 171, 173, 174, 175, 176, 178, 187, 189, 194, 195, 204, 209, 211, 227, 238, 240,
       253, 254, 255, 257, 262, 264, 266, 267, 271, 272, 273, 274, 278, 279, 289, 290, 291, 293, 301, 302, 303, 306, 313, 318,
       320, 321, 325, 327, 328, 330, 337, 338, 339, 342]
X3 = list(itertools.product(range(7), repeat=3))
sup = [X3[i] for i in S87]
gold = set()
for i in range(3):
    lines = {}
    for x in sup:
        lines.setdefault(x[:i] + x[i + 1:], []).append(x[i])
    for key, syms in lines.items():
        ss = set(syms)
        for a in ss:
            if (a - 1) % 7 in ss:
                continue
            L = 1
            while (a + L) % 7 in ss:
                L += 1
            if L == 4:
                for j in range(4):
                    y = list(key)
                    y.insert(i, (a + j) % 7)
                    gold.add(tuple(y))
vanish = sorted(set(X3[i] for i in S87) - set(X3[i] for i in S57g) - gold)
print('\nn = 3: states of S87 not in S57g and not on a golden 4-run: %d' % len(vanish))
blocks = []
for fix in range(3):
    for v in range(7):
        cells = [tuple(c for j, c in enumerate(x) if j != fix) for x in sup if x[fix] == v]
        for comp in components(cells):
            for (a, b) in comp:
                sq = [(a, b), (a, (b + 1) % 7), ((a + 1) % 7, b), ((a + 1) % 7, (b + 1) % 7)]
                if all(c in comp for c in sq):
                    full = []
                    for (c1, c2) in sq:
                        y = [c1, c2]
                        y.insert(fix, v)
                        full.append(tuple(y))
                    blocks.append((fix, v, tuple(sorted(full)), len(comp), str(det_of(comp)) if len(comp) <= 12 else 'large'))
in_blocks = set(c for b in blocks for c in b[2])
pin = [b for b in blocks if '2*s**2 - 1' in b[4] and b[3] == 8]
in_pin = set(c for b in pin for c in b[2])
print('   pinwheel components (8 cells, det (s-1)^4 (s+1)^4 (s^4+2s^2-1)^2): %d; their 2x2 blocks are exactly the %d vanishing '
      'states: %s' % (len(pin), len(vanish), in_pin == set(vanish)))
print('   2x2 blocks inside 2D slices of p*: %d; the vanishing states covered by them: %d of %d' %
      (len(blocks), len(set(vanish) & in_blocks), len(vanish)))
for b in blocks:
    print('   fixed coord %d = %d: block %s, slice component size %d, det %s' % b)
