#!/usr/bin/env python3
"""Base case n = 1, every s in (0, 1): all KKT points of m_1(s) = min_{p in simplex} p^T W_s p, W_s = I + s A(C7).

Exact: integer polynomials in s and exact real-root isolation (SymPy); no floating point enters a decision.
For each support S (one representative per dihedral orbit; 17 nonempty orbits), with D = det W_SS(s) and
N = adj(W_SS(s)) 1 (polynomials), the KKT candidate on S is
    p_i = N_i / sum N,   m = D / sum N,   slack_j = (W p)_j - m = (s * sum_{i in S, i ~ j} N_i - D) / sum N.
(At every s where D != 0 and sum N != 0 this is the unique solution of W_SS p = m 1, 1^T p = 1.)
KKT on S at s      <=>  every p_i > 0 and every slack_j >= 0;
strict local min   <=>  KKT, every slack_j > 0, and R = Z^T W_SS Z positive definite (Z = [I; -1^T] spans
                        the tangent space 1^T d = 0), by Sylvester's criterion on its leading principal minors.
(0, 1) is cut at every real root of every polynomial above; on each open cell all signs are constant and are
read off exactly at a rational sample point. Cells are reported with exact algebraic endpoints.
C1 on each KKT cell: exact rational values at three rational points of the cell from the n = 1 closed form
C1 = 2 Var_p(x) + E^2 + E_q[(x(X)-x(Y))^2], x = p/m, E = 1 - <x>_p (n1_rational.py checks this form against
the definitions at rational s, sharing no code). C1 >= E^2 > 0 is the proof; the values are for the record.
Output: n1_branches.json (next to this script).
"""
import itertools
import json
from fractions import Fraction as Fr
from pathlib import Path

import sympy as sp

s = sp.symbols('s')
N = 7
ADJ = [[1 if (i - j) % N in (1, N - 1) else 0 for j in range(N)] for i in range(N)]
HERE = Path(__file__).resolve().parent


def dihedral_images(S):
    return {tuple(sorted((g * x + r) % N for x in S)) for r in range(N) for g in (1, -1)}


reps, seen = [], set()
for k in range(1, N + 1):
    for S in itertools.combinations(range(N), k):
        if S not in seen:
            orb = dihedral_images(S)
            seen |= orb
            reps.append((S, len(orb)))
assert sum(o for _, o in reps) == 2 ** N - 1 and len(reps) == 17


def roots_01(P):
    if P.degree() <= 0:
        return []
    return [r for r in P.real_roots() if 0 < r < 1]


def desc(r):
    if r in (0, 1) or isinstance(r, sp.Rational):
        return str(r)
    return '%.12f, root of %s' % (float(sp.N(r, 30)), sp.minimal_polynomial(r, s))


def c1_exact(S, t):
    """n = 1 closed form at rational s = t (Fractions)."""
    k = len(S)
    Wm = [[Fr(1) if i == j else t * ADJ[S[i]][S[j]] for j in range(k)] for i in range(k)]
    # Gaussian elimination for x = W^{-1} 1
    M = [row[:] + [Fr(1)] for row in Wm]
    for c in range(k):
        piv = next(r for r in range(c, k) if M[r][c] != 0)
        M[c], M[piv] = M[piv], M[c]
        for r in range(k):
            if r != c and M[r][c] != 0:
                f = M[r][c] / M[c][c]
                M[r] = [a - f * b for a, b in zip(M[r], M[c])]
    x = [M[i][k] / M[i][i] for i in range(k)]
    sig = sum(x)
    p = [xi / sig for xi in x]
    mean = sum(pi * xi for pi, xi in zip(p, x))
    E = 1 - mean
    Vh = sum(pi * (xi - mean) ** 2 for pi, xi in zip(p, x))
    grad = sum(p[i] * p[j] * t * (x[i] - x[j]) ** 2 * sig for i in range(k) for j in range(k) if ADJ[S[i]][S[j]])
    return 2 * Vh + E * E + grad, E, 1 / sig


branches = []
for S, orb in reps:
    k = len(S)
    Wss = sp.Matrix(k, k, lambda i, j: (1 if i == j else s * ADJ[S[i]][S[j]]))
    D = sp.Poly(Wss.det(method='berkowitz'), s)
    adj = Wss.adjugate(method='berkowitz') if k > 1 else sp.Matrix([[1]])
    Nv = [sp.Poly(sp.expand(sum(adj[i, j] for j in range(k))), s) for i in range(k)]
    SN = sum(Nv[1:], Nv[0])
    slack = [(j, sp.Poly(s, s) * sum([Nv[i] for i in range(k) if ADJ[j][S[i]]], sp.Poly(0, s)) - D)
             for j in range(N) if j not in S]
    if k > 1:
        Z = sp.zeros(k, k - 1)
        for i in range(k - 1):
            Z[i, i], Z[k - 1, i] = 1, -1
        R = (Z.T * Wss * Z).applyfunc(sp.expand)
        minors = [sp.Poly(R[:t, :t].det(method='berkowitz'), s) for t in range(1, k)]
    else:
        minors = []
    polys = [D, SN] + Nv + [P for _, P in slack] + minors
    cuts = sorted({r for P in polys for r in roots_01(P)}, key=lambda r: sp.N(r, 60))
    pts = [sp.Integer(0)] + cuts + [sp.Integer(1)]
    for a, b in zip(pts[:-1], pts[1:]):
        lo, hi = sp.Rational(sp.N(a, 80)), sp.Rational(sp.N(b, 80))
        samples = [lo + (hi - lo) * f for f in (sp.Rational(1, 4), sp.Rational(1, 2), sp.Rational(3, 4))]
        assert all(a < t < b for t in samples)
        t = samples[1]
        assert all(P.eval(t) != 0 for P in polys if P.degree() > 0)
        sn = SN.eval(t)
        pv = [Pn.eval(t) / sn for Pn in Nv]
        sv = [P.eval(t) / sn for _, P in slack]
        kkt = all(v > 0 for v in pv) and all(v >= 0 for v in sv)
        if not kkt:
            continue
        strict = all(v > 0 for v in sv) and all(P.eval(t) > 0 for P in minors)
        neg = sum(1 for P in minors if P.eval(t) <= 0)
        c1s = []
        for tt in samples:
            C1, E, m = c1_exact(S, Fr(int(tt.p), int(tt.q)))
            assert C1 >= E * E > 0
            c1s.append(float(C1))
        m_expr = sp.factor(D.as_expr() / SN.as_expr())
        branches.append(dict(support=list(S), orbit_size=orb, s_lo=desc(a), s_hi=desc(b),
                             s_lo_float=float(sp.N(a, 30)), s_hi_float=float(sp.N(b, 30)),
                             strict_local_min=bool(strict), m=str(m_expr),
                             m_mid=float(sp.N(m_expr.subs(s, t), 20)), C1_at_quarter_points=c1s))

print('KKT cells of m_1(s) on (0,1) (one support per dihedral orbit):')
for b in branches:
    print('  S=%-21s orb %2d  s in (%.10f, %.10f)  strict=%-5s  m=%-40s C1 at 1/4,1/2,3/4: %s'
          % (b['support'], b['orbit_size'], b['s_lo_float'], b['s_hi_float'], b['strict_local_min'], b['m'],
             ', '.join('%.4f' % c for c in b['C1_at_quarter_points'])))

# exact facts about the two global-minimum branches on [u1, 1)
m_P4K1 = sp.factor(sp.sympify([b for b in branches if b['support'] == [0, 1, 2, 3, 5]][0]['m']))
m_P2 = sp.factor(sp.sympify([b for b in branches if b['support'] == [0, 1, 3, 5]][0]['m']))
diff = sp.factor(m_P4K1 - m_P2)
print('m(P4+K1) =', m_P4K1, ';  m(P2+2K1) =', m_P2, ';  difference =', diff)
rphi = (sp.sqrt(5) - 1) / 2
assert sp.simplify(m_P4K1.subs(s, rphi) - 1 / (1 + sp.sqrt(5))) == 0
assert sp.simplify(m_P2.subs(s, rphi) - 1 / (1 + sp.sqrt(5))) == 0
u1 = 1 / (2 * sp.cos(sp.pi / 7))
assert abs(sp.N(m_P4K1.subs(s, u1) - (1 + 2 * u1) / 7, 80)) < sp.Float('1e-70')
P4 = sp.Matrix(4, 4, lambda i, j: 1 if i == j else (s if abs(i - j) == 1 else 0))
assert sp.expand(P4.det() - (s ** 2 + s - 1) * (s ** 2 - s - 1)) == 0
(HERE / 'n1_branches.json').write_text(json.dumps(dict(
    branches=branches, m_P4K1=str(m_P4K1), m_P2K1K1=str(m_P2), m_difference=str(diff)), indent=1))
print('wrote', HERE / 'n1_branches.json')
