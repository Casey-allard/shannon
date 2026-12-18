#!/usr/bin/env python3
"""COMPLEX seat, n = 3 follow-up: the branch that continues p* just above s = 1/phi.

complex_branches_n3.py found (Danskin face analysis) that the lowest continuation of the p* branch past 1/phi drops the
six states of a vertex of the degenerate face and settles on 57 states, with value below the 63-state point of
2026-12-18_golden-convergents. This script
  1. rebuilds that 57-state support S57u and lists which weights of the 87-branch vanish at 1/phi;
  2. computes m_S87 and m_S57u as reduced rational functions (multi-modular, as in complex_branches_n3.py), checks
     m_S57u(1/phi) = m_S87(1/phi) = (165 - 4 sqrt5)/5429 and the slopes there, and the multiplicity of s^2+s-1 in
     numer(m_S87 - m_S57u) (1 = transversal crossing = kink); prints the zeros and poles of the reduced m_S87;
  3. solves the KKT system exactly at s = 34/55 (a Fibonacci convergent above 1/phi) on S57u, checks every weight and
     every outside slack exactly, and computes C1 there exactly (definition of W4_C1N3 section 1, as implemented in
     2026-12-18_golden-convergents/checks/golden_n3.py); does the same for the 63-state point for comparison;
  4. compares S57u with the 57-state C1<0 basin of 2026-12-18_subproduct-c1-conjecture (rebuilt from S62 the same way
     as there) up to the symmetry group of C7^3 (order 16464);
  5. follows the S57u branch upward until its first support change.
Run: PYTHONDONTWRITEBYTECODE=1 python -B -W error complex_n3_golden57.py > complex_n3_golden57.out.txt
"""
import itertools
import json
import sys
from fractions import Fraction as Fr
from pathlib import Path

import mpmath as mp
import numpy as np
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
import complex_exactlib as L  # noqa: E402

s = sp.symbols('s')
X = L.states(3)
S87 = [9, 11, 22, 33, 34, 38, 45, 47, 49, 54, 55, 60, 61, 62, 69, 71, 73, 74, 78, 82, 83, 84, 85, 96, 100, 113, 120, 122,
       127, 129, 136, 151, 152, 153, 160, 164, 165, 171, 173, 174, 175, 176, 178, 187, 189, 194, 195, 204, 209, 211, 227, 238,
       240, 253, 254, 255, 257, 262, 264, 266, 267, 271, 272, 273, 274, 278, 279, 289, 290, 291, 293, 301, 302, 303, 306, 313,
       318, 320, 321, 325, 327, 328, 330, 337, 338, 339, 342]
S62 = [3, 18, 20, 29, 30, 34, 38, 39, 43, 48, 54, 57, 59, 64, 67, 73, 74, 98, 108, 117, 118, 127, 131, 132, 137, 139, 140,
       142, 143, 152, 162, 171, 176, 178, 193, 194, 196, 205, 207, 214, 216, 218, 229, 231, 240, 258, 266, 268, 275, 276, 278,
       280, 290, 292, 295, 300, 302, 305, 307, 310, 319, 337]
ZEROED = [(0, 4, 5), (0, 4, 6), (5, 2, 5), (5, 3, 0), (5, 4, 0), (6, 2, 5)]
PHI_INV = (5 ** 0.5 - 1) / 2
A7 = np.zeros((7, 7))
for i in range(7):
    A7[i, (i + 1) % 7] = A7[i, (i - 1) % 7] = 1
OUT = {}


def W3(x):
    W1 = np.eye(7) + x * A7
    return np.kron(np.kron(W1, W1), W1)


def active_set(W, S0, maxit=3000, tol=1e-13):
    S_ = set(S0)
    for _ in range(maxit):
        idv = np.array(sorted(S_))
        z = np.linalg.solve(W[np.ix_(idv, idv)], np.ones(len(idv)))
        ps, mm = z / z.sum(), 1 / z.sum()
        if ps.min() < -tol:
            S_.discard(int(idv[np.argmin(ps)]))
            continue
        full = np.zeros(343)
        full[idv] = ps
        sl = W @ full - mm
        sl[idv] = np.inf
        if sl.min() < -tol:
            S_.add(int(np.argmin(sl)))
            continue
        return idv.tolist(), mm, full
    return None


def tangent_lmin(W, S):
    k = len(S)
    Q, _ = np.linalg.qr(np.column_stack([np.ones(k), np.eye(k)[:, :k - 1]]))
    return float(np.linalg.eigvalsh(Q[:, 1:].T @ W[np.ix_(S, S)] @ Q[:, 1:])[0])


# 1. the support just above 1/phi
Sp = [i for i in S87 if X[i] not in ZEROED]
S57u, m_eps, _ = active_set(W3(PHI_INV + 1e-5), Sp)
print('1. S57u (|S| = %d) =' % len(S57u), S57u)
OUT['S57u'] = S57u


def polys(S, nprimes=12):
    E = L.adj_exponent_matrix(S, 3)
    k = len(S)
    deg = 3 * k + 2
    cm = []
    for p in L.PRIMES[:nprimes]:
        xs = np.arange(1, deg + 33, dtype=np.int64) * 7919 % p
        det, N, u, sg, ok = L.eval_branch_modp_safe(E, np.zeros((0, k), dtype=np.int64), xs, p)
        assert ok.all()
        vals = np.column_stack([det, N, u])
        c = L.interp_columns_fast(vals, xs, p, deg)
        for xi, row in zip(xs[deg + 1:], vals[deg + 1:]):
            acc = np.zeros(c.shape[0], dtype=np.int64)
            for d in range(deg, -1, -1):
                acc = ((acc * int(xi)) % p + c[:, d]) % p
            assert np.array_equal(acc, row % p)
        cm.append(c)
    C = L.crt_matrix(cm, L.PRIMES[:nprimes])
    assert C == L.crt_matrix(cm[:nprimes - 2], L.PRIMES[:nprimes - 2])
    P = [sp.Poly(list(reversed(c)), s) for c in C]
    g = sp.gcd(P[0], P[1])
    return {'det': P[0], 'N': P[1], 'u': P[2:], 'num': sp.quo(P[0], g), 'den': sp.quo(P[1], g)}


F = sp.Poly(s ** 2 + s - 1, s)


def mult(P, f):
    k, q = 0, P
    while not q.is_zero:
        qo, r = sp.div(q, f)
        if not r.is_zero:
            break
        q, k = qo, k + 1
    return k


b87 = polys(S87)
b57 = polys(S57u)
assert sp.Rational(b87['det'].eval(sp.Rational(3, 5))) / sp.Rational(b87['N'].eval(sp.Rational(3, 5))) == sp.Rational(2218112, 77998197)
k87 = mult(b87['N'], F)
vanish = [X[S87[i]] for i, u in enumerate(b87['u']) if mult(u, F) > k87]
print('   weights of the 87-branch that vanish at 1/phi (weight numerator has s^2+s-1 to a higher power than N):', vanish)
OUT['p87_weights_vanishing_at_inv_phi'] = [list(v) for v in vanish]

# 2. reduced branch functions, values and slopes at 1/phi
R5 = sp.sqrt(5)
t_ = (R5 - 1) / 2


def at_golden(P):
    r = sp.rem(P, F).all_coeffs()
    a, b = (r[1], r[0]) if len(r) == 2 else (r[0], 0)
    return sp.Integer(a) + sp.Integer(b) * t_


def val_slope(b):
    D, N = b['num'], b['den']
    v = sp.radsimp(at_golden(D) / at_golden(N))
    sl = sp.radsimp(at_golden(D.diff(s) * N - D * N.diff(s)) / at_golden(N ** 2))
    return v, sl


v87, sl87 = val_slope(b87)
v57, sl57 = val_slope(b57)
print('\n2. reduced degrees: m_S87 %d/%d, m_S57u %d/%d' % (b87['num'].degree(), b87['den'].degree(), b57['num'].degree(), b57['den'].degree()))
print('   m_S87(1/phi) = %s, m_S57u(1/phi) = %s  (equal: %s)' % (v87, v57, sp.simplify(v87 - v57) == 0))
print('   slopes at 1/phi: m_S87\' = %s = %.12f;  m_S57u\' = %s = %.12f' % (sl87, float(sl87), sl57, float(sl57)))
assert sp.simplify(v87 - v57) == 0
diffnum = sp.Poly(sp.expand(b87['num'].as_expr() * b57['den'].as_expr() - b57['num'].as_expr() * b87['den'].as_expr()), s)
kd = mult(diffnum, F)
print('   multiplicity of s^2+s-1 in numer(m_S87 - m_S57u) = %d  (1 = transversal crossing: a kink of size %.6e)' % (kd, float(sl87 - sl57)))
OUT['inv_phi'] = {'m': str(v87), 'slope_87': str(sl87), 'slope_57u': str(sl57), 'slope_jump': float(sl87 - sl57), 'crossing_multiplicity': kd}
print('   m_S87 = num/den with')
for lab, P in (('num', b87['num']), ('den', b87['den'])):
    fl = sp.factor_list(P.as_expr())
    print('     %s = %s * %s' % (lab, fl[0], ' * '.join('(%s)^%d' % (f, e) for f, e in fl[1])))
    rts = []
    for f, e in fl[1]:
        rts += [complex(z) for z in sp.Poly(f, s).nroots(n=30)] * int(e)     # roots of each irreducible factor
    rts.sort(key=lambda z: (abs(z.imag) > 1e-20, z.real))
    print('       roots:', ', '.join(('%.8f' % z.real) if abs(z.imag) < 1e-20 else ('%.6f%+.6fi' % (z.real, z.imag)) for z in rts))
    OUT['m87_' + lab] = {'factors': [[str(f), int(e)] for f, e in fl[1]], 'roots': [[z.real, z.imag] for z in rts]}

# 3. exact KKT and C1 at s = 34/55


def exact_kkt(S, q):
    k = len(S)

    def w(i, j):
        v = Fr(1)
        for a, b in zip(X[i], X[j]):
            d = (a - b) % 7
            if d in (1, 6):
                v *= q
            elif d:
                return Fr(0)
        return v
    M = [[w(S[i], S[j]) for j in range(k)] + [Fr(1)] for i in range(k)]
    for c in range(k):
        r = next(r for r in range(c, k) if M[r][c] != 0)
        M[c], M[r] = M[r], M[c]
        pv = M[c][c]
        M[c] = [v / pv for v in M[c]]
        for r in range(k):
            if r != c and M[r][c] != 0:
                f = M[r][c]
                M[r] = [a - f * b for a, b in zip(M[r], M[c])]
    z = [M[i][k] for i in range(k)]
    tot = sum(z)
    p = {S[i]: z[i] / tot for i in range(k)}
    m = 1 / tot
    slack = {y: sum(w(y, x) * px for x, px in p.items()) - m for y in range(343) if y not in p}
    return p, m, slack, w


def c1_exact(p, m, w):
    S = sorted(p)

    def a(i, j):
        return sum(1 for u, v in zip(X[i], X[j]) if (u - v) % 7 in (1, 6))
    q = {(i, j): p[i] * p[j] * w(i, j) / m for i in S for j in S}
    h = {i: sum(w(i, j) * a(i, j) * p[j] for j in S) / m for i in S}
    E = sum(q[i, j] * a(i, j) for i in S for j in S)
    varh = sum(p[i] * (h[i] - E) ** 2 for i in S)
    varr = sum(q[i, j] * (a(i, j) - h[i] - h[j] + E) ** 2 for i in S for j in S if q[i, j] != 0)
    return 2 * varh + E - varr


q34 = Fr(34, 55)
W34 = W3(34 / 55)
S63, m63f, _ = active_set(W34, S87)
res3 = {}
for lab, S in (('57u', S57u), ('63', S63)):
    p, m, slack, w = exact_kkt(S, q34)
    okw = all(v > 0 for v in p.values())
    oks = all(v >= 0 for v in slack.values())
    c1 = c1_exact(p, m, w)
    lmin = tangent_lmin(W34, S)
    res3[lab] = {'size': len(S), 'm': str(m), 'm_float': float(m), 'weights_positive': okw, 'slacks_nonnegative': oks,
                 'tangent_lmin': lmin, 'C1': float(c1), 'C1_positive': c1 > 0}
    print('\n3. s = 34/55, support %s (|S| = %d): exact KKT (weights > 0: %s, outside slacks >= 0: %s), m = %.15f,'
          ' tangent lambda_min = %.4e, C1 = %.9f (exact sign > 0: %s)' % (lab, len(S), okw, oks, float(m), lmin, float(c1), c1 > 0))
print('   m(57u) - m(63) = %.6e' % (res3['57u']['m_float'] - res3['63']['m_float']))
OUT['s_34_55'] = res3

# 4. compare with the subproduct-campaign 57-state basin (rebuilt as there: S62 tracked by KKT in steps of 0.0025)
Sb = list(S62)
for x in np.arange(0.6, 0.61751, 0.0025):
    Sb = active_set(W3(x), Sb, tol=1e-12)[0]
print('\n4. subproduct-campaign basin rebuilt: |S| = %d' % len(Sb))
perms = []
for sg in itertools.product((1, -1), repeat=3):
    for sh in itertools.product(range(7), repeat=3):
        for pm in itertools.permutations(range(3)):
            perm = []
            for x_ in X:
                y = [(sg[k] * x_[k] + sh[k]) % 7 for k in range(3)]
                perm.append(49 * y[pm[0]] + 7 * y[pm[1]] + y[pm[2]])
            perms.append(perm)


def canon(S):
    return min(tuple(sorted(pp[i] for i in S)) for pp in perms)


same_class = canon(S57u) == canon(Sb)
overlap = max(len(set(pp[i] for i in Sb) & set(S57u)) for pp in perms)
print('   same symmetry class as S57u: %s; best overlap after a symmetry: %d of 57' % (same_class, overlap))
OUT['compare_subproduct_basin'] = {'same_class': same_class, 'best_overlap': overlap}

# 5. follow S57u upward
S_ = S57u
first = None
for x in np.arange(PHI_INV + 1e-5, 0.70, 2e-4):
    W = W3(x)
    r = active_set(W, S_)
    if r[0] != S_ or tangent_lmin(W, r[0]) <= 1e-12:
        first = (float(x), len(r[0]), tangent_lmin(W, r[0]), sorted(set(S_) - set(r[0])), sorted(set(r[0]) - set(S_)))
        break
    S_ = r[0]
if first:
    print('\n5. S57u branch: first support change / second-order failure at s ~ %.4f -> |S| = %d (tangent lmin %.2e);'
          ' removed %s added %s' % (first[0], first[1], first[2], [X[i] for i in first[3]], [X[i] for i in first[4]]))
OUT['S57u_first_change'] = first
Path(__file__).with_suffix('.json').write_text(json.dumps(OUT, indent=1, default=str) + '\n')
print('wrote', Path(__file__).with_suffix('.json').name)
