#!/usr/bin/env python3
"""Independent verifier (shares no code with ../checks/) for the COMPLEX seat's n = 1 and Galois claims.

G1. The conjugates of theta(C7) (roots of x^3+7x^2-49x+49) are exactly 7/(1+2 s_j) over the roots s_j of
    s^3-2s^2-s+1, and those s_j are -1/lambda for lambda = 2cos(2 pi j/7), j = 3, 2, 1.
G2. p splits completely in Q(sqrt5, cos 2pi/7) iff p = +-1, +-6 mod 35 (brute-force root counts, primes < 2000);
    the first such prime is 29.
G3. det(I + sA(P_k)) = s^k sin((k+1)th)/sin th with cos th = 1/(2s) (s > 1/2), and det(I + sA(C_N)) =
    2 s^N (cos N th - (-1)^N) (numerical, 30 digits, random s); det(I + sA(P_k)) = I(P_(k-1); -s^2) (exact, k <= 12).
N1. m_7 = (2s+1)/7, m_5 = (s^2-s-1)/(s^2+s-5), m_4 = (s+1)/(2(s+2)) by direct linear solves; m_7 - m_5 vanishes on the
    u1-orbit and m_5 - m_4 on {1/phi, -phi, 1}, all simple zeros; slopes differ at u1 and at 1/phi (kinks).
N2. F_inf is not real-analytic at u1: F_inf = 7/(1+2s) on [0, u1] (left slope -3.14483), while F_inf >= F_1 = 1/m_5 on
    [u1, 1/phi] whose right slope at u1 is -1.39958; hence the right lower Dini derivative of F_inf at u1 is >= -1.39958.
N3. Bordered identity det_S N_{S+x} - N_S det_{S+x} = (w_x^T adj(W_SS) 1 - det_S)^2 for every S of Z7, x not in S,
    with N computed as -det of the bordered matrix (not as a sum of adjugate entries).
Run: PYTHONDONTWRITEBYTECODE=1 python -B -W error verify_complex_n1_galois.py
"""
import itertools
import random

import mpmath as mp
import sympy as sp

s, x = sp.symbols('s x')
mp.mp.dps = 40

# G1
th_roots = sorted(mp.polyroots([1, 7, -49, 49]))
sj = sorted(mp.polyroots([1, -2, -1, 1]))
vals = sorted(7 / (1 + 2 * r) for r in sj)
assert all(abs(a - b) < mp.mpf(10) ** -30 for a, b in zip(th_roots, vals))
lam = sorted([-1 / r for r in sj])
assert all(abs(a - b) < mp.mpf(10) ** -30 for a, b in zip(lam, sorted([2 * mp.cos(2 * mp.pi * j / 7) for j in (1, 2, 3)])))
print('G1: conjugates of theta = 7/(1+2 s_j) over the u1-orbit; s_j = -1/(2cos(2 pi j/7)), j=1,2,3: OK', flush=True)

# G2
split = []
for p in sp.primerange(3, 2000):
    if p in (5, 7):
        continue
    r2 = sum(1 for t in range(p) if (t * t + t - 1) % p == 0)
    r3 = sum(1 for t in range(p) if (t ** 3 - 2 * t * t - t + 1) % p == 0)
    full = (r2 == 2 and r3 == 3)
    assert full == (p % 35 in (1, 6, 29, 34)), p
    if full:
        split.append(p)
assert split[0] == 29
print('G2: complete splitting <=> p = +-1, +-6 mod 35 for all primes < 2000; first:', split[:6])

# G3
random.seed(7)


def A_path(k):
    return sp.Matrix(k, k, lambda i, j: 1 if abs(i - j) == 1 else 0)


def A_cyc(N):
    return sp.Matrix(N, N, lambda i, j: 1 if (i - j) % N in (1, N - 1) else 0)


for _ in range(6):
    sv = mp.mpf(random.uniform(0.51, 3.0))
    th = mp.acos(1 / (2 * sv))
    for k in range(1, 10):
        Mk = mp.matrix(k, k)
        for i in range(k):
            Mk[i, i] = 1
            if i + 1 < k:
                Mk[i, i + 1] = Mk[i + 1, i] = sv
        assert abs(mp.det(Mk) - sv ** k * mp.sin((k + 1) * th) / mp.sin(th)) < mp.mpf(10) ** -25
    for N in range(3, 12):
        Mc = mp.matrix(N, N)
        for i in range(N):
            Mc[i, i] = 1
            Mc[i, (i + 1) % N] = Mc[(i + 1) % N, i] = sv
        assert abs(mp.det(Mc) - 2 * sv ** N * (mp.cos(N * th) - (-1) ** N)) < mp.mpf(10) ** -20


def indep(m, z):
    tot = 0
    for r in range(m + 1):
        for S in itertools.combinations(range(m), r):
            if all(S[i + 1] - S[i] >= 2 for i in range(len(S) - 1)):
                tot += z ** r
    return sp.expand(tot)


for k in range(1, 13):
    assert sp.expand((sp.eye(k) + s * A_path(k)).det() - indep(k - 1, -s ** 2)) == 0
print('G3: path and cycle determinants in transfer-matrix form (random s, 1e-20) and det(I+sA(P_k)) = I(P_(k-1); -s^2): OK')

# N1
A7 = A_cyc(7)
W1 = sp.eye(7) + s * A7


def m_of(S):
    # m_S = 1/(1^T W^{-1} 1) computed as det(W_SS) / (-det of the bordered matrix), both by the Berkowitz algorithm
    S = list(S)
    M = W1.extract(S, S)
    d = sp.expand(M.berkowitz_det())
    bord = M.row_join(sp.ones(len(S), 1)).col_join(sp.Matrix([[1] * len(S) + [0]]))
    N = sp.expand(-bord.berkowitz_det())
    return sp.factor(sp.cancel(d / N))


m7, m5, m4 = m_of(range(7)), m_of((0, 2, 4, 5, 6)), m_of((0, 2, 4, 5))
assert sp.simplify(m7 - (2 * s + 1) / 7) == 0
assert sp.simplify(m5 - (s ** 2 - s - 1) / (s ** 2 + s - 5)) == 0
assert sp.simplify(m4 - (s + 1) / (2 * (s + 2))) == 0
n75 = sp.factor(sp.numer(sp.together(m7 - m5)))
n54 = sp.factor(sp.numer(sp.together(m5 - m4)))
assert sp.rem(n75, s ** 3 - 2 * s ** 2 - s + 1, s) == 0 and sp.degree(n75, s) == 3
assert sp.rem(n54, (s - 1) * (s ** 2 + s - 1), s) == 0 and sp.degree(n54, s) == 3
u1 = 1 / (2 * sp.cos(sp.pi / 7))
phi_inv = (sp.sqrt(5) - 1) / 2
sl = [float(sp.N(sp.diff(f, s).subs(s, pt), 30)) for f, pt in ((m7, u1), (m5, u1), (m5, phi_inv), (m4, phi_inv))]
assert abs(sl[0] - sl[1]) > 0.1 and abs(sl[2] - sl[3]) > 0.03
print('N1: m7, m5, m4 confirmed; coincidence sets = u1-orbit and {1/phi, -phi, 1}; slopes at u1 %.6f | %.6f, at 1/phi'
      ' %.6f | %.6f: kinks' % tuple(sl))

# N2
left = float(sp.N(-14 / (1 + 2 * u1) ** 2, 30))
right = float(sp.N((-sp.diff(m5, s) / m5 ** 2).subs(s, u1), 30))
assert abs(left + 3.144833) < 1e-5 and abs(right + 1.399582) < 1e-5
assert abs(float(sp.N(7 / (1 + 2 * u1))) - float(sp.N(1 / m5.subs(s, u1)))) < 1e-12
print('N2: F_inf left slope at u1 = %.6f; F_1 right slope at u1 = %.6f (F_1(u1) = theta): F_inf has a kink at u1' % (left, right))

# N3 (DomainMatrix over Z[s]; N as minus the bordered determinant, the slack numerator by Cramer's rule)
from sympy.polys.matrices import DomainMatrix
Rz = sp.ZZ[s]


def dm(rows):
    return DomainMatrix([[Rz.from_sympy(sp.sympify(e)) for e in r] for r in rows], (len(rows), len(rows[0])), Rz)


def Wrows(T):
    return [[W1[i, j] for j in T] for i in T]


def det_and_N(T):
    Wt = Wrows(T)
    d = Rz.to_sympy(dm(Wt).det())
    bord = [r + [1] for r in Wt] + [[1] * len(T) + [0]]
    return sp.expand(d), sp.expand(-Rz.to_sympy(dm(bord).det()))


cache = {}
cnt = 0
for r in range(1, 7):
    for S in itertools.combinations(range(7), r):
        S = list(S)
        if tuple(S) not in cache:
            cache[tuple(S)] = det_and_N(S)
        detS, NS = cache[tuple(S)]
        Ws = Wrows(S)
        # adj(W_SS) 1 by Cramer: component i = det of W_SS with column i replaced by ones
        adj1 = []
        for i in range(r):
            Mi = [row[:i] + [1] + row[i + 1:] for row in Ws]
            adj1.append(Rz.to_sympy(dm(Mi).det()))
        for xo in range(7):
            if xo in S:
                continue
            T = tuple(sorted(S + [xo]))
            if T not in cache:
                cache[T] = det_and_N(list(T))
            detT, NT = cache[T]
            sig = sp.expand(sum(W1[xo, S[i]] * adj1[i] for i in range(r)) - detS)
            assert sp.expand(detS * NT - NS * detT - sig ** 2) == 0
            cnt += 1
print('N3: bordered identity holds for all %d (S, x) pairs at n = 1' % cnt, flush=True)
print('ALL n = 1 / GALOIS CHECKS PASSED')
