#!/usr/bin/env python3
"""Adversarial check of TMP-1, TMP-2, TMP-4, TMP-5, TMP-21 (temporal seat, Prop 1-3, 4-window, ladder).

Independent methods (the seat used SymPy symbolic algebra):
  * determinants of T_k = I + sA(P_k) and I + sA(C_n) computed from scratch by exact Fraction elimination at integer
    points and Newton interpolation (no recurrence assumed);
  * Chebyshev U_k built from its own recurrence; matchings / independent sets by brute-force bitmask enumeration;
  * generating function expanded as a geometric series sum_j (t - s^2 t^2)^j;
  * LDL pivots by exact elimination at rational s; inertia compared with floor((k+1)theta/pi) at 60 digits;
  * Mobius map / Hecke matrix facts at 60 digits (mpmath); exact Q(sqrt5) arithmetic for the golden values;
  * u1(C_N) = sigma_{N-1} tested for odd AND even N (the seat states it 'in general').
"""
import math
import sys
from fractions import Fraction as Fr
from itertools import combinations
from pathlib import Path

import mpmath as mp

sys.path.insert(0, str(Path(__file__).resolve().parent))
from temporal_adv_lib import (NF, padd, pmul, psub, pinterp, ptrim, peval, pdivmod, sturm_count,  # noqa: E402
                              squarefree, isolate_root)

mp.mp.dps = 60
OUT = []
FAIL = []


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True)
    OUT.append(s)


def check(name, ok, detail=''):
    say(('PASS ' if ok else 'FAIL ') + name + (('  ' + detail) if detail else ''))
    if not ok:
        FAIL.append(name)


def det_frac(M):
    M = [list(r) for r in M]
    n = len(M)
    det = Fr(1)
    for c in range(n):
        p = next((r for r in range(c, n) if M[r][c] != 0), None)
        if p is None:
            return Fr(0)
        if p != c:
            M[c], M[p] = M[p], M[c]
            det = -det
        det *= M[c][c]
        for r in range(c + 1, n):
            if M[r][c] != 0:
                f = M[r][c] / M[c][c]
                M[r] = [x - f * y for x, y in zip(M[r], M[c])]
    return det


def path_matrix(k, s):
    return [[Fr(1) if i == j else (Fr(s) if abs(i - j) == 1 else Fr(0)) for j in range(k)] for i in range(k)]


def cycle_matrix(n, s):
    return [[Fr(1) if i == j else (Fr(s) if (i - j) % n in (1, n - 1) else Fr(0)) for j in range(n)] for i in range(n)]


def det_poly(builder, k, deg):
    xs = list(range(deg + 2))
    return pinterp(xs, [det_frac(builder(k, x)) for x in xs])


KMAX = 16
D = {k: det_poly(path_matrix, k, k) if k >= 1 else [Fr(1)] for k in range(0, KMAX + 1)}
D[0] = [Fr(1)]
S2 = [Fr(0), Fr(0), Fr(1)]  # s^2

# ---------------------------------------------------------------- TMP-1 (i) recurrence and transfer matrix
ok = all(D[k] == psub(D[k - 1], pmul(S2, D[k - 2])) for k in range(2, KMAX + 1)) and D[1] == [Fr(1)]
check('TMP-1(i) D_k = D_{k-1} - s^2 D_{k-2}, D_0 = D_1 = 1 (dets computed directly), k <= %d' % KMAX, ok)
# M^k (1,0) with polynomial entries
Mm = [[[Fr(1)], [Fr(0), Fr(0), Fr(-1)]], [[Fr(1)], []]]
vec = [[Fr(1)], []]
ok = True
for k in range(1, KMAX + 1):
    vec = [padd(pmul(Mm[0][0], vec[0]), pmul(Mm[0][1], vec[1])), padd(pmul(Mm[1][0], vec[0]), pmul(Mm[1][1], vec[1]))]
    ok &= vec[0] == ptrim(D[k]) and vec[1] == ptrim(D[k - 1])
check('TMP-1(i) (D_k, D_{k-1}) = M^k (1,0), M = [[1,-s^2],[1,0]], k <= %d' % KMAX, ok)

# ---------------------------------------------------------------- (ii) Chebyshev and trig form
U = {0: [Fr(1)], 1: [Fr(0), Fr(2)]}
for k in range(2, KMAX + 1):
    U[k] = psub(pmul([Fr(0), Fr(2)], U[k - 1]), U[k - 2])
ok = True
for k in range(KMAX + 1):
    # s^k U_k(1/(2s)) = sum_j c_j s^k (2s)^{-j} = sum_j c_j 2^{-j} s^{k-j}; requires c_j = 0 unless j <= k (true)
    poly = [Fr(0)] * (k + 1)
    for j, c in enumerate(U[k]):
        if c:
            poly[k - j] += c / Fr(2) ** j
    ok &= ptrim(poly) == ptrim(D[k])
check('TMP-1(ii) D_k = s^k U_k(1/(2s)), k <= %d' % KMAX, ok)
worst = mp.mpf(0)
for sv in ('0.5001', '0.55', '0.6180339887', '0.7', '0.9', '1.3', '2.5', '7'):
    s = mp.mpf(sv)
    th = mp.acos(1 / (2 * s))
    for k in range(KMAX + 1):
        lhs = mp.mpf(peval([mp.mpf(c.numerator) / c.denominator for c in D[k]], s))
        rhs = s ** k * mp.sin((k + 1) * th) / mp.sin(th)
        worst = max(worst, abs(lhs - rhs))
check('TMP-1(ii) D_k = s^k sin((k+1)th)/sin th, cos th = 1/(2s), 8 values s > 1/2, k <= %d (60 digits)' % KMAX,
      worst < mp.mpf('1e-40'), 'max err %.1e' % float(worst))


# ---------------------------------------------------------------- (iii) independence / matching polynomials
def indep_poly_path(L):
    """I(P_L; x) by brute force over bitmasks of length L (no two adjacent 1s)."""
    cnt = [0] * (L // 2 + 2)
    for mask in range(1 << L):
        if mask & (mask >> 1):
            continue
        cnt[bin(mask).count('1')] += 1
    return cnt


def matching_counts_path(k):
    edges = [(i, i + 1) for i in range(k - 1)]
    cnt = [0] * (k // 2 + 2)
    for r in range(len(edges) + 1):
        for E in combinations(edges, r):
            used = [v for e in E for v in e]
            if len(used) == len(set(used)):
                cnt[r] += 1
    return cnt


ok_i = ok_m = True
for k in range(1, 13):
    ip = indep_poly_path(k - 1) if k >= 2 else [1]
    mc = matching_counts_path(k)
    poly_i = ptrim([Fr(0)] * (2 * len(ip)))
    poly_i = [Fr(0)] * (2 * len(ip) + 1)
    poly_m = [Fr(0)] * (2 * len(mc) + 1)
    for j, c in enumerate(ip):
        poly_i[2 * j] += Fr(c) * (-1) ** j
    for j, c in enumerate(mc):
        poly_m[2 * j] += Fr(c) * (-1) ** j
    ok_i &= ptrim(poly_i) == ptrim(D[k])
    ok_m &= ptrim(poly_m) == ptrim(D[k])
check('TMP-1(iii) D_k = I(P_{k-1}; -s^2) (brute-force independent sets), k = 1..12', ok_i)
check('TMP-1(iii) D_k = sum_j m_j(P_k)(-s^2)^j (brute-force matchings), k = 1..12', ok_m)

# ---------------------------------------------------------------- (iv) LDL pivots at rational s
ok = True
for s in (Fr(1, 3), Fr(1, 2), Fr(3, 5), Fr(5, 8), Fr(7, 10), Fr(9, 10), Fr(13, 10), Fr(5, 2)):
    k = 12
    M = path_matrix(k, s)
    piv = []
    A = [list(r) for r in M]
    for c in range(k):
        d = A[c][c]
        piv.append(d)
        if d == 0:
            break
        for r in range(c + 1, k):
            if A[r][c] != 0:
                f = A[r][c] / d
                A[r] = [x - f * y for x, y in zip(A[r], A[c])]
    for j in range(1, len(piv) + 1):
        Dj = peval(D[j], s)
        Dj1 = peval(D[j - 1], s)
        if Dj1 != 0:
            ok &= piv[j - 1] == Dj / Dj1
        if j >= 2 and piv[j - 2] != 0:
            ok &= piv[j - 1] == 1 - s * s / piv[j - 2]
check('TMP-1(iv) LDL pivots d_j = D_j/D_{j-1} and d_{j+1} = 1 - s^2/d_j (exact elimination, 8 rational s, k = 12)', ok)

# ---------------------------------------------------------------- (v) generating function as geometric series
# 1/(1 - u) with u = t - s^2 t^2: coefficient of t^k is sum_j [t^k] u^j = sum_j sum_i C(j,i) (-s^2)^i [k = j + i]
ok = True
for k in range(KMAX + 1):
    poly = [Fr(0)] * (2 * k + 1)
    for i in range(k + 1):
        j = k - i
        if i > j:
            continue
        poly[2 * i] += Fr(math.comb(j, i)) * (-1) ** i
    ok &= ptrim(poly) == ptrim(D[k])
check('TMP-1(v) sum_k D_k t^k = 1/(1 - t + s^2 t^2) (geometric-series expansion), through t^%d' % KMAX, ok)

# ---------------------------------------------------------------- (vi) D_k(i) = F_{k+1}
fib = [0, 1]
while len(fib) < 64:
    fib.append(fib[-1] + fib[-2])
ok = True
for k in range(KMAX + 1):
    re = im = Fr(0)
    pr, pi = Fr(1), Fr(0)   # powers of i
    for c in D[k]:
        re += c * pr
        im += c * pi
        pr, pi = -pi, pr
    ok &= im == 0 and re == fib[k + 1]
check('TMP-1(vi) D_k(s = i) = F_{k+1}, k <= %d (Gaussian-integer evaluation)' % KMAX, ok)

# ---------------------------------------------------------------- TMP-2
ok = True
worst = mp.mpf(0)
for sv in ('0.5001', '0.554958132087371', '0.6', '0.618033988749895', '0.75', '1', '2', '10'):
    s = mp.mpf(sv)
    th = mp.acos(1 / (2 * s))
    z0 = (1 + 1j * mp.sqrt(4 * s * s - 1)) / 2
    g = lambda d: 1 - s * s / d  # noqa: E731
    worst = max(worst, abs(g(z0) - z0), abs(abs(z0) - s), abs(mp.arg(z0) - th), abs(z0 - s * mp.expj(th)),
                abs(s * s / z0 ** 2 - mp.expj(-2 * th)), abs(mp.diff(g, z0) - mp.expj(-2 * th)))
    ok &= mp.im(z0) > 0
check('TMP-2(i) g(d) = 1 - s^2/d: fixed point z0 = s e^{i th} in H, g\'(z0) = e^{-2 i th} (60 digits, 8 values of s)',
      ok and worst < mp.mpf('1e-30'), 'max err %.1e' % float(worst))
# det of the Mobius matrix [[1,-s^2],[1,0]] is s^2 > 0 (orientation preserving) -- trivially s^2
# normalised map w = d/s -> 1/s - 1/w
ok = True
for sv in ('0.6', '0.75', '3'):
    s = mp.mpf(sv)
    for d in (mp.mpf('0.3') + 0.7j, mp.mpf(2) + 0.1j):
        w = d / s
        ok &= abs((1 - s * s / d) / s - (1 / s - 1 / w)) < mp.mpf('1e-50')
    lam = 1 / s
    ev = mp.eig(mp.matrix([[lam, -1], [1, 0]]))[0]
    th = mp.acos(1 / (2 * s))
    ok &= min(abs(ev[0] - mp.expj(th)), abs(ev[0] - mp.expj(-th))) < mp.mpf('1e-40')
check('TMP-2(ii) w = d/s gives w -> lambda - 1/w, N = [[lambda,-1],[1,0]] has eigenvalues e^{+-i th}', ok)


def sigma(k):
    return 1 / (2 * mp.cos(mp.pi / (k + 1)))


ok = True
for k in range(2, 13):
    sk = sigma(k)
    # smallest positive root of D_k is sigma_k: exact sign pattern of D_k at rationals and Sturm count below
    lo = Fr(mp.nstr(sk - mp.mpf('1e-9'), 30))
    hi = Fr(mp.nstr(sk + mp.mpf('1e-9'), 30))
    sq = squarefree(D[k])
    ok &= sturm_count(sq, Fr(0), lo) == 0 and (peval(D[k], lo) > 0) and (peval(D[k], hi) < 0)
    # PD below, not PD above, by Sylvester on the leading minors D_1..D_k (exact)
    ok &= all(peval(D[j], lo) > 0 for j in range(1, k + 1))
    ok &= any(peval(D[j], hi) <= 0 for j in range(1, k + 1))
    # eigenvalue formula
    for j in range(1, k + 1):
        pass
check('TMP-2(iii) T_k > 0 iff s < sigma_k: D_k has no root in (0, sigma_k - 1e-9) (Sturm), leading minors > 0 just '
      'below and D_k < 0 just above, k = 2..12', ok)
ok = True
for q in range(3, 13):
    lam = 2 * mp.cos(mp.pi / q)
    N = mp.matrix([[lam, -1], [1, 0]])
    P = mp.eye(2)
    for j in range(1, q + 1):
        P = P * N
        near_pm = min(mp.mnorm(P - mp.eye(2), 1), mp.mnorm(P + mp.eye(2), 1))
        if j < q:
            ok &= near_pm > mp.mpf('1e-3')
    ok &= mp.mnorm(P + mp.eye(2), 1) < mp.mpf('1e-45')
check('TMP-2(iv) at s = sigma_k (lambda = 2cos(pi/q), q = k+1 = 3..12): N^q = -I, no smaller power = +-I (60 digits)', ok)
# pivot orbit at 1/phi exactly in Q(sqrt5)
K5 = NF([Fr(-1), Fr(1), Fr(1)], 0.6180339887498949, 'Q5')
sK = K5.t
s = sK
d1 = K5.one
d2 = 1 - s * s / d1
d3 = 1 - s * s / d2
d4 = 1 - s * s / d3
phi = s + 1
ok = d2 == 1 / phi and d3 == 1 / (phi * phi) and d4.is_zero()
check('TMP-2(iv) pivot orbit at 1/phi: d = 1, 1/phi, 1/phi^2, 0 (exact, Q(sqrt5)); next step 1 - s^2/0 = oo', ok,
      'd2=%s d3=%s d4=%s' % (d2, d3, d4))
# inertia formula: exact negative pivots at random rationals vs floor((k+1) th/pi)
import random  # noqa: E402
random.seed(20261218)
ok, ntest, nres = True, 0, 0
for _ in range(1500):
    s = Fr(random.randint(5051, 30000), 10000)
    if s == 1:
        continue
    k = random.randint(1, 12)
    # exact LDL pivots (zero pivot -> resonance; skip such samples but count them)
    A = path_matrix(k, s)
    piv = []
    zero = False
    for c in range(k):
        d = A[c][c]
        if d == 0:
            zero = True
            break
        piv.append(d)
        for r in range(c + 1, k):
            if A[r][c] != 0:
                f = A[r][c] / d
                A[r] = [x - f * y for x, y in zip(A[r], A[c])]
    if zero:
        nres += 1
        continue
    neg_piv = sum(1 for d in piv if d < 0)
    th = mp.acos(1 / (2 * mp.mpf(s.numerator) / s.denominator))
    x = (k + 1) * th / mp.pi
    pred = int(mp.floor(x))
    neg_eig = sum(1 for j in range(1, k + 1)
                  if 1 + 2 * mp.mpf(s.numerator) / s.denominator * mp.cos(j * mp.pi / (k + 1)) < 0)
    ok &= neg_piv == pred == neg_eig and abs(x - mp.nint(x)) > mp.mpf('1e-30')
    ntest += 1
check('TMP-2(v) #neg eigenvalues = #neg pivots = floor((k+1)th/pi), %d random (s, k), s in (0.505, 3], k <= 12' % ntest, ok,
      '(resonant samples skipped: %d)' % nres)

# ---------------------------------------------------------------- TMP-4 cycles
ok = True
for n in range(3, 13):
    Dc = det_poly(cycle_matrix, n, n)
    # tr(M^n) - 2(-s)^n with polynomial matrix powers
    P = [[[Fr(1)], []], [[], [Fr(1)]]]
    for _ in range(n):
        P = [[padd(pmul(P[i][0], Mm[0][j]), pmul(P[i][1], Mm[1][j])) for j in range(2)] for i in range(2)]
    tr = padd(P[0][0], P[1][1])
    rhs = psub(tr, [Fr(0)] * n + [Fr(2) * (-1) ** n])
    ok &= ptrim(Dc) == ptrim(rhs)
    # 2 s^n (cos n th - (-1)^n) at s = 0.8
    sv = mp.mpf('0.8')
    th = mp.acos(1 / (2 * sv))
    ok &= abs(peval([mp.mpf(c.numerator) / c.denominator for c in Dc], sv) - 2 * sv ** n * (mp.cos(n * th) - (-1) ** n)) < 1e-40
    if n == 7:
        D7 = Dc
check('TMP-4 det(I + sA(C_n)) = tr(M^n) - 2(-s)^n = 2 s^n (cos n th - (-1)^n), n = 3..12', ok)
cub = [Fr(1), Fr(-1), Fr(-2), Fr(1)]  # 1 - s - 2 s^2 + s^3
fac = pmul(pmul([Fr(1), Fr(2)], cub), cub)
check('TMP-4 det(I + sA(C7)) = (2s+1)(s^3 - 2s^2 - s + 1)^2', ptrim(fac) == ptrim(D7), 'det = ' + str([str(c) for c in D7]))
rts = sorted(mp.re(r) for r in mp.polyroots([float(c) for c in reversed([Fr(1), Fr(-1), Fr(-2), Fr(1)])], maxsteps=200, extraprec=200))
pred = sorted(-1 / (2 * mp.cos(2 * mp.pi * j / 7)) for j in (1, 2, 3))
ok = all(abs(a - b) < 1e-12 for a, b in zip(rts, pred))
sq7 = squarefree(D7)
n_in_01 = sturm_count(sq7, Fr(0), Fr(1))
u1 = 1 / (2 * mp.cos(mp.pi / 7))
check('TMP-4 real roots -1/2 and -1/(2cos(2 pi j/7)) j=1,2,3; exactly one root in (0,1], equal to u1', ok and n_in_01 == 1
      and abs(min(r for r in rts if r > 0) - u1) < 1e-12, 'roots %s' % [mp.nstr(r, 12) for r in rts])
s = sK
v = (2 * s + 1) * (s * s * s - 2 * s * s - s + 1) * (s * s * s - 2 * s * s - s + 1)
# (47 sqrt5 - 105)/2 with sqrt5 = 2s + 1
target = (47 * (2 * s + 1) - 105) / 2
check('TMP-4 det at 1/phi = (47 sqrt5 - 105)/2 != 0 (exact Q(sqrt5))', v == target and v.sign() == 1, 'value %s' % v)
# W_s^{(x)n} nonsingular at 1/phi: eigenvalues are products of 1 + 2s cos(2 pi j/7), all nonzero
lam = [1 + 2 * mp.mpf(float(s)) * mp.cos(2 * mp.pi * j / 7) for j in range(7)]
check('TMP-4 all 7 eigenvalues of I + sA(C7) nonzero at 1/phi (min |lambda| = %s) => every tensor power nonsingular'
      % mp.nstr(min(abs(x) for x in lam), 8), min(abs(x) for x in lam) > mp.mpf('0.01'))

# ---------------------------------------------------------------- TMP-5 the 4-window
f = [Fr(1), Fr(-1), Fr(-1)]          # 1 - s - s^2
fm = [Fr(1), Fr(1), Fr(-1)]          # 1 + s - s^2
check('TMP-5 det T_4 = (1-s-s^2)(1+s-s^2)', ptrim(pmul(f, fm)) == ptrim(D[4]))
# det(I - sF) = 1 - s - s^2 at integer points
ok = all(det_frac([[1 - Fr(x), -Fr(x)], [-Fr(x), Fr(1)]]) == peval(f, x) for x in range(-5, 6))
check('TMP-5 det(I - sF) = 1 - s - s^2, F = [[1,1],[1,0]]', ok)
# orthogonal Q: columns e2=(0,1,1,0), e1=(1,0,0,1), o2=(0,1,-1,0), -o1=(-1,0,0,1), all scaled by 1/sqrt2
R = [[0, 1, 0, -1], [1, 0, 1, 0], [1, 0, -1, 0], [0, 1, 0, 1]]
A4 = [[1 if abs(i - j) == 1 else 0 for j in range(4)] for i in range(4)]
RtR = [[sum(R[k][i] * R[k][j] for k in range(4)) for j in range(4)] for i in range(4)]
RtAR = [[sum(R[a][i] * A4[a][b] * R[b][j] for a in range(4) for b in range(4)) for j in range(4)] for i in range(4)]
target = [[2, 2, 0, 0], [2, 0, 0, 0], [0, 0, -2, -2], [0, 0, -2, 0]]
mirror_even = all(R[k][c] == R[3 - k][c] for c in (0, 1) for k in range(4))
mirror_odd = all(R[k][c] == -R[3 - k][c] for c in (2, 3) for k in range(4))
check('TMP-5 A(P_4) = Q (F (+) -F) Q^T with Q = R/sqrt2 orthogonal (R^T R = 2I, R^T A R = 2(F (+) -F)); '
      'F block on mirror-even modes, -F on odd modes', RtR == [[2 if i == j else 0 for j in range(4)] for i in range(4)]
      and RtAR == target and mirror_even and mirror_odd)
g = [K5.one, -phi, phi, -K5.one]
T4 = [[K5.one if i == j else (sK if abs(i - j) == 1 else K5.zero) for j in range(4)] for i in range(4)]
Tg = [sum((T4[i][j] * g[j] for j in range(4)), K5.zero) for i in range(4)]
check('TMP-5 golden vector (1,-phi,phi,-1) is odd under 1<->4 and T_4(1/phi) g = 0 (exact)', all(x.is_zero() for x in Tg)
      and all(g[i] == -g[3 - i] for i in range(4)))
# resolvent entry: (I - sF)^{-1}_{12} = s/(1-s-s^2) and its series = Fibonacci
ok = True
for x in (Fr(1, 3), Fr(2, 7), Fr(-3, 5)):
    a, b, c, d = 1 - x, -x, -x, Fr(1)
    det = a * d - b * c
    ok &= (-b / det) == x / peval(f, x)
# series of s/(1-s-s^2): c_n = c_{n-1} + c_{n-2}
ser = [Fr(0), Fr(1)]
for n_ in range(2, 30):
    ser.append(ser[-1] + ser[-2])
ok &= ser[1:] == [Fr(fib[n_]) for n_ in range(1, 30)]
check('TMP-5 (I - sF)^{-1}_{12} = s/(1-s-s^2) = sum F_k s^k', ok)
ok = True
for k in range(2, 13):
    rho = 2 * mp.cos(mp.pi / (k + 1))   # spectral radius of A(P_k)
    ok &= abs(1 / rho - sigma(k)) < 1e-50
check('TMP-5 sigma_k = 1/rho(A(P_k)) (rho = 2cos(pi/(k+1))), k = 2..12; T_4 > 0 iff s < 1/phi = 1/rho(F)', ok and
      abs(1 / ((1 + mp.sqrt(5)) / 2) - sigma(4)) < 1e-50)
cnt = [1, 0, 0, 0]
walks = []
for t in range(0, 40):
    walks.append(sum(cnt))
    cnt = [cnt[1], cnt[0] + cnt[2], cnt[1] + cnt[3], cnt[2]]
check('TMP-5 walks of length t from an end of P_4 = F_{t+1}, t = 0..39', walks == fib[1:41], str(walks[:12]))

# ---------------------------------------------------------------- TMP-21 ladder vs cycles
say('')
say('u1(C_N) = PSD threshold of I + sA(C_N) = smallest positive root of det; compare with sigma_{N-1}:')
ok_odd, bad_even = True, []
for N in range(3, 14):
    lam_min = min(2 * mp.cos(2 * mp.pi * j / N) for j in range(N))
    u1N = -1 / lam_min
    sN = sigma(N - 1)
    eq = abs(u1N - sN) < 1e-40
    say('   N = %2d: u1(C_N) = %s, sigma_{N-1} = %s, equal: %s' % (N, mp.nstr(u1N, 15), mp.nstr(sN, 15), eq))
    if N % 2 == 1:
        ok_odd &= eq
    elif not eq:
        bad_even.append(N)
check('TMP-21 u1(C_N) = sigma_{N-1} for odd N = 3..13 (includes the tested N = 5, 7, 9, 11)', ok_odd)
say(('REFUTED ' if bad_even else 'PASS ') + 'TMP-21 "in general" (all N): u1(C_N) = sigma_{N-1} is FALSE for even N, '
    'where C_N is bipartite and u1(C_N) = 1/2 -- counterexamples N = %s' % bad_even)
K7 = [Fr(1), Fr(-1), Fr(-2), Fr(1)]
lo, hi = isolate_root(K7, Fr(55, 100), Fr(56, 100))
check('TMP-21 sigma_6 = u1(C7) is the root of s^3 - 2s^2 - s + 1 in (0.55, 0.56) and sigma_4 = 1/phi = 1/(2cos(pi/5))',
      abs(mp.mpf(lo.numerator) / lo.denominator - sigma(6)) < 1e-50 and abs(sigma(4) - (mp.sqrt(5) - 1) / 2) < 1e-50)
D5 = det_poly(cycle_matrix, 5, 5)
check('TMP-21 det(I + sA(C5)) = (2s+1)(s^2+s-1)^2 (so u1(C5) = 1/phi)',
      ptrim(D5) == ptrim(pmul(pmul([Fr(1), Fr(2)], [Fr(-1), Fr(1), Fr(1)]), [Fr(-1), Fr(1), Fr(1)])))

say('')
say('ALL PASS' if not FAIL else 'FAILURES: %s' % FAIL)
Path(__file__).with_suffix('.out.txt').write_text('\n'.join(OUT) + '\n')
