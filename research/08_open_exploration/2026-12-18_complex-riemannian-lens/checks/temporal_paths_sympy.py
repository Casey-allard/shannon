#!/usr/bin/env python3
"""TEMPORAL seat, task 1: exact checks (SymPy, k, n <= 12) of the time-direction picture of a run.

Objects.  A(P_k) = adjacency of the path on k vertices, T_k = I + s A(P_k) (W restricted to a run of k cyclically
consecutive symbols in one coordinate, the other coordinates fixed), D_k = det T_k (D_0 = 1), A(C_n) = cycle.

Checked exactly (polynomial identities in Q[s] unless noted):
  1. D_k = D_{k-1} - s^2 D_{k-2}  (D_0 = D_1 = 1), and (D_k, D_{k-1}) = M^k (1, 0) with M = [[1, -s^2], [1, 0]].
  2. D_k = s^k U_k(1/(2s))  (U_k Chebyshev of the 2nd kind), hence D_k = s^k sin((k+1)th)/sin(th) when cos th = 1/(2s).
  3. D_k = I(P_{k-1}; -s^2)  (independence polynomial of the path, brute force)  = sum_j m_j(P_k) (-s^2)^j  (matchings).
  4. LDL^T pivots of T_k (SymPy LDLdecomposition) are d_j = D_j / D_{j-1} and obey d_{j+1} = 1 - s^2 / d_j.
  5. Generating function sum_k D_k t^k = 1/(1 - t + s^2 t^2); at s = i (fugacity -s^2 = +1) D_k = F_{k+1} (Fibonacci).
  6. Threshold: the smallest positive root of D_k is sigma_k = 1/(2 cos(pi/(k+1))) (exact: the minimal polynomial of
     sigma_k divides D_k, and D_k has no root in (0, sigma_k): real-root isolation of D_k over Q).  Eigenvalues of T_k
     are 1 + 2 s cos(j pi/(k+1)) (checked: char. poly of A(P_k) = prod (x - 2cos(j pi/(k+1))) to 60 digits).
  7. Moebius/rotation: the fixed point of d -> 1 - s^2/d in the upper half-plane is z0 = (1 + i sqrt(4s^2-1))/2,
     |z0| = s, Re z0 = 1/2 (so z0 = s e^{i th}), and the derivative there is s^2/z0^2 = e^{-2 i th}: an elliptic
     rotation by angle 2 th about z0.  Normalised map w -> lam - 1/w with lam = 1/s (w = d/s) is the Hecke element
     U = S_lam T; at lam = lam_q = 2cos(pi/q) its matrix N = [[lam, -1], [1, 0]] satisfies N^q = -I exactly (q = 3..12,
     arithmetic in Q(lam_q)), and N^j != +-I for 0 < j < q.
  8. Orbit of the pivots at s = sigma_k: d_0 = oo -> d_1 = 1 -> ... -> d_k = 0 (exactly, in Q(sigma_k)).
  9. Inertia ("Maslov count"): #negative eigenvalues of T_k = #negative pivots = floor((k+1) th / pi) for s > 1/2
     away from resonances (numerical grid, k <= 12).
 10. Cycles: det(I + s A(C_n)) = 2 s^n T_n(1/(2s)) - 2 (-s)^n = tr(M^n) - 2(-s)^n  (= 2 s^n (cos n th - (-1)^n)),
     n = 3..12; for n = 7 it factors as (2s+1)(s^3-2s^2-s+1)^2, whose positive roots are u1 = 0.5549... and 2.2469...;
     1/phi is not a root (value in Q(sqrt5) printed), and the same holds for W_s^{tensor n} (its eigenvalues are
     products of the C7 eigenvalues).
 11. The 4-window: det T_4 = (1 - s - s^2)(1 + s - s^2) = f(s) f(-s), f = denominator of sum F_k s^k = s/(1-s-s^2);
     A(P_4) = Q (F + (-F)) Q^T with F = [[1,1],[1,0]] (golden-mean-shift transfer matrix) and an explicit orthogonal Q
     (even/odd modes of the mirror 1<->4); the dying mode at 1/phi is the odd (golden) vector (1, -phi, phi, -1).
     Walks of length t from an end of P_4 number F_{t+1}.
 12. The ladder sigma_k, k = 1..6 (q = k+1): minimal polynomials; sigma_6 = u1 (the C7 point, q = 7) and
     sigma_4 = 1/phi = u1(C5) (the C5 theta point, q = 5).
Run: PYTHONDONTWRITEBYTECODE=1 python -B -W error temporal_paths_sympy.py > temporal_paths_sympy.out.txt
"""
import itertools
import math

import mpmath as mp
import numpy as np
import sympy as sp

mp.mp.dps = 60
s, t, x, lam = sp.symbols('s t x lam')
KMAX = 12
ok_all = []


def check(name, cond):
    ok_all.append(bool(cond))
    print(('PASS ' if cond else 'FAIL ') + name, flush=True)


def A_path(k):
    return sp.Matrix(k, k, lambda i, j: 1 if abs(i - j) == 1 else 0)


def A_cycle(n):
    return sp.Matrix(n, n, lambda i, j: 1 if (i - j) % n in (1, n - 1) else 0)


def T(k):
    return sp.eye(k) + s * A_path(k)


# ---------------------------------------------------------------- 1. determinants, recurrence, transfer matrix
D = [sp.Integer(1)] + [sp.expand(T(k).det()) for k in range(1, KMAX + 1)]
check('1a recurrence D_k = D_{k-1} - s^2 D_{k-2}, k = 2..12',
      all(sp.expand(D[k] - D[k - 1] + s ** 2 * D[k - 2]) == 0 for k in range(2, KMAX + 1)) and D[1] == 1)
M = sp.Matrix([[1, -s ** 2], [1, 0]])
v = sp.Matrix([1, 0])
okM = True
for k in range(0, KMAX + 1):
    w = (M ** k) * v
    okM &= sp.expand(w[0] - D[k]) == 0 and (k == 0 or sp.expand(w[1] - D[k - 1]) == 0)
check('1b (D_k, D_{k-1}) = M^k (1,0), M = [[1,-s^2],[1,0]], k = 0..12', okM)
print('   D_1..D_6 =', [sp.factor(D[k]) for k in range(1, 7)])

# ---------------------------------------------------------------- 2. Chebyshev U form
check('2  D_k = s^k U_k(1/(2s)), k = 0..12',
      all(sp.simplify(sp.expand(s ** k * sp.chebyshevu(k, 1 / (2 * s))) - D[k]) == 0 for k in range(0, KMAX + 1)))
okTrig = True
for sv in ('0.51', '0.5549581320873711914', '0.6', '0.61803398874989484820', '0.75', '0.99', '1.7'):
    S = mp.mpf(sv)
    th = mp.acos(1 / (2 * S))
    for k in range(0, KMAX + 1):
        val = sp.N(D[k].subs(s, sp.Float(sv, 60)), 50)
        okTrig &= abs(mp.mpf(str(val)) - S ** k * mp.sin((k + 1) * th) / mp.sin(th)) < mp.mpf(10) ** -40
check('2b D_k = s^k sin((k+1)th)/sin(th), cos th = 1/(2s), at 7 values of s > 1/2 (60-digit)', okTrig)


# ---------------------------------------------------------------- 3. independence / matching polynomials
def indep_poly_path(m):
    tot = sp.Integer(0)
    for r in range(m + 1):
        for S in itertools.combinations(range(m), r):
            if all(b - a > 1 for a, b in zip(S, S[1:])):
                tot += x ** r
    return sp.expand(tot)


def matching_poly_path(k):
    edges = [(i, i + 1) for i in range(k - 1)]
    tot = sp.Integer(0)
    for r in range(len(edges) + 1):
        for E in itertools.combinations(edges, r):
            used = [v for e in E for v in e]
            if len(used) == len(set(used)):
                tot += x ** r
    return sp.expand(tot)


check('3a D_k = I(P_{k-1}; -s^2), k = 1..12 (brute-force independent sets)',
      all(sp.expand(indep_poly_path(k - 1).subs(x, -s ** 2) - D[k]) == 0 for k in range(1, KMAX + 1)))
check('3b D_k = sum_j m_j(P_k)(-s^2)^j, k = 1..12 (brute-force matchings)',
      all(sp.expand(matching_poly_path(k).subs(x, -s ** 2) - D[k]) == 0 for k in range(1, KMAX + 1)))
print('   golden-mean shift: binary words of length k-1 with no 11 =', [indep_poly_path(k - 1).subs(x, 1) for k in range(1, 11)])

# ---------------------------------------------------------------- 4. LDL^T pivots and the Moebius recursion
okP = True
for k in range(1, 9):
    Lm, Dm = T(k).LDLdecomposition(hermitian=False)
    piv = [sp.simplify(Dm[j, j]) for j in range(k)]
    okP &= all(sp.simplify(piv[j] - D[j + 1] / D[j]) == 0 for j in range(k))
    okP &= all(sp.simplify(piv[j + 1] - (1 - s ** 2 / piv[j])) == 0 for j in range(k - 1))
check('4  LDL^T pivots d_j = D_j/D_{j-1} and d_{j+1} = 1 - s^2/d_j, k = 1..8 (SymPy LDLdecomposition)', okP)

# ---------------------------------------------------------------- 5. generating function, Fibonacci at s = i
ser = sp.series(1 / (1 - t + s ** 2 * t ** 2), t, 0, KMAX + 1).removeO()
check('5a sum_k D_k t^k = 1/(1 - t + s^2 t^2) through t^12',
      all(sp.expand(ser.coeff(t, k) - D[k]) == 0 for k in range(0, KMAX + 1)))
fib = [sp.fibonacci(k + 1) for k in range(0, KMAX + 1)]
check('5b D_k(s = i) = F_{k+1} (fugacity -s^2 = +1: the golden-mean shift)',
      all(sp.expand(D[k].subs(s, sp.I)) == fib[k] for k in range(0, KMAX + 1)))

# ---------------------------------------------------------------- 6. thresholds
print('   k  sigma_k = 1/(2cos(pi/(k+1)))   minimal polynomial         divides D_k  roots of D_k in (0, sigma_k)')
okT = True
for k in range(2, KMAX + 1):
    sig = 1 / (2 * sp.cos(sp.pi / (k + 1)))
    mpol = sp.Poly(sp.minimal_polynomial(sig, s), s)
    divides = sp.rem(sp.Poly(D[k], s), mpol).is_zero
    sig_f = mp.mpf(1) / (2 * mp.cos(mp.pi / (k + 1)))
    roots = [r for r in sp.Poly(D[k], s).real_roots() if r.is_positive]
    smallest = min(roots, key=lambda r: sp.N(r, 50))
    below = [r for r in roots if sp.N(r, 50) < sig_f - mp.mpf(10) ** -40]
    same = abs(mp.mpf(str(sp.N(smallest, 50))) - sig_f) < mp.mpf(10) ** -40
    okT &= divides and not below and same
    print('  %2d  %.15f            %-26s %-11s %d' % (k, float(sig_f), str(mpol.as_expr()), divides, len(below)))
    # eigenvalues of A(P_k): characteristic polynomial equals prod (x - 2 cos(j pi/(k+1)))
    cp = sp.Poly(A_path(k).charpoly(x).as_expr(), x)
    for xv in (mp.mpf('0.3'), mp.mpf('-1.7'), mp.mpf('2.9')):
        lhs = mp.mpf(str(sp.N(cp.as_expr().subs(x, sp.Float(str(xv), 60)), 50)))
        rhs = mp.fprod([xv - 2 * mp.cos(j * mp.pi / (k + 1)) for j in range(1, k + 1)])
        okT &= abs(lhs - rhs) < mp.mpf(10) ** -35
check('6  smallest positive root of D_k is sigma_k (exact divisibility + root isolation), k = 2..12; '
      'char. poly of A(P_k) = prod(x - 2cos(j pi/(k+1)))', okT)

# ---------------------------------------------------------------- 7. Moebius picture, Hecke element
r = sp.symbols('r', positive=True)          # r = sqrt(4 s^2 - 1) > 0, i.e. s = sqrt(1 + r^2)/2 > 1/2
sp_ = sp.sqrt(1 + r ** 2) / 2
z0 = (1 + sp.I * r) / 2
fix_ok = sp.simplify(1 - sp_ ** 2 / z0 - z0) == 0
mod_ok = sp.simplify(sp.expand(z0 * sp.conjugate(z0)) - sp_ ** 2) == 0 and sp.re(z0) == sp.Rational(1, 2)
eith = z0 / sp_
der = sp_ ** 2 / z0 ** 2                    # d/dz (1 - s^2/z) at z0
der_ok = sp.simplify(der * eith ** 2 - 1) == 0 and sp.simplify(sp.Abs(eith) - 1) == 0
check('7a fixed point z0 = (1 + i sqrt(4s^2-1))/2 of d -> 1 - s^2/d has |z0| = s (z0 = s e^{i th}), '
      'derivative there = e^{-2 i th} (rotation by 2 th)', fix_ok and mod_ok and der_ok)
okH = True
print('   q  lam_q = 2cos(pi/q)  N^q = -I  order in PSL(2,R)  s_q = 1/lam_q')
for q in range(3, 13):
    lq = 2 * sp.cos(sp.pi / q)
    mpol = sp.Poly(sp.minimal_polynomial(lq, lam), lam)
    N = sp.Matrix([[lam, -1], [1, 0]])
    P = sp.eye(2)
    order = None
    for j in range(1, q + 1):
        P = (P * N).applyfunc(lambda e: sp.rem(sp.Poly(sp.expand(e), lam), mpol).as_expr())
        if j < q and (P == sp.eye(2) or P == -sp.eye(2)):
            order = j
    negI = P == -sp.eye(2)
    okH &= negI and order is None
    print('  %2d  %.12f      %-8s  %-16s  %.12f' % (q, float(sp.N(lq)), negI, q if order is None else order, 1 / float(sp.N(lq))))
check('7b Hecke: N = [[lam_q,-1],[1,0]] (w -> lam_q - 1/w = S_lam T) has N^q = -I and no smaller power = +-I, q = 3..12', okH)

# ---------------------------------------------------------------- 8. pivot orbit at the threshold
okO = True
orbits = {}
for k in range(2, 8):
    sig = 1 / (2 * sp.cos(sp.pi / (k + 1)))          # exact radical for q = 3..6; symbolic cos(pi/7), cos(pi/8) otherwise
    mpol = sp.Poly(sp.minimal_polynomial(sig, s), s)
    Dj = [sp.Poly(Dk, s).rem(mpol) for Dk in D[:k + 1]]   # D_j(sigma_k) = 0 iff mpol | D_j (mpol irreducible)
    vanish = [Dj[j].is_zero for j in range(k + 1)]
    okO &= vanish[k] and not any(vanish[:k])
    if k + 1 in (3, 4, 5, 6):
        orbits[k] = [sp.radsimp(sp.simplify(D[j].subs(s, sig) / D[j - 1].subs(s, sig))) for j in range(1, k + 1)]
check('8  at s = sigma_k the first vanishing minor is D_k (orbit oo -> 1 -> ... -> 0 in k steps), k = 2..7', okO)
for k, o in orbits.items():
    print('   k = %d, s = sigma_k: pivots d_1..d_k =' % k, o)

# ---------------------------------------------------------------- 9. inertia = floor((k+1) th/pi)
okI = True
cnt = 0
for k in range(1, KMAX + 1):
    Ak = np.array(A_path(k).tolist(), dtype=float)
    for sv in np.linspace(0.505, 3.0, 400):
        th = math.acos(1 / (2 * sv))
        frac = (k + 1) * th / math.pi
        if abs(frac - round(frac)) < 1e-6:
            continue
        neg_eig = int((np.linalg.eigvalsh(np.eye(k) + sv * Ak) < 0).sum())
        dd, negp = 1.0, 0
        for j in range(k):
            dd = 1.0 if j == 0 else 1 - sv * sv / dd
            negp += dd < 0
        okI &= neg_eig == math.floor(frac) == negp
        cnt += 1
check('9  #neg eigenvalues of T_k = #neg pivots = floor((k+1) th/pi), k = 1..12, %d grid points in s in (0.505, 3]' % cnt, okI)

# ---------------------------------------------------------------- 10. cycles
okC = True
for n in range(3, KMAX + 1):
    Dc = sp.expand((sp.eye(n) + s * A_cycle(n)).det())
    f1 = sp.expand(2 * s ** n * sp.chebyshevt(n, 1 / (2 * s)) - 2 * (-s) ** n)
    trM = sp.expand((M ** n).trace() - 2 * (-s) ** n)
    okC &= sp.simplify(Dc - f1) == 0 and sp.expand(Dc - trM) == 0
check('10a det(I + sA(C_n)) = 2 s^n T_n(1/(2s)) - 2(-s)^n = tr(M^n) - 2(-s)^n, n = 3..12', okC)
D7 = sp.expand((sp.eye(7) + s * A_cycle(7)).det())
print('   det(I + s A(C7)) =', sp.factor(D7))
c7roots = [sp.N(r, 20) for r in sp.Poly(D7, s).real_roots()]
print('   its real roots:', sorted(set(c7roots)))
sing = sorted(set(float(-1 / (2 * math.cos(2 * math.pi * j / 7))) for j in range(1, 4)) | {-0.5})
print('   -1/(2cos(2 pi j/7)), j = 1,2,3, and -1/2:', sing)
phi_inv = (sp.sqrt(5) - 1) / 2
val = sp.nsimplify(sp.simplify(sp.expand(D7.subs(s, phi_inv))))
check('10b det(I + sA(C7)) at s = 1/phi is nonzero (exact value %s = %.6f); only positive root in (0,1] is u1' % (val, float(val)),
      val != 0 and [r for r in c7roots if 0 < r <= 1] and abs(min(r for r in c7roots if r > 0) - 1 / (2 * math.cos(math.pi / 7))) < 1e-15)

# ---------------------------------------------------------------- 11. the 4-window and the Fibonacci matrix
f = 1 - s - s ** 2
check('11a det T_4 = (1-s-s^2)(1+s-s^2) = f(s) f(-s)', sp.expand(D[4] - f * f.subs(s, -s)) == 0)
Fm = sp.Matrix([[1, 1], [1, 0]])
check('11b det(I - sF) = 1 - s - s^2 and (I - sF)^{-1}[0,1] = s/(1-s-s^2) = sum F_k s^k',
      sp.expand((sp.eye(2) - s * Fm).det() - f) == 0 and
      sp.simplify((sp.eye(2) - s * Fm).inv()[0, 1] - s / f) == 0 and
      [sp.series(s / f, s, 0, 12).removeO().coeff(s, k) for k in range(12)] == [sp.fibonacci(k) for k in range(12)])
r2 = 1 / sp.sqrt(2)
Q = sp.Matrix([[0, r2, 0, -r2], [r2, 0, r2, 0], [r2, 0, -r2, 0], [0, r2, 0, r2]])   # columns: v, u, v', -u'
blk = sp.diag(Fm, -Fm)
check('11c A(P_4) = Q (F (+) -F) Q^T with Q orthogonal (even modes carry F, odd modes carry -F)',
      sp.simplify(Q.T * Q - sp.eye(4)) == sp.zeros(4) and sp.simplify(Q * blk * Q.T - A_path(4)) == sp.zeros(4))
ph = (1 + sp.sqrt(5)) / 2
gv = sp.Matrix([1, -ph, ph, -1])
check('11d golden vector (1,-phi,phi,-1) is odd under 1<->4 and spans ker T_4 at s = 1/phi',
      sp.simplify((sp.eye(4) + phi_inv * A_path(4)) * gv) == sp.zeros(4, 1) and list(gv[::-1]) == [-e for e in gv])
walks = [int((sp.Matrix(A_path(4)) ** tt)[0, :].dot(sp.ones(4, 1))) for tt in range(12)]
check('11e walks of length t from an end of P_4 = F_{t+1}: %s' % walks, walks == [sp.fibonacci(tt + 1) for tt in range(12)])

# ---------------------------------------------------------------- 12. ladder
print('   ladder: k (run length), q = k+1, sigma_k, minimal polynomial')
for k in range(1, 7):
    sig = 1 / (2 * sp.cos(sp.pi / (k + 1)))
    print('   k=%d q=%d sigma=%s %s' % (k, k + 1, ('%.15f' % float(sp.N(sig))) if k > 1 else 'inf (T_1 = 1)',
                                         sp.minimal_polynomial(sig, s) if k > 1 else '-'))
u1 = 1 / (2 * sp.cos(sp.pi / 7))
check('12a sigma_6 = u1 (min poly s^3-2s^2-s+1, the C7 theta point) and sigma_4 = 1/phi = 1/(2cos(pi/5)) = u1(C5)',
      sp.minimal_polynomial(u1, s) == s ** 3 - 2 * s ** 2 - s + 1 and
      sp.simplify(1 / (2 * sp.cos(sp.pi / 5)) - phi_inv) == 0)
D5c = sp.factor((sp.eye(5) + s * A_cycle(5)).det())
print('   det(I + s A(C5)) =', D5c, '-> C5 threshold 1/phi; C_N threshold = sigma_{N-1} (longest window) for N = 5, 7:')
okN = True
for N in (5, 7, 9, 11):
    DN = sp.Poly(sp.expand((sp.eye(N) + s * A_cycle(N)).det()), s)
    smallest = min((r for r in DN.real_roots() if r.is_positive), key=lambda r: sp.N(r, 40))
    okN &= abs(sp.N(smallest, 40) - sp.N(1 / (2 * sp.cos(sp.pi / N)), 40)) < 1e-35
check('12b smallest positive root of det(I + sA(C_N)) = 1/(2cos(pi/N)) = sigma_{N-1}, N = 5,7,9,11', okN)

print('\nALL PASS' if all(ok_all) else '\nSOME CHECK FAILED', '(%d checks)' % len(ok_all))
