#!/usr/bin/env python3
"""Adversarial check of seat GEOMETRY claims G-1, G-2, G-3, G-4, G-5, G-25, G-26 (spectral / transfer facts).

Methods differ from the seat's (which used real-root isolation of characteristic polynomials, sympy fields,
CLARABEL/SCS, a branch and bound): here exact Sylvester inertia by symmetric congruence over Q, Q(sqrt5) and
the cubic field Q[t]/(t^3 - 2t^2 - t + 1) (hand-written classes), polynomial identities proved by evaluation at
more points than the degree, CP-SAT for alpha(C7 x C7), L-BFGS restarts for the R^3 representation test,
mpmath at 60 digits for transfer matrices.
"""
import itertools
import json
import math
import os
import sys
from fractions import Fraction as Fr

import mpmath as mp
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from geometry_adv_lib import QS5, INVPHI, NumberField, inertia, rank, solve  # noqa: E402

mp.mp.dps = 60
OUT = {}


def cyc(q, s):
    return [[(1 if i == j else (s if (i - j) % q in (1, q - 1) else 0 * s)) for j in range(q)] for i in range(q)]


def path(k, s):
    return [[(1 if i == j else (s if abs(i - j) == 1 else 0 * s)) for j in range(k)] for i in range(k)]


def det_frac(M):
    A = [list(r) for r in M]
    n = len(A)
    d = Fr(1)
    for c in range(n):
        piv = next((r for r in range(c, n) if A[r][c] != 0), None)
        if piv is None:
            return Fr(0)
        if piv != c:
            A[c], A[piv] = A[piv], A[c]
            d = -d
        d *= A[c][c]
        for r in range(c + 1, n):
            if A[r][c] != 0:
                f = Fr(A[r][c]) / A[c][c]
                A[r] = [x - f * y for x, y in zip(A[r], A[c])]
    return d


# ------------------------------------------------------------------------------------------------ G-1
u1 = 1 / (2 * mp.cos(mp.pi / 7))
u2 = 1 / (2 * mp.cos(3 * mp.pi / 7))
um = -1 / (2 * mp.cos(2 * mp.pi / 7))
cub = lambda u: u ** 3 - 2 * u ** 2 - u + 1  # noqa: E731
g1 = {'roots_of_cubic': [float(cub(u1)), float(cub(u2)), float(cub(um))],
      'u1': float(u1), 'u2': float(u2), 'um': float(um)}
# zeros of eigenvalues 1 + 2 s cos(2 pi k / 7): k=0 -> -1/2, k=1 -> um, k=2 -> -1/(2cos(4pi/7)) = u2, k=3 -> u1
g1['k2_zero_equals_u2'] = float(-1 / (2 * mp.cos(4 * mp.pi / 7)) - u2)
g1['k3_zero_equals_u1'] = float(-1 / (2 * mp.cos(6 * mp.pi / 7)) - u1)
# det(I + sA(C7)) = (2s+1)(s^3-2s^2-s+1)^2: both sides degree 7, test at 20 rational points
pts = [Fr(k, 7) for k in range(-10, 10)]
g1['det_factorisation_identity'] = all(det_frac(cyc(7, s)) == (2 * s + 1) * (s ** 3 - 2 * s ** 2 - s + 1) ** 2 for s in pts)
claimed = [(Fr(-1), (4, 3, 0)), (Fr(-9, 10), (4, 3, 0)), (Fr(-7, 10), (6, 1, 0)), (Fr(-1, 2), (6, 0, 1)),
           (Fr(-2, 5), (7, 0, 0)), (Fr(0), (7, 0, 0)), (Fr(1, 2), (7, 0, 0)), (Fr(11, 20), (7, 0, 0)),
           (Fr(14, 25), (5, 2, 0)), (Fr(3, 5), (5, 2, 0)), (Fr(1), (5, 2, 0)), (Fr(2), (5, 2, 0)),
           (Fr(56, 25), (5, 2, 0)), (Fr(9, 4), (3, 4, 0)), (Fr(5, 2), (3, 4, 0)), (Fr(10), (3, 4, 0))]
g1['inertia_at_rationals'] = []
ok = True
for s, exp in claimed:
    got = inertia(cyc(7, s))
    g1['inertia_at_rationals'].append([str(s), list(got), list(exp)])
    ok &= got == exp
g1['inertia_rationals_match'] = ok
# exact inertia at the three roots of t^3 - 2t^2 - t + 1 (each real embedding of the cubic field)
exp_root = {'um': (4, 1, 2), 'u1': (5, 0, 2), 'u2': (3, 2, 2)}
g1['inertia_at_roots'] = {}
for name, r in (('um', um), ('u1', u1), ('u2', u2)):
    K = NumberField([1, -1, -2, 1], r)          # t^3 - 2t^2 - t + 1, low degree first
    t = K.gen()
    M = cyc(7, t)
    got = inertia(M)
    g1['inertia_at_roots'][name] = {'inertia': list(got), 'rank': rank(M), 'expected': list(exp_root[name])}
    ok &= got == exp_root[name]
# the claim lists (5,0,2) at u1 and (3,2,2) at u2; at the root um the k = +-1 eigenvalues vanish and lambda_0 < 0: (4,1,2)
g1['all_ok'] = ok
OUT['G-1'] = g1
print('G-1', 'identity det:', g1['det_factorisation_identity'], 'inertia at 16 rationals match:', g1['inertia_rationals_match'],
      'at roots:', g1['inertia_at_roots'], 'ALL', ok)

# ------------------------------------------------------------------------------------------------ G-2
g2 = {}
c5 = [(Fr(1, 2), (5, 0, 0)), (Fr(3, 5), (5, 0, 0)), (Fr(617, 1000), (5, 0, 0)), (Fr(619, 1000), (3, 2, 0)),
      (Fr(5, 8), (3, 2, 0)), (Fr(1), (3, 2, 0)), (Fr(3), (3, 2, 0)), (Fr(100), (3, 2, 0)), (Fr(-1, 2), (4, 0, 1)),
      (Fr(-1), (4, 1, 0)), (Fr(-3, 2), (4, 1, 0)), (Fr(-2), (2, 3, 0)), (Fr(-2, 5), (5, 0, 0))]
okc = True
g2['inertia'] = []
for s, exp in c5:
    got = inertia(cyc(5, s))
    g2['inertia'].append([str(s), list(got), list(exp)])
    okc &= got == exp
M = cyc(5, INVPHI)
g2['rank_at_inv_phi'] = rank(M)
g2['inertia_at_inv_phi'] = list(inertia(M))
okc &= g2['rank_at_inv_phi'] == 3 and g2['inertia_at_inv_phi'] == [3, 0, 2]
g2['det_identity'] = all(det_frac(cyc(5, s)) == (1 + 2 * s) * (1 - s - s * s) ** 2 for s in [Fr(k, 3) for k in range(-6, 7)])
okc &= g2['det_identity']
g2['all_ok'] = okc
OUT['G-2'] = g2
print('G-2', g2['inertia_at_inv_phi'], 'rank', g2['rank_at_inv_phi'], 'det identity', g2['det_identity'], 'ALL', okc)

# ------------------------------------------------------------------------------------------------ G-3
A7 = np.array([[1.0 if (i - j) % 7 in (1, 6) else 0.0 for j in range(7)] for i in range(7)])


def counts(ev, tol):
    return (int((ev > tol).sum()), int((ev < -tol).sum()), int((np.abs(ev) <= tol).sum()))


g3 = {'numeric': []}
ok3 = True
for n in (1, 2, 3, 4):
    for s in (0.56, 0.6, 0.6180339887, 0.8, 1.0, 2.0, 2.24, 2.25, 2.5):
        W1 = np.eye(7) + s * A7
        W = W1
        for _ in range(n - 1):
            W = np.kron(W, W1)
        ev = np.linalg.eigvalsh(W)
        lam1 = 1 + 2 * s * np.cos(2 * np.pi * np.arange(7) / 7)
        prod = np.sort(np.array([np.prod(c) for c in itertools.product(lam1, repeat=n)]))
        g3.setdefault('max_dev_from_product_formula', 0.0)
        g3['max_dev_from_product_formula'] = max(g3['max_dev_from_product_formula'], float(np.max(np.abs(np.sort(ev) - prod))))
        if s < float(u2):
            exp = ((7 ** n + 3 ** n) // 2, (7 ** n - 3 ** n) // 2, 0)
        else:
            exp = ((7 ** n + (-1) ** n) // 2, (7 ** n - (-1) ** n) // 2, 0)
        got = counts(ev, 1e-12)
        g3['numeric'].append([n, s, list(got), list(exp)])
        ok3 &= got == exp
    W1 = np.eye(7) + float(u1) * A7
    W = W1
    for _ in range(n - 1):
        W = np.kron(W, W1)
    ev = np.linalg.eigvalsh(W)
    got = counts(ev, 1e-9)
    g3['numeric'].append([n, 'u1', list(got), [5 ** n, 0, 7 ** n - 5 ** n]])
    ok3 &= got == (5 ** n, 0, 7 ** n - 5 ** n)
# exact n = 2 inertia (49 x 49 over Q) and exact rank at u1 over the cubic field
def kron(M1, M2):
    a, b = len(M1), len(M2)
    return [[M1[i // b][j // b] * M2[i % b][j % b] for j in range(a * b)] for i in range(a * b)]


g3['exact_n2'] = {}
for s in (Fr(3, 5), Fr(1), Fr(5, 2)):
    got = inertia(kron(cyc(7, s), cyc(7, s)))
    exp = (29, 20, 0) if s < 2 else (25, 24, 0)
    g3['exact_n2'][str(s)] = [list(got), list(exp)]
    ok3 &= got == exp
K = NumberField([1, -1, -2, 1], u1)
t = K.gen()
Mu = kron(cyc(7, t), cyc(7, t))
g3['exact_n2_u1'] = list(inertia(Mu))
ok3 &= g3['exact_n2_u1'] == [25, 0, 24]
g3['all_ok'] = ok3
OUT['G-3'] = g3
print('G-3 numeric n<=4 and exact n=2 inertia/rank:', ok3, g3['exact_n2'], g3['exact_n2_u1'])

# ------------------------------------------------------------------------------------------------ G-4
lam = [1 + 2 * u1 * mp.cos(2 * mp.pi * k / 7) for k in range(4)]
U = []
for j in range(7):
    U.append([mp.sqrt(lam[0] / 7), mp.sqrt(2 * lam[1] / 7) * mp.cos(2 * mp.pi * j / 7), mp.sqrt(2 * lam[1] / 7) * mp.sin(2 * mp.pi * j / 7),
              mp.sqrt(2 * lam[2] / 7) * mp.cos(4 * mp.pi * j / 7), mp.sqrt(2 * lam[2] / 7) * mp.sin(4 * mp.pi * j / 7)])
gram_err = max(abs(sum(U[i][k] * U[j][k] for k in range(5)) - (1 if i == j else (u1 if (i - j) % 7 in (1, 6) else 0)))
               for i in range(7) for j in range(7))
theta7 = 7 * mp.cos(mp.pi / 7) / (1 + mp.cos(mp.pi / 7))
handle = [1 / U[j][0] ** 2 for j in range(7)]
g4 = {'lambda3_at_u1': float(lam[3]), 'lambda1': float(lam[1]), 'lambda2': float(lam[2]),
      'gram_err_60dps': float(gram_err), 'handle_minus_theta': float(max(abs(h - theta7) for h in handle)),
      'theta_C7': float(theta7), 'one_plus_2u1': float(1 + 2 * u1), 'theta7_times_1p2u1': float(theta7 * (1 + 2 * u1))}
# C5 umbrella at 1/phi
ip = (mp.sqrt(5) - 1) / 2
l5 = [1 + 2 * ip * mp.cos(2 * mp.pi * k / 5) for k in range(3)]
U5 = [[mp.sqrt(l5[0] / 5), mp.sqrt(2 * l5[1] / 5) * mp.cos(2 * mp.pi * j / 5), mp.sqrt(2 * l5[1] / 5) * mp.sin(2 * mp.pi * j / 5)]
      for j in range(5)]
g5err = max(abs(sum(U5[i][k] * U5[j][k] for k in range(3)) - (1 if i == j else (ip if (i - j) % 5 in (1, 4) else 0)))
            for i in range(5) for j in range(5))
g4.update({'C5_lambda2_at_inv_phi': float(l5[2]), 'C5_gram_err': float(g5err), 'C5_handle_minus_sqrt5': float(1 / U5[0][0] ** 2 - mp.sqrt(5)),
           'C5_cos2_minus_inv_sqrt5': float(U5[0][0] ** 2 - 1 / mp.sqrt(5))})
g4['all_ok'] = (gram_err < 1e-50 and abs(lam[3]) < 1e-50 and lam[1] > 0 and lam[2] > 0 and g4['handle_minus_theta'] < 1e-50
                and abs(theta7 * (1 + 2 * u1) - 7) < 1e-50 and g5err < 1e-50 and abs(l5[2]) < 1e-50)
OUT['G-4'] = g4
print('G-4', g4)

# ------------------------------------------------------------------------------------------------ G-5
from ortools.sat.python import cp_model  # noqa: E402

V2 = list(itertools.product(range(7), repeat=2))


def adj_strong(x, y):
    return x != y and all((a - b) % 7 in (0, 1, 6) for a, b in zip(x, y))


mdl = cp_model.CpModel()
xv = {v: mdl.NewBoolVar(str(v)) for v in V2}
for i, a in enumerate(V2):
    for b in V2[i + 1:]:
        if adj_strong(a, b):
            mdl.AddBoolOr([xv[a].Not(), xv[b].Not()])
mdl.Maximize(sum(xv.values()))
solver = cp_model.CpSolver()
solver.parameters.num_workers = 8
solver.parameters.max_time_in_seconds = 600
st = solver.Solve(mdl)
alpha = int(solver.ObjectiveValue())
bound = int(solver.BestObjectiveBound())
code = [v for v in V2 if solver.Value(xv[v])]
indep_ok = all(not adj_strong(a, b) for a in code for b in code if a != b)
g5 = {'alpha_C7xC7': alpha, 'cpsat_bound': bound, 'status_optimal': st == cp_model.OPTIMAL, 'code_independent': indep_ok}
# R^3 / R^4 representation test: minimise sum over non-adjacent pairs of (u_i.u_j)^2, unit vectors by normalisation
from scipy.optimize import minimize  # noqa: E402

nonadj = [(i, j) for i in range(7) for j in range(i + 1, 7) if (i - j) % 7 not in (1, 6)]


def obj(z, d):
    V = z.reshape(7, d)
    V = V / np.linalg.norm(V, axis=1, keepdims=True)
    G = V @ V.T
    return sum(G[i, j] ** 2 for i, j in nonadj)


rng = np.random.default_rng(20261218)
for d in (3, 4):
    best = min(minimize(obj, rng.standard_normal(7 * d), args=(d,), method='L-BFGS-B',
                        options={'maxiter': 5000, 'gtol': 1e-14, 'ftol': 1e-16}).fun for _ in range(400))
    g5['min_violation_R%d' % d] = best
# exact R^4 representation from the clique cover {0,1},{2,3},{4,5},{6}
cover = {0: 0, 1: 0, 2: 1, 3: 1, 4: 2, 5: 2, 6: 3}
g5['clique_cover_ONR_R4_ok'] = all(cover[i] != cover[j] for i, j in nonadj)
# step-by-step check of the hand proof of (b): the forced pattern u5=+-u4, u3=+-u2, u6=+-u0, u1=+-u2 needs these
need = [(0, 2), (0, 3), (0, 4), (0, 5), (2, 4), (5, 2), (3, 5), (6, 2), (6, 4), (1, 4), (1, 6), (1, 3)]
g5['proof_orthogonality_pairs_all_nonadjacent'] = all((i - j) % 7 not in (0, 1, 6) for i, j in need)
g5['all_ok'] = (alpha == 10 and bound == 10 and indep_ok and g5['min_violation_R3'] > 0.5 and g5['min_violation_R4'] < 1e-12
                and g5['clique_cover_ONR_R4_ok'] and g5['proof_orthogonality_pairs_all_nonadjacent'])
OUT['G-5'] = g5
print('G-5', g5)

# ------------------------------------------------------------------------------------------------ G-25
def cheb_U(k, x):
    a, b = Fr(1), 2 * x                      # U_0, U_1
    if k == 0:
        return a
    for _ in range(k - 1):
        a, b = b, 2 * x * b - a
    return b


def cheb_T(k, x):
    a, b = Fr(1), x
    if k == 0:
        return a
    for _ in range(k - 1):
        a, b = b, 2 * x * b - a
    return b


okp = all(det_frac(path(k, s)) == s ** k * cheb_U(k, 1 / (2 * s))
          for k in range(1, 17) for s in [Fr(j, 11) for j in range(1, 20)])
okc_ = all(det_frac(cyc(n, s)) == 2 * s ** n * (cheb_T(n, 1 / (2 * s)) - (-1) ** n)
           for n in range(3, 16) for s in [Fr(j, 13) for j in range(1, 19)])
g25 = {'path_det_identity_k1_16': okp, 'cycle_det_identity_n3_15': okc_}
# exact orders: N(s) = [[1/s, -s],[1/s, 0]] with c = 1/s_k = 2cos(pi/(k+1)) in Q(c)
fields = {2: None, 3: ([-2, 0, 1], mp.sqrt(2)), 4: ([-1, -1, 1], (1 + mp.sqrt(5)) / 2), 5: ([-3, 0, 1], mp.sqrt(3)),
          6: ([1, -2, -1, 1], 2 * mp.cos(mp.pi / 7)), 8: ([-1, -3, 0, 1], 2 * mp.cos(mp.pi / 9))}
orders = {}
for k, spec in fields.items():
    if spec is None:
        c = Fr(1)
        one, zero = Fr(1), Fr(0)
    else:
        Kc = NumberField(spec[0], spec[1])
        c = Kc.gen()
        one, zero = Kc.one(), Kc.zero()
    inv_c = (1 / c) if isinstance(c, Fr) else c.inv()
    N = [[c, -inv_c], [c, zero]]
    P = [[one, zero], [zero, one]]
    first = None
    for j in range(1, 2 * (k + 1) + 1):
        P = [[P[0][0] * N[0][0] + P[0][1] * N[1][0], P[0][0] * N[0][1] + P[0][1] * N[1][1]],
             [P[1][0] * N[0][0] + P[1][1] * N[1][0], P[1][0] * N[0][1] + P[1][1] * N[1][1]]]
        if P[0][0] == -one and P[1][1] == -one and P[0][1] == zero and P[1][0] == zero and first is None:
            first = j
    orders[k] = first
g25['first_power_equal_minus_I'] = orders
g25['orders_ok'] = all(orders[k] == k + 1 for k in orders)
# numerics: fixed point, rotation angle, Killing sign, for several s > 1/2
rot = []
for s in (mp.mpf('0.6'), u1, ip, mp.mpf(1), mp.mpf(2)):
    th = mp.acos(1 / (2 * s))
    z0 = s * mp.e ** (1j * th)
    Mz = lambda z: (z / s - s) / (z / s)  # noqa: E731
    fixed_err = abs(Mz(z0) - z0)
    deriv = s ** 2 / z0 ** 2                  # M(z) = 1 - s^2/z, so M'(z) = s^2/z^2
    Nmat = mp.matrix([[1 / s, -s], [1 / s, 0]])
    X = mp.logm(Nmat)
    detX = X[0, 0] * X[1, 1] - X[0, 1] * X[1, 0]
    rot.append({'s': float(s), 'fixed_err': float(fixed_err), 'Re_z0': float(z0.real), 'abs_deriv': float(abs(deriv)),
                'rotation_deg': float(-mp.arg(deriv) * 180 / mp.pi), 'two_theta_deg': float(2 * th * 180 / mp.pi),
                'killing_det_logN_positive(timelike)': bool(detX.real > 0)})
g25['rotation'] = rot
g25['all_ok'] = okp and okc_ and g25['orders_ok'] and all(r['fixed_err'] < 1e-40 and abs(r['rotation_deg'] - r['two_theta_deg']) < 1e-30
                                                          and abs(r['abs_deriv'] - 1) < 1e-40 and r['killing_det_logN_positive(timelike)'] for r in rot)
OUT['G-25'] = g25
print('G-25', {k: v for k, v in g25.items() if k != 'rotation'})
for r in rot:
    print('    ', r)

# ------------------------------------------------------------------------------------------------ G-26
def Nm(s):
    return mp.matrix([[1 / s, -s], [1 / s, 0]])


N1, Nu = Nm(mp.mpf(1)), Nm(u1)
tr = lambda M: M[0, 0] + M[1, 1]  # noqa: E731
traces = {'tr(N(u1)N(1))': float(tr(Nu * N1)), 'tr(N(u1)N(1)^-1)': float(tr(Nu * N1 ** -1)),
          'tr(N(u1)^-1 N(1))': float(tr(Nu ** -1 * N1)), 'tr(N(u1)^2 N(1))': float(tr(Nu ** 2 * N1)),
          'tr(N(u1)^3 N(1))': float(tr(Nu ** 3 * N1)), 'tr(N(u1)^2 N(1)^-1)': float(tr(Nu ** 2 * N1 ** -1)),
          'tr(N(u1)^3 N(1)^-1)': float(tr(Nu ** 3 * N1 ** -1))}
z1 = (1 + 1j * mp.sqrt(3)) / 2
zu = u1 * mp.e ** (1j * mp.acos(1 / (2 * u1)))
dH = mp.acosh(1 + abs(z1 - zu) ** 2 / (2 * z1.imag * zu.imag))
side = mp.acosh(mp.cot(mp.pi / 3) * mp.cot(mp.pi / 7))
inv73 = {'coshR': float(mp.cot(mp.pi / 7) * mp.cot(mp.pi / 3)), 'coshr': float(mp.cos(mp.pi / 3) / mp.sin(mp.pi / 7)),
         'cosh_half_edge': float(mp.cos(mp.pi / 7) / mp.sin(mp.pi / 3))}
thetas = {'theta(C7)': theta7, 'theta(C7bar)': 1 + 2 * u1, '1/theta(C7)': 1 / theta7, '1/theta(C7bar)': 1 / (1 + 2 * u1),
          'sqrt5': mp.sqrt(5), '1/sqrt5': 1 / mp.sqrt(5), 'u1': u1, 'theta(C7)^(1/2)': mp.sqrt(theta7)}
matches = [(a, b) for a, va in inv73.items() for b, vb in thetas.items() if abs(va - vb) < 1e-3]
# C5 self-complementary via x -> 2x mod 5, diagonal code of size 5 in C5 x C5
sig = {x: (2 * x) % 5 for x in range(5)}
selfcomp = all(((x - y) % 5 in (1, 4)) == ((sig[x] - sig[y]) % 5 in (2, 3)) for x in range(5) for y in range(5) if x != y)
codeC5 = [(x, sig[x]) for x in range(5)]
indepC5 = all(not all((a - b) % 5 in (0, 1, 4) for a, b in zip(u, v)) for u in codeC5 for v in codeC5 if u != v)
only5 = [n for n in range(3, 200) if n == n * (n - 3) // 2 and n * (n - 3) % 2 == 0]
g26 = {'traces': traces, 'dH_fixed_points': float(dH), 'dH_formula_ln(sqrt3/tan(pi/7))': float(mp.log(mp.sqrt(3) / mp.tan(mp.pi / 7))),
       'side_237': float(side), '{7,3}_invariants': inv73, 'matches_with_theta_numbers(1e-3)': matches,
       'C5_selfcomplementary_via_2x': selfcomp, 'C5_diagonal_code_independent': indepC5, 'cycles_self_complementary_n<200': only5,
       'p(s)_6_threshold_is_1/sqrt3': float(1 / (2 * mp.cos(mp.pi / 6)) - 1 / mp.sqrt(3))}
g26['all_ok'] = (abs(traces['tr(N(u1)N(1))'] + float(u1)) < 1e-12 and abs(traces['tr(N(u1)N(1)^-1)'] - float(u1 + 1 / u1)) < 1e-12
                 and abs(dH - mp.log(mp.sqrt(3) / mp.tan(mp.pi / 7))) < 1e-40 and not matches and selfcomp and indepC5 and only5 == [5])
OUT['G-26'] = g26
print('G-26', g26)

with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'geometry_adv_spectral.json'), 'w') as fh:
    json.dump(OUT, fh, indent=1, default=str)
print('wrote geometry_adv_spectral.json')
