#!/usr/bin/env python3
"""GEOMETRY seat, items 1-2: orthonormal representations, handles, and the convex-hull form of Lovasz's theta.

1. At s = u1 the rank-5 Gram matrix I + u1 A(C7) is realised by 7 explicit unit vectors in R^5 (an orthonormal
   representation of C7 in Lovasz's sense: non-adjacent => orthogonal); with handle e_1 every (c.u_j)^2 = (1+2u1)/7,
   so the handle value is 7/(1+2u1) = theta(C7) (identity checked exactly in Q(cos 2pi/7)).  Same for C5 at 1/phi in R^3
   (handle value sqrt5, exact in Q(sqrt5)).
2. SDP: max t s.t. M - tJ PSD, M_ii = 1, M_ij = 0 for non-adjacent i != j  equals 1/theta(G)  (CLARABEL and SCS),
   for C5, C7, complement of C7, C5 x C5, C7 x C7 (strong products).  At the optimum the minimum of p^T M p over the
   simplex is also 1/theta (convex QP), i.e. 1/theta = max over orthonormal representations of the squared Euclidean
   distance from 0 to the convex hull of the vectors.
3. No orthonormal representation of C7 in R^3: multistart minimisation of sum over non-adjacent pairs of (u_i.u_j)^2
   stays bounded away from 0 in R^3, reaches 0 in R^4 (a clique-cover representation is also checked exactly).
   alpha(C7 x C7) = 10 by exact branch and bound (so Theta(C7) >= sqrt10 > 3 = any R^3 bound).
4. In signature (5,2) (s > u1) the same handle formula gives 7/(1+2s), which is below alpha(C7) = 3 at s = 1: the
   handle bound is unsound once time-like directions exist (cf. Step 19 Thm B2.5 boost lemma).
"""
import itertools
import json
from pathlib import Path

import cvxpy as cp
import mpmath as mpm
import numpy as np
import sympy as sp
from scipy.optimize import minimize

OUT = Path(__file__).with_suffix('.json')
res = {}
mpm.mp.dps = 40

# ---------- 1. explicit ONR at u1 (C7) and 1/phi (C5) ----------
u1 = 1 / (2 * mpm.cos(mpm.pi / 7))
lam = [1 + 2 * u1 * mpm.cos(2 * mpm.pi * k / 7) for k in range(7)]
assert abs(lam[3]) < mpm.mpf(10) ** -35 and abs(lam[4]) < mpm.mpf(10) ** -35
U = []
for j in range(7):
    U.append([mpm.sqrt(lam[0] / 7),
              mpm.sqrt(2 * lam[1] / 7) * mpm.cos(2 * mpm.pi * j / 7), mpm.sqrt(2 * lam[1] / 7) * mpm.sin(2 * mpm.pi * j / 7),
              mpm.sqrt(2 * lam[2] / 7) * mpm.cos(4 * mpm.pi * j / 7), mpm.sqrt(2 * lam[2] / 7) * mpm.sin(4 * mpm.pi * j / 7)])
err = 0
for i in range(7):
    for j in range(7):
        g = sum(a * b for a, b in zip(U[i], U[j]))
        d = (i - j) % 7
        target = 1 if d == 0 else (u1 if d in (1, 6) else 0)
        err = max(err, abs(g - target))
handle7 = 1 / U[0][0] ** 2
theta7 = 7 * mpm.cos(mpm.pi / 7) / (1 + mpm.cos(mpm.pi / 7))
res['C7_R5_ONR_gram_error'] = float(err)
res['C7_handle_value'] = mpm.nstr(handle7, 20)
res['theta_C7'] = mpm.nstr(theta7, 20)
print('C7: 7 unit vectors in R^5, Gram = I + u1 A to %.1e; handle value 1/(c.u)^2 = %s, theta(C7) = %s' %
      (err, mpm.nstr(handle7, 16), mpm.nstr(theta7, 16)))
# exact: 7/(1 + 2u1) - 7cos(pi/7)/(1+cos(pi/7)) = 0  (minimal polynomial of the difference is x)
x = sp.symbols('x')
u1s = 1 / (2 * sp.cos(sp.pi / 7))
diff = 7 / (1 + 2 * u1s) - 7 * sp.cos(sp.pi / 7) / (1 + sp.cos(sp.pi / 7))
res['C7_handle_equals_theta_exact'] = str(sp.minimal_polynomial(diff, x))
print('exact: minimal polynomial of 7/(1+2u1) - theta(C7) is', res['C7_handle_equals_theta_exact'])
# also theta(C7-bar) = 1 + 2 u1 (the umbrella of the complement, Stage 35 H3) and theta * thetabar = 7
res['thetabar_C7_equals_1_plus_2u1_exact'] = str(sp.minimal_polynomial((1 + 2 * u1s) - (1 + sp.cos(sp.pi / 7)) / sp.cos(sp.pi / 7), x))

phi = (1 + mpm.sqrt(5)) / 2
s5 = 1 / phi
lam5 = [1 + 2 * s5 * mpm.cos(2 * mpm.pi * k / 5) for k in range(5)]
U5 = [[mpm.sqrt(lam5[0] / 5), mpm.sqrt(2 * lam5[1] / 5) * mpm.cos(2 * mpm.pi * j / 5), mpm.sqrt(2 * lam5[1] / 5) * mpm.sin(2 * mpm.pi * j / 5)]
      for j in range(5)]
err5 = max(abs(sum(a * b for a, b in zip(U5[i], U5[j])) - (1 if i == j else (s5 if (i - j) % 5 in (1, 4) else 0)))
           for i in range(5) for j in range(5))
res['C5_R3_umbrella_gram_error'] = float(err5)
res['C5_handle_value'] = mpm.nstr(1 / U5[0][0] ** 2, 20)
res['C5_handle_minus_sqrt5_exact'] = str(sp.minimal_polynomial(5 / (1 + 2 * 2 / (1 + sp.sqrt(5))) - sp.sqrt(5), x))
res['C5_umbrella_cos2_handle_angle'] = mpm.nstr(U5[0][0] ** 2, 20)
print('C5: 5 unit vectors in R^3 (umbrella), Gram error %.1e, handle value %s (sqrt5 = %s); cos^2(angle) = %s = 5^(-1/2)' %
      (err5, mpm.nstr(1 / U5[0][0] ** 2, 16), mpm.nstr(mpm.sqrt(5), 16), mpm.nstr(U5[0][0] ** 2, 12)))

# ---------- 2. convex-hull SDP for 1/theta ----------
def adj_cycle(n, steps=(1,)):
    A = np.zeros((n, n), dtype=int)
    for i in range(n):
        for st in steps:
            A[i, (i + st) % n] = A[i, (i - st) % n] = 1
    return A


def strong(A, B):
    I1, I2 = np.eye(len(A), dtype=int), np.eye(len(B), dtype=int)
    return np.kron(A + I1, B + I2) - np.eye(len(A) * len(B), dtype=int)


def hull_sdp(A, solver):
    n = len(A)
    M = cp.Variable((n, n), symmetric=True)
    t = cp.Variable()
    cons = [M - t * np.ones((n, n)) >> 0, cp.diag(M) == 1]
    for i in range(n):
        for j in range(i + 1, n):
            if not A[i, j]:
                cons.append(M[i, j] == 0)
    prob = cp.Problem(cp.Maximize(t), cons)
    if solver == 'SCS':
        prob.solve(solver=solver, eps=1e-9, max_iters=200000)
    else:
        prob.solve(solver=solver)
    return prob.value, M.value


def simplex_min(M):
    w, V = np.linalg.eigh((M + M.T) / 2)
    L = (V * np.sqrt(np.clip(w, 0, None))).T            # M ~ L^T L
    p = cp.Variable(len(M))
    prob = cp.Problem(cp.Minimize(cp.sum_squares(L @ p)), [p >= 0, cp.sum(p) == 1])
    prob.solve(solver='CLARABEL')
    return prob.value, w.min()


th7 = float(theta7)
graphs = {'C5': (adj_cycle(5), 5 ** 0.5), 'C7': (adj_cycle(7), th7), 'C7bar': (adj_cycle(7, (2, 3)), 7 / th7),
          'C5xC5': (strong(adj_cycle(5), adj_cycle(5)), 5.0), 'C7xC7': (strong(adj_cycle(7), adj_cycle(7)), th7 ** 2)}
res['hull_sdp'] = {}
for name, (A, theta) in graphs.items():
    v1, M1 = hull_sdp(A, 'CLARABEL')
    v2, _ = hull_sdp(A, 'SCS')
    mins, mineig = simplex_min(M1)
    res['hull_sdp'][name] = {'CLARABEL': v1, 'SCS': v2, '1/theta': 1 / theta, 'simplex_min_at_opt': mins,
                             'min_eig_M': float(mineig)}
    print('%-6s SDP max t: CLARABEL %.10f SCS %.10f | 1/theta %.10f | min over simplex at optimum M: %.10f' %
          (name, v1, v2, 1 / theta, mins))
    assert abs(v1 - 1 / theta) < 1e-6 and abs(v2 - 1 / theta) < 1e-5 and abs(mins - 1 / theta) < 1e-5

# ---------- 3. no ONR of C7 in R^3 ----------
A7 = adj_cycle(7)
nonadj = [(i, j) for i in range(7) for j in range(i + 1, 7) if not A7[i, j]]


def viol(xflat, d):
    X = xflat.reshape(7, d)
    Xn = X / np.linalg.norm(X, axis=1, keepdims=True)
    G = Xn @ Xn.T
    return sum(G[i, j] ** 2 for i, j in nonadj)


rng = np.random.default_rng(20261218)
best = {}
for d in (3, 4, 5):
    vals = []
    for _ in range(300):
        r = minimize(viol, rng.standard_normal(7 * d), args=(d,), method='L-BFGS-B', options={'maxiter': 5000, 'ftol': 1e-16, 'gtol': 1e-12})
        vals.append(r.fun)
    best[d] = float(min(vals))
    print('d=%d: min over 300 restarts of sum_{non-adjacent} (u_i.u_j)^2 = %.3e' % (d, best[d]))
res['onr_violation_min'] = best
assert best[3] > 1e-3 and best[4] < 1e-12
# exact clique-cover ONR in R^4: cliques {0,1},{2,3},{4,5},{6}
E4 = np.eye(4)
cc = [E4[0], E4[0], E4[1], E4[1], E4[2], E4[2], E4[3]]
assert all(abs(cc[i] @ cc[j]) == 0 for i, j in nonadj)
res['clique_cover_ONR_R4_exact'] = True


# alpha(C7 x C7) by exact branch and bound on bitmasks
A49 = strong(A7, A7)
N = 49
nbr = [sum(1 << j for j in range(N) if A49[i, j] or i == j) for i in range(N)]


def mis(cand, size, best_):
    if cand == 0:
        return max(best_, size)
    if size + bin(cand).count('1') <= best_:
        return best_
    i = (cand & -cand).bit_length() - 1
    best_ = mis(cand & ~nbr[i], size + 1, best_)        # take i
    return mis(cand & ~(1 << i), size, best_)            # skip i


alpha2 = mis((1 << N) - 1, 0, 0)
res['alpha_C7xC7'] = alpha2
print('alpha(C7 x C7) =', alpha2, '(exact branch and bound) > 9 = 3^2, so no ONR of C7 in R^3 can exist (it would give alpha(C7^2) <= 9)')
assert alpha2 == 10

# ---------- 4. signature (5,2): handle formula unsound ----------
for sv in (0.6, 0.8, 1.0):
    lamv = 1 + 2 * sv * np.cos(2 * np.pi * np.arange(7) / 7)
    print('s=%.2f: eigenvalues of I+sA %s; "handle" 7/(1+2s) = %.4f vs alpha(C7) = 3' % (sv, np.round(np.sort(lamv), 4), 7 / (1 + 2 * sv)))
res['handle_formula_at_s1'] = 7 / 3
OUT.write_text(json.dumps(res, indent=1, default=float) + '\n')
print('wrote', OUT.name)
