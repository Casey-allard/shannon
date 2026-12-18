#!/usr/bin/env python3
"""Adversarial check of seat GEOMETRY claims G-7, G-9, G-10, G-20, G-21, G-22 (KKT algebra, pins, Fisher-Rao).

Methods (different from the seat's float checks):
  G-7  exact rational instances: W = Pi^T B Pi + m J with p_i = r_i^2 for a rational point r on the unit sphere,
       so sqrt(p) is rational and K_T can be formed exactly; Sylvester inertia over Q of W and of K_T in a
       rational basis of sqrt(p)^perp; kernels computed exactly; also singular (low-rank) instances.
  G-9  Lemma 2.7 on exact random instances (W_TT built with a prescribed zero-sum kernel vector g, g_y != 0);
       path null vectors at s_k and their sums at 60 digits for k = 1..30 against tan(pi/(2(k+1))).
  G-10 cycle null modes restricted to C_{k+1} minus a vertex (60 digits), k even up to 20.
  G-20 Riemannian Hessian of f(x) = (x o x)^T W (x o x) on the unit sphere by second differences along the
       retraction (x + t xi)/|x + t xi| at 40 digits, at exact KKT points (n = 1, 2, 3 and the 63-state saddle),
       compared with 8 m K_T (+) diag(4 slack); full matrix at n = 1, random directions otherwise.
  G-21 exact rational finite differences of p(s) and log m(s) along fixed supports (eps = 1e-9) vs the formulas;
       C1 from its definition in exact arithmetic vs the Neumann form.
  G-22 exact KKT and slack formula for p1 (x) p2 (n = 1 optimum (x) S20 at s = 3/5), spectrum union check.
"""
import itertools
import json
import os
import sys
from fractions import Fraction as Fr

import mpmath as mp
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from geometry_adv_lib import (c1_exact, inertia, kkt_exact, nadj, nullspace, slacks_exact, states,  # noqa: E402
                              W_sub, Wentry, solve)

OUT = {}
rng = np.random.default_rng(31415)


def rat(x, den=7):
    return Fr(int(round(x * den)), den)


# ---------------------------------------------------------------------------------------------------- G-7
def rational_sphere_point(n):
    while True:
        t = [Fr(int(rng.integers(-9, 10)), int(rng.integers(1, 6))) for _ in range(n - 1)]
        q = sum(x * x for x in t)
        x = [2 * ti / (q + 1) for ti in t] + [(q - 1) / (q + 1)]
        if all(xi != 0 for xi in x):
            return [abs(xi) for xi in x]


def matmul(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(len(B))) for j in range(len(B[0]))] for i in range(len(A))]


def transpose(A):
    return [list(r) for r in zip(*A)]


g7 = {'instances': 0, 'indefinite': 0, 'singular': 0, 'violations': 0, 'kernel_not_perp_1': 0}
for trial in range(400):
    n = int(rng.integers(3, 9))
    r = rational_sphere_point(n)                       # sqrt(p), rational, sum r^2 = 1
    p = [x * x for x in r]
    m = Fr(int(rng.integers(1, 9)), int(rng.integers(1, 9)))
    rank_B = n - 1 if trial % 3 else int(rng.integers(1, n - 1))
    C = [[Fr(int(rng.integers(-4, 5))) for _ in range(rank_B)] for _ in range(n)]
    sgn = [int(rng.choice([-1, 1])) for _ in range(rank_B)]
    B = [[sum(C[i][k] * C[j][k] * sgn[k] for k in range(rank_B)) for j in range(n)] for i in range(n)]
    Pi = [[(1 if i == j else 0) - p[i] for j in range(n)] for i in range(n)]       # Pi = I - p 1^T, Pi p = 0
    W = matmul(matmul(transpose(Pi), B), Pi)
    W = [[W[i][j] + m for j in range(n)] for i in range(n)]
    Wp = [sum(W[i][j] * p[j] for j in range(n)) for i in range(n)]
    assert all(v == m for v in Wp)
    iW = inertia(W)
    K = [[r[i] * W[i][j] * r[j] / m for j in range(n)] for i in range(n)]
    # rational basis of r^perp: b_j = e_j - (r_j / r_{n-1}) e_{n-1}, j < n-1
    Bt = [[(1 if i == j else 0) - (r[j] / r[n - 1] if i == n - 1 else 0) for j in range(n - 1)] for i in range(n)]
    KT = matmul(matmul(transpose(Bt), K), Bt)
    iK = inertia(KT)
    g7['instances'] += 1
    g7['indefinite'] += iW[1] > 0
    g7['singular'] += iW[2] > 0
    if iW != (iK[0] + 1, iK[1], iK[2]):
        g7['violations'] += 1
    for v in nullspace(W):
        if sum(v) != 0:
            g7['kernel_not_perp_1'] += 1
g7['all_ok'] = g7['violations'] == 0 and g7['kernel_not_perp_1'] == 0
OUT['G-7'] = g7
print('G-7 exact rational KKT instances:', g7)

# ---------------------------------------------------------------------------------------------------- G-9
g9 = {'lemma27_instances': 0, 'lemma27_nonzero_slack': 0}
for trial in range(200):
    k = int(rng.integers(2, 7))                       # |S| = k, T = S + {y}, y last
    T = k + 1
    while True:
        g = [Fr(int(rng.integers(-5, 6))) for _ in range(T - 1)]
        g.append(-sum(g))
        if g[-1] != 0:
            break
    # W_TT = Q^T C Q + c0 * (projection-free) ... build symmetric W_TT with W_TT g = 0: W = P^T B P, P = I - g g^T/|g|^2
    gg = sum(x * x for x in g)
    P = [[(1 if i == j else 0) - g[i] * g[j] / gg for j in range(T)] for i in range(T)]
    Bm = [[Fr(int(rng.integers(-3, 4))) for _ in range(T)] for _ in range(T)]
    Bm = [[Bm[i][j] + Bm[j][i] + (6 if i == j else 0) for j in range(T)] for i in range(T)]
    WT = matmul(matmul(P, Bm), P)
    assert all(sum(WT[i][j] * g[j] for j in range(T)) == 0 for i in range(T))
    WS = [row[:k] for row in WT[:k]]
    try:
        z = solve(WS, [Fr(1)] * k)
    except ZeroDivisionError:
        continue
    tot = sum(z)
    if tot <= 0 or any(zi <= 0 for zi in z):
        continue
    pp = [zi / tot for zi in z]
    mm = 1 / tot
    slack_y = sum(WT[k][j] * pp[j] for j in range(k)) - mm
    g9['lemma27_instances'] += 1
    g9['lemma27_nonzero_slack'] += slack_y != 0
paths = []
for k in range(2, 31):            # k = 1 has no threshold (P_1 = [1] is always positive definite)
    sk = 1 / (2 * mp.cos(mp.pi / (k + 1)))
    gv = [mp.sin(j * k * mp.pi / (k + 1)) for j in range(1, k + 1)]
    alt = max(abs(gv[j - 1] - (-1) ** (j + 1) * mp.sin(j * mp.pi / (k + 1))) for j in range(1, k + 1))
    res = max(abs(gv[i] + sk * ((gv[i - 1] if i > 0 else 0) + (gv[i + 1] if i < k - 1 else 0))) for i in range(k))
    ssum = sum(gv)
    target = 0 if k % 2 == 0 else mp.tan(mp.pi / (2 * (k + 1)))
    # second-smallest eigenvalue of I + s_k A(P_k) stays positive: kernel is one-dimensional
    lam2 = 1 + 2 * sk * mp.cos((k - 1) * mp.pi / (k + 1)) if k > 1 else mp.mpf(1)
    rev = max(abs(gv[k - 1 - j] - (-1) ** (k + 1) * gv[j]) for j in range(k))
    paths.append({'k': k, 'residual': float(res), 'alt_form_err': float(alt), 'sum': float(ssum), 'sum_minus_target': float(ssum - target),
                  'lambda2_positive': bool(lam2 > 0), 'reversal_err': float(rev)})
g9['paths'] = paths
g9['all_ok'] = (g9['lemma27_nonzero_slack'] == 0 and g9['lemma27_instances'] > 50
                and all(q['residual'] < 1e-50 and abs(q['sum_minus_target']) < 1e-50 and q['lambda2_positive'] and q['reversal_err'] < 1e-50
                        and q['alt_form_err'] < 1e-50 for q in paths))
OUT['G-9'] = g9
print('G-9 Lemma 2.7 exact instances:', g9['lemma27_instances'], 'nonzero slack:', g9['lemma27_nonzero_slack'],
      '| path null vectors k=2..30 ok:', all(q['residual'] < 1e-50 and abs(q['sum_minus_target']) < 1e-50 for q in paths))

# --------------------------------------------------------------------------------------------------- G-10
g10 = {'cycles': []}
ok10 = True
for k in range(2, 21, 2):
    q = k + 1
    u = 1 / (2 * mp.cos(mp.pi / q))
    sk = 1 / (2 * mp.cos(mp.pi / (k + 1)))
    l = k // 2
    mode = [mp.sin(2 * mp.pi * l * x / q) for x in range(q)]          # cycle null mode vanishing at vertex 0
    res = max(abs(mode[x] + u * (mode[(x - 1) % q] + mode[(x + 1) % q])) for x in range(q))
    gv = [mp.sin(j * k * mp.pi / (k + 1)) for j in range(1, k + 1)]
    diff = max(abs(mode[j] - gv[j - 1]) for j in range(1, k + 1))
    g10['cycles'].append({'k': k, 's_k_minus_u1(C_k+1)': float(sk - u), 'cycle_mode_residual': float(res), 'restriction_minus_path_null': float(diff)})
    ok10 &= abs(sk - u) < 1e-50 and res < 1e-50 and diff < 1e-50
phi = (1 + mp.sqrt(5)) / 2
g4v = [mp.sin(j * 4 * mp.pi / 5) for j in range(1, 5)]
g10['golden_ratio_vector'] = [float(x / g4v[0]) for x in g4v]
ok10 &= max(abs(a - b) for a, b in zip([x / g4v[0] for x in g4v], [1, -phi, phi, -1])) < 1e-50
# even-run thresholds inside (u1, 1): only k = 4
ladder = {k: float(1 / (2 * mp.cos(mp.pi / (k + 1)))) for k in range(1, 8)}
g10['ladder'] = ladder
g10['even_thresholds_in_open_(u1,1)'] = [k for k in (2, 4, 6) if ladder[6] < ladder[k] < 1]
ok10 &= g10['even_thresholds_in_open_(u1,1)'] == [4]
g10['all_ok'] = ok10
OUT['G-10'] = g10
print('G-10 ok:', ok10, 'golden vector:', g10['golden_ratio_vector'])

# ------------------------------------------------------------------------------- shared data for G-20..22
S20i = [0, 4, 5, 7, 9, 16, 17, 18, 20, 22, 23, 24, 27, 31, 33, 35, 36, 40, 44, 45]
S20 = [divmod(i, 7) for i in S20i]
S87i = [9, 11, 22, 33, 34, 38, 45, 47, 49, 54, 55, 60, 61, 62, 69, 71, 73, 74, 78, 82, 83, 84, 85, 96, 100, 113, 120, 122, 127,
        129, 136, 151, 152, 153, 160, 164, 165, 171, 173, 174, 175, 176, 178, 187, 189, 194, 195, 204, 209, 211, 227, 238, 240,
        253, 254, 255, 257, 262, 264, 266, 267, 271, 272, 273, 274, 278, 279, 289, 290, 291, 293, 301, 302, 303, 306, 313, 318,
        320, 321, 325, 327, 328, 330, 337, 338, 339, 342]
S87 = [(i // 49, (i // 7) % 7, i % 7) for i in S87i]
SQ24 = [(1, 0, 5), (1, 0, 6), (1, 1, 5), (1, 1, 6), (1, 3, 1), (1, 4, 1), (2, 3, 1), (2, 3, 3), (2, 4, 1), (2, 4, 3), (3, 0, 5), (3, 0, 6),
        (3, 3, 3), (3, 4, 3), (3, 6, 5), (3, 6, 6), (5, 1, 1), (5, 1, 2), (5, 6, 2), (5, 6, 3), (6, 1, 1), (6, 1, 2), (6, 6, 2), (6, 6, 3)]
S63 = [x for x in S87 if x not in SQ24]
S1 = [(0,), (1,), (2,), (3,), (5,)]
s35 = Fr(3, 5)
points = {}
for name, S, s, n in (('n1_opt_3/5', S1, s35, 1), ('n2_S20_3/5', S20, s35, 2), ('n3_pstar_3/5', S87, s35, 3), ('n3_saddle63_5/8', S63, Fr(5, 8), 3)):
    z, p, m = kkt_exact(S, s)
    sl = slacks_exact(S, p, m, s, n)
    points[name] = (S, s, n, p, m, sl)
    print('  point', name, '|S| =', len(S), 'm =', float(m), 'min weight > 0:', min(p) > 0, 'min slack:', float(min(sl.values())))


# --------------------------------------------------------------------------------------------------- G-20
def KT_matrix(S, s, p, m):
    sq = np.sqrt(np.array([float(x) for x in p]))
    Wn = np.array([[float(Wentry(x, y, s)) for y in S] for x in S])
    K = sq[:, None] * Wn * sq[None, :] / float(m)
    Q, _ = np.linalg.qr(np.column_stack([sq, np.eye(len(S))[:, :len(S) - 1]]))
    return Q[:, 1:].T @ K @ Q[:, 1:], K, sq, Wn


mp.mp.dps = 40
g20 = {}
ok20 = True
for name, (S, s, n, p, m, sl) in points.items():
    allst = states(n)
    idx = {x: i for i, x in enumerate(allst)}
    N = len(allst)
    sm = mp.mpf(s.numerator) / s.denominator
    nbr = [[(idx[y], Wentry(x, y, sm)) for y in allst if Wentry(x, y, sm) != 0] for x in allst]
    x0 = [mp.mpf(0)] * N
    for st, pv in zip(S, p):
        x0[idx[st]] = mp.sqrt(mp.mpf(pv.numerator) / pv.denominator)

    def f(x):
        pp = [xi * xi for xi in x]
        return sum(pp[i] * sum(w * pp[j] for j, w in nbr[i]) for i in range(N) if pp[i] != 0)

    def hess_fd(xi, h=mp.mpf('1e-12')):
        def c(t):
            y = [a + t * b for a, b in zip(x0, xi)]
            nr = mp.sqrt(sum(v * v for v in y))
            return [v / nr for v in y]
        return (f(c(h)) - 2 * f(c(0)) + f(c(-h))) / h ** 2

    Wsupp = [[Wentry(a, b, sm) for b in S] for a in S]
    mm = mp.mpf(m.numerator) / m.denominator
    slk = {idx[y]: mp.mpf(v.numerator) / v.denominator for y, v in sl.items()}
    supp_idx = [idx[st] for st in S]

    def hess_formula(xi):
        xs = [xi[i] for i in supp_idx]
        dxs = [x0[i] * v for i, v in zip(supp_idx, xs)]           # D xi_S with D = diag(sqrt p)
        val = 8 * sum(dxs[a] * sum(Wsupp[a][b] * dxs[b] for b in range(len(S))) for a in range(len(S)))
        val += 4 * sum(slk[i] * xi[i] ** 2 for i in slk)
        return val

    errs = []
    ndir = 12 if n == 3 else 25
    for _ in range(ndir):
        v = [mp.mpf(float(rng.standard_normal())) for _ in range(N)]
        dot = sum(a * b for a, b in zip(v, x0))
        v = [a - dot * b for a, b in zip(v, x0)]               # tangent: xi . x0 = 0 (|x0| = 1)
        nv = mp.sqrt(sum(a * a for a in v))
        v = [a / nv for a in v]
        hf, hm = hess_fd(v), hess_formula(v)
        errs.append(float(abs(hf - hm) / max(1, abs(hm))))
    KT, K, sq, Wn = KT_matrix(S, s, p, m)
    lam_KT = np.linalg.eigvalsh(KT)
    # golden_n3-style lam_min re-implemented from its description vs lambda_min(Hess_FR on S-block)/(2m)
    # Hess_FR on the S-block (FR-orthonormal frame) = (1/4) * 8 m K_T = 2 m K_T  -> divide by 2m
    HFR_S = 0.25 * 8 * float(m) * KT
    g20[name] = {'max_rel_err_FD_vs_formula': max(errs), 'lam_min_KT': float(lam_KT[0]),
                 'lam_min_HessFR_S_over_2m': float(np.linalg.eigvalsh(HFR_S)[0] / (2 * float(m))),
                 'n_minus_KT': int((lam_KT < -1e-12).sum()), 'negative_slacks': int(sum(1 for v in sl.values() if v < 0)),
                 'Morse_index_formula': int((lam_KT < -1e-12).sum()) + int(sum(1 for v in sl.values() if v < 0))}
    ok20 &= max(errs) < 1e-12
    print('G-20', name, g20[name])
# full Hessian matrix at n = 1 in an orthonormal tangent basis and its spectrum vs {8m K_T} u {4 slack}
S, s, n, p, m, sl = points['n1_opt_3/5']
sm = mp.mpf(3) / 5
x0 = [mp.sqrt(mp.mpf(p[S.index((i,))].numerator) / p[S.index((i,))].denominator) if (i,) in S else mp.mpf(0) for i in range(7)]
Wf = [[Wentry((i,), (j,), sm) for j in range(7)] for i in range(7)]


def f1(x):
    pp = [v * v for v in x]
    return sum(pp[i] * Wf[i][j] * pp[j] for i in range(7) for j in range(7))


X = np.array([float(v) for v in x0])
Qb, _ = np.linalg.qr(np.column_stack([X, np.eye(7)[:, :6]]))
basis = [[mp.mpf(float(Qb[i, j])) for i in range(7)] for j in range(1, 7)]
# re-orthonormalise the basis in mpmath against x0
ortho = []
for b in basis:
    v = list(b)
    for u in [x0] + ortho:
        d = sum(a * c for a, c in zip(v, u))
        v = [a - d * c for a, c in zip(v, u)]
    nv = mp.sqrt(sum(a * a for a in v))
    ortho.append([a / nv for a in v])


def c1curve(xi, t):
    y = [a + t * b for a, b in zip(x0, xi)]
    nr = mp.sqrt(sum(v * v for v in y))
    return [v / nr for v in y]


h = mp.mpf('1e-12')
Hm = np.zeros((6, 6))
for i in range(6):
    for j in range(i, 6):
        xi = [a + b for a, b in zip(ortho[i], ortho[j])]
        xd = [a - b for a, b in zip(ortho[i], ortho[j])]
        qa = (f1(c1curve(xi, h)) - 2 * f1(c1curve(xi, 0)) + f1(c1curve(xi, -h))) / h ** 2
        qb = (f1(c1curve(xd, h)) - 2 * f1(c1curve(xd, 0)) + f1(c1curve(xd, -h))) / h ** 2
        Hm[i, j] = Hm[j, i] = float((qa - qb) / 4)
specFD = np.sort(np.linalg.eigvalsh(Hm))
KT, K, sq, Wn = KT_matrix(S, Fr(3, 5), p, m)
specF = np.sort(np.concatenate([8 * float(m) * np.linalg.eigvalsh(KT), [4 * float(v) for v in sl.values()]]))
g20['n1_full_spectrum_err'] = float(np.max(np.abs(specFD - specF)))
ok20 &= g20['n1_full_spectrum_err'] < 1e-10
# Fisher-Rao metric factor: sum dp^2/p = 4 |dx|^2 for p = x o x (symbolic identity, checked at random points)
xr = rng.random(7) + 0.1
dx = rng.standard_normal(7)
g20['FR_metric_factor'] = float(np.sum((2 * xr * dx) ** 2 / xr ** 2) / np.sum(dx ** 2))
ok20 &= abs(g20['FR_metric_factor'] - 4) < 1e-12
g20['all_ok'] = ok20
OUT['G-20'] = g20
print('G-20 full n=1 spectrum err %.2e, FR factor %.12f, ALL %s' % (g20['n1_full_spectrum_err'], g20['FR_metric_factor'], ok20))


# --------------------------------------------------------------------------------------------------- G-21
def branch_quantities(S, s):
    z, p, m = kkt_exact(S, s)
    return p, m


g21 = {}
ok21 = True
mp.mp.dps = 50
eps = Fr(1, 10 ** 9)
for name in ('n1_opt_3/5', 'n2_S20_3/5', 'n3_pstar_3/5'):
    S, s, n, p, m, sl = points[name]
    pP, mP = branch_quantities(S, s + eps)
    pM, mM = branch_quantities(S, s - eps)
    sF = float(s)
    dp_dt_fd = np.array([float(s * (a - b) / (2 * eps)) for a, b in zip(pP, pM)])
    L = lambda mm: mp.log(mp.mpf(mm.numerator) / mm.denominator)  # noqa: E731
    Ls = (L(mP) - L(mM)) / (2 * mp.mpf(eps.numerator) / eps.denominator)
    Lss = (L(mP) - 2 * L(m) + L(mM)) / (mp.mpf(eps.numerator) / eps.denominator) ** 2
    d2logm_dt2_fd = float(mp.mpf(s.numerator) ** 2 / s.denominator ** 2 * Lss + mp.mpf(s.numerator) / s.denominator * Ls)
    # formula side (float64), K_T in the sqrt(p) representation
    KT, K, sq, Wn = KT_matrix(S, s, p, m)
    Q, _ = np.linalg.qr(np.column_stack([sq, np.eye(len(S))[:, :len(S) - 1]]))
    T = Q[:, 1:]
    pf = sq ** 2
    mf = float(m)
    Aadj = np.array([[nadj(a, b) for b in S] for a in S], dtype=float)
    qm = np.outer(pf, pf) * Wn / mf
    h = (Wn * Aadj) @ pf / mf
    E = float((qm * Aadj).sum())
    varqa = float((qm * Aadj ** 2).sum() - E ** 2)
    u = h - E
    w = sq * u                                         # sqrt(p) o u, lies in sqrt(p)^perp
    KTinv_w = T @ np.linalg.solve(KT, T.T @ w)
    dp_dt_formula = -sq * KTinv_w                      # = -p o K_T^{-1}(h - E) in the p-weighted representation
    quad = float(w @ KTinv_w)                          # <u, K_T^{-1} u>_p
    d2_formula = varqa - 2 * quad
    Phi = 2 * quad - (varqa - E)
    C1_neumann = 2 * float(w @ (2 * w - K @ w)) - (varqa - E)
    C1_def, parts = c1_exact(S, p, m, s)
    IK = np.eye(len(S)) - K
    gap = 2 * float(w @ (T @ np.linalg.solve(KT, T.T @ (IK @ (IK @ w)))))
    g21[name] = {'dp_dt_maxerr': float(np.max(np.abs(dp_dt_fd - dp_dt_formula))), 'dp_dt_scale': float(np.max(np.abs(dp_dt_fd))),
                 'd2logm_fd': d2logm_dt2_fd, 'd2logm_formula(E - Phi)': d2_formula, 'E_minus_Phi': E - Phi,
                 'C1_definition_exact': float(C1_def), 'C1_neumann_form': C1_neumann, 'Phi': Phi, 'Phi_minus_C1': Phi - float(C1_def),
                 'D_res_formula': gap, 'KT_min': float(np.linalg.eigvalsh(KT)[0])}
    ok21 &= (g21[name]['dp_dt_maxerr'] < 1e-7 * max(1, g21[name]['dp_dt_scale']) and abs(d2logm_dt2_fd - d2_formula) < 1e-6
             and abs(float(C1_def) - C1_neumann) < 1e-9 and abs(Phi - float(C1_def) - gap) < 1e-9 and gap >= 0)
    print('G-21', name, {k: (round(v, 10) if isinstance(v, float) else v) for k, v in g21[name].items()})
g21['all_ok'] = ok21
OUT['G-21'] = g21

# --------------------------------------------------------------------------------------------------- G-22
S1p, s, _, p1, m1, sl1 = points['n1_opt_3/5']
S2p, _, _, p2, m2, sl2 = points['n2_S20_3/5']
Sprod = [a + b for a in S1p for b in S2p]
pprod = [x * y for x in p1 for y in p2]
mprod = m1 * m2
slp = slacks_exact(Sprod, pprod, mprod, s, 3)
Wp_on_S = max(abs(sum(Wentry(x, y, s) * py for y, py in zip(Sprod, pprod)) - mprod) for x in Sprod)
form_ok = True
for st, v in slp.items():
    a, b = st[:1], st[1:]
    sa = sl1.get(a, Fr(0))
    sb = sl2.get(b, Fr(0))
    if a in S1p:
        pred = m1 * sb
    elif b in S2p:
        pred = m2 * sa
    else:
        pred = m1 * sb + m2 * sa + sa * sb
    form_ok &= v == pred
KT1 = np.linalg.eigvalsh(KT_matrix(S1p, s, p1, m1)[0])
KT2 = np.linalg.eigvalsh(KT_matrix(S2p, s, p2, m2)[0])
KTp = np.sort(np.linalg.eigvalsh(KT_matrix(Sprod, s, pprod, mprod)[0]))
pred_spec = np.sort(np.concatenate([KT1, KT2, np.outer(KT1, KT2).ravel()]))
g22 = {'KKT_residual_exact': float(Wp_on_S), 'slack_formula_exact': form_ok, 'min_slack_product': float(min(slp.values())),
       'spectrum_err': float(np.max(np.abs(KTp - pred_spec))), 'KT_min_product': float(KTp[0])}
g22['all_ok'] = Wp_on_S == 0 and form_ok and g22['spectrum_err'] < 1e-12 and g22['min_slack_product'] > 0
OUT['G-22'] = g22
print('G-22', g22)

with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'geometry_adv_kkt.json'), 'w') as fh:
    json.dump(OUT, fh, indent=1, default=float)
print('wrote geometry_adv_kkt.json')
