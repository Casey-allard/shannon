#!/usr/bin/env python3
"""GEOMETRY seat, item 3: the Fisher-Rao (Hellinger sphere) picture.

x = sqrt(p) maps the simplex onto the positive orthant of the unit sphere; f(x) = (x o x)^T W (x o x).
Theorem (seats/geometry.md): at a KKT point (support S, W_SS p_S = m 1) the round-sphere Riemannian Hessian is
    8 m K_T (on tangent vectors supported on S)  (+)  diag(4 slack_k, k not in S),
so for the Fisher-Rao metric g = sum dp^2/p (= 4 x round) it is 2 m K_T (+) diag(slack_k).  K_T is the operator whose
smallest eigenvalue is lam_min in ../../2026-12-18_golden-convergents/checks/golden_n3.py.
Checked here:
  1. full Hessian spectrum (343 x 343 at n = 3) = {8 m eig(K_T)} u {4 slack}; geodesic finite differences; grad = 0;
     at: n = 1 optimum (3/5), n = 2 S20 (3/5), n = 3 p* (3/5), n = 3 index-6 saddle above 1/phi (0.625).
  2. response dp/dlog s = -p o K_T^{-1}(h - E) and (log m)'' = E - Phi, Phi = 2<u,K_T^{-1}u>_p - (Var_q a - E),
     and Phi - C1 = 2<u, K_T^{-1}(I - K_T)^2 u>_p, by finite differences on fixed supports.
  3. Segre points: the product p1 x p2 (n = 1 x n = 2 at 3/5) is KKT, its K_T spectrum is spec(K1) u spec(K2) u
     {products}; Schmidt spectra of sqrt(p*) across the three cuts (non-product = 'entangled' amplitude).
  4. Multiplicativity m(W x W') = m(W) m(W') for random PSD W, W' (convex QP, CLARABEL); strict failure for the
     indefinite C7 case (m_2(3/5) < m_1(3/5)^2).
  5. Fisher-Rao Hessian at the uniform point = (2/7)(I + sA) on sum-zero vectors: two negative directions for s > u1.
"""
import itertools
import json
import math
from pathlib import Path

import cvxpy as cp
import numpy as np

OUT = Path(__file__).with_suffix('.json')
res = {}
PHI_INV = (5 ** 0.5 - 1) / 2


def states(n):
    return list(itertools.product(range(7), repeat=n))


def A7():
    A = np.zeros((7, 7))
    for i in range(7):
        A[i, (i + 1) % 7] = A[i, (i - 1) % 7] = 1
    return A


def Wnum(s, n):
    W1 = np.eye(7) + s * A7()
    W = W1
    for _ in range(n - 1):
        W = np.kron(W, W1)
    return W


def adjcount(n):
    A, On = A7(), np.ones((7, 7))
    tot = np.zeros((7 ** n, 7 ** n))
    for k in range(n):
        M = np.ones((1, 1))
        for j in range(n):
            M = np.kron(M, A if j == k else On)
        tot += M
    return tot


def solve_on(W, S):
    S = list(S)
    z = np.linalg.solve(W[np.ix_(S, S)], np.ones(len(S)))
    p = np.zeros(len(W))
    p[S] = z / z.sum()
    return p, 1 / z.sum()


# lam_min exactly as in ../../2026-12-18_golden-convergents/checks/golden_n3.py (copied verbatim, the convention under test)
def lam_min(p, Wm):
    S = np.flatnonzero(p > 0)
    sq = np.sqrt(p[S])
    M = sq[:, None] * Wm[np.ix_(S, S)] * sq[None, :] / (p @ Wm @ p)
    Q, _ = np.linalg.qr(np.column_stack([sq, np.eye(len(S))[:, :len(S) - 1]]))
    return float(np.linalg.eigvalsh(Q[:, 1:].T @ M @ Q[:, 1:])[0])


def KT_all(p, Wm):
    S = np.flatnonzero(p > 0)
    sq = np.sqrt(p[S])
    M = sq[:, None] * Wm[np.ix_(S, S)] * sq[None, :] / (p @ Wm @ p)
    Q, _ = np.linalg.qr(np.column_stack([sq, np.eye(len(S))[:, :len(S) - 1]]))
    return np.linalg.eigvalsh(Q[:, 1:].T @ M @ Q[:, 1:])


def sphere_hessian(x, W):
    """Riemannian Hessian (round unit sphere) of f(x) = (x o x)^T W (x o x), as an N x N matrix on x^perp."""
    p = x * x
    Wp = W @ p
    egrad = 4 * x * Wp
    ehess = 4 * np.diag(Wp) + 8 * (x[:, None] * W * x[None, :])
    P = np.eye(len(x)) - np.outer(x, x)
    H = P @ (ehess - (x @ egrad) * np.eye(len(x))) @ P
    rgrad = P @ egrad
    return (H + H.T) / 2, rgrad


def f_sphere(x, W):
    p = x * x
    return p @ W @ p


SAMPLE = {}
X3 = states(3)
S20 = [0, 4, 5, 7, 9, 16, 17, 18, 20, 22, 23, 24, 27, 31, 33, 35, 36, 40, 44, 45]
S87 = [9, 11, 22, 33, 34, 38, 45, 47, 49, 54, 55, 60, 61, 62, 69, 71, 73, 74, 78, 82, 83, 84, 85, 96, 100, 113, 120, 122, 127,
       129, 136, 151, 152, 153, 160, 164, 165, 171, 173, 174, 175, 176, 178, 187, 189, 194, 195, 204, 209, 211, 227, 238, 240,
       253, 254, 255, 257, 262, 264, 266, 267, 271, 272, 273, 274, 278, 279, 289, 290, 291, 293, 301, 302, 303, 306, 313, 318,
       320, 321, 325, 327, 328, 330, 337, 338, 339, 342]
# 63-state support: p*'s KKT branch on S87 loses six 2x2 squares at 1/phi (see geometry_spacelike.py, part G)
Wg = Wnum(PHI_INV - 1e-7, 3)
p_ = solve_on(Wg, S87)[0]
S63 = [i for i in S87 if p_[i] > 1e-5]
cases = [('n1_opt_3/5', 1, 0.6, [0, 1, 2, 3, 5]), ('n2_S20_3/5', 2, 0.6, S20), ('n3_pstar_3/5', 3, 0.6, S87),
         ('n3_saddle63_0.625', 3, 0.625, S63)]
rng = np.random.default_rng(7)
res['hessian'] = {}
for name, n, sv, S in cases:
    W = Wnum(sv, n)
    p, m = solve_on(W, S)
    x = np.sqrt(p)
    H, g = sphere_hessian(x, W)
    ev = np.linalg.eigvalsh(H)
    # drop the one structural zero (the normal direction x)
    k0 = int(np.argmin(np.abs(ev - 0) + 1e9 * 0))
    evH = np.sort(np.delete(ev, np.argmin(np.abs(ev))))
    kt = KT_all(p, W)
    sl = W @ p - m
    out_idx = [k for k in range(len(W)) if k not in set(S)]
    pred = np.sort(np.concatenate([8 * m * kt, 4 * sl[out_idx]]))
    err = np.abs(evH - pred).max()
    # geodesic finite differences
    fd = []
    for _ in range(5):
        xi = rng.standard_normal(len(x))
        xi -= (xi @ x) * x
        xi /= np.linalg.norm(xi)
        h = 1e-4
        d2 = (f_sphere(np.cos(h) * x + np.sin(h) * xi, W) - 2 * f_sphere(x, W) + f_sphere(np.cos(-h) * x + np.sin(-h) * xi, W)) / h ** 2
        fd.append(abs(d2 - xi @ H @ xi) / max(1e-12, abs(xi @ H @ xi)))
    lm = lam_min(p, W)
    res['hessian'][name] = {'m': m, 'grad_norm': float(np.linalg.norm(g)), 'max_abs_err_spectrum_vs_8mKT_4slack': float(err),
                            'geodesic_fd_rel_err_max': float(max(fd)), 'lam_min_convention': lm,
                            'FR_Hessian_min_on_S_block_over_2m': float(kt.min()), 'FR_index': int((pred < -1e-12).sum()),
                            'min_slack': float(min(sl[out_idx])) if out_idx else None}
    print('%-18s m=%.10f |grad|=%.1e  spectrum(Hess_round) vs {8m K_T} u {4 slack}: max err %.1e; geodesic FD rel err %.1e;'
          ' lam_min(golden_n3 convention)=%.6e = lambda_min(Hess_FR on S)/(2m)=%.6e; FR index %d' %
          (name, m, np.linalg.norm(g), err, max(fd), lm, kt.min(), res['hessian'][name]['FR_index']))
    assert err < 1e-9 and np.linalg.norm(g) < 1e-10 and abs(lm - kt.min()) < 1e-12
    SAMPLE[name] = (n, sv, S, p, m)


# ---------------------------------------------------------------- 2. response, (log m)'', Phi, C1, D_res
def stats(p, W, n):
    Acnt = adjcount(n)
    S = np.flatnonzero(p > 0)
    ps, Ws, As = p[S], W[np.ix_(S, S)], Acnt[np.ix_(S, S)]
    m = ps @ Ws @ ps
    Q = np.outer(ps, ps) * Ws / m
    h = (Ws * As) @ ps / m
    E = (Q * As).sum()
    u = h - E
    VarA = (Q * As ** 2).sum() - E ** 2
    Vh = (ps * u ** 2).sum()
    Vr = (Q * (As - h[:, None] - h[None, :] + E) ** 2).sum()
    C1 = 2 * Vh + E - Vr
    # K on functions on S with <.,.>_p : (K v)(x) = sum_y W_xy p_y v_y / m ; restrict to T = {E_p v = 0}
    K = Ws * ps[None, :] / m
    # solve K_T w = u on T: use the symmetric form with sqrt(p)
    sq = np.sqrt(ps)
    Msym = sq[:, None] * Ws * sq[None, :] / m
    Qb, _ = np.linalg.qr(np.column_stack([sq, np.eye(len(S))[:, :len(S) - 1]]))
    B = Qb[:, 1:]
    KT = B.T @ Msym @ B
    ut = B.T @ (sq * u)                       # coordinates of u in the orthonormal basis of T (sqrt(p)-weighted)
    Kinv_u = B @ np.linalg.solve(KT, ut) / sq  # K_T^{-1} u as a function on S
    Phi = 2 * (ps * u * Kinv_u).sum() - (VarA - E)
    ImK = np.eye(len(S)) - K
    w = ImK @ (ImK @ u)
    w_t = B.T @ (sq * w)
    Dres = 2 * (ps * (B @ np.linalg.solve(KT, w_t) / sq) * w).sum() if False else None
    # D_res = 2 <u, K^{-1}(I-K)^2 u>_p computed in the symmetric frame
    Lt = B.T @ (np.eye(len(S)) - Msym) @ B
    Dres = 2 * ut @ np.linalg.solve(KT, Lt @ Lt @ ut)
    return {'m': m, 'E': E, 'C1': C1, 'Phi': Phi, 'D_res': Dres, 'u': u, 'Kinv_u': Kinv_u, 'S': S}


res['response'] = {}
for name in ('n1_opt_3/5', 'n2_S20_3/5', 'n3_pstar_3/5'):
    n, sv, S, p, m = SAMPLE[name]
    st = stats(p, Wnum(sv, n), n)
    hh = 1e-4
    pP, mP = solve_on(Wnum(sv * math.exp(hh), n), S)
    pM, mM = solve_on(Wnum(sv * math.exp(-hh), n), S)
    dp_fd = (pP - pM) / (2 * hh)
    dp_th = np.zeros_like(p)
    dp_th[st['S']] = -p[st['S']] * st['Kinv_u']
    g2_fd = (math.log(mP) - 2 * math.log(m) + math.log(mM)) / hh ** 2
    out = {'response_max_err': float(np.abs(dp_fd - dp_th).max()), 'response_scale': float(np.abs(dp_th).max()),
           'logm_second_derivative_fd': g2_fd, 'E_minus_Phi': st['E'] - st['Phi'], 'C1': st['C1'], 'Phi': st['Phi'],
           'Phi_minus_C1': st['Phi'] - st['C1'], 'D_res': st['D_res']}
    res['response'][name] = out
    print('%-14s dp/dlog s: FD vs -p o K_T^-1(h-E): err %.1e (scale %.2e); (log m)\'\' FD %.6f vs E - Phi %.6f; C1 %.6f, Phi %.6f, '
          'Phi - C1 %.6f = D_res %.6f' % (name, out['response_max_err'], out['response_scale'], g2_fd, out['E_minus_Phi'],
                                          st['C1'], st['Phi'], out['Phi_minus_C1'], st['D_res']))
    assert out['response_max_err'] < 1e-6 * max(1, out['response_scale']) and abs(g2_fd - out['E_minus_Phi']) < 1e-4
    assert abs(out['Phi_minus_C1'] - st['D_res']) < 1e-9

# ---------------------------------------------------------------- 3. Segre points and Schmidt spectra
n1p, _, _, p1, m1 = SAMPLE['n1_opt_3/5']
n2p, _, _, p2, m2 = SAMPLE['n2_S20_3/5']
W3 = Wnum(0.6, 3)
pp = np.kron(p1, p2)                     # coordinate 1 from p1, coordinates 2,3 from p2
mp_ = pp @ W3 @ pp
x = np.sqrt(pp)
H, g = sphere_hessian(x, W3)
k1, k2 = KT_all(p1, Wnum(0.6, 1)), KT_all(p2, Wnum(0.6, 2))
kp = KT_all(pp, W3)
pred = np.sort(np.concatenate([k1, k2, np.multiply.outer(k1, k2).ravel()]))
res['segre'] = {'product_m': mp_, 'm1*m2': m1 * m2, 'grad_norm': float(np.linalg.norm(g)),
                'KT_spectrum_err_vs_union_and_products': float(np.abs(np.sort(kp) - pred).max()),
                'product_min_slack': float(min((W3 @ pp - mp_)[pp == 0]))}
print('Segre point p1 x p2 at 3/5: m = %.12f = m1 m2 = %.12f; Riemannian grad %.1e; K_T spectrum = spec(K1) u spec(K2) u products: '
      'err %.1e; min outside slack %.3e' % (mp_, m1 * m2, np.linalg.norm(g), res['segre']['KT_spectrum_err_vs_union_and_products'],
                                            res['segre']['product_min_slack']))
assert res['segre']['KT_spectrum_err_vs_union_and_products'] < 1e-10


def schmidt(p, cut):
    T = np.sqrt(p).reshape(7, 7, 7)
    T = np.moveaxis(T, cut, 0).reshape(7, 49)
    sv_ = np.linalg.svd(T, compute_uv=False)
    lam = sv_ ** 2
    lam = lam[lam > 1e-14]
    return lam, float(-(lam * np.log(lam)).sum())


def mutual_info(p, cut):
    P = np.moveaxis(p.reshape(7, 7, 7), cut, 0).reshape(7, 49)
    a, b = P.sum(1), P.sum(0)
    mask = P > 0
    return float((P[mask] * np.log(P[mask] / np.outer(a, b)[mask])).sum())


n3, _, _, pstar, mstar = SAMPLE['n3_pstar_3/5']
res['schmidt'] = {}
for nm, pv in (('pstar', pstar), ('p1xp2', pp)):
    rows = {}
    for cut in range(3):
        lam, ent = schmidt(pv, cut)
        rows['cut %d|rest' % (cut + 1)] = {'schmidt_rank': len(lam), 'entropy': ent, 'top': float(lam[0]), 'mutual_info': mutual_info(pv, cut)}
    res['schmidt'][nm] = rows
    print('%-6s Schmidt (rank, entropy, top weight, classical I) per cut:' % nm,
          {k: (v['schmidt_rank'], round(v['entropy'], 4), round(v['top'], 4), round(v['mutual_info'], 4)) for k, v in rows.items()})
print('   p* beats the product: m* = %.10f < m1 m2 = %.10f (by %.2f%%)' % (mstar, m1 * m2, 100 * (m1 * m2 - mstar) / (m1 * m2)))

# ---------------------------------------------------------------- 4. multiplicativity for PSD forms
def simplex_min_psd(M):
    w, V = np.linalg.eigh((M + M.T) / 2)
    L = (V * np.sqrt(np.clip(w, 0, None))).T
    pv = cp.Variable(len(M))
    prob = cp.Problem(cp.Minimize(cp.sum_squares(L @ pv)), [pv >= 0, cp.sum(pv) == 1])
    prob.solve(solver='CLARABEL')
    return prob.value


mult = []
trial = 0
while trial < 6:
    d1, d2, n1_, n2_ = 4, 3, 6, 5
    U1 = rng.standard_normal((n1_, d1)) + np.array([1.0, 0, 0, 0])
    U2 = rng.standard_normal((n2_, d2)) + np.array([1.0, 0, 0])
    U1 /= np.linalg.norm(U1, axis=1, keepdims=True)
    U2 /= np.linalg.norm(U2, axis=1, keepdims=True)
    Wa, Wb = U1 @ U1.T, U2 @ U2.T          # PSD, entries of both signs allowed
    ma, mb = simplex_min_psd(Wa), simplex_min_psd(Wb)
    if min(ma, mb) < 1e-2:                 # origin (nearly) in a hull: the identity is 0 = 0, skip for a clean relative test
        continue
    mab = simplex_min_psd(np.kron(Wa, Wb))
    mult.append({'m(W)': ma, "m(W')": mb, "m(WxW')": mab, 'rel_err': abs(mab - ma * mb) / (ma * mb),
                 'min_entry_W': float(Wa.min()), "min_entry_W'": float(Wb.min())})
    print('PSD trial %d: m(W) m(W\') = %.10f, m(W x W\') = %.10f, rel diff %.1e (min entries %.2f, %.2f)' %
          (trial, ma * mb, mab, abs(mab - ma * mb) / (ma * mb), Wa.min(), Wb.min()))
    assert abs(mab - ma * mb) / (ma * mb) < 1e-6
    trial += 1
res['psd_multiplicativity'] = mult
res['indefinite_strict'] = {'m1(3/5)^2': (31 / 101) ** 2, 'm2_S20(3/5)': m2, 'strict': m2 < (31 / 101) ** 2}
print('indefinite C7 at 3/5: m_2 <= %.10f < m_1^2 = %.10f (strict submultiplicativity, non-product S20)' % (m2, (31 / 101) ** 2))

# ---------------------------------------------------------------- 5. FR Hessian at the uniform point
fr_u = {}
for sv in (0.5, 1 / (2 * math.cos(math.pi / 7)), 0.6, 1.0):
    W = Wnum(sv, 1)
    pu = np.ones(7) / 7
    H, g = sphere_hessian(np.sqrt(pu), W)
    ev = np.sort(np.delete(np.linalg.eigvalsh(H), np.argmin(np.abs(np.linalg.eigvalsh(H)))))
    pred = np.sort(4 * (2 / 7) * (1 + 2 * sv * np.cos(2 * np.pi * np.arange(1, 7) / 7)))   # round = 4 x FR
    fr_u['%.6f' % sv] = {'FR_hessian_eigs': (ev / 4).tolist(), 'negatives': int((ev < -1e-12).sum()), 'err': float(np.abs(ev - pred).max())}
    print('uniform point, s=%.6f: Fisher-Rao Hessian eigenvalues %s (negative: %d)' % (sv, np.round(ev / 4, 5), fr_u['%.6f' % sv]['negatives']))
    assert np.abs(ev - pred).max() < 1e-12
res['FR_uniform'] = fr_u
OUT.write_text(json.dumps(res, indent=1, default=lambda o: o.item() if isinstance(o, (np.integer, np.floating, np.bool_)) else str(o)) + '\n')
print('wrote', OUT.name)
