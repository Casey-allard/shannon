#!/usr/bin/env python3
"""Identity claims, own code.

(1) spectral-6: exact delta-expansion of m_{p_delta}(s + delta) with p_delta = p (1 - delta u / s) at the witness
    (polynomial in delta with rational coefficients): compare the delta^2 coefficient with the seat's formula
    m (D/2 - 2Vh + <u,Ku>)/s^2 and with m ((D + E^2)/2 - 2Vh + <u,Ku>)/s^2, and check C1 = -s^2 f''(0) exactly.
(2) marginals-4 (i), (ii): exact at the witness for all three splits.  (iii): C1 = C1_k + C1_rest + 2 kappa_k, exact.
    (iv): mixed-difference identity by Gauss-Legendre quadrature (float) at the witness and p*.
(3) theory-2: Z(z) = p^T (I + zA)^{tensor 3} p at p*: roots (real or not), and the Poisson-binomial identity at a
    product of n = 1 points; D at the n = 2 S20 point.
(4) theory-6: the algebraic identity p^T[W - lam (s^2 W'' - 2 e0 s W')]p = m (1 - lam (L - 2 e0 E)) at random p.
(5) theory-7: own SLSQP maximisation of D_o(p) = Var_q(a) - E_q(a) over the simplex subject to p^T W p <= T.
"""
import itertools
import json
import sys
import time
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

from vlib import S20, Point, Space, n1_global

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import v_points_s35_supports as SUPS  # noqa: E402

out = {}
s = Fr(3, 5)
sp3 = Space(3, s)
W = Point(sp3, SUPS.S62, 'witness')
st = W.stats()
p, m, u = W.p, W.m, st['u']

# ---------------------------------------------------------------- (1) spectral-6 exact expansion
c = [Fr(0)] * 3
for x in W.S:
    for y, a, _ in sp3.nbr[x]:
        if y not in W.pos:
            continue
        # p_d(x) p_d(y) (s + d)^a, keep terms up to d^2
        px0, px1 = p[x], -p[x] * u[x] / s
        py0, py1 = p[y], -p[y] * u[y] / s
        pp = [px0 * py0, px0 * py1 + px1 * py0, px1 * py1]
        wpoly = [Fr(0)] * 3                      # (s + d)^a up to d^2
        for k in range(3):
            if k <= a:
                from math import comb
                wpoly[k] = comb(a, k) * s ** (a - k)
        for i in range(3):
            for j in range(3 - i):
                c[i + j] += pp[i] * wpoly[j]
assert c[0] == m
assert c[1] == m * st['E'] / s
seat = m * (st['D'] / 2 - 2 * st['Vh'] + st['uKu']) / s ** 2
corr = m * ((st['D'] + st['E'] ** 2) / 2 - 2 * st['Vh'] + st['uKu']) / s ** 2
fpp = 2 * c[2] / c[0] - (c[1] / c[0]) ** 2
out['spectral6'] = {'delta2_coeff': float(c[2]), 'seat_formula': float(seat), 'corrected_formula': float(corr),
                    'seat_formula_exact_match': c[2] == seat, 'corrected_exact_match': c[2] == corr,
                    'C1_eq_minus_s2_fpp': -s ** 2 * fpp == st['C1'],
                    'with_seat_coefficient_minus_s2_fpp': float(-s ** 2 * (2 * seat / c[0] - (c[1] / c[0]) ** 2))}
print('(1) spectral-6 at the witness: delta^2 coefficient %.12g; seat formula %.12g (exact match %s); with E^2/2 added '
      '%.12g (exact match %s); -s^2 f\'\'(0) == C1 exactly: %s; using the seat coefficient would give %.6f instead of C1 = %.6f'
      % (float(c[2]), float(seat), c[2] == seat, float(corr), c[2] == corr, -s ** 2 * fpp == st['C1'],
         out['spectral6']['with_seat_coefficient_minus_s2_fpp'], float(st['C1'])))

# ---------------------------------------------------------------- (2) marginals-4
rest = {0: (1, 2), 1: (0, 2), 2: (0, 1)}
res2 = []
for k in range(3):
    pk = W.marginal((k,))
    pr = W.marginal(rest[k])
    mk = W.marginal_energy((k,))
    mr = W.marginal_energy(rest[k])
    gain = mk * mr - m
    # (i) -Cov(W1(X_k,Y_k), W2(X_r,Y_r)) under X, Y iid p
    EW1 = EW2 = EW12 = Fr(0)
    for x in W.S:
        for y in W.S:
            xs, ys = sp3.states[x], sp3.states[y]
            w1 = sp3.w(x, y)[0] if False else None
            def wc(a_, b_):
                d = (a_ - b_) % 7
                return Fr(1) if d == 0 else (s if d in (1, 6) else Fr(0))
            a1 = wc(xs[k], ys[k])
            a2 = Fr(1)
            for j in rest[k]:
                a2 *= wc(xs[j], ys[j])
            pq = p[x] * p[y]
            EW1 += pq * a1
            EW2 += pq * a2
            EW12 += pq * a1 * a2
    ok_i = gain == -(EW12 - EW1 * EW2)
    # (ii) gain = 2 sum_x pi_x ((Wp)_x - m) + delta^T W delta, pi = p_k x p_rest
    pi = {}
    for a_, va in pk.items():
        for b_, vb in pr.items():
            st_ = [0, 0, 0]
            st_[k] = a_[0]
            for j, bj in zip(rest[k], b_):
                st_[j] = bj
            pi[sp3.index(tuple(st_))] = va * vb
    Wp = {}
    keys = set(pi) | set(p)
    for x in keys:
        Wp[x] = sum(p[y] * sp3.spow[a] for y, a, _ in sp3.nbr[x] if y in W.pos)
    term1 = 2 * sum(v * (Wp[x] - m) for x, v in pi.items())
    dlt = {x: p.get(x, Fr(0)) - pi.get(x, Fr(0)) for x in keys}
    dWd = Fr(0)
    for x, dx in dlt.items():
        if dx == 0:
            continue
        for y, a, _ in sp3.nbr[x]:
            dy = dlt.get(y)
            if dy:
                dWd += dx * dy * sp3.spow[a]
    ok_ii = gain == term1 + dWd
    # (iii) C1 = C1_k + C1_rest + 2 kappa_k with h_k, r_k from the coordinate split (exact)
    hk = {x: st['h'][x] * 0 for x in W.S}
    hr = {x: Fr(0) for x in W.S}
    for x in W.S:
        for y, a, pat in sp3.nbr[x]:
            if y in W.pos and a:
                kxy = p[y] * sp3.spow[a] / m
                hk[x] += kxy * pat[k]
                hr[x] += kxy * sum(pat[j] for j in rest[k])
    Ek = sum(p[x] * hk[x] for x in W.S)
    Er = sum(p[x] * hr[x] for x in W.S)
    Vk = sum(p[x] * (hk[x] - Ek) ** 2 for x in W.S)
    Vr = sum(p[x] * (hr[x] - Er) ** 2 for x in W.S)
    Covh = sum(p[x] * (hk[x] - Ek) * (hr[x] - Er) for x in W.S)
    Vrk = Vrr = Crr = Cak = Fr(0)
    uKu_kr = Fr(0)
    for x in W.S:
        for y, a, pat in sp3.nbr[x]:
            if y not in W.pos:
                continue
            q = p[x] * p[y] * sp3.spow[a] / m
            ak = pat[k]
            ar = sum(pat[j] for j in rest[k])
            rk = ak - hk[x] - hk[y] + Ek
            rr = ar - hr[x] - hr[y] + Er
            Vrk += q * rk * rk
            Vrr += q * rr * rr
            Crr += q * rk * rr
            Cak += q * (ak - Ek) * (ar - Er)
            uKu_kr += q * (hk[x] - Ek) * (hr[y] - Er)
    C1k = 2 * Vk + Ek - Vrk
    C1r = 2 * Vr + Er - Vrr
    kap = 4 * Covh - 2 * uKu_kr - Cak
    ok_iii = st['C1'] == C1k + C1r + 2 * kap
    res2.append({'split': k, 'i': ok_i, 'ii': ok_ii, 'iii': ok_iii, 'gain': float(gain)})
print('(2) marginals-4 at the witness, exact: %s' % res2)
out['marginals4_exact'] = res2

# (iv) mixed difference, float quadrature


def mixed_check(P, k):
    S = P.S
    pf = np.array([float(P.p[x]) for x in S])
    sts = [sp3.states[x] for x in S]
    nS = len(S)
    A_k = np.zeros((nS, nS))
    A_r = np.zeros((nS, nS))
    C_k = np.zeros((nS, nS))         # coordinate k compatible
    C_r = np.zeros((nS, nS))
    for i in range(nS):
        for j in range(nS):
            okk = True
            ar = 0
            ak = 0
            ok_r = True
            for c_ in range(3):
                d = (sts[i][c_] - sts[j][c_]) % 7
                rel = 0 if d == 0 else (1 if d in (1, 6) else None)
                if c_ == k:
                    if rel is None:
                        okk = False
                    else:
                        ak = rel
                else:
                    if rel is None:
                        ok_r = False
                    else:
                        ar += rel
            C_k[i, j] = okk
            C_r[i, j] = ok_r
            A_k[i, j] = ak
            A_r[i, j] = ar
    CC = C_k * C_r
    PP = np.outer(pf, pf) * CC

    def F(s1, s2):
        return np.log(np.sum(PP * s1 ** A_k * s2 ** A_r))

    def cov(s1, s2):
        wq = PP * s1 ** A_k * s2 ** A_r
        wq /= wq.sum()
        return np.sum(wq * A_k * A_r) - np.sum(wq * A_k) * np.sum(wq * A_r)
    # Sep from marginals (float)
    pk = {}
    pr = {}
    for x, v in zip(S, pf):
        sx = sp3.states[x]
        pk[sx[k]] = pk.get(sx[k], 0) + v
        key = tuple(sx[j] for j in rest[k])
        pr[key] = pr.get(key, 0) + v

    def wc(a_, b_, sg):
        d = (a_ - b_) % 7
        return 1.0 if d == 0 else (sg if d in (1, 6) else 0.0)

    def sep(s1, s2):
        e1 = sum(pk[a_] * pk[b_] * wc(a_, b_, s1) for a_ in pk for b_ in pk)
        e2 = sum(pr[a_] * pr[b_] * wc(a_[0], b_[0], s2) * wc(a_[1], b_[1], s2) for a_ in pr for b_ in pr)
        return np.log(e1) + np.log(e2)

    def G(s1, s2):
        return sep(s1, s2) - F(s1, s2)
    sf = float(s)
    xg, wg = np.polynomial.legendre.leggauss(60)
    nodes = (xg + 1) * sf / 2
    wts = wg * sf / 2
    I = 0.0
    for a_, wa in zip(nodes, wts):
        for b_, wb in zip(nodes, wts):
            I += wa * wb * cov(a_, b_) / (a_ * b_)
    lhs = G(sf, sf)
    rhs = G(0.0, sf) + G(sf, 0.0) - G(0.0, 0.0) - I
    return lhs, rhs, I


res4 = []
PS = Point(sp3, SUPS.S87, 'p*')
for nm, P in (('witness', W), ('p*', PS)):
    for k in range(3):
        lhs, rhs, I = mixed_check(P, k)
        res4.append({'point': nm, 'split': k, 'lhs': lhs, 'rhs': rhs, 'residual': lhs - rhs, 'I': I})
        print('(2iv) %s split %d: log-gain %.15f  boundary-and-integral %.15f  residual %.2e  I=%.4f' % (
            nm, k, lhs, rhs, lhs - rhs, I), flush=True)
out['marginals4_iv'] = res4

# ---------------------------------------------------------------- (3) theory-2
st_ps = PS.stats()
cz = [Fr(0)] * 4
for x in PS.S:
    for y, a, _ in sp3.nbr[x]:
        if y in PS.pos:
            cz[a] += PS.p[x] * PS.p[y]
rts = np.roots([float(v) for v in cz[::-1]])
print('(3) p*: Z(z) coefficients %s, roots %s; D_o(p*) = %.10f' % ([float(v) for v in cz], rts, float(st_ps['D'])))
out['theory2_pstar_roots'] = [str(r) for r in rts]
P1 = n1_global(s)
prod_sup = [49 * a + 7 * b + c_ for a in P1.S for b in P1.S for c_ in P1.S]
PP3 = Point(sp3, prod_sup, 'p1^3')
st_p3 = PP3.stats()
E1 = Point(Space(1, s), P1.S).stats()['E']
print('    p1^{x3}: D = %s, -3 E1^2 = %s, equal: %s' % (st_p3['D'], -3 * E1 ** 2, st_p3['D'] == -3 * E1 ** 2))
out['theory2_product_identity'] = st_p3['D'] == -3 * E1 ** 2
P2 = Point(Space(2, s), S20)
print('    n = 2 S20 point at 3/5: D_o = %.6f (sign %s)' % (float(P2.stats()['D']), '+' if P2.stats()['D'] > 0 else '-'))
out['theory2_S20_D'] = float(P2.stats()['D'])

# ---------------------------------------------------------------- (4) theory-6 identity at random p
rng = np.random.default_rng(7)
sf = 0.6
W1 = np.eye(7)
A1 = np.zeros((7, 7))
for i in range(7):
    A1[i, (i + 1) % 7] = A1[i, (i - 1) % 7] = 1
Acnt = np.zeros((343, 343))
Wf = np.zeros((343, 343))
for x in range(343):
    for y, a, _ in sp3.nbr[x]:
        Wf[x, y] = sf ** a
        Acnt[x, y] = a
Wd = Wf * Acnt / sf                    # W'
Wdd = Wf * Acnt * (Acnt - 1) / sf ** 2  # W''
maxerr = 0
for _ in range(20):
    pv = rng.dirichlet(np.ones(343) * 0.3)
    mm = pv @ Wf @ pv
    E_ = pv @ (Wf * Acnt) @ pv / mm
    L_ = pv @ (Wf * Acnt * (Acnt - 1)) @ pv / mm
    lam, e0 = rng.uniform(0.01, 0.1), rng.uniform(0.3, 0.8)
    lhs = pv @ (Wf - lam * (sf ** 2 * Wdd - 2 * e0 * sf * Wd)) @ pv
    rhs = mm * (1 - lam * (L_ - 2 * e0 * E_))
    maxerr = max(maxerr, abs(lhs - rhs))
print('(4) theory-6 identity max error over 20 random p: %.2e' % maxerr)
out['theory6_identity_maxerr'] = maxerr

# ---------------------------------------------------------------- (5) theory-7: own SLSQP
Tf = 4436224 / 154985611
WA = Wf * Acnt
WA2 = Wf * Acnt ** 2


def Do_and_grad(pv):
    mm = pv @ Wf @ pv
    a1 = pv @ WA @ pv
    a2 = pv @ WA2 @ pv
    E_ = a1 / mm
    E2 = a2 / mm
    gm, g1, g2 = 2 * Wf @ pv, 2 * WA @ pv, 2 * WA2 @ pv
    gE = (g1 - E_ * gm) / mm
    gE2 = (g2 - E2 * gm) / mm
    return E2 - E_ ** 2 - E_, gE2 - 2 * E_ * gE - gE


def run(p0, iters=500):
    cons = [{'type': 'eq', 'fun': lambda v: v.sum() - 1, 'jac': lambda v: np.ones_like(v)},
            {'type': 'ineq', 'fun': lambda v: Tf - v @ Wf @ v, 'jac': lambda v: -2 * Wf @ v}]
    r = minimize(lambda v: -Do_and_grad(v)[0], p0, jac=lambda v: -Do_and_grad(v)[1], bounds=[(0, 1)] * 343,
                 constraints=cons, method='SLSQP', options={'maxiter': iters, 'ftol': 1e-12})
    v = np.clip(r.x, 0, None)
    v /= v.sum()
    return v


best = None
starts = {}
for nm, sup in (('p*', SUPS.S87), ('S57', SUPS.S57), ('S63', SUPS.S63), ('S59', SUPS.S59)):
    P = Point(sp3, sup)
    v = np.zeros(343)
    for x in P.S:
        v[x] = float(P.p[x])
    starts[nm] = v
for t in range(4):
    starts['rand%d' % t] = rng.dirichlet(np.ones(343) * 0.5)
t0 = time.time()
rows5 = []
for nm, v0 in starts.items():
    v = run(v0)
    mm = v @ Wf @ v
    # enforce m <= T exactly in float by mixing with p* if needed
    if mm > Tf:
        ps = starts['p*']
        lo_, hi_ = 0.0, 1.0
        for _ in range(60):
            t_ = (lo_ + hi_) / 2
            vv = (1 - t_) * v + t_ * ps
            if vv @ Wf @ vv <= Tf * (1 - 1e-12):
                hi_ = t_
            else:
                lo_ = t_
        v = (1 - hi_) * v + hi_ * ps
        mm = v @ Wf @ v
    Do = Do_and_grad(v)[0]
    rows5.append({'start': nm, 'D_o': float(Do), 'm_over_T': float(mm / Tf)})
    print('(5) SLSQP from %-6s: D_o = %.4f at m/T = %.12f' % (nm, Do, mm / Tf), flush=True)
    if best is None or Do > best[0]:
        best = (Do, nm, v)
out['theory7_slsqp'] = rows5
out['theory7_best'] = {'D_o': float(best[0]), 'start': best[1], 'seconds': time.time() - t0}
np.save(HERE / 'v_theory7_best_p.npy', best[2])
(HERE / 'v_identities.json').write_text(json.dumps(out, indent=1, default=str) + '\n')
sys.exit(0)
