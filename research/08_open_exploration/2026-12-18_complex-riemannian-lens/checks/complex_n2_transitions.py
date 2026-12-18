#!/usr/bin/env python3
"""COMPLEX seat, item 2 at n = 2: every support change of the lowest known n = 2 branch on [u1, 1), classified exactly.

Numerical part (locates the events): active-set KKT continuation in steps of 2e-4 from S21 at s = 0.5575, with a
second-order check (lambda_min of W_SS on the tangent space of the support). When that check fails the old point is
pushed along its negative-curvature directions and descended (projected gradient) to the new local minimum. Every
10 steps the continued value is compared with a 300-start multistart minimum; a lower point found there is aligned
with the current support by the symmetry group of C7^2 (order 392) and the crossing is located by tracking both
branches.
Exact part (classifies them): for consecutive supports the integer polynomials det, N, weights and slacks
(complex_exactlib); the branch functions are reduced (gcd(det, N) cancelled) before evaluation. For each event: the
exact point (a root of a weight / slack numerator, of det_old, or of numer(m_old - m_new)), its minimal polynomial and
Galois group (sympy galois_group for degree <= 6, plus an abelian test by unequal factor degrees mod p), the
multiplicity of the event factor in numer(m_old - m_new) (2 = tangential C^1 junction, 1 = transversal crossing =
kink), and the one-sided slopes.
Run: PYTHONDONTWRITEBYTECODE=1 python -B -W error complex_n2_transitions.py > complex_n2_transitions.out.txt
"""
import itertools
import json
import sys
from pathlib import Path

import mpmath as mp
import numpy as np
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
import complex_exactlib as L  # noqa: E402

s = sp.symbols('s')
rng = np.random.default_rng(20261218)
A7 = np.zeros((7, 7))
for i in range(7):
    A7[i, (i + 1) % 7] = A7[i, (i - 1) % 7] = 1
S21 = [0, 4, 5, 7, 9, 16, 17, 18, 20, 22, 23, 24, 27, 31, 33, 35, 36, 40, 44, 45, 48]
OUT = {'events': []}
G = []
for e1, e2, c1, c2, sw in itertools.product((1, -1), (1, -1), range(7), range(7), (0, 1)):
    perm = []
    for x in range(49):
        a, b = divmod(x, 7)
        a2, b2 = (e1 * a + c1) % 7, (e2 * b + c2) % 7
        if sw:
            a2, b2 = b2, a2
        perm.append(7 * a2 + b2)
    G.append(np.array(perm))


def W2(x):
    W1 = np.eye(7) + x * A7
    return np.kron(W1, W1)


def kkt(W, S, maxit=3000):
    S = set(S)
    for _ in range(maxit):
        if not S:
            return None
        idx = np.array(sorted(S))
        try:
            z = np.linalg.solve(W[np.ix_(idx, idx)], np.ones(len(idx)))
        except np.linalg.LinAlgError:
            return None
        if z.sum() <= 0:
            return None
        ps, m = z / z.sum(), 1 / z.sum()
        if ps.min() < -1e-14:
            S.discard(int(idx[np.argmin(ps)]))
            continue
        full = np.zeros(len(W))
        full[idx] = np.maximum(ps, 0)
        sl = W @ full - m
        sl[idx] = np.inf
        if sl.min() < -1e-13:
            S.add(int(np.argmin(sl)))
            continue
        return full, m, tuple(idx.tolist())
    return None


def tangent_eig(W, S):
    idx = list(S)
    k = len(idx)
    if k == 1:
        return 1.0, None
    Q, _ = np.linalg.qr(np.column_stack([np.ones(k), np.eye(k)[:, :k - 1]]))
    T = Q[:, 1:]
    ev, V = np.linalg.eigh(T.T @ W[np.ix_(idx, idx)] @ T)
    return float(ev[0]), (T @ V[:, ev < 0])


def proj(V):
    U = -np.sort(-V, axis=1)
    css = np.cumsum(U, axis=1) - 1
    k = np.arange(1, V.shape[1] + 1)
    rho = V.shape[1] - 1 - np.argmax((U - css / k > 0)[:, ::-1], axis=1)
    th = css[np.arange(V.shape[0]), rho] / (rho + 1)
    return np.maximum(V - th[:, None], 0)


def descend(W, P, iters=4000):
    L_ = 2 * np.linalg.eigvalsh(W)[-1]
    x = P.copy()
    for _ in range(iters):
        x = proj(x - (2 / L_) * (x @ W))
    return x


def multistart(W, n_starts=300):
    P = np.vstack([rng.dirichlet(np.ones(49), n_starts // 2), rng.dirichlet(np.full(49, 0.3), n_starts - n_starts // 2)])
    x = descend(W, P, 2000)
    f = ((x @ W) * x).sum(1)
    best = None
    for b in np.argsort(f)[:30]:
        r = kkt(W, np.flatnonzero(x[b] > 1e-10))
        if r and tangent_eig(W, r[2])[0] > 1e-12 and (best is None or r[1] < best[1]):
            best = r
    return best


def align(p_new, S_ref):
    best = max(G, key=lambda g: len(set(g[np.flatnonzero(p_new > 0)].tolist()) & set(S_ref)))
    q = np.zeros(49)
    q[best] = p_new
    return q


def escape(W, p_old, S_old):
    lm, V = tangent_eig(W, S_old)
    cands = []
    for k in range(V.shape[1] if V is not None else 0):
        for sg in (1, -1):
            for eps in (1e-3, 1e-2):
                q = p_old.copy()
                q[list(S_old)] += sg * eps * V[:, k]
                cands.append(np.maximum(q, 0) / np.maximum(q, 0).sum())
    for _ in range(16):
        q = p_old * np.exp(0.05 * rng.standard_normal(49))
        cands.append(q / q.sum())
    xx = descend(W, np.array(cands), 20000)
    res = [kkt(W, np.flatnonzero(q > 1e-10)) for q in xx]
    res = [r for r in res if r and tangent_eig(W, r[2])[0] > 1e-12]
    if not res:                      # fall back to a multistart, aligned with the old support
        ms = multistart(W, 600)
        q = align(ms[0], S_old)
        res = [kkt(W, np.flatnonzero(q > 0))]
    return min(res, key=lambda r: r[1])


# ---------------- numerical tracking ----------------
s_grid = np.round(np.arange(0.5575, 0.99995, 2e-4), 6)
p, m, S = kkt(W2(s_grid[0]), S21)
changes, ms_checks, track = [], [], []
for k, x in enumerate(s_grid):
    W = W2(x)
    r = kkt(W, S)
    if r is None or tangent_eig(W, r[2])[0] <= 1e-12:
        r = escape(W, p, S)
        changes.append({'s': float(x), 'kind': 'second-order failure', 'old': S, 'new': r[2], 'p_old': p})
    elif r[2] != S:
        changes.append({'s': float(x), 'kind': 'active-set', 'old': S, 'new': r[2], 'p_old': p})
    p, m, S = r
    track.append((float(x), m, len(S)))
    if k % 10 == 0:
        ms = multistart(W)
        if ms is None:
            continue
        ms_checks.append((float(x), m, ms[1]))
        if ms[1] < m - 1e-12:
            q = align(ms[0], S)
            r2 = kkt(W, np.flatnonzero(q > 0))
            changes.append({'s': float(x), 'kind': 'level crossing', 'old': S, 'new': r2[2], 'p_old': p,
                            's_prev_check': ms_checks[-2][0] if len(ms_checks) > 1 else float(x)})
            p, m, S = r2
print('numerical track: %d steps from %.4f to %.4f; %d multistart checks; the continued branch was never above the'
      ' multistart value except at the level crossings listed' % (len(track), s_grid[0], s_grid[-1], len(ms_checks)))
OUT['track_end'] = {'s': track[-1][0], 'm': track[-1][1], 'size': track[-1][2]}
for c in changes:
    print('  change at s=%.4f (%s): |S| %d -> %d; removed %s added %s' % (
        c['s'], c['kind'], len(c['old']), len(c['new']), [divmod(v, 7) for v in sorted(set(c['old']) - set(c['new']))],
        [divmod(v, 7) for v in sorted(set(c['new']) - set(c['old']))]))

# ---------------- exact classification ----------------
mp.mp.dps = 60


def polys(S):
    S = list(S)
    E = L.adj_exponent_matrix(S, 2)
    out, Eout = L.outside_rows(S, 2)
    deg = 2 * len(S) + 2
    vals, xss = [], []
    primes = L.PRIMES[:3]
    for pr in primes:
        xs = np.arange(1, deg + 30, dtype=np.int64) * 7919 % pr
        det, N, u, sg, ok = L.eval_branch_modp_safe(E, Eout, xs, pr)
        assert ok.all()
        vals.append(np.column_stack([det, N, u, sg]))
        xss.append(xs.tolist())
    cols = L.interp_poly_columns(vals, xss, primes, deg)
    for vals_p, xs, pr in zip(vals, xss, primes):          # the interpolants must reproduce the extra points
        for col in (0, 1):
            for xi, yi in zip(xs[deg + 1:], vals_p[deg + 1:, col]):
                v = 0
                for cc in reversed(cols[col]):
                    v = (v * xi + cc) % pr
                assert v == int(yi) % pr
    P = [sp.Poly(list(reversed(c)), s) for c in cols]
    k = len(S)
    g = sp.gcd(P[0], P[1])
    return {'S': S, 'out': out, 'det': P[0], 'N': P[1], 'u': dict(zip(S, P[2:2 + k])), 'sg': dict(zip(out, P[2 + k:])),
            'num': sp.quo(P[0], g), 'den': sp.quo(P[1], g)}


def pe(P, x):
    return mp.polyval([mp.mpf(int(c)) for c in P.all_coeffs()], x)


def mval(b, x):
    return pe(b['num'], x) / pe(b['den'], x)


def slope(b, x):
    D, N = b['num'], b['den']
    return pe(D.diff(s) * N - D * N.diff(s), x) / pe(N, x) ** 2


def galois_info(f):
    f = sp.Poly(f, s)
    info = {'degree': f.degree()}
    if f.degree() <= 6:
        try:
            info['galois_group'] = str(sp.galois_group(f.as_expr(), s, by_name=True)[0])
        except Exception as e:  # pragma: no cover
            info['galois_group'] = 'n/a (%s)' % type(e).__name__
    disc = sp.discriminant(f)
    info['abelian'] = 'not excluded by p < 500'
    for pr in sp.primerange(3, 500):
        if disc % pr == 0 or f.LC() % pr == 0:
            continue
        degs = sorted(sp.degree(g, s) for g, mm in sp.Poly(f.as_expr(), s, modulus=pr).factor_list()[1] for _ in range(mm))
        if len(set(degs)) > 1:
            info['unequal_mod_p'] = [int(pr), [int(d) for d in degs]]
            info['abelian'] = False
            break
    return info


def roots_in(P, lo, hi):
    res = []
    for f, _ in sp.factor_list(P.as_expr())[1]:
        if sp.degree(f, s) < 1:
            continue
        for (a, b_), _m in sp.Poly(f, s).intervals(eps=sp.Rational(1, 10 ** 40)):
            if a >= lo and b_ <= hi:
                res.append((sp.Poly(f, s), a, b_))
    return sorted(res, key=lambda t: t[1])


def mult_in(P, f):
    k, q = 0, P
    while not q.is_zero and sp.rem(q.as_expr(), f.as_expr(), s) == 0:
        q = sp.Poly(sp.quo(q.as_expr(), f.as_expr(), s), s)
        k += 1
    return k


cache = {}
for c in changes:
    old, new = tuple(c['old']), tuple(c['new'])
    for X in (old, new):
        if X not in cache:
            cache[X] = polys(X)
    bo, bn = cache[old], cache[new]
    removed, added = sorted(set(old) - set(new)), sorted(set(new) - set(old))
    diffnum = sp.Poly(sp.expand(bo['num'].as_expr() * bn['den'].as_expr() - bn['num'].as_expr() * bo['den'].as_expr()), s)
    if c['kind'] == 'level crossing':
        lo = sp.Rational(int(round(c['s_prev_check'] * 10 ** 6)), 10 ** 6) - sp.Rational(1, 10 ** 4)
        cand = roots_in(diffnum, lo, sp.Rational(int(round(c['s'] * 10 ** 6)), 10 ** 6))
    elif c['kind'] == 'second-order failure':
        lo = sp.Rational(int(round((c['s'] - 2e-4) * 10 ** 6)), 10 ** 6)
        cand = roots_in(bo['det'], lo, sp.Rational(int(round(c['s'] * 10 ** 6)), 10 ** 6))
    else:
        lo = sp.Rational(int(round((c['s'] - 2e-4) * 10 ** 6)), 10 ** 6)
        cand = []
        for P in [bo['u'][v] for v in removed] + [bo['sg'][v] for v in added]:
            cand += roots_in(P, lo, sp.Rational(int(round(c['s'] * 10 ** 6)), 10 ** 6))
        cand.sort(key=lambda t: t[1])
    assert cand, c['s']
    f, a, b_ = cand[0]
    x0 = mp.findroot(lambda t: pe(f, t), (mp.mpf(a) + mp.mpf(b_)) / 2)
    which = ['weight %s' % (divmod(v, 7),) for v in removed if sp.rem(bo['u'][v].as_expr(), f.as_expr(), s) == 0]
    which += ['slack %s' % (divmod(v, 7),) for v in added if sp.rem(bo['sg'][v].as_expr(), f.as_expr(), s) == 0]
    mo, mn = mval(bo, x0), mval(bn, x0)
    so, sn = slope(bo, x0), slope(bn, x0)
    mult = mult_in(diffnum, f)
    rec = {'s_numeric': c['s'], 'kind_numeric': c['kind'], 'old_size': len(old), 'new_size': len(new),
           'old': [list(divmod(v, 7)) for v in old], 'new': [list(divmod(v, 7)) for v in new],
           'removed': [list(divmod(v, 7)) for v in removed], 'added': [list(divmod(v, 7)) for v in added],
           'event_point': mp.nstr(x0, 30), 'event_minpoly': str(f.as_expr()), 'vanishing': which,
           'det_old_mult': mult_in(bo['det'], f), 'N_old_mult': mult_in(bo['N'], f),
           'det_new_mult': mult_in(bn['det'], f), 'N_new_mult': mult_in(bn['N'], f),
           'multiplicity_in_m_old_minus_m_new': mult, 'm_old': float(mo), 'm_new': float(mn),
           'slope_old': float(so), 'slope_new': float(sn), 'galois': galois_info(f)}
    rec['type'] = 'C^1 junction (tangential)' if mult >= 2 else ('kink (transversal crossing)' if mult == 1 else 'no contact?')
    OUT['events'].append(rec)
    print('\nevent at s = %s  [%s]  numerical detection: %s at s=%.4f' % (mp.nstr(x0, 25), rec['type'], c['kind'], c['s']))
    print('   |S| %d -> %d, removed %s, added %s' % (len(old), len(new), rec['removed'], rec['added']))
    print('   exact point: root of %s;  vanishing: %s' % (f.as_expr(), ', '.join(which) if which else '-'))
    print('   multiplicity of the event factor: det_old %d, N_old %d, det_new %d, N_new %d, numer(m_old - m_new) %d' % (
        rec['det_old_mult'], rec['N_old_mult'], rec['det_new_mult'], rec['N_new_mult'], mult))
    print('   m_old = %s, m_new = %s;  slopes old/new = %s / %s' % (mp.nstr(mo, 16), mp.nstr(mn, 16), mp.nstr(so, 16), mp.nstr(sn, 16)))
    print('   Galois:', rec['galois'])
Path(__file__).with_suffix('.json').write_text(json.dumps(OUT, indent=1, default=str) + '\n')
print('\nwrote', Path(__file__).with_suffix('.json').name)
