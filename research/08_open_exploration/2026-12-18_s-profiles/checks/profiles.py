#!/usr/bin/env python3
"""Profiles F_n(s) = m_n(s)^(-1/n), m_n(s) = min_{p in simplex} p^T (I + sA(C7))^{tensor n} p, for n = 1, 2, 3 on [u1, 1].

Facts used: F_n(u1) = theta(C7) exactly for every n (W is PSD there, so the uniform point is optimal);
uniform weight on an independent set I of C7^n gives m = 1/|I| for every s, so m_n(s) <= 1/alpha(C7^n);
m_{a+b} <= m_a m_b, so by Fekete the limit profile is sup_n F_n(s), and every feasible p gives a valid lower bound on it.
Values: n=1 by enumerating all supports; n=2 by multistart + KKT refinement; n=3 by continuation from p* (W6_B3)
both ways, multistart, kicks of the previous best, and the products / code values. All are upper bounds on m_n,
so the plotted F_n are lower bounds (and, numerically, the best found).
"""
import itertools
import json
import sys
from pathlib import Path

import numpy as np

OUT = Path(sys.argv[1] if len(sys.argv) > 1 else 'profiles.json')
rng = np.random.default_rng(2026)
U1 = 1 / (2 * np.cos(np.pi / 7))
THETA = 7 * np.cos(np.pi / 7) / (1 + np.cos(np.pi / 7))
A7 = np.zeros((7, 7))
for i in range(7):
    A7[i, (i + 1) % 7] = A7[i, (i - 1) % 7] = 1
ALPHA = {1: 3, 2: 10, 3: 33}
S87 = [9, 11, 22, 33, 34, 38, 45, 47, 49, 54, 55, 60, 61, 62, 69, 71, 73, 74, 78, 82, 83, 84, 85, 96, 100, 113, 120, 122,
       127, 129, 136, 151, 152, 153, 160, 164, 165, 171, 173, 174, 175, 176, 178, 187, 189, 194, 195, 204, 209, 211, 227, 238,
       240, 253, 254, 255, 257, 262, 264, 266, 267, 271, 272, 273, 274, 278, 279, 289, 290, 291, 293, 301, 302, 303, 306, 313,
       318, 320, 321, 325, 327, 328, 330, 337, 338, 339, 342]


def Wn(s, n):
    W1 = np.eye(7) + s * A7
    W = W1
    for _ in range(n - 1):
        W = np.kron(W, W1)
    return W


def kkt(W, S, maxit=600):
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
        if ps.min() < -1e-13:
            S.discard(int(idx[np.argmin(ps)]))
            continue
        full = np.zeros(len(W))
        full[idx] = np.maximum(ps, 0)
        sl = W @ full - m
        sl[idx] = np.inf
        if sl.min() < -1e-12:
            S.add(int(np.argmin(sl)))
            continue
        return full, m
    return None


def proj(V):
    U = -np.sort(-V, axis=1)
    css = np.cumsum(U, axis=1) - 1
    k = np.arange(1, V.shape[1] + 1)
    rho = V.shape[1] - 1 - np.argmax((U - css / k > 0)[:, ::-1], axis=1)
    th = css[np.arange(V.shape[0]), rho] / (rho + 1)
    return np.maximum(V - th[:, None], 0)


def fista(P, W, iters, L):
    x, y, t = P.copy(), P.copy(), np.ones(len(P))
    fx = ((x @ W) * x).sum(axis=1)
    for _ in range(iters):
        xn = proj(y - (2 / L) * (y @ W))
        fn = ((xn @ W) * xn).sum(axis=1)
        tn = (1 + np.sqrt(1 + 4 * t * t)) / 2
        bad = fn > fx
        y = np.where(bad[:, None], xn, xn + ((t - 1) / tn)[:, None] * (xn - x))
        t = np.where(bad, 1.0, tn)
        x, fx = xn, fn
    return x, fx


def search(W, n, s, seeds, starts, iters):
    N = len(W)
    L = 2 * (1 + 2 * s) ** n
    P = [rng.dirichlet(np.ones(N), starts // 2), rng.dirichlet(np.full(N, 0.3), starts - starts // 2)]
    for q in seeds:
        K = q[None, :] * np.exp(rng.uniform(0.2, 2.0, (64, 1)) * rng.standard_normal((64, N))) + 1e-3 / N * (rng.random((64, N)) < 0.05)
        P.append(K / K.sum(axis=1, keepdims=True))
    x, f = fista(np.vstack(P), W, iters, L)
    best = (np.inf, None)
    for b in np.argsort(f)[:40]:
        r = kkt(W, np.flatnonzero(x[b] > 1e-10))
        if r and r[1] < best[0]:
            best = (r[1], r[0])
    return best


def m1(s):
    W1 = Wn(s, 1)
    best = 1 / 3
    for r in range(1, 8):
        for S in itertools.combinations(range(7), r):
            r_ = kkt(W1, S)
            if r_:
                best = min(best, r_[1])
    return best


grid = [float(U1)] + [round(x, 4) for x in np.arange(0.5625, 1.00001, 0.0125)]
rows = {s: {'s': s} for s in grid}
for s in grid:
    rows[s]['m1'] = ((1 + 2 * s) / 7) if s == U1 else m1(s)
    if s == U1:
        rows[s]['m2'] = rows[s]['m1'] ** 2
    else:
        W2 = Wn(s, 2)
        b, _ = search(W2, 2, s, [], 768, 3000)
        rows[s]['m2'] = min(b, 1 / 10)
    print('s=%.4f m1=%.8f m2=%.8f' % (s, rows[s]['m1'], rows[s]['m2']), flush=True)

# n = 3: continuation from p* at .60 both ways, plus search, plus products and the 33-code value
W60 = Wn(0.6, 3)
p_up = kkt(W60, S87)[0]
order_up = [s for s in grid if s >= 0.6]
order_dn = [s for s in grid if s < 0.6][::-1]
for seq in (order_up, order_dn):
    prev = p_up
    for s in seq:
        if s == U1:
            rows[s]['m3'], rows[s]['m3_source'] = rows[s]['m1'] ** 3, 'uniform (convex point)'
            continue
        W = Wn(s, 3)
        cands = [(rows[s]['m1'] * rows[s]['m2'], 'product p1 x p2'), (rows[s]['m1'] ** 3, 'product p1^3'), (1 / 33, '33-code (alpha = 33)')]
        r = kkt(W, np.flatnonzero(prev > 0))
        if r:
            cands.append((r[1], 'continuation'))
        b, q = search(W, 3, s, [prev] if r is None else [r[0], prev], 1024, 2500)
        cands.append((b, 'search'))
        m, src = min(cands)
        rows[s]['m3'], rows[s]['m3_source'] = m, src
        if src in ('continuation', 'search'):
            prev = r[0] if src == 'continuation' else q
        print('s=%.4f m3=%.10f via %s' % (s, m, src), flush=True)

out = []
for s in grid:
    r = rows[s]
    out.append({'s': s, **{k: r[k] for k in ('m1', 'm2', 'm3', 'm3_source')},
                'F1': r['m1'] ** -1, 'F2': r['m2'] ** -0.5, 'F3': r['m3'] ** (-1 / 3)})
OUT.write_text(json.dumps({'u1': U1, 'theta': THETA, 'alpha': ALPHA, 'rows': out}, indent=1) + '\n')
print('done', flush=True)
