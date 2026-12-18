#!/usr/bin/env python3
"""Follow the Wave 6 C1<0 witness (support 62 at n=3, s=3/5) and the support-65 point as branches in s, and compare
their m(s) with the best-product line T(s) = m_1(s) * m_2(s). m_1(s) is computed by enumerating all supports;
m_2(s) by n=2 multistart (49 states) plus KKT refinement, which also checks the recorded n=2 branch (G2) on the grid.
A branch point with m(s) <= T(s), C1 < 0 and lambda_min(K_T) > 0 would refute the below-product conjecture at that s.
"""
import itertools
import json
import sys
from pathlib import Path

import numpy as np

OUT = Path(sys.argv[1] if len(sys.argv) > 1 else 'witness_track.json')
rng = np.random.default_rng(62)
U1 = 1 / (2 * np.cos(np.pi / 7))
A7 = np.zeros((7, 7))
for i in range(7):
    A7[i, (i + 1) % 7] = A7[i, (i - 1) % 7] = 1
ONES = np.ones((7, 7))
ADJ3 = sum(np.kron(np.kron(A7 if k == 0 else ONES, A7 if k == 1 else ONES), A7 if k == 2 else ONES) for k in range(3))
S20 = [0, 4, 5, 7, 9, 16, 17, 18, 20, 22, 23, 24, 27, 31, 33, 35, 36, 40, 44, 45]
S21 = S20 + [48]
S62 = [3, 18, 20, 29, 30, 34, 38, 39, 43, 48, 54, 57, 59, 64, 67, 73, 74, 98, 108, 117, 118, 127, 131, 132, 137, 139, 140,
       142, 143, 152, 162, 171, 176, 178, 193, 194, 196, 205, 207, 214, 216, 218, 229, 231, 240, 258, 266, 268, 275, 276, 278,
       280, 290, 292, 295, 300, 302, 305, 307, 310, 319, 337]
S65 = [10, 20, 22, 23, 29, 30, 34, 39, 43, 45, 48, 54, 57, 59, 61, 64, 73, 74, 79, 98, 108, 117, 118, 127, 131, 132, 137, 139,
       140, 142, 152, 162, 171, 172, 176, 178, 193, 194, 196, 205, 207, 214, 216, 227, 229, 231, 240, 258, 266, 268, 275, 276,
       278, 280, 281, 283, 290, 292, 300, 301, 302, 304, 306, 319, 337]


def kkt(W, S, maxit=500):
    S = set(S)
    N = len(W)
    for _ in range(maxit):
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
        full = np.zeros(N)
        full[idx] = np.maximum(ps, 0)
        sl = W @ full - m
        sl[idx] = np.inf
        if sl.min() < -1e-12:
            S.add(int(np.argmin(sl)))
            continue
        return full, m, tuple(idx.tolist())
    return None


def c1(p, W, ADJ):
    S = np.flatnonzero(p > 0)
    ps, Ws, As = p[S], W[np.ix_(S, S)], ADJ[np.ix_(S, S)]
    m = ps @ Ws @ ps
    Q = np.outer(ps, ps) * Ws / m
    h = (Ws * As) @ ps / m
    E = (Q * As).sum()
    Vh = (ps * (h - E) ** 2).sum()
    R = As - h[:, None] - h[None, :] + E
    return 2 * Vh + E - (Q * R * R).sum()


def lam_min(p, W):
    S = np.flatnonzero(p > 0)
    sq = np.sqrt(p[S])
    M = sq[:, None] * W[np.ix_(S, S)] * sq[None, :] / (p @ W @ p)
    Q, _ = np.linalg.qr(np.column_stack([sq, np.eye(len(S))[:, :len(S) - 1]]))
    return float(np.linalg.eigvalsh(Q[:, 1:].T @ M @ Q[:, 1:])[0])


def m1(s):
    W1 = np.eye(7) + s * A7
    best = np.inf
    for r in range(1, 8):
        for S in itertools.combinations(range(7), r):
            try:
                z = np.linalg.solve(W1[np.ix_(S, S)], np.ones(r))
            except np.linalg.LinAlgError:
                continue
            if (z <= 0).any():
                continue
            p = np.zeros(7)
            p[list(S)] = z / z.sum()
            if (W1 @ p >= 1 / z.sum() - 1e-14).all():
                best = min(best, 1 / z.sum())
    return best


def proj(V):
    U = -np.sort(-V, axis=1)
    css = np.cumsum(U, axis=1) - 1
    k = np.arange(1, V.shape[1] + 1)
    rho = V.shape[1] - 1 - np.argmax((U - css / k > 0)[:, ::-1], axis=1)
    th = css[np.arange(V.shape[0]), rho] / (rho + 1)
    return np.maximum(V - th[:, None], 0)


def m2_global(s, starts=768, iters=3000):
    W1 = np.eye(7) + s * A7
    W2 = np.kron(W1, W1)
    L = 2 * (1 + 2 * s) ** 2
    P = np.vstack([rng.dirichlet(np.ones(49), starts // 2), rng.dirichlet(np.full(49, 0.3), starts // 2)])
    x, y, t = P.copy(), P.copy(), np.ones(len(P))
    fx = ((x @ W2) * x).sum(axis=1)
    for _ in range(iters):
        xn = proj(y - (2 / L) * (y @ W2))
        fn = ((xn @ W2) * xn).sum(axis=1)
        tn = (1 + np.sqrt(1 + 4 * t * t)) / 2
        bad = fn > fx
        y = np.where(bad[:, None], xn, xn + ((t - 1) / tn)[:, None] * (xn - x))
        t = np.where(bad, 1.0, tn)
        x, fx = xn, fn
    best = np.inf
    for b in np.argsort(fx)[:60]:
        r = kkt(W2, np.flatnonzero(x[b] > 1e-10))
        if r:
            best = min(best, r[1])
    branch = [kkt(W2, S)[1] for S in (S20, S21) if kkt(W2, S) is not None]
    return best, min(branch) if branch else np.nan


def track(S0, direction, s0=0.6, step=0.0025, lo=U1 + 1e-4, hi=0.75):
    rows, S, s = [], S0, s0
    while lo <= s <= hi:
        W1 = np.eye(7) + s * A7
        W = np.kron(np.kron(W1, W1), W1)
        r = kkt(W, S)
        if r is None:
            break
        p, m, S = r
        lm = lam_min(p, W)
        rows.append({'s': round(s, 6), 'support': len(S), 'm': m, 'C1': c1(p, W, ADJ3), 'lambda_min': lm})
        if lm <= 1e-9:
            break
        s += direction * step
    return rows


grid = sorted(set(np.round(np.r_[np.arange(0.5575, 0.75001, 0.0125), 0.6], 6)))
line = {}
for s in grid:
    a = m1(s)
    b, br = m2_global(s)
    line[round(s, 6)] = {'m1': a, 'm2_global': b, 'm2_branch_S20_S21': br, 'T': a * b}
    print('s=%.4f m1=%.10f m2=%.10f (branch %.10f, diff %.1e) T=%.10f' % (s, a, b, br, br - b, a * b), flush=True)


def T_at(s):
    ks = sorted(line)
    return float(np.interp(s, ks, [line[k]['T'] for k in ks]))


out = {'line': {str(k): v for k, v in line.items()}, 'branches': {}}
for name, S0 in (('S62_witness', S62), ('S65', S65)):
    rows = track(S0, -1)[::-1] + track(S0, +1)[1:]
    for r in rows:
        r['T_interp'] = T_at(r['s'])
        r['below_line'] = r['m'] <= r['T_interp']
    out['branches'][name] = rows
    bad = [r for r in rows if r['below_line'] and r['C1'] < 0 and r['lambda_min'] > 1e-9]
    print('%s: tracked s in [%.4f, %.4f]; C1 range %.5f..%.5f; min (m - T) %.2e; below-line C1<0 strict minima: %d'
          % (name, rows[0]['s'], rows[-1]['s'], min(r['C1'] for r in rows), max(r['C1'] for r in rows),
             min(r['m'] - r['T_interp'] for r in rows), len(bad)), flush=True)
OUT.write_text(json.dumps(out, indent=1, default=float) + '\n')
