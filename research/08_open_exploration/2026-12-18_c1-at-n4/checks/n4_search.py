#!/usr/bin/env python3
"""n = 4, s = 3/5: look for non-product KKT points of m_4 = min_{p in simplex} p^T (I + sA(C7))^{tensor 4} p
below the best product p2 (x) p2 (m = m_2^2 = 0.0086968811), and compute C1 at the lowest points.
Seeds: kicks of p2 (x) p2 and of p* (x) p1 (p* = W6_B3 n=3 record, p1 = an exact n=1 minimiser), plus generic
Dirichlet starts. FISTA with adaptive restart, active-set KKT refinement, float64 C1 (definitions of W4_C1N3 §1).
"""
import json
import sys
import time
from pathlib import Path

import numpy as np

OUT = Path(sys.argv[1] if len(sys.argv) > 1 else 'n4_out.json')
rng = np.random.default_rng(4)
s, N = 0.6, 2401
A7 = np.zeros((7, 7))
for i in range(7):
    A7[i, (i + 1) % 7] = A7[i, (i - 1) % 7] = 1
W1 = np.eye(7) + s * A7
W = np.kron(np.kron(W1, W1), np.kron(W1, W1))
ONES = np.ones((7, 7))
ADJ = sum(np.kron(np.kron(A7 if k == 0 else ONES, A7 if k == 1 else ONES),
                  np.kron(A7 if k == 2 else ONES, A7 if k == 3 else ONES)) for k in range(4))
L = 2 * (1 + 2 * s) ** 4


def proj(V):
    U = -np.sort(-V, axis=1)
    css = np.cumsum(U, axis=1) - 1
    k = np.arange(1, V.shape[1] + 1)
    rho = V.shape[1] - 1 - np.argmax((U - css / k > 0)[:, ::-1], axis=1)
    th = css[np.arange(V.shape[0]), rho] / (rho + 1)
    return np.maximum(V - th[:, None], 0)


def fista(P, iters):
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


def kkt_refine(p, maxit=3000):
    S = set(np.flatnonzero(p > 1e-10).tolist())
    for _ in range(maxit):
        idx = np.array(sorted(S))
        z = np.linalg.solve(W[np.ix_(idx, idx)], np.ones(len(idx)))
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
        return full, m, idx
    return None


def c1(p):
    m = p @ W @ p
    S = np.flatnonzero(p > 0)
    ps, Ws, As = p[S], W[np.ix_(S, S)], ADJ[np.ix_(S, S)]
    Q = np.outer(ps, ps) * Ws / m
    h = (Ws * As) @ ps / m
    E = (Q * As).sum()
    Vh = (ps * (h - E) ** 2).sum()
    R = As - h[:, None] - h[None, :] + E
    VarA = (Q * As * As).sum() - E * E
    return 2 * Vh + E - (Q * R * R).sum(), 2 * Vh - (VarA - E)


def lam_min(p):
    S = np.flatnonzero(p > 0)
    sq = np.sqrt(p[S])
    M = sq[:, None] * W[np.ix_(S, S)] * sq[None, :] / (p @ W @ p)
    Q, _ = np.linalg.qr(np.column_stack([sq, np.eye(len(S))[:, :len(S) - 1]]))
    return float(np.linalg.eigvalsh(Q[:, 1:].T @ M @ Q[:, 1:])[0])


def product_kind(p):
    sv49 = np.linalg.svd(p.reshape(49, 49), compute_uv=False)
    sv343 = np.linalg.svd(p.reshape(343, 7), compute_uv=False)
    sv7 = np.linalg.svd(p.reshape(7, 343), compute_uv=False)
    tags = []
    if sv49[1] < 1e-9 * sv49[0]:
        tags.append('p2 (x) p2-type')
    if sv343[1] < 1e-9 * sv343[0] or sv7[1] < 1e-9 * sv7[0]:
        tags.append('p3 (x) p1-type')
    return ', '.join(tags) or 'non-product (in coordinate order 12|34, 123|4, 1|234)'


# exact-ish building blocks
W2 = np.kron(W1, W1)
S20 = [0, 4, 5, 7, 9, 16, 17, 18, 20, 22, 23, 24, 27, 31, 33, 35, 36, 40, 44, 45]
z = np.linalg.solve(W2[np.ix_(S20, S20)], np.ones(20))
p2 = np.zeros(49)
p2[S20] = z / z.sum()
p1 = np.zeros(7)
p1[[0, 1, 2, 3, 5]] = np.linalg.solve(W1[np.ix_([0, 1, 2, 3, 5], [0, 1, 2, 3, 5])], np.ones(5))
p1 /= p1.sum()
S87 = [9, 11, 22, 33, 34, 38, 45, 47, 49, 54, 55, 60, 61, 62, 69, 71, 73, 74, 78, 82, 83, 84, 85, 96, 100, 113, 120, 122,
       127, 129, 136, 151, 152, 153, 160, 164, 165, 171, 173, 174, 175, 176, 178, 187, 189, 194, 195, 204, 209, 211, 227, 238,
       240, 253, 254, 255, 257, 262, 264, 266, 267, 271, 272, 273, 274, 278, 279, 289, 290, 291, 293, 301, 302, 303, 306, 313,
       318, 320, 321, 325, 327, 328, 330, 337, 338, 339, 342]
N87 = [17329000, 5555200, 17329000, 3577600, 3577600, 5555200, 13995880, 5555200, 17329000, 433225, 433225, 13995880,
       433225, 433225, 17329000, 433225, 13995880, 5555200, 433225, 7694080, 7694080, 5555200, 13995880, 13995880, 17744896,
       17329000, 433225, 433225, 433225, 433225, 17329000, 17329000, 433225, 433225, 13995880, 13995880, 5555200, 433225,
       9840640, 9840640, 5555200, 13995880, 433225, 17329000, 13995880, 433225, 433225, 13995880, 5555200, 5555200, 17329000,
       5555200, 17329000, 433225, 433225, 13995880, 7694080, 5555200, 3577600, 3577600, 7694080, 2990650, 978250, 3577600,
       7694080, 10369450, 2990650, 433225, 433225, 17329000, 9840640, 17329000, 433225, 433225, 7694080, 3577600, 9840640,
       978250, 4332250, 9840640, 2990650, 978250, 5555200, 13995880, 433225, 433225, 9840640]
p3 = np.zeros(343)
p3[S87] = np.array(N87) / 623985576
P22, P31 = np.kron(p2, p2), np.kron(p3, p1)
m22, m31 = P22 @ W @ P22, P31 @ W @ P31
c22 = c1(P22)
assert abs(m22 - 0.008696881136) < 1e-11 and abs(c22[0] - 0.521254283) < 1e-8, (m22, c22)
log = {'m_p2xp2': m22, 'C1_p2xp2': c22[0], 'm_pstar_x_p1': m31, 'C1_pstar_x_p1': c1(P31)[0], 'runs': []}
print('baselines: p2xp2 m=%.12f C1=%.6f | p*xp1 m=%.12f C1=%.6f' % (m22, c22[0], m31, log['C1_pstar_x_p1']), flush=True)


def kicks(base, B):
    sig = rng.uniform(0.3, 2.5, B)[:, None]
    K = base[None, :] * np.exp(sig * rng.standard_normal((B, N))) + rng.uniform(0, 2e-4, (B, 1)) * (rng.random((B, N)) < 0.04)
    return K / K.sum(axis=1, keepdims=True)


finals = []
plan = [('kicks of p2xp2', lambda: kicks(P22, 256)), ('kicks of p2xp2', lambda: kicks(P22, 256)),
        ('kicks of p*xp1', lambda: kicks(P31, 256)), ('kicks of p*xp1', lambda: kicks(P31, 256)),
        ('Dirichlet(0.3)', lambda: rng.dirichlet(np.full(N, 0.3), 256))]
for name, gen in plan:
    t0 = time.time()
    P, f = fista(gen(), 6000)
    finals.append(P)
    log['runs'].append({'seeds': name, 'min_m': float(f.min()), 'below_p2xp2': int((f < m22 - 1e-12).sum()), 'seconds': round(time.time() - t0)})
    print(log['runs'][-1], flush=True)

P = np.vstack(finals)
fv = ((P @ W) * P).sum(axis=1)
seen, pts = set(), []
for b in np.argsort(fv)[:400]:
    r = kkt_refine(P[b])
    if r is None:
        continue
    full, m, idx = r
    key = round(m, 12)
    if key in seen:
        continue
    seen.add(key)
    pts.append((m, full, idx))
pts.sort(key=lambda t: t[0])
top = []
for m, full, idx in pts[:8]:
    C, Th = c1(full)
    top.append({'m': m, 'm_minus_m_p2xp2': m - m22, 'support': len(idx), 'C1': C, 'Theta': Th, 'lambda_min_K_T': lam_min(full),
                'structure': product_kind(full), 'support_idx': idx.tolist() if m < m22 - 1e-12 else None})
    print({k: v for k, v in top[-1].items() if k != 'support_idx'}, flush=True)
log['lowest'] = top
log['n_distinct'] = len(pts)
log['n_below_p2xp2'] = sum(1 for t in pts if t[0] < m22 - 1e-12)
OUT.write_text(json.dumps(log, indent=1) + '\n')
print('distinct KKT points:', len(pts), '| below p2xp2:', log['n_below_p2xp2'], flush=True)
