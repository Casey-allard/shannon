#!/usr/bin/env python3
"""n = 5, s = 3/5 (16,807 states): look for KKT points of m_5 below the best product p* (x) p2
(m = m_3* x m_2 = 0.0026520), and compute C1 at the lowest points. W = W1^{tensor 5} is never stored:
W p is applied one 7x7 factor per axis. Seeds: kicks of p* (x) p2 and p2 (x) p2 (x) p1, and Dirichlet starts.
Float64; definitions of C1 as in WAVE4/W4_C1N3 section 1.
"""
import json
import sys
import time
from pathlib import Path

import numpy as np

OUT = Path(sys.argv[1] if len(sys.argv) > 1 else 'n5_out.json')
rng = np.random.default_rng(5)
s, n, N = 0.6, 5, 7 ** 5
A7 = np.zeros((7, 7))
for i in range(7):
    A7[i, (i + 1) % 7] = A7[i, (i - 1) % 7] = 1
W1 = np.eye(7) + s * A7
DIG = np.array(np.unravel_index(np.arange(N), (7,) * n)).T   # state -> digits (x1..x5), x1 most significant
L = 2 * (1 + 2 * s) ** n


def Wp(P):
    """Apply W = W1^{tensor 5} to each row of P (B x N)."""
    T = P.reshape((len(P),) + (7,) * n)
    for ax in range(1, n + 1):
        T = np.moveaxis(np.tensordot(T, W1, axes=([ax], [0])), -1, ax)
    return T.reshape(len(P), N)


def proj(V):
    U = -np.sort(-V, axis=1)
    css = np.cumsum(U, axis=1) - 1
    k = np.arange(1, V.shape[1] + 1)
    rho = V.shape[1] - 1 - np.argmax((U - css / k > 0)[:, ::-1], axis=1)
    th = css[np.arange(V.shape[0]), rho] / (rho + 1)
    return np.maximum(V - th[:, None], 0)


def fista(P, iters):
    x, y, t = P.copy(), P.copy(), np.ones(len(P))
    fx = (Wp(x) * x).sum(axis=1)
    for _ in range(iters):
        xn = proj(y - (2 / L) * Wp(y))
        fn = (Wp(xn) * xn).sum(axis=1)
        tn = (1 + np.sqrt(1 + 4 * t * t)) / 2
        bad = fn > fx
        y = np.where(bad[:, None], xn, xn + ((t - 1) / tn)[:, None] * (xn - x))
        t = np.where(bad, 1.0, tn)
        x, fx = xn, fn
    return x, fx


def block(idx, M1):
    D = DIG[idx]
    out = np.ones((len(idx), len(idx)))
    for k in range(n):
        out *= M1[D[:, k][:, None], D[:, k][None, :]]
    return out


def adj_block(idx):
    D = DIG[idx]
    return sum(A7[D[:, k][:, None], D[:, k][None, :]] for k in range(n))


def kkt_refine(p, maxit=4000):
    S = set(np.flatnonzero(p > 1e-11).tolist())
    for _ in range(maxit):
        idx = np.array(sorted(S))
        z = np.linalg.solve(block(idx, W1), np.ones(len(idx)))
        if z.sum() <= 0:
            return None
        ps, m = z / z.sum(), 1 / z.sum()
        if ps.min() < -1e-13:
            S.discard(int(idx[np.argmin(ps)]))
            continue
        full = np.zeros(N)
        full[idx] = np.maximum(ps, 0)
        sl = Wp(full[None, :])[0] - m
        sl[idx] = np.inf
        if sl.min() < -1e-12:
            S.add(int(np.argmin(sl)))
            continue
        return full, m, idx
    return None


def c1(p):
    S = np.flatnonzero(p > 0)
    ps, Ws, As = p[S], block(S, W1), adj_block(S)
    m = ps @ Ws @ ps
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
    M = sq[:, None] * block(S, W1) * sq[None, :] / (p[S] @ block(S, W1) @ p[S])
    Q, _ = np.linalg.qr(np.column_stack([sq, np.eye(len(S))[:, :len(S) - 1]]))
    return float(np.linalg.eigvalsh(Q[:, 1:].T @ M @ Q[:, 1:])[0])


def structure(p):
    tags = []
    for a, b in ((343, 49), (49, 343), (2401, 7), (7, 2401)):
        sv = np.linalg.svd(p.reshape(a, b), compute_uv=False)
        if sv[1] < 1e-9 * sv[0]:
            tags.append('product split %d|%d' % (a, b))
    return ', '.join(tags) or 'non-product in the tested coordinate splits'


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
P32 = np.kron(p3, p2)
P221 = np.kron(np.kron(p2, p2), p1)
m32, m221 = (Wp(P32[None])[0] @ P32), (Wp(P221[None])[0] @ P221)
c32 = c1(P32)
m2 = p2 @ W2 @ p2
assert abs(m32 - 2218112 / 77998197 * m2) < 1e-15 and abs(c32[0] - (0.3959177195645597 + 0.260627141)) < 1e-6, (m32, c32)
log = {'m_pstar_x_p2': m32, 'C1_pstar_x_p2': c32[0], 'm_p2_p2_p1': m221, 'C1_p2_p2_p1': c1(P221)[0], 'runs': []}
print('baselines: p*xp2 m=%.12f C1=%.6f | p2xp2xp1 m=%.12f C1=%.6f' % (m32, c32[0], m221, log['C1_p2_p2_p1']), flush=True)


def kicks(base, B):
    sig = rng.uniform(0.3, 2.5, B)[:, None]
    K = base[None, :] * np.exp(sig * rng.standard_normal((B, N))) + rng.uniform(0, 3e-5, (B, 1)) * (rng.random((B, N)) < 0.03)
    return K / K.sum(axis=1, keepdims=True)


finals = []
plan = [('kicks of p*xp2', lambda: kicks(P32, 64)), ('kicks of p*xp2', lambda: kicks(P32, 64)),
        ('kicks of p2xp2xp1', lambda: kicks(P221, 64)), ('Dirichlet(0.3)', lambda: rng.dirichlet(np.full(N, 0.3), 64))]
for name, gen in plan:
    t0 = time.time()
    P, f = fista(gen(), 8000)
    finals.append(P)
    log['runs'].append({'seeds': name, 'min_m': float(f.min()), 'below_pstar_x_p2': int((f < m32 - 1e-13).sum()), 'seconds': round(time.time() - t0)})
    print(log['runs'][-1], flush=True)

P = np.vstack(finals)
fv = (Wp(P) * P).sum(axis=1)
seen, pts = set(), []
for b in np.argsort(fv)[:60]:
    r = kkt_refine(P[b])
    if r is None:
        continue
    full, m, idx = r
    key = round(m, 13)
    if key in seen:
        continue
    seen.add(key)
    pts.append((m, full, idx))
pts.sort(key=lambda t: t[0])
top = []
for m, full, idx in pts[:6]:
    C, Th = c1(full)
    top.append({'m': float(m), 'm_minus_m_pstar_x_p2': float(m - m32), 'support': len(idx), 'C1': float(C), 'Theta': float(Th),
                'lambda_min_K_T': lam_min(full), 'structure': structure(full),
                'support_idx': idx.tolist() if m < m32 - 1e-13 else None})
    print({k: v for k, v in top[-1].items() if k != 'support_idx'}, flush=True)
log.update(lowest=top, n_distinct=len(pts), n_below_pstar_x_p2=sum(1 for t in pts if t[0] < m32 - 1e-13))
OUT.write_text(json.dumps(log, indent=1) + '\n')
print('distinct KKT points:', len(pts), '| below p*xp2:', log['n_below_pstar_x_p2'], flush=True)
