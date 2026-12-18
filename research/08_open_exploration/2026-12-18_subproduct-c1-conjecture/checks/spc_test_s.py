#!/usr/bin/env python3
"""Sub-product C1 conjecture (SPC) test at n=3, s=3/5.

SPC: every strict local KKT minimiser p of m_3 with m(p) <= T = m_1 * m_2 (the best product value) has C1(p) > 0.
Adversarial test: steepest-descent support-swap basin hopping on C1 over strict local KKT points, in two modes:
  FREE (no constraint on m; positive control: should reproduce C1 < 0, as W6_C1 did above the product line) and
  SUB  (only points with m <= T accepted).
Float64; C1 definitions of W4_C1N3 section 1. Any SUB point with C1 < 0 must be confirmed exactly.
"""
import json
import sys
import time
from pathlib import Path

import numpy as np

OUT = Path(sys.argv[1] if len(sys.argv) > 1 else 'spc_out.json')
rng = np.random.default_rng(353)
s = float(sys.argv[2]) if len(sys.argv) > 2 else 0.6
A7 = np.zeros((7, 7))
for i in range(7):
    A7[i, (i + 1) % 7] = A7[i, (i - 1) % 7] = 1
W1 = np.eye(7) + s * A7
W = np.kron(np.kron(W1, W1), W1)
ONES = np.ones((7, 7))
ADJ = sum(np.kron(np.kron(A7 if k == 0 else ONES, A7 if k == 1 else ONES), A7 if k == 2 else ONES) for k in range(3))
W2 = np.kron(W1, W1)
S20 = [0, 4, 5, 7, 9, 16, 17, 18, 20, 22, 23, 24, 27, 31, 33, 35, 36, 40, 44, 45]
z2 = np.linalg.solve(W2[np.ix_(S20, S20)], np.ones(20))
import itertools


def m1_of(s):
    best = np.inf
    for r in range(1, 8):
        for S_ in itertools.combinations(range(7), r):
            try:
                zz = np.linalg.solve(W1[np.ix_(S_, S_)], np.ones(r))
            except np.linalg.LinAlgError:
                continue
            if (zz <= 0).any():
                continue
            pp = np.zeros(7)
            pp[list(S_)] = zz / zz.sum()
            if (W1 @ pp >= 1 / zz.sum() - 1e-14).all():
                best = min(best, 1 / zz.sum())
    return best


M1 = m1_of(s)
def m2_branch():
    S = set(S20)
    for _ in range(200):
        idx = sorted(S)
        z = np.linalg.solve(W2[np.ix_(idx, idx)], np.ones(len(idx)))
        if z.min() < 0:
            S.discard(idx[int(np.argmin(z))])
            continue
        p = np.zeros(49)
        p[idx] = z / z.sum()
        sl = W2 @ p - 1 / z.sum()
        sl[idx] = np.inf
        if sl.min() < -1e-12:
            S.add(int(np.argmin(sl)))
            continue
        return 1 / z.sum()


M2 = m2_branch()                                      # n=2 branch value (active set from S20); global on [.5575,.6575]
T = M1 * M2                                           # best product value at n = 3
M3 = M1 ** 3


def kkt(S, maxit=300):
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
        full = np.zeros(343)
        full[idx] = np.maximum(ps, 0)
        sl = W @ full - m
        sl[idx] = np.inf
        if sl.min() < -1e-12:
            S.add(int(np.argmin(sl)))
            continue
        return full, m, tuple(idx.tolist()), sl
    return None


def c1(p):
    S = np.flatnonzero(p > 0)
    ps, Ws, As = p[S], W[np.ix_(S, S)], ADJ[np.ix_(S, S)]
    m = ps @ Ws @ ps
    Q = np.outer(ps, ps) * Ws / m
    h = (Ws * As) @ ps / m
    E = (Q * As).sum()
    Vh = (ps * (h - E) ** 2).sum()
    R = As - h[:, None] - h[None, :] + E
    return 2 * Vh + E - (Q * R * R).sum()


def lam_min(p):
    S = np.flatnonzero(p > 0)
    sq = np.sqrt(p[S])
    M = sq[:, None] * W[np.ix_(S, S)] * sq[None, :] / (p @ W @ p)
    Q, _ = np.linalg.qr(np.column_stack([sq, np.eye(len(S))[:, :len(S) - 1]]))
    return float(np.linalg.eigvalsh(Q[:, 1:].T @ M @ Q[:, 1:])[0])


def proj(V):
    U = -np.sort(-V, axis=1)
    css = np.cumsum(U, axis=1) - 1
    k = np.arange(1, V.shape[1] + 1)
    rho = V.shape[1] - 1 - np.argmax((U - css / k > 0)[:, ::-1], axis=1)
    th = css[np.arange(V.shape[0]), rho] / (rho + 1)
    return np.maximum(V - th[:, None], 0)


def fista(P, iters):
    L = 2 * (1 + 2 * s) ** 3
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
    return x


t0 = time.time()
starts = [rng.dirichlet(np.ones(343), 1024), rng.dirichlet(np.full(343, 0.3), 1024)]
R = np.zeros((1024, 343))
for b in range(1024):
    R[b, rng.choice(343, rng.integers(40, 141), replace=False)] = 1
starts.append(R / R.sum(axis=1, keepdims=True))
S87 = [9, 11, 22, 33, 34, 38, 45, 47, 49, 54, 55, 60, 61, 62, 69, 71, 73, 74, 78, 82, 83, 84, 85, 96, 100, 113, 120, 122,
       127, 129, 136, 151, 152, 153, 160, 164, 165, 171, 173, 174, 175, 176, 178, 187, 189, 194, 195, 204, 209, 211, 227, 238,
       240, 253, 254, 255, 257, 262, 264, 266, 267, 271, 272, 273, 274, 278, 279, 289, 290, 291, 293, 301, 302, 303, 306, 313,
       318, 320, 321, 325, 327, 328, 330, 337, 338, 339, 342]
pstar = kkt(S87)[0]
K = pstar[None, :] * np.exp(rng.uniform(0.3, 2.5, (2048, 1)) * rng.standard_normal((2048, 343))) + rng.uniform(0, 3e-3, (2048, 1)) * (rng.random((2048, 343)) < 0.06)
starts.append(K / K.sum(axis=1, keepdims=True))
P = fista(np.vstack(starts), 4000)
pool = {}
for p in P:
    r = kkt(np.flatnonzero(p > 1e-9))
    if r is None or r[2] in pool:
        continue
    full, m, sup, _ = r
    lm = lam_min(full)
    if lm > 1e-9:
        pool[sup] = (m, c1(full), lm)
print('pool: %d strict local KKT points, %d below T=%.10f, %.0fs' % (len(pool), sum(v[0] <= T for v in pool.values()), T, time.time() - t0), flush=True)


S65 = (10, 20, 22, 23, 29, 30, 34, 39, 43, 45, 48, 54, 57, 59, 61, 64, 73, 74, 79, 98, 108, 117, 118, 127, 131, 132, 137, 139,
       140, 142, 152, 162, 171, 172, 176, 178, 193, 194, 196, 205, 207, 214, 216, 227, 229, 231, 240, 258, 266, 268, 275, 276,
       278, 280, 281, 283, 290, 292, 300, 301, 302, 304, 306, 319, 337)


VISITED = []


def descend(sup, sub, steps=60):
    """First-improvement descent on C1 over the full single drop/add/swap neighbourhood, random order."""
    full, m, sup, sl = kkt(sup)
    cur = c1(full)
    path, seen = [(len(sup), m, cur)], {sup}
    for _ in range(steps):
        inside = list(sup)
        outside = [j for j in range(343) if j not in set(sup)]
        moves = [(i, None) for i in inside] + [(None, j) for j in outside] + [(i, j) for i in inside for j in outside]
        improved = False
        for k in rng.permutation(len(moves)):
            i, j = moves[k]
            c = set(sup)
            if i is not None:
                c.discard(i)
            if j is not None:
                c.add(j)
            rr = kkt(c)
            if rr is None or rr[2] in seen:
                continue
            seen.add(rr[2])
            f2, m2, s2, sl2 = rr
            if sub and m2 > T:
                continue
            v = c1(f2)
            if v < cur - 1e-12 and lam_min(f2) > 1e-9:
                cur, full, m, sup, sl = v, f2, m2, s2, sl2
                path.append((len(sup), m, cur))
                VISITED.append((m, cur))
                improved = True
                break
        if not improved:
            break
    return {'start': path[0], 'end': path[-1], 'steps': len(path) - 1, 'path': path, 'end_support': list(sup)}


def hop(sup, kicks=4):
    best = descend(sup, True)
    for _ in range(kicks):
        base = set(best['end_support'])
        for _ in range(3):
            base.discard(int(rng.choice(sorted(base))))
            base.add(int(rng.choice([j for j in range(343) if j not in base])))
        r = kkt(base)
        if r is None or r[1] > T or lam_min(r[0]) <= 1e-9:
            continue
        e = descend(r[2], True)
        if e['end'][2] < best['end'][2]:
            best = e
    return best


order = sorted(pool.items(), key=lambda kv: kv[1][1])
S62 = (3, 18, 20, 29, 30, 34, 38, 39, 43, 48, 54, 57, 59, 64, 67, 73, 74, 98, 108, 117, 118, 127, 131, 132, 137, 139, 140,
       142, 143, 152, 162, 171, 176, 178, 193, 194, 196, 205, 207, 214, 216, 218, 229, 231, 240, 258, 266, 268, 275, 276, 278,
       280, 290, 292, 295, 300, 302, 305, 307, 310, 319, 337)
free_starts = [S62, S65]
sub_starts = [k for k, v in order if v[0] <= T][:16]
log = {'s': s, 'm1': M1, 'm2_branch': M2, 'T_best_product': T, 'm1_cubed': M3, 'pool_size': len(pool), 'pool_below_T': int(sum(v[0] <= T for v in pool.values())),
       'pool_min_C1_all': float(order[0][1][1]),
       'pool_min_C1_below_T': float(min((v[1] for v in pool.values() if v[0] <= T), default=float('nan'))),
       'free': [], 'sub': []}
for name, starts_, sub in (('free', free_starts, False), ('sub', sub_starts, True)):
    for k in starts_:
        t1 = time.time()
        e = hop(k) if sub else descend(k, sub)
        log[name].append(e)
        print('%s start C1=%.6f m=%.8f -> end C1=%.6f m=%.8f |S|=%d steps=%d (%.0fs)' % (name.upper(), e['start'][2], e['start'][1],
              e['end'][2], e['end'][1], e['end'][0], e['steps'], time.time() - t1), flush=True)
pts = [(v[0], v[1]) for v in pool.values()] + VISITED
edges = np.linspace(min(p[0] for p in pts), max(p[0] for p in pts), 25)
log['envelope_min_C1_by_m'] = [[float(edges[i]), float(edges[i + 1]), float(min((c for m_, c in pts if edges[i] <= m_ <= edges[i + 1]), default=float('nan')))]
                               for i in range(24)]
log['pool_points'] = [[float(v[0]), float(v[1]), len(k)] for k, v in pool.items()]
log['free_min_C1'] = min(e['end'][2] for e in log['free'])
log['sub_min_C1'] = min(e['end'][2] for e in log['sub']) if log['sub'] else None
log['seconds'] = round(time.time() - t0)
OUT.write_text(json.dumps(log, indent=1, default=float) + '\n')
print('FREE min C1 %.6f | SUB min C1 %s | %ds' % (log['free_min_C1'], log['sub_min_C1'], log['seconds']), flush=True)
