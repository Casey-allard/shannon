#!/usr/bin/env python3
"""Theory seat: use minimisers of the Lagrangian-modified StQPs as seeds for SPC counterexample search.

For (lam, e0), M = W - lam (s^2 W'' - 2 e0 s W') rewards conflict over-dispersion.  Its minimisers (multistart projected
gradient + active-set KKT on M) can sit below the product line T with large over-dispersion D_o = Var_q(a) - E.
Each seed is moved to a strict local minimiser of the ORIGINAL problem (projected-gradient descent on W warm-started
at the seed, then active-set KKT on W), and a first-improvement C1 descent over the full single drop/add/swap
neighbourhood is run, accepting only strict local minimisers (lambda_min(K_T) > 1e-9) with m <= T.
Float64 throughout; any point with m <= T and C1 <= 0 must then be confirmed exactly (exact_identity_check.py style).
Usage: lagrangian_seed_hunt.py out.json [s] [lam:e0,lam:e0,...] [descent_steps] [kicks]
"""
import itertools
import json
import sys
import time
from pathlib import Path

import numpy as np

OUT = Path(sys.argv[1] if len(sys.argv) > 1 else 'lagrangian_seed_hunt_out.json')
s = float(sys.argv[2]) if len(sys.argv) > 2 else 0.6
PAIRS = [tuple(float(v) for v in t.split(':')) for t in sys.argv[3].split(',')] if len(sys.argv) > 3 else [(0.03, 0.65)]
STEPS = int(sys.argv[4]) if len(sys.argv) > 4 else 8
rng = np.random.default_rng(11)
A7 = np.zeros((7, 7))
for i in range(7):
    A7[i, (i + 1) % 7] = A7[i, (i - 1) % 7] = 1
W1 = np.eye(7) + s * A7
W2 = np.kron(W1, W1)
W = np.kron(W1, W2)
ONES = np.ones((7, 7))
AA = sum(np.kron(np.kron(A7 if k == 0 else ONES, A7 if k == 1 else ONES), A7 if k == 2 else ONES) for k in range(3)) * (W > 0)


def kkt(S, Wm, N=343, maxit=400):
    S = set(S)
    for _ in range(maxit):
        if not S:
            return None
        idx = np.array(sorted(S))
        try:
            z = np.linalg.solve(Wm[np.ix_(idx, idx)], np.ones(len(idx)))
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
        sl = Wm @ full - m
        sl[idx] = np.inf
        if sl.min() < -1e-12:
            S.add(int(np.argmin(sl)))
            continue
        return full, m, tuple(idx.tolist())
    return None


def m1_value():
    best = np.inf
    for r in range(1, 8):
        for S_ in itertools.combinations(range(7), r):
            r_ = kkt(S_, W1, 7)
            if r_ is not None:
                best = min(best, r_[1])
    return best


S20 = [0, 4, 5, 7, 9, 16, 17, 18, 20, 22, 23, 24, 27, 31, 33, 35, 36, 40, 44, 45]
T = m1_value() * kkt(S20, W2, 49)[1]


def stats(p):
    S = np.flatnonzero(p > 0)
    ps = p[S]
    Ws = W[np.ix_(S, S)]
    m = ps @ Ws @ ps
    Q = np.outer(ps, ps) * Ws / m
    a = AA[np.ix_(S, S)]
    E = (Q * a).sum()
    L = (Q * a * (a - 1)).sum()
    h = (Ws * a) @ ps / m
    u = h - E
    Vh = (ps * u * u).sum()
    Kuu = (ps * u * ((Ws * ps[None, :] / m) @ u)).sum()
    sq = np.sqrt(ps)
    Msym = sq[:, None] * Ws * sq[None, :] / m
    Qb, _ = np.linalg.qr(np.column_stack([sq, np.eye(len(S))[:, :len(S) - 1]]))
    lamT = float(np.linalg.eigvalsh(Qb[:, 1:].T @ Msym @ Qb[:, 1:])[0])
    R = 4 * Vh - 2 * Kuu
    Do = L - E * E
    q3 = float((Q * (a == 3)).sum())
    return {'m_over_T': float(m / T), 'C1': float(R - Do), 'D_o': float(Do), 'R': float(R), 'E': float(E), 'q3': q3,
            'lamT': lamT, 'k': len(S)}


def proj(V):
    U = -np.sort(-V, axis=1)
    css = np.cumsum(U, axis=1) - 1
    k = np.arange(1, V.shape[1] + 1)
    rho = V.shape[1] - 1 - np.argmax((U - css / k > 0)[:, ::-1], axis=1)
    th = css[np.arange(V.shape[0]), rho] / (rho + 1)
    return np.maximum(V - th[:, None], 0)


def fista(P, M, iters):
    Lc = 2 * np.abs(M).sum(1).max()
    x, y, t = P.copy(), P.copy(), np.ones(len(P))
    fx = ((x @ M) * x).sum(axis=1)
    for _ in range(iters):
        xn = proj(y - (2 / Lc) * (y @ M))
        fn = ((xn @ M) * xn).sum(axis=1)
        tn = (1 + np.sqrt(1 + 4 * t * t)) / 2
        bad = fn > fx
        y = np.where(bad[:, None], xn, xn + ((t - 1) / tn)[:, None] * (xn - x))
        t = np.where(bad, 1.0, tn)
        x, fx = xn, fn
    return x


def descend(sup, steps):
    full, m, sup = kkt(sup, W)
    cur = stats(full)
    path, seen = [cur], {sup}
    for _ in range(steps):
        inside = list(sup)
        outside = [j for j in range(343) if j not in set(sup)]
        moves = [(i, None) for i in inside] + [(None, j) for j in outside] + [(i, j) for i in inside for j in outside]
        improved = False
        for kk in rng.permutation(len(moves)):
            i, j = moves[kk]
            c = set(sup)
            if i is not None:
                c.discard(i)
            if j is not None:
                c.add(j)
            rr = kkt(c, W)
            if rr is None or rr[2] in seen:
                continue
            seen.add(rr[2])
            if rr[1] > T:
                continue
            st = stats(rr[0])
            if st['lamT'] > 1e-9 and st['C1'] < cur['C1'] - 1e-12:
                cur, sup = st, rr[2]
                path.append(cur)
                improved = True
                break
        if not improved:
            break
    return path, list(sup)


S87 = [9, 11, 22, 33, 34, 38, 45, 47, 49, 54, 55, 60, 61, 62, 69, 71, 73, 74, 78, 82, 83, 84, 85, 96, 100, 113, 120, 122,
       127, 129, 136, 151, 152, 153, 160, 164, 165, 171, 173, 174, 175, 176, 178, 187, 189, 194, 195, 204, 209, 211, 227, 238,
       240, 253, 254, 255, 257, 262, 264, 266, 267, 271, 272, 273, 274, 278, 279, 289, 290, 291, 293, 301, 302, 303, 306, 313,
       318, 320, 321, 325, 327, 328, 330, 337, 338, 339, 342]
S62 = [3, 18, 20, 29, 30, 34, 38, 39, 43, 48, 54, 57, 59, 64, 67, 73, 74, 98, 108, 117, 118, 127, 131, 132, 137, 139, 140,
       142, 143, 152, 162, 171, 176, 178, 193, 194, 196, 205, 207, 214, 216, 218, 229, 231, 240, 258, 266, 268, 275, 276, 278,
       280, 290, 292, 295, 300, 302, 305, 307, 310, 319, 337]
seeds = [kkt(S87, W)[0], kkt(S62, W)[0]]
t0 = time.time()
log = {'s': s, 'T': T, 'runs': []}
for lam, e0 in PAIRS:
    M = W * (1 - lam * AA * (AA - 1 - 2 * e0))
    starts = [rng.dirichlet(np.ones(343), 384)]
    Rr = np.zeros((384, 343))
    for b in range(384):
        Rr[b, rng.choice(343, rng.integers(40, 141), replace=False)] = 1
    starts.append(Rr / Rr.sum(1, keepdims=True))
    for sd in seeds:
        Kk = sd[None, :] * np.exp(rng.uniform(0.3, 2.0, (256, 1)) * rng.standard_normal((256, 343))) \
            + rng.uniform(0, 3e-3, (256, 1)) * (rng.random((256, 343)) < 0.06)
        starts.append(Kk / Kk.sum(1, keepdims=True))
    P = fista(np.vstack(starts), M, 2500)
    vals = ((P @ M) * P).sum(1)
    cands = []
    for i in np.argsort(vals)[:60]:
        r = kkt(np.flatnonzero(P[i] > 1e-9), M)
        if r is not None and r[2] not in [c[2] for c in cands]:
            cands.append(r)
    cands.sort(key=lambda r: r[1])
    for rank, (pM, muM, supM) in enumerate(cands[:4]):
        # seed statistics measured with the ORIGINAL W (seed is not a W-KKT point)
        m_seed = pM @ W @ pM
        # move to a strict local minimiser of W: projected-gradient descent on W from the seed, then active set on W
        pW = fista(pM[None, :], W, 3000)[0]
        rW = kkt(np.flatnonzero(pW > 1e-9), W)
        rS = kkt(supM, W)                                   # also: active set on W directly from the seed support
        out = {'lam': lam, 'e0': e0, 'rank': rank, 'mu_over_T': float(muM / T), 'seed_m_over_T': float(m_seed / T),
               'seed_support': list(supM)}
        for tag, rr in (('from_descent', rW), ('from_support', rS)):
            if rr is None:
                out[tag] = None
                continue
            st = stats(rr[0])
            st['support'] = list(rr[2])
            out[tag] = st
            print('lam=%.3f e0=%.2f seed#%d (seed m/T=%.5f): W-KKT %s: m/T=%.6f C1=%+.4f D_o=%.4f R=%.4f q3=%.4f lamT=%.1e |S|=%d  %.0fs' % (
                lam, e0, rank, m_seed / T, tag, st['m_over_T'], st['C1'], st['D_o'], st['R'], st['q3'], st['lamT'], st['k'],
                time.time() - t0), flush=True)
        log['runs'].append(out)
        OUT.write_text(json.dumps(log, default=float) + '\n')
# C1 descent below T from every distinct below-T strict local W-minimiser reached
starts_d = {}
for o in log['runs']:
    for tag in ('from_descent', 'from_support'):
        st = o.get(tag)
        if st and st['m_over_T'] <= 1 and st['lamT'] > 1e-9:
            starts_d[tuple(st['support'])] = st
log['descents'] = []
KICKS = int(sys.argv[5]) if len(sys.argv) > 5 else 0


def hop(sup, steps, kicks):
    path, end = descend(sup, steps)
    for _ in range(kicks):
        base = set(end)
        for _ in range(3):
            base.discard(int(rng.choice(sorted(base))))
            base.add(int(rng.choice([j for j in range(343) if j not in base])))
        r = kkt(base, W)
        if r is None or r[1] > T or stats(r[0])['lamT'] <= 1e-9:
            continue
        p2, e2 = descend(r[2], steps)
        if p2[-1]['C1'] < path[-1]['C1']:
            path, end = path + p2, e2
    return path, end


for sup, st in sorted(starts_d.items(), key=lambda kv: kv[1]['C1'])[:4]:
    t1 = time.time()
    path, end = hop(sup, STEPS, KICKS)
    log['descents'].append({'start': path[0], 'end': path[-1], 'steps': len(path) - 1, 'end_support': end})
    print('DESCENT below T: C1 %.4f (D_o %.4f R %.4f) -> %.4f (D_o %.4f R %.4f, m/T=%.6f, q3=%.4f) in %d steps, %.0fs' % (
        path[0]['C1'], path[0]['D_o'], path[0]['R'], path[-1]['C1'], path[-1]['D_o'], path[-1]['R'], path[-1]['m_over_T'],
        path[-1]['q3'], len(path) - 1, time.time() - t1), flush=True)
    OUT.write_text(json.dumps(log, default=float) + '\n')
log['seconds'] = round(time.time() - t0)
OUT.write_text(json.dumps(log, default=float) + '\n')
