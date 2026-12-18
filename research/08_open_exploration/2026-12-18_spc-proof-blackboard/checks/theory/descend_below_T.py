#!/usr/bin/env python3
"""Theory seat: kicked first-improvement C1 descent constrained to m <= T(s), from a given support, at a given s.
Moves: every single drop / add / swap of a support state (random order); accepted only if the active-set KKT point is a
strict local minimiser (lambda_min(K_T) > 1e-9), has m <= T(s) and lowers C1.  After convergence, `kicks` random 3-swap
restarts.  T(s) = m1(s) m2(s) with m2 the recorded n = 2 branch (S20).  Float64; any C1 <= 0 must be confirmed exactly.
Usage: descend_below_T.py point.json out.json s steps kicks [seed]
"""
import itertools
import json
import sys
import time
from pathlib import Path

import numpy as np

with open(sys.argv[1]) as fh:
    SUP0 = json.load(fh)['support']
OUT = Path(sys.argv[2])
s = float(sys.argv[3])
STEPS, KICKS = int(sys.argv[4]), int(sys.argv[5])
rng = np.random.default_rng(int(sys.argv[6]) if len(sys.argv) > 6 else 5)
A7 = np.zeros((7, 7))
for i in range(7):
    A7[i, (i + 1) % 7] = A7[i, (i - 1) % 7] = 1
ONES = np.ones((7, 7))
ADJ = sum(np.kron(np.kron(A7 if k == 0 else ONES, A7 if k == 1 else ONES), A7 if k == 2 else ONES) for k in range(3))
S20 = [0, 4, 5, 7, 9, 16, 17, 18, 20, 22, 23, 24, 27, 31, 33, 35, 36, 40, 44, 45]
W1 = np.eye(7) + s * A7
W2 = np.kron(W1, W1)
W = np.kron(W1, W2)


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


M1 = min(r[1] for r_ in range(1, 8) for S_ in itertools.combinations(range(7), r_) for r in [kkt(S_, W1, 7)] if r is not None)
T = M1 * kkt(S20, W2, 49)[1]


def stats(p):
    S = np.flatnonzero(p > 0)
    ps = p[S]
    Ws = W[np.ix_(S, S)]
    m = ps @ Ws @ ps
    Q = np.outer(ps, ps) * Ws / m
    a = ADJ[np.ix_(S, S)] * (Ws > 0)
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
    R, Do = 4 * Vh - 2 * Kuu, L - E * E
    return {'m_over_T': float(m / T), 'C1': float(R - Do), 'R': float(R), 'D_o': float(Do), 'lamT': lamT, 'k': len(S)}


def descend(sup):
    full, m, sup = kkt(sup, W)
    cur = stats(full)
    path, seen = [cur], {sup}
    for _ in range(STEPS):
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


t0 = time.time()
r0 = kkt(SUP0, W)
st0 = stats(r0[0])
print('s=%.4f T=%.10f start: m/T=%.6f C1=%.5f lamT=%.2e |S|=%d' % (s, T, st0['m_over_T'], st0['C1'], st0['lamT'], st0['k']), flush=True)
best_path, best_end = descend(r0[2])
print('  descent -> C1=%.5f (m/T=%.6f) in %d steps' % (best_path[-1]['C1'], best_path[-1]['m_over_T'], len(best_path) - 1), flush=True)
for kk in range(KICKS):
    base = set(best_end)
    for _ in range(3):
        base.discard(int(rng.choice(sorted(base))))
        base.add(int(rng.choice([j for j in range(343) if j not in base])))
    r = kkt(base, W)
    if r is None or r[1] > T or stats(r[0])['lamT'] <= 1e-9:
        continue
    p2, e2 = descend(r[2])
    print('  kick %d: start C1=%.5f -> %.5f (m/T=%.6f)' % (kk, p2[0]['C1'], p2[-1]['C1'], p2[-1]['m_over_T']), flush=True)
    if p2[-1]['C1'] < best_path[-1]['C1']:
        best_path, best_end = p2, e2
res = {'s': s, 'T': T, 'start': st0, 'best_end': best_path[-1], 'best_end_support': best_end, 'seconds': round(time.time() - t0)}
OUT.write_text(json.dumps(res, indent=1) + '\n')
print('BEST below-T C1 = %.5f at m/T = %.6f (|S|=%d) after %d kicks, %ds' % (best_path[-1]['C1'], best_path[-1]['m_over_T'],
                                                                               best_path[-1]['k'], KICKS, res['seconds']), flush=True)
