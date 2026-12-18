#!/usr/bin/env python3
"""Theory seat: test of the two-lemma split of SPC at n = 3.

C1 = S_self - X  (exact identity, see c1_decomp.py), with
  S_self = 4 Var_p(h) - 2 <u,Ku>_p + sum_i E_i^2 > 0   and   X = 2 sum_{i<j} Cov_q(a_i, a_j).
Split architecture:  SPC  <=  [Lemma A: m <= T => X <= x*]  and  [Lemma B: m <= T => S_self >= sigma*]  with x* < sigma*.
Test 1 (known points): a FISTA multistart pool of strict local KKT minimisers; report max X and min S_self below T,
        and the same above T (the C1 < 0 witness has X = 0.3821 > S_self = 0.3800).
Test 2 (adversarial): first-improvement descent over the full single drop/add/swap neighbourhood, restricted to strict
        local minimisers with m <= T, separately maximising X and minimising S_self.
Also reports the approximate-tensorisation constant  delta = X / sum_i Var_q(a_i)  and lambda_max of Corr_q(a_1,a_2,a_3).
Usage: lemma_split_test.py out.json [s] [chains] [maxsteps]
"""
import itertools
import json
import sys
import time
from pathlib import Path

import numpy as np

OUT = Path(sys.argv[1] if len(sys.argv) > 1 else 'lemma_split_out.json')
s = float(sys.argv[2]) if len(sys.argv) > 2 else 0.6
CHAINS = int(sys.argv[3]) if len(sys.argv) > 3 else 6
MAXSTEPS = int(sys.argv[4]) if len(sys.argv) > 4 else 12
rng = np.random.default_rng(20261218)
A7 = np.zeros((7, 7))
for i in range(7):
    A7[i, (i + 1) % 7] = A7[i, (i - 1) % 7] = 1
W1 = np.eye(7) + s * A7
W2 = np.kron(W1, W1)
W = np.kron(W1, W2)
ONES = np.ones((7, 7))
ADJ = np.array([np.kron(np.kron(A7 if k == 0 else ONES, A7 if k == 1 else ONES), A7 if k == 2 else ONES) for k in range(3)])


def kkt(S, Wm=W, N=343, maxit=400):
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
M1 = m1_value()
M2 = kkt(S20, W2, 49)[1]
T = M1 * M2


def stats(p):
    S = np.flatnonzero(p > 0)
    ps = p[S]
    Ws = W[np.ix_(S, S)]
    m = ps @ Ws @ ps
    Q = np.outer(ps, ps) * Ws / m
    A = ADJ[:, S][:, :, S]
    E_i = np.einsum('xy,ixy->i', Q, A)
    h_i = np.einsum('xy,ixy,y->ix', Ws, A, ps) / m
    u = (h_i - E_i[:, None]).sum(0)
    Vh = (ps * u * u).sum()
    Kuu = (ps * u * ((Ws * ps[None, :] / m) @ u)).sum()
    PQ = np.einsum('xy,ixy,jxy->ij', Q, A, A)
    cov = PQ - np.outer(E_i, E_i)
    X = 2 * (cov[0, 1] + cov[0, 2] + cov[1, 2])
    S_self = 4 * Vh - 2 * Kuu + (E_i ** 2).sum()
    var_i = np.diag(cov)
    sd = np.sqrt(np.maximum(var_i, 1e-300))
    lam_corr = float(np.linalg.eigvalsh(cov / np.outer(sd, sd))[-1])
    sq = np.sqrt(ps)
    Msym = sq[:, None] * Ws * sq[None, :] / m
    Qb, _ = np.linalg.qr(np.column_stack([sq, np.eye(len(S))[:, :len(S) - 1]]))
    lamT = float(np.linalg.eigvalsh(Qb[:, 1:].T @ Msym @ Qb[:, 1:])[0])
    a = A.sum(0)
    q3 = float((Q * (a == 3)).sum())
    return {'m': float(m), 'C1': float(S_self - X), 'S_self': float(S_self), 'X': float(X), 'Vh': float(Vh), 'Kuu': float(Kuu),
            'E': float(E_i.sum()), 'delta': float(X / var_i.sum()), 'lam_corr': lam_corr, 'q3': q3, 'lamT': lamT, 'k': len(S)}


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
S87 = [9, 11, 22, 33, 34, 38, 45, 47, 49, 54, 55, 60, 61, 62, 69, 71, 73, 74, 78, 82, 83, 84, 85, 96, 100, 113, 120, 122,
       127, 129, 136, 151, 152, 153, 160, 164, 165, 171, 173, 174, 175, 176, 178, 187, 189, 194, 195, 204, 209, 211, 227, 238,
       240, 253, 254, 255, 257, 262, 264, 266, 267, 271, 272, 273, 274, 278, 279, 289, 290, 291, 293, 301, 302, 303, 306, 313,
       318, 320, 321, 325, 327, 328, 330, 337, 338, 339, 342]
pstar = kkt(S87)[0]
starts = [rng.dirichlet(np.ones(343), 1024), rng.dirichlet(np.full(343, 0.3), 1024)]
R = np.zeros((1024, 343))
for b in range(1024):
    R[b, rng.choice(343, rng.integers(40, 141), replace=False)] = 1
starts.append(R / R.sum(axis=1, keepdims=True))
Kk = pstar[None, :] * np.exp(rng.uniform(0.3, 2.5, (2048, 1)) * rng.standard_normal((2048, 343))) \
    + rng.uniform(0, 3e-3, (2048, 1)) * (rng.random((2048, 343)) < 0.06)
starts.append(Kk / Kk.sum(axis=1, keepdims=True))
P = fista(np.vstack(starts), 4000)
pool = {}
for p in P:
    r = kkt(np.flatnonzero(p > 1e-9))
    if r is None or r[2] in pool:
        continue
    st = stats(r[0])
    if st['lamT'] > 1e-9:
        pool[r[2]] = st
below = {k: v for k, v in pool.items() if v['m'] <= T}
above = {k: v for k, v in pool.items() if v['m'] > T}
print('s=%.4f T=%.10f pool %d strict local minimisers (%d below T), %.0fs' % (s, T, len(pool), len(below), time.time() - t0), flush=True)


def summ(d):
    if not d:
        return None
    vals = list(d.values())
    return {'n': len(vals), 'max_X': max(v['X'] for v in vals), 'min_S_self': min(v['S_self'] for v in vals),
            'min_C1': min(v['C1'] for v in vals), 'max_delta': max(v['delta'] for v in vals),
            'max_lam_corr': max(v['lam_corr'] for v in vals), 'max_q3': max(v['q3'] for v in vals)}


log = {'s': s, 'm1': M1, 'm2': M2, 'T': T, 'pool_below': summ(below), 'pool_above': summ(above),
       'pool': [[v['m'], v['C1'], v['S_self'], v['X'], v['q3'], v['delta'], v['k']] for v in pool.values()]}
print('pool below T:', log['pool_below'], flush=True)
print('pool above T:', log['pool_above'], flush=True)


def descend(sup, key, sign, steps):
    """First-improvement descent of sign*key over strict local minimisers with m <= T (full neighbourhood)."""
    full, m, sup = kkt(sup)
    cur = stats(full)
    path, seen = [(cur['k'], cur['m'], cur['C1'], cur['S_self'], cur['X'])], {sup}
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
            rr = kkt(c)
            if rr is None or rr[2] in seen:
                continue
            seen.add(rr[2])
            if rr[1] > T:
                continue
            st = stats(rr[0])
            if st['lamT'] > 1e-9 and sign * st[key] < sign * cur[key] - 1e-12:
                cur, sup = st, rr[2]
                path.append((cur['k'], cur['m'], cur['C1'], cur['S_self'], cur['X']))
                improved = True
                break
        if not improved:
            break
    return {'key': key, 'sign': sign, 'start': path[0], 'end': path[-1], 'steps': len(path) - 1, 'path': path,
            'end_support': list(sup), 'end_stats': cur}


log['adv'] = []
for key, sign in (('X', -1), ('S_self', +1)):
    order = sorted(below.items(), key=lambda kv: sign * kv[1][key])[:CHAINS]
    for sup, _ in order:
        t1 = time.time()
        e = descend(sup, key, sign, MAXSTEPS)
        log['adv'].append(e)
        print('%s %s: start (X=%.4f S_self=%.4f C1=%.4f) -> end (X=%.4f S_self=%.4f C1=%.4f m/T=%.6f) steps=%d %.0fs'
              % ('max' if sign < 0 else 'min', key, e['start'][4], e['start'][3], e['start'][2], e['end'][4], e['end'][3],
                 e['end'][2], e['end'][1] / T, e['steps'], time.time() - t1), flush=True)
        OUT.write_text(json.dumps(log, default=float) + '\n')
adv_X = [e for e in log['adv'] if e['key'] == 'X']
adv_S = [e for e in log['adv'] if e['key'] == 'S_self']
log['adv_max_X'] = max(e['end'][4] for e in adv_X)
log['adv_min_S_self'] = min(e['end'][3] for e in adv_S)
log['adv_min_C1_seen'] = min(min(pp[2] for pp in e['path']) for e in log['adv'])
log['seconds'] = round(time.time() - t0)
OUT.write_text(json.dumps(log, default=float) + '\n')
print('ADV: max X below T %.4f | min S_self below T %.4f | min C1 seen %.4f | %ds'
      % (log['adv_max_X'], log['adv_min_S_self'], log['adv_min_C1_seen'], log['seconds']), flush=True)
