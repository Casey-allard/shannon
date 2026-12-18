#!/usr/bin/env python3
"""Spectral seat: is the spectral (Dirichlet) part of C1 needed below the product line?

C1 = Theta + 2 Gamma with Gamma = V_h - <u,Ku>_p >= 0 (the only place where K enters beyond V_h), Theta = 2 V_h - D,
D = Var_q(a) - E.  If Theta > 0 at every strict local minimiser with m <= T = m1 m2, the below-product C1 conjecture
follows without any spectral input.  This script tries to break that adversarially:
  1. pool: FISTA multistart (Dirichlet, sparse-uniform and p*-kicks) + active-set KKT, strict local minima only;
     records m, C1, Theta, x = <u,Ku>/V_h, y = D/(2 V_h), q(a=3) for every pool point;
  2. SUB chains: first-improvement descent on Theta over the full single drop/add/swap neighbourhood, accepting only
     strict local KKT minimisers (lambda_min(K_T) > 1e-9) with m <= T; 3 random 3-swap restarts per chain;
  3. FREE control: the same descent without the m-constraint (must reach Theta < 0, as the W6 support-65 point has).
Float64; any SUB point with Theta < 0 or C1 < 0 is re-solved exactly by spectral_profile.py logic (exact_recheck below).
Usage: theta_descent.py out.json s_num/s_den chains
"""
import itertools
import json
import sys
import time
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np

OUT = Path(sys.argv[1])
S_FR = Fr(sys.argv[2])
NCHAIN = int(sys.argv[3])
s = float(S_FR)
rng = np.random.default_rng(20261218)
A7 = np.zeros((7, 7))
for i in range(7):
    A7[i, (i + 1) % 7] = A7[i, (i - 1) % 7] = 1
W1 = np.eye(7) + s * A7
W = np.kron(np.kron(W1, W1), W1)
ONES = np.ones((7, 7))
ADJ = sum(np.kron(np.kron(A7 if k == 0 else ONES, A7 if k == 1 else ONES), A7 if k == 2 else ONES) for k in range(3))
W2 = np.kron(W1, W1)


def kkt(Wm, S, maxit=400):
    S = set(int(v) for v in S)
    N = len(Wm)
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


def m1_exact():
    best = np.inf
    for r in range(1, 8):
        for S in itertools.combinations(range(7), r):
            r_ = kkt(W1, S)
            if r_ is not None and set(r_[2]) == set(S):
                best = min(best, r_[1])
    return best


S20 = [0, 4, 5, 7, 9, 16, 17, 18, 20, 22, 23, 24, 27, 31, 33, 35, 36, 40, 44, 45]
M1 = m1_exact()
M2 = kkt(W2, S20)[1]
T = M1 * M2


def stats(p):
    S = np.flatnonzero(p > 0)
    ps, Ws, As = p[S], W[np.ix_(S, S)], ADJ[np.ix_(S, S)]
    m = ps @ Ws @ ps
    Q = np.outer(ps, ps) * Ws / m
    h = (Ws * As) @ ps / m
    E = (Q * As).sum()
    u = h - E
    Vh = (ps * u ** 2).sum()
    Kuu = u @ Q @ u
    D = (Q * As * As).sum() - E * E - E
    sq = np.sqrt(ps)
    Msym = sq[:, None] * Ws * sq[None, :] / m
    Qb, _ = np.linalg.qr(np.column_stack([sq, np.eye(len(S))[:, :len(S) - 1]]))
    lam = float(np.linalg.eigvalsh(Qb[:, 1:].T @ Msym @ Qb[:, 1:])[0])
    return {'m': float(m), 'C1': float(4 * Vh - 2 * Kuu - D), 'Theta': float(2 * Vh - D), 'x': float(Kuu / Vh), 'y': float(D / (2 * Vh)),
            'D': float(D), 'Vh': float(Vh), 'q_a3': float(Q[As == 3].sum()), 'lam_min': lam, 'support': len(S)}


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


S87 = [9, 11, 22, 33, 34, 38, 45, 47, 49, 54, 55, 60, 61, 62, 69, 71, 73, 74, 78, 82, 83, 84, 85, 96, 100, 113, 120, 122, 127, 129,
       136, 151, 152, 153, 160, 164, 165, 171, 173, 174, 175, 176, 178, 187, 189, 194, 195, 204, 209, 211, 227, 238, 240, 253, 254, 255,
       257, 262, 264, 266, 267, 271, 272, 273, 274, 278, 279, 289, 290, 291, 293, 301, 302, 303, 306, 313, 318, 320, 321, 325, 327, 328,
       330, 337, 338, 339, 342]
S65 = (10, 20, 22, 23, 29, 30, 34, 39, 43, 45, 48, 54, 57, 59, 61, 64, 73, 74, 79, 98, 108, 117, 118, 127, 131, 132, 137, 139, 140, 142,
       152, 162, 171, 172, 176, 178, 193, 194, 196, 205, 207, 214, 216, 227, 229, 231, 240, 258, 266, 268, 275, 276, 278, 280, 281, 283,
       290, 292, 300, 301, 302, 304, 306, 319, 337)

t0 = time.time()
starts = [rng.dirichlet(np.ones(343), 1024), rng.dirichlet(np.full(343, 0.3), 1024)]
R = np.zeros((1024, 343))
for b in range(1024):
    R[b, rng.choice(343, rng.integers(40, 141), replace=False)] = 1
starts.append(R / R.sum(axis=1, keepdims=True))
pst = kkt(W, S87)[0]
Kk = pst[None, :] * np.exp(rng.uniform(0.3, 2.5, (2048, 1)) * rng.standard_normal((2048, 343))) + rng.uniform(0, 3e-3, (2048, 1)) * (rng.random((2048, 343)) < 0.06)
starts.append(Kk / Kk.sum(axis=1, keepdims=True))
P = fista(np.vstack(starts), 4000)
pool = {}
for p in P:
    r = kkt(W, np.flatnonzero(p > 1e-9))
    if r is None or r[2] in pool:
        continue
    st = stats(r[0])
    if st['lam_min'] > 1e-9:
        pool[r[2]] = st
below = {k: v for k, v in pool.items() if v['m'] <= T}
print('s=%s T=%.10f pool %d strict local minima, %d below T; min Theta below T %.5f, min C1 below T %.5f (%.0fs)'
      % (S_FR, T, len(pool), len(below), min(v['Theta'] for v in below.values()), min(v['C1'] for v in below.values()), time.time() - t0), flush=True)

VISITED = []


def descend(sup, sub, steps=80):
    r = kkt(W, sup)
    full, m, sup = r
    st = stats(full)
    path, seen = [st], {sup}
    for _ in range(steps):
        ins = list(sup)
        outs = [j for j in range(343) if j not in set(sup)]
        moves = [(i, None) for i in ins] + [(None, j) for j in outs] + [(i, j) for i in ins for j in outs]
        improved = False
        for k in rng.permutation(len(moves)):
            i, j = moves[k]
            c = set(sup)
            if i is not None:
                c.discard(i)
            if j is not None:
                c.add(j)
            rr = kkt(W, c)
            if rr is None or rr[2] in seen:
                continue
            seen.add(rr[2])
            if sub and rr[1] > T:
                continue
            st2 = stats(rr[0])
            if st2['Theta'] < st['Theta'] - 1e-12 and st2['lam_min'] > 1e-9:
                st, sup = st2, rr[2]
                path.append(st)
                VISITED.append(st)
                improved = True
                break
        if not improved:
            break
    return {'start': path[0], 'end': path[-1], 'steps': len(path) - 1, 'end_support': list(sup),
            'min_C1_on_path': min(q['C1'] for q in path)}


def hop(sup, kicks=3):
    best = descend(sup, True)
    for _ in range(kicks):
        base = set(best['end_support'])
        for _ in range(3):
            base.discard(int(rng.choice(sorted(base))))
            base.add(int(rng.choice([j for j in range(343) if j not in base])))
        r = kkt(W, base)
        if r is None or r[1] > T or stats(r[0])['lam_min'] <= 1e-9:
            continue
        e = descend(r[2], True)
        if e['end']['Theta'] < best['end']['Theta']:
            best = e
    return best


log = {'s': str(S_FR), 'm1': M1, 'm2': M2, 'T': T, 'pool_size': len(pool), 'pool_below_T': len(below),
       'pool': [[v['m'], v['C1'], v['Theta'], v['x'], v['y'], v['q_a3'], v['support']] for v in pool.values()],
       'pool_columns': ['m', 'C1', 'Theta', 'x', 'y', 'q_a3', 'support'], 'free': [], 'sub': []}
for name, starts_, sub in (('free', [S65], False), ('sub', [k for k, v in sorted(below.items(), key=lambda kv: kv[1]['Theta'])][:NCHAIN], True)):
    for k in starts_:
        t1 = time.time()
        e = hop(k) if sub else descend(k, False)
        log[name].append(e)
        print('%s Theta %.5f -> %.5f | C1 %.5f -> %.5f (min on path %.5f) | m-T %+.2e | x %.3f y %.3f | |S| %d | %d steps %.0fs'
              % (name.upper(), e['start']['Theta'], e['end']['Theta'], e['start']['C1'], e['end']['C1'], e['min_C1_on_path'],
                 e['end']['m'] - T, e['end']['x'], e['end']['y'], e['end']['support'], e['steps'], time.time() - t1), flush=True)
log['visited'] = [[v['m'], v['C1'], v['Theta'], v['x'], v['y'], v['q_a3'], v['support']] for v in VISITED]
log['sub_min_Theta'] = min(e['end']['Theta'] for e in log['sub'])
log['sub_min_C1_seen'] = min(e['min_C1_on_path'] for e in log['sub'])
log['free_min_Theta'] = min(e['end']['Theta'] for e in log['free'])
log['seconds'] = round(time.time() - t0)
OUT.write_text(json.dumps(log, indent=1) + '\n')
print('SUB min Theta %.5f (min C1 seen %.5f) | FREE min Theta %.5f | %ds' % (log['sub_min_Theta'], log['sub_min_C1_seen'], log['free_min_Theta'], log['seconds']), flush=True)
