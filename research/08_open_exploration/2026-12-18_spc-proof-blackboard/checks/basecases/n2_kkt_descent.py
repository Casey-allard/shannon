#!/usr/bin/env python3
"""n = 2: adversarial descent on C1 over ALL KKT points (any inertia: minimisers and saddles), float64.

A KKT point on support S: W_SS p = m 1, 1^T p = 1, p > 0 on S, (W p)_y >= m off S. No second-order condition.
First-improvement descent on C1 over the full single drop / add / swap neighbourhood (supports solved directly,
no active-set repair, so saddles are kept), from (a) every class in an n2_search output and (b) random KKT
supports found by FISTA from random starts. Reports the lowest C1 and Theta seen, split by inertia.
Usage: n2_kkt_descent.py s n2_search_out.json out.json
"""
import json
import sys
import time
from pathlib import Path

import numpy as np

s = float(sys.argv[1])
src = json.loads(Path(sys.argv[2]).read_text())['classes']
OUT = Path(sys.argv[3])
rng = np.random.default_rng(7)
A7 = np.zeros((7, 7))
for i in range(7):
    A7[i, (i + 1) % 7] = A7[i, (i - 1) % 7] = 1
W1 = np.eye(7) + s * A7
W = np.kron(W1, W1)
ADJ = np.kron(A7, np.ones((7, 7))) + np.kron(np.ones((7, 7)), A7)
N = 49


def direct(S):
    S = sorted(S)
    if not S:
        return None
    try:
        z = np.linalg.solve(W[np.ix_(S, S)], np.ones(len(S)))
    except np.linalg.LinAlgError:
        return None
    if abs(z.sum()) < 1e-12:
        return None
    p = np.zeros(N)
    p[S] = z / z.sum()
    if p[S].min() <= 1e-12:
        return None
    m = 1 / z.sum()
    if m <= 0:
        return None
    sl = W @ p - m
    sl[S] = np.inf
    if sl.min() < -1e-12:
        return None
    return p, m


def c1(p):
    S = np.flatnonzero(p > 0)
    ps, Ws, As = p[S], W[np.ix_(S, S)], ADJ[np.ix_(S, S)]
    m = ps @ Ws @ ps
    Q = np.outer(ps, ps) * Ws / m
    h = (Q * As).sum(axis=1) / ps
    E = (Q * As).sum()
    Vh = (ps * (h - E) ** 2).sum()
    R = As - h[:, None] - h[None, :] + E
    C1 = 2 * Vh + E - (Q * R * R).sum()
    Theta = 2 * Vh + E * E - (Q * As * (As - 1)).sum()
    return float(C1), float(Theta)


def inertia_neg(S):
    S = sorted(S)
    k = len(S)
    if k == 1:
        return 0
    B = np.linalg.qr(np.column_stack([np.ones(k), np.eye(k)[:, :k - 1]]))[0][:, 1:]
    ev = np.linalg.eigvalsh(B.T @ W[np.ix_(S, S)] @ B)
    return int((ev < -1e-10).sum())


seen = {}


def record(S, p, m):
    key = tuple(sorted(S))
    if key not in seen:
        C1, Th = c1(p)
        seen[key] = (m, C1, Th, inertia_neg(key))
    return seen[key]


def descend(S0, maxsteps=40):
    r = direct(S0)
    if r is None:
        return None
    cur = record(S0, *r)[1]
    S = set(S0)
    for _ in range(maxsteps):
        inside, outside = list(S), [j for j in range(N) if j not in S]
        moves = [(i, None) for i in inside] + [(None, j) for j in outside] + [(i, j) for i in inside for j in outside]
        improved = False
        for t in rng.permutation(len(moves)):
            i, j = moves[t]
            C = set(S)
            if i is not None:
                C.discard(i)
            if j is not None:
                C.add(j)
            rr = direct(C)
            if rr is None:
                continue
            val = record(C, *rr)[1]
            if val < cur - 1e-12:
                S, cur, improved = C, val, True
                break
        if not improved:
            break
    return cur


t0 = time.time()
starts = [c['support'] for c in src]
for c in src:
    descend(c['support'])
print('[%6.1fs] descents from %d classes; KKT points seen %d' % (time.time() - t0, len(src), len(seen)), flush=True)
# random KKT points: random support repaired by an active-set loop (drop most negative weight / add most
# violated state); the end point may be a saddle; then descend
def active_set(S, maxit=300):
    S = set(int(i) for i in S)
    for _ in range(maxit):
        idx = sorted(S)
        if not idx:
            return None
        try:
            z = np.linalg.solve(W[np.ix_(idx, idx)], np.ones(len(idx)))
        except np.linalg.LinAlgError:
            return None
        if z.sum() <= 0:
            return None
        ps = z / z.sum()
        if ps.min() <= 1e-12:
            S.discard(idx[int(np.argmin(ps))])
            continue
        p = np.zeros(N)
        p[idx] = ps
        sl = W @ p - 1 / z.sum()
        sl[idx] = np.inf
        if sl.min() < -1e-12:
            S.add(int(np.argmin(sl)))
            continue
        return idx
    return None


tries = 0
found = 0
while found < 400 and tries < 20000:
    tries += 1
    k = int(rng.integers(4, 40))
    S = active_set(rng.choice(N, k, replace=False))
    if S is None:
        continue
    found += 1
    descend(S)
print('[%6.1fs] + descents from %d random KKT supports (%d tries); KKT points seen %d'
      % (time.time() - t0, found, tries, len(seen)), flush=True)
vals = list(seen.values())
by = {}
for m, C1, Th, neg in vals:
    key = 'strict_or_psd' if neg == 0 else 'saddle'
    b = by.setdefault(key, dict(n=0, minC1=np.inf, minTheta=np.inf))
    b['n'] += 1
    b['minC1'] = min(b['minC1'], C1)
    b['minTheta'] = min(b['minTheta'], Th)
print(json.dumps(by, indent=1))
worst = sorted(seen.items(), key=lambda kv: kv[1][1])[:10]
for S, (m, C1, Th, neg) in worst:
    print('  C1=%+.6f Theta=%+.6f m=%.8f k=%d neg=%d' % (C1, Th, m, len(S), neg))
OUT.write_text(json.dumps(dict(s=s, summary=by, n_seen=len(seen),
                               worst=[dict(support=list(S), m=m, C1=C1, Theta=Th, n_negative_tangent=neg)
                                      for S, (m, C1, Th, neg) in worst]), indent=1))
