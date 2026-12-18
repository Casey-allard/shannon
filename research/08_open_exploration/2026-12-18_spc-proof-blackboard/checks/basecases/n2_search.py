#!/usr/bin/env python3
"""Base case n = 2: find every strict local minimiser of m_2(s) = min_p p^T (W_s (x) W_s) p we can (49 states).

Float64 search; every sign claim is re-checked exactly by n2_exact.py.
  Phase 1  multistart FISTA (Dirichlet starts at several concentrations + random-subset starts), each end point
           refined by an exact-support active-set KKT solve; kept if it is a strict local minimiser
           (all weights > 0, every off-support slack > 0, reduced tangent form positive definite).
  Phase 2  full support-swap closure: from every class found, every single drop / add / swap of one state is
           refined by the same active-set solve; new strict local minimisers are added; repeated to closure.
  Phase 3  kicks: random multiplicative kicks of every class, FISTA, refine; then Phase 2 again.
  Phase 4  (optional) every pair of simultaneous swaps from each of the lowest classes, then Phase 2 again.
Classes are taken up to the 392 symmetries (D7 x D7 and the coordinate swap).
Usage: n2_search.py s out.json [starts_per_family] [number of lowest classes for the 2-swap sweep]
"""
import itertools
import json
import sys
import time
from pathlib import Path

import numpy as np

s = float(sys.argv[1]) if len(sys.argv) > 1 else 0.6
OUT = Path(sys.argv[2] if len(sys.argv) > 2 else 'n2_out.json')
NST = int(sys.argv[3]) if len(sys.argv) > 3 else 3000
PAIRS = int(sys.argv[4]) if len(sys.argv) > 4 else 0
rng = np.random.default_rng(20261218)
N1, N = 7, 49
A7 = np.zeros((7, 7))
for i in range(7):
    A7[i, (i + 1) % 7] = A7[i, (i - 1) % 7] = 1
W1 = np.eye(7) + s * A7
W = np.kron(W1, W1)                                   # state index 7*x1 + x2
ONES = np.ones((7, 7))
A1 = np.kron(A7, ONES)                                # coordinate-1 adjacency indicator a_1(x, y)
A2 = np.kron(ONES, A7)
ADJ = A1 + A2                                         # a(x, y) = number of adjacent coordinates

# symmetry group: (D7 x D7) x swap, as permutations of the 49 states
d7 = []
for r in range(7):
    for sg in (1, -1):
        d7.append(np.array([(sg * x + r) % 7 for x in range(7)]))
PERM = []
for g1 in d7:
    for g2 in d7:
        for sw in (False, True):
            pm = np.empty(N, dtype=int)
            for x1 in range(7):
                for x2 in range(7):
                    y1, y2 = g1[x1], g2[x2]
                    if sw:
                        y1, y2 = y2, y1
                    pm[7 * x1 + x2] = 7 * y1 + y2
            PERM.append(pm)
PERM = np.array(PERM)
assert len({tuple(p) for p in PERM}) == 392
for pm in PERM[:: 7]:
    assert np.allclose(W[np.ix_(pm, pm)], W)


def canon(sup):
    arr = np.sort(PERM[:, list(sup)], axis=1)
    return min(map(tuple, arr.tolist()))


def kkt(S, maxit=400):
    S = set(int(i) for i in S)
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
        full = np.zeros(N)
        full[idx] = np.maximum(ps, 0)
        sl = W @ full - m
        sl[idx] = np.inf
        if sl.min() < -1e-12:
            S.add(int(np.argmin(sl)))
            continue
        return full, m, tuple(idx.tolist()), sl
    return None


def tangent_min(idx):
    """Smallest eigenvalue of the Euclidean reduced tangent form of W_SS (orthonormal basis of 1-perp)."""
    k = len(idx)
    if k == 1:
        return np.inf
    B = np.linalg.qr(np.column_stack([np.ones(k), np.eye(k)[:, :k - 1]]))[0][:, 1:]
    return float(np.linalg.eigvalsh(B.T @ W[np.ix_(idx, idx)] @ B)[0])


def lam_KT(p):
    S = np.flatnonzero(p > 0)
    if len(S) == 1:
        return np.inf
    sq = np.sqrt(p[S])
    M = sq[:, None] * W[np.ix_(S, S)] * sq[None, :] / (p @ W @ p)
    Q = np.linalg.qr(np.column_stack([sq, np.eye(len(S))[:, :len(S) - 1]]))[0]
    return float(np.linalg.eigvalsh(Q[:, 1:].T @ M @ Q[:, 1:])[0])


def stats(p):
    S = np.flatnonzero(p > 0)
    ps, Ws, As = p[S], W[np.ix_(S, S)], ADJ[np.ix_(S, S)]
    m = ps @ Ws @ ps
    Q = np.outer(ps, ps) * Ws / m
    h = (Ws * As) @ ps / m
    E = (Q * As).sum()
    Vh = (ps * (h - E) ** 2).sum()
    R = As - h[:, None] - h[None, :] + E
    C1 = 2 * Vh + E - (Q * R * R).sum()
    q11 = (Q * A1[np.ix_(S, S)] * A2[np.ix_(S, S)]).sum()
    grad = (Q * (h[:, None] - h[None, :]) ** 2).sum()
    Theta = 2 * Vh - ((Q * As * As).sum() - E * E - E)
    e1 = (Q * A1[np.ix_(S, S)]).sum()
    e2 = (Q * A2[np.ix_(S, S)]).sum()
    return dict(C1=float(C1), Theta=float(Theta), E=float(E), Vh=float(Vh), q11=float(q11), grad=float(grad),
                e1=float(e1), e2=float(e2))


CLASSES = {}          # canonical support -> record


def consider(r, origin):
    if r is None:
        return False
    full, m, sup, sl = r
    if full[list(sup)].min() <= 1e-13 or sl.min() <= 1e-11:
        return False
    tm = tangent_min(np.array(sup))
    if tm <= 1e-10:
        return False
    c = canon(sup)
    if c in CLASSES:
        return False
    st = stats(full)
    CLASSES[c] = dict(support=list(sup), canon=list(c), k=len(sup), m=float(m), tangent_min=tm,
                      lam_KT=lam_KT(full), min_weight=float(full[list(sup)].min()), min_slack=float(sl.min()),
                      origin=origin, orbit=len({tuple(sorted(PERM[g][list(sup)].tolist())) for g in range(len(PERM))}), **st)
    return True


def proj(V):
    U = -np.sort(-V, axis=1)
    css = np.cumsum(U, axis=1) - 1
    k = np.arange(1, V.shape[1] + 1)
    rho = V.shape[1] - 1 - np.argmax((U - css / k > 0)[:, ::-1], axis=1)
    th = css[np.arange(V.shape[0]), rho] / (rho + 1)
    return np.maximum(V - th[:, None], 0)


def fista(P, iters):
    L = 2 * (1 + 2 * s) ** 2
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


def harvest(P, origin):
    new = 0
    for p in P:
        for thr in (1e-9, 1e-6, 1e-4):
            new += consider(kkt(np.flatnonzero(p > thr)), origin)
    return new


def neighbours(sup):
    inside = list(sup)
    outside = [j for j in range(N) if j not in set(sup)]
    for i in inside:
        yield set(sup) - {i}
    for j in outside:
        yield set(sup) | {j}
    for i in inside:
        for j in outside:
            yield (set(sup) - {i}) | {j}


def swap_closure(label):
    done = set()
    total_new = 0
    while True:
        todo = [c for c in CLASSES if c not in done]
        if not todo:
            return total_new
        for c in todo:
            done.add(c)
            for cand in neighbours(CLASSES[c]['support']):
                total_new += consider(kkt(cand), label)


def pair_sweep(label, keys):
    """Every pair of simultaneous swaps (i1->j1, i2->j2) from each class in keys."""
    total_new = 0
    for c in keys:
        sup = CLASSES[c]['support']
        inside = list(sup)
        outside = [j for j in range(N) if j not in set(sup)]
        for i1, i2 in itertools.combinations(inside, 2):
            for j1, j2 in itertools.combinations(outside, 2):
                cand = (set(sup) - {i1, i2}) | {j1, j2}
                total_new += consider(kkt(cand), label)
    return total_new


t0 = time.time()
log = []


def dump(stage):
    recs = sorted(CLASSES.values(), key=lambda r: r['m'])
    OUT.write_text(json.dumps(dict(s=s, stage=stage, n_classes=len(recs), classes=recs, log=log), indent=1))


def note(msg):
    line = '[%7.1fs] %s' % (time.time() - t0, msg)
    print(line, flush=True)
    log.append(line)


# Phase 1
starts = []
for a in (0.05, 0.2, 1.0, 5.0):
    starts.append(rng.dirichlet(np.full(N, a), NST))
R = np.zeros((NST, N))
for b in range(NST):
    R[b, rng.choice(N, rng.integers(3, 45), replace=False)] = 1
starts.append(R / R.sum(axis=1, keepdims=True))
P0 = np.vstack(starts)
for chunk in np.array_split(P0, max(1, len(P0) // 2000)):
    harvest(fista(chunk, 3000), 'multistart')
note('phase 1 multistart (%d starts): %d classes' % (len(P0), len(CLASSES)))
dump('phase 1')
n1 = swap_closure('swap')
note('phase 2 swap closure: +%d -> %d classes' % (n1, len(CLASSES)))
dump('phase 2')
# Phase 3 kicks
K = []
for c, rec in list(CLASSES.items()):
    p = kkt(rec['support'])[0]
    for _ in range(40):
        kk = p * np.exp(rng.uniform(0.3, 2.5) * rng.standard_normal(N)) + rng.uniform(0, 0.02) * (rng.random(N) < 0.15)
        K.append(kk / kk.sum())
K = np.array(K)
for chunk in np.array_split(K, max(1, len(K) // 2000)):
    harvest(fista(chunk, 3000), 'kick')
note('phase 3 kicks (%d): %d classes' % (len(K), len(CLASSES)))
n2 = swap_closure('swap')
note('phase 3b swap closure: +%d -> %d classes' % (n2, len(CLASSES)))
dump('phase 3')
if PAIRS:
    keys = sorted(CLASSES, key=lambda c: CLASSES[c]['m'])[:PAIRS]
    n3 = pair_sweep('pair', keys)
    n3 += swap_closure('swap')
    note('phase 4 2-swap sweep over the %d lowest classes + closure: +%d -> %d classes' % (len(keys), n3, len(CLASSES)))

recs = sorted(CLASSES.values(), key=lambda r: r['m'])
M1 = None
# exact n = 1 minimum (all 127 supports) for the threshold m1^2
best = np.inf
for k in range(1, 8):
    for S_ in itertools.combinations(range(7), k):
        z = np.linalg.solve(W1[np.ix_(S_, S_)], np.ones(k))
        if z.min() <= 0 or z.sum() <= 0:
            continue
        pp = np.zeros(7)
        pp[list(S_)] = z / z.sum()
        if (W1 @ pp >= 1 / z.sum() - 1e-14).all():
            best = min(best, 1 / z.sum())
M1 = best
thr = M1 ** 2
for r in recs:
    r['below_m1sq'] = bool(r['m'] <= thr)
note('m1 = %.12f, threshold m1^2 = %.12f' % (M1, thr))
note('classes: %d; below m1^2: %d; min C1 overall %.6f; min C1 below m1^2 %s; min Theta %.6f'
     % (len(recs), sum(r['below_m1sq'] for r in recs), min(r['C1'] for r in recs),
        ('%.6f' % min(r['C1'] for r in recs if r['below_m1sq'])) if any(r['below_m1sq'] for r in recs) else 'n/a',
        min(r['Theta'] for r in recs)))
for r in recs[:12]:
    note('  m=%.10f k=%2d C1=%+.6f Theta=%+.6f tmin=%.2e lamKT=%.2e %s' % (r['m'], r['k'], r['C1'], r['Theta'],
                                                                       r['tangent_min'], r['lam_KT'], r['origin']))
neg = [r for r in recs if r['C1'] <= 0]
note('classes with C1 <= 0: %d' % len(neg))
OUT.write_text(json.dumps(dict(s=s, m1=M1, threshold=thr, n_classes=len(recs), classes=recs, log=log), indent=1))
note('wrote %s' % OUT)
