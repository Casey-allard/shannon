#!/usr/bin/env python3
"""n = 3 near the golden boundary s = 1/phi: follow the lowest known point p* (support 87 at s = 3/5) upward through
1/phi in small steps (active-set KKT), recording support changes, lambda_min(K_T), C1 and the best-product line
T(s) = m1(s) * m2(s). At the rational Fibonacci convergents re-solve the KKT system exactly and compute C1 exactly
(exact checker from ../2026-12-18_m3-low-branch-search/checks/c1_exact_check.py, with its table rebuilt for each s).
"""
import importlib.util
import json
import sys
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np

R = Path('/home/callard/shannon/research/08_open_exploration')
spec = importlib.util.spec_from_file_location('X', R / '2026-12-18_m3-low-branch-search/checks/c1_exact_check.py')
X = importlib.util.module_from_spec(spec)
spec.loader.exec_module(X)
OUT = Path(sys.argv[1] if len(sys.argv) > 1 else 'golden_n3.json')
PHI_INV = (5 ** 0.5 - 1) / 2
A7 = np.zeros((7, 7))
for i in range(7):
    A7[i, (i + 1) % 7] = A7[i, (i - 1) % 7] = 1
ONES = np.ones((7, 7))
ADJ = sum(np.kron(np.kron(A7 if k == 0 else ONES, A7 if k == 1 else ONES), A7 if k == 2 else ONES) for k in range(3))
S20 = [0, 4, 5, 7, 9, 16, 17, 18, 20, 22, 23, 24, 27, 31, 33, 35, 36, 40, 44, 45]


def W(s, n=3):
    W1 = np.eye(7) + s * A7
    out = W1
    for _ in range(n - 1):
        out = np.kron(out, W1)
    return out


def kkt(Wm, S, maxit=600):
    S = set(S)
    for _ in range(maxit):
        idx = np.array(sorted(S))
        z = np.linalg.solve(Wm[np.ix_(idx, idx)], np.ones(len(idx)))
        ps = z / z.sum()
        if ps.min() < -1e-13:
            S.discard(int(idx[np.argmin(ps)]))
            continue
        full = np.zeros(len(Wm))
        full[idx] = np.maximum(ps, 0)
        sl = Wm @ full - 1 / z.sum()
        sl[idx] = np.inf
        if sl.min() < -1e-12:
            S.add(int(np.argmin(sl)))
            continue
        return full, 1 / z.sum(), tuple(idx.tolist())
    return None


def lam_min(p, Wm):
    S = np.flatnonzero(p > 0)
    sq = np.sqrt(p[S])
    M = sq[:, None] * Wm[np.ix_(S, S)] * sq[None, :] / (p @ Wm @ p)
    Q, _ = np.linalg.qr(np.column_stack([sq, np.eye(len(S))[:, :len(S) - 1]]))
    return float(np.linalg.eigvalsh(Q[:, 1:].T @ M @ Q[:, 1:])[0])


def c1(p, Wm):
    S = np.flatnonzero(p > 0)
    ps, Ws, As = p[S], Wm[np.ix_(S, S)], ADJ[np.ix_(S, S)]
    m = ps @ Ws @ ps
    Q = np.outer(ps, ps) * Ws / m
    h = (Ws * As) @ ps / m
    E = (Q * As).sum()
    return 2 * (ps * (h - E) ** 2).sum() + E - (Q * (As - h[:, None] - h[None, :] + E) ** 2).sum()


def m1(s):
    return (s * s - s - 1) / (s * s + s - 5) if s <= PHI_INV else (s + 1) / (2 * (s + 2))


def m2(s):
    r = kkt(W(s, 2), S20)
    return r[1]


def nbr(t):
    rows = []
    for x in X.STATES:
        row = []
        for j, y in enumerate(X.STATES):
            w, a = Fr(1), 0
            for u, v in zip(x, y):
                d = (u - v) % 7
                if d in (1, 6):
                    w *= t
                    a += 1
                elif d:
                    w = Fr(0)
                    break
            if w:
                row.append((j, w, a))
        rows.append(row)
    return rows


p0 = np.zeros(343)
p0[X.S87] = np.array(X.N87) / 623985576
S, track, events = tuple(X.S87), [], []
for s in np.arange(0.6, 0.6305, 0.0005):
    Wm = W(s)
    r = kkt(Wm, S)
    if r is None:
        events.append('active set failed at s=%.4f' % s)
        break
    p, m, S2 = r
    lm = lam_min(p, Wm)
    if len(S2) != len(S):
        events.append('s=%.4f: support %d -> %d' % (s, len(S), len(S2)))
    T = m1(s) * m2(s)
    track.append({'s': round(float(s), 4), 'support': len(S2), 'm': m, 'T': T, 'T_minus_m': T - m, 'C1': c1(p, Wm), 'lambda_min': lm})
    if lm <= 1e-9:
        events.append('stops being a strict local minimiser at s=%.4f' % s)
        break
    S = S2
print('\n'.join(events) or 'no support change', flush=True)
for r in track[::4]:
    print('s=%.4f |S|=%d m=%.10f T-m=%+.3e C1=%.5f lmin=%.2e' % (r['s'], r['support'], r['m'], r['T_minus_m'], r['C1'], r['lambda_min']), flush=True)

exact = []
for num, den in ((3, 5), (8, 13), (21, 34), (55, 89), (34, 55), (13, 21), (5, 8)):
    t = Fr(num, den)
    sf = num / den
    if sf > track[-1]['s'] + 1e-9:
        continue
    Sq, s_ = tuple(X.S87), 0.6
    while s_ < sf - 1e-12:
        s_ = min(sf, s_ + 0.0005)
        Sq = kkt(W(s_), Sq)[2]
    X.NBR = nbr(t)
    pe = X.kkt_solve(list(Sq))
    mm, on, off = X.check_kkt(pe)
    st = X.stats(pe, mm)
    ok = on == 0 and off > 0 and min(pe.values()) > 0
    exact.append({'s': '%d/%d' % (num, den), 'support': len(pe), 'exact_KKT': ok, 'm': float(mm), 'C1': float(st['C1']),
                  'C1_positive_exact': st['C1'] > 0, 'side': 'below' if sf < PHI_INV else 'above'})
    print('exact at %d/%d (%s 1/phi): |S|=%d KKT=%s m=%.10f C1=%.6f (>0: %s)' % (num, den, exact[-1]['side'], len(pe), ok, mm, st['C1'], st['C1'] > 0), flush=True)
OUT.write_text(json.dumps({'events': events, 'track': track, 'exact': exact}, indent=1, default=float) + '\n')
