#!/usr/bin/env python3
"""Theory seat: follow a strict local KKT minimiser of m_3(s) in s (active-set KKT continuation) against the best-product
line T(s) = m1(s) m2(s) (m1 by exhaustive support enumeration, m2 = the recorded n = 2 branch from S20 by active set).
Records m/T, C1, R, D_o, lambda_min(K_T) and support size; stops a direction when the point stops being a strict local
minimiser.  Float64 (any sign change found here must be confirmed exactly at a rational s).
Usage: track_branch.py point.json out.json [s0] [s_hi] [s_lo] [step]
"""
import itertools
import json
import sys
from pathlib import Path

import numpy as np

with open(sys.argv[1]) as fh:
    SUP0 = json.load(fh)['support']
OUT = Path(sys.argv[2])
S0 = float(sys.argv[3]) if len(sys.argv) > 3 else 0.6
S_HI = float(sys.argv[4]) if len(sys.argv) > 4 else 0.625
S_LO = float(sys.argv[5]) if len(sys.argv) > 5 else 0.575
STEP = float(sys.argv[6]) if len(sys.argv) > 6 else 0.0025
A7 = np.zeros((7, 7))
for i in range(7):
    A7[i, (i + 1) % 7] = A7[i, (i - 1) % 7] = 1
ONES = np.ones((7, 7))
ADJ = sum(np.kron(np.kron(A7 if k == 0 else ONES, A7 if k == 1 else ONES), A7 if k == 2 else ONES) for k in range(3))
S20 = [0, 4, 5, 7, 9, 16, 17, 18, 20, 22, 23, 24, 27, 31, 33, 35, 36, 40, 44, 45]


def kkt(S, Wm, N, maxit=400):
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
        return full, m, tuple(idx.tolist()), float(sl.min())
    return None


def line(s):
    W1 = np.eye(7) + s * A7
    m1 = min(r[1] for r_ in range(1, 8) for S_ in itertools.combinations(range(7), r_) for r in [kkt(S_, W1, 7)] if r is not None)
    W2 = np.kron(W1, W1)
    m2 = kkt(S20, W2, 49)[1]
    return m1 * m2, np.kron(W1, W2)


def stats(p, W):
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
    return {'m': float(m), 'C1': float(R - Do), 'R': float(R), 'D_o': float(Do), 'lamT': lamT, 'k': len(S),
            'q3': float((Q * (a == 3)).sum())}


rows = []
for direction in (+1, -1):
    sup = tuple(sorted(SUP0))
    s = S0 if direction > 0 else S0 - STEP
    while (direction > 0 and s <= S_HI + 1e-12) or (direction < 0 and s >= S_LO - 1e-12):
        T, W = line(s)
        r = kkt(sup, W, 343)
        if r is None:
            break
        st = stats(r[0], W)
        if st['lamT'] <= 1e-9:
            print('s=%.4f: active-set point not strict (lamT=%.2e); stop' % (s, st['lamT']))
            break
        sup = r[2]
        st.update({'s': round(s, 6), 'T': float(T), 'm_over_T': st['m'] / T, 'min_slack': r[3], 'support': list(sup)})
        rows.append(st)
        print('s=%.4f |S|=%3d m/T=%.6f C1=%+.5f R=%.4f D_o=%.4f q3=%.4f lamT=%.2e min_slack=%.1e' % (
            s, st['k'], st['m_over_T'], st['C1'], st['R'], st['D_o'], st['q3'], st['lamT'], st['min_slack']), flush=True)
        s += direction * STEP
rows.sort(key=lambda r: r['s'])
OUT.write_text(json.dumps({'start_support': SUP0, 'rows': rows}, indent=1) + '\n')
