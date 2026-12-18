#!/usr/bin/env python3
"""SPC stress test around the plane lattice L = {(x, y, 2x + 3y)} (49 states) at n = 3, near u1. Float64.

L is a strict local minimiser for s in (u1, u1^(1/3)) with C1(L) = 3q(3q - 2) < 0, q = 2s^3/(1+2s^3), and
m(L) = (1 + 2s^3)/49, which tends to T(u1) = theta^-3 as s -> u1 (proofs in the report). Here, at several s,
every single drop / add / swap of L (and then a first-improvement descent on m among strict local minimisers
with C1 <= 0.05, and separately on C1 among those with m <= T) is refined by an active-set KKT solve; we
record every strict local minimiser met, and report any with m <= T(s) and C1 <= 0 (none expected if SPC holds).
Usage: lattice_L_neighbourhood.py out.json
"""
import json
import sys
import time
from pathlib import Path

import numpy as np

A7 = np.zeros((7, 7))
for i in range(7):
    A7[i, (i + 1) % 7] = A7[i, (i - 1) % 7] = 1
O = np.ones((7, 7))
ADJ3 = (np.kron(np.kron(A7, O), O) + np.kron(np.kron(O, A7), O) + np.kron(np.kron(O, O), A7))
S20 = [0, 4, 5, 7, 9, 16, 17, 18, 20, 22, 23, 24, 27, 31, 33, 35, 36, 40, 44, 45]
L = sorted(49 * x + 7 * y + (2 * x + 3 * y) % 7 for x in range(7) for y in range(7))
U1 = 0.5549581320873712
rng = np.random.default_rng(11)


def m1(s):
    return (1 + s - s * s) / (5 - s - s * s) if s < (5 ** .5 - 1) / 2 else (1 + s) / (4 + 2 * s)


def active(W, S, n, maxit=400):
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
        if ps.min() < -1e-13:
            S.discard(idx[int(np.argmin(ps))])
            continue
        p = np.zeros(n)
        p[idx] = np.maximum(ps, 0)
        sl = W @ p - 1 / z.sum()
        sl[idx] = np.inf
        if sl.min() < -1e-12:
            S.add(int(np.argmin(sl)))
            continue
        return tuple(idx), p, 1 / z.sum(), sl.min()
    return None


def m2_branch(s):
    W1 = np.eye(7) + s * A7
    r = active(np.kron(W1, W1), S20, 49)
    return r[2]


def strict_c1(W, r):
    idx, p, m, minsl = r
    k = len(idx)
    if p[list(idx)].min() <= 1e-12 or minsl <= 1e-12:
        return None
    Ws = W[np.ix_(idx, idx)]
    B = np.linalg.qr(np.column_stack([np.ones(k), np.eye(k)[:, :k - 1]]))[0][:, 1:]
    if np.linalg.eigvalsh(B.T @ Ws @ B)[0] <= 1e-10:
        return None
    ps = p[list(idx)]
    As = ADJ3[np.ix_(idx, idx)]
    Q = np.outer(ps, ps) * Ws / m
    h = (Q * As).sum(1) / ps
    E = (Q * As).sum()
    Vh = (ps * (h - E) ** 2).sum()
    R = As - h[:, None] - h[None, :] + E
    return float(2 * Vh + E - (Q * R * R).sum())


def neighbours(sup):
    inside = list(sup)
    outside = [j for j in range(343) if j not in set(sup)]
    moves = [(i, None) for i in inside] + [(None, j) for j in outside] + [(i, j) for i in inside for j in outside]
    for t in rng.permutation(len(moves)):
        i, j = moves[t]
        c = set(sup)
        if i is not None:
            c.discard(i)
        if j is not None:
            c.add(j)
        yield c


out = []
t0 = time.time()
for s in (U1 + 1e-4, U1 + 1e-3, 0.558, 0.56, 0.57, 0.58, 0.6):
    W1 = np.eye(7) + s * A7
    W = np.kron(np.kron(W1, W1), W1)
    T = m1(s) * m2_branch(s)
    pool = {}

    def look(S):
        r = active(W, S, 343)
        if r is None:
            return None
        if r[0] not in pool:
            pool[r[0]] = (r[2], strict_c1(W, r))
        return r[0]

    look(L)
    mL, cL = pool[tuple(L)]
    assert cL is not None and cL < 0
    # 1) full single-move neighbourhood of L
    for c in neighbours(L):
        look(c)
    # 2) descents: (a) on m among strict points with C1 <= 0.05; (b) on C1 among strict points with m <= T
    for mode in ('m_given_negC1', 'C1_given_below'):
        for start in range(2):
            cur = tuple(L)
            curval = mL if mode == 'm_given_negC1' else np.inf
            for step in range(15):
                moved = False
                for c in neighbours(cur):
                    key = look(c)
                    if key is None:
                        continue
                    mm, cc = pool[key]
                    if cc is None:
                        continue
                    if mode == 'm_given_negC1' and cc <= 0.05 and mm < curval - 1e-14:
                        cur, curval, moved = key, mm, True
                        break
                    if mode == 'C1_given_below' and mm <= T and cc < curval - 1e-12:
                        cur, curval, moved = key, cc, True
                        break
                if not moved:
                    break
    strict = [(m, c) for (m, c) in pool.values() if c is not None]
    viol = [(m, c) for (m, c) in strict if m <= T and c <= 0]
    neg = [(m, c) for (m, c) in strict if c <= 0]
    below = [(m, c) for (m, c) in strict if m <= T]
    line = ('s=%.6f T=%.10f m(L)-T=%+.3e C1(L)=%+.4f | strict pts %d, C1<=0: %d (min m-T among them %s), '
            'below T: %d (min C1 %s), VIOLATIONS %d  [%.0fs]'
            % (s, T, mL - T, cL, len(strict), len(neg), ('%+.3e' % (min(m for m, _ in neg) - T)) if neg else '-',
               len(below), ('%+.4f' % min(c for _, c in below)) if below else '-', len(viol), time.time() - t0))
    print(line, flush=True)
    out.append(dict(s=s, T=T, mL_minus_T=mL - T, C1_L=cL, n_strict=len(strict), n_negC1=len(neg),
                    min_gap_negC1=(min(m for m, _ in neg) - T) if neg else None, n_below=len(below),
                    min_C1_below=min(c for _, c in below) if below else None, violations=len(viol)))
Path(sys.argv[1]).write_text(json.dumps(out, indent=1))
