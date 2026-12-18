#!/usr/bin/env python3
"""Adversarial local search (own code) over strict local KKT minimisers of m_3(s) constrained to m <= T.

Moves from the current point: add each outside state (mass 0.03), drop each support state, and random swaps; each
move is refined by replicator dynamics (minimising p^T W p) plus an active-set polish, and kept if it is a strict
local KKT minimiser (float: positive weights, slacks > 1e-10, W_SS positive definite).  Objectives: 'C1' (minimise C1)
and 'q111' (maximise q(a=3)), always subject to m <= T.  Best-improvement hill climbing with a few rounds.
Any point that matters is re-verified in exact arithmetic afterwards (v_local_search_exact.py).

Usage: v_local_search.py s_num/s_den T_float objective start_support_json out.json [rounds] [nswap]
"""
import itertools
import json
import sys
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import scipy.sparse as sps

HERE = Path(__file__).resolve().parent
num, den = map(int, sys.argv[1].split('/'))
s = num / den
T = float(sys.argv[2])
OBJ = sys.argv[3]
start = json.loads(Path(sys.argv[4]).read_text())
OUT = Path(sys.argv[5])
ROUNDS = int(sys.argv[6]) if len(sys.argv) > 6 else 5
NSWAP = int(sys.argv[7]) if len(sys.argv) > 7 else 1500

STATES = np.array(list(itertools.product(range(7), repeat=3)))
rows, cols, vals, acnt = [], [], [], []
AK = [[] for _ in range(3)]
for x in range(343):
    for d in itertools.product((-1, 0, 1), repeat=3):
        y = tuple((STATES[x][i] + d[i]) % 7 for i in range(3))
        j = 49 * y[0] + 7 * y[1] + y[2]
        a = sum(1 for c in d if c)
        rows.append(x)
        cols.append(j)
        vals.append(s ** a)
        acnt.append(a)
        for k in range(3):
            AK[k].append(1.0 if d[k] else 0.0)
Wsp = sps.csr_matrix((vals, (rows, cols)), shape=(343, 343))
Wd = Wsp.toarray()
Acnt = sps.csr_matrix((acnt, (rows, cols)), shape=(343, 343)).toarray()
Akd = [sps.csr_matrix((AK[k], (rows, cols)), shape=(343, 343)).toarray() for k in range(3)]


def polish(p):
    S = list(np.flatnonzero(p > 1e-9))
    for _ in range(200):
        M = Wd[np.ix_(S, S)]
        try:
            z = np.linalg.solve(M, np.ones(len(S)))
        except np.linalg.LinAlgError:
            return None
        if z.min() <= 0:
            S.pop(int(np.argmin(z)))
            continue
        m = 1 / z.sum()
        q = np.zeros(343)
        q[S] = z * m
        sl = Wd @ q - m
        sl[S] = np.inf
        if sl.min() < -1e-13:
            S.append(int(np.argmin(sl)))
            S.sort()
            continue
        return q, S, float(sl.min())
    return None


def refine(p):
    for _ in range(20000):
        Wp = Wsp @ p
        mm = p @ Wp
        pn = p * (1 - Wp) / (1 - mm)
        if np.abs(pn - p).max() < 1e-15:
            p = pn
            break
        p = pn
    r = polish(p)
    if r is None:
        return None
    q, S, minsl = r
    if minsl <= 1e-10:
        return None
    if np.linalg.eigvalsh(Wd[np.ix_(S, S)])[0] <= 1e-10:
        return None
    return q, tuple(int(x) for x in S)


def stats(q, S):
    S = list(S)
    ps = q[S]
    Ws = Wd[np.ix_(S, S)]
    m = float(ps @ Ws @ ps)
    Q = np.outer(ps, ps) * Ws / m
    A = Acnt[np.ix_(S, S)]
    h = (Ws * A) @ ps / m
    E = float((Q * A).sum())
    Vh = float(ps @ (h - E) ** 2)
    VarA = float((Q * A * A).sum() - E * E)
    r = A - h[:, None] - h[None, :] + E
    C1 = 2 * Vh + E - float((Q * r * r).sum())
    q111 = float((Q * (A == 3)).sum())
    return {'m': m, 'C1': C1, 'Theta': 2 * Vh - (VarA - E), 'q111': q111}


def score(st):
    if OBJ == 'C1free':
        return st['C1']
    if st['m'] > T * (1 - 1e-12):
        return None
    return st['C1'] if OBJ == 'C1' else -st['q111']


def support_move(S):
    """active set started from a forced support; falls back to replicator descent if the KKT point is not strict"""
    v = np.zeros(343)
    v[list(S)] = 1.0 / len(S)
    r = polish(v)
    if r is None:
        return refine(v)
    q, S2, minsl = r
    if minsl > 1e-10 and np.linalg.eigvalsh(Wd[np.ix_(S2, S2)])[0] > 1e-10:
        return q, tuple(S2)
    return refine(0.9 * q + 0.1 * v)


def try_move(args):
    p, kind, a, b = args
    if kind == 'kick':
        r = refine((1 - a) * p + a * b)
        if r is None:
            return None
        q, S2 = r
        S2 = tuple(int(x) for x in S2)
        return S2, stats(q, S2)
    S = set(np.flatnonzero(p > 0).tolist())
    if kind == 'add':
        S.add(a)
    elif kind == 'drop':
        S.discard(a)
    else:
        S.discard(a)
        S.add(b)
    r = support_move(sorted(S))
    if r is None:
        return None
    q, S2 = r
    S2 = tuple(int(x) for x in S2)
    st = stats(q, S2)
    return S2, st


def main():
    rng = np.random.default_rng(2026)
    S0 = sorted(start)
    q = np.zeros(343)
    r = polish(np.where(np.isin(np.arange(343), S0), 1.0 / len(S0), 0.0))
    q = r[0]
    S = tuple(int(x) for x in r[1])
    cur = stats(q, S)
    assert score(cur) is not None or OBJ == 'C1free', 'start not below the line'
    seen = {S: cur}
    hist = [{'round': 0, 'S': list(S), **cur}]
    print('start |S|=%d m-T=%+.3e C1=%.5f Theta=%+.5f q111=%.5f' % (len(S), cur['m'] - T, cur['C1'], cur['Theta'],
                                                                   cur['q111']), flush=True)
    with Pool(24) as P:
        for rd in range(1, ROUNDS + 1):
            t0 = time.time()
            Sl = list(S)
            outside = [v for v in range(343) if v not in S]
            moves = [(q, 'add', v, None) for v in outside] + [(q, 'drop', x, None) for x in Sl]
            for _ in range(NSWAP):
                moves.append((q, 'swap', int(rng.choice(Sl)), int(rng.choice(outside))))
            # large random kicks toward random subsets of the support's closed W-neighbourhood
            nbhd = sorted(set(int(y) for x in Sl for y in np.flatnonzero(Wd[x] > 0)))
            for _ in range(NSWAP):
                k = int(rng.integers(10, 90))
                sub = rng.choice(nbhd, size=min(k, len(nbhd)), replace=False)
                r_ = np.zeros(343)
                r_[sub] = rng.dirichlet(np.ones(len(sub)))
                moves.append((q, 'kick', float(rng.uniform(0.1, 0.6)), r_))
            res = P.map(try_move, moves, chunksize=8)
            best = None
            nb_below = 0
            for rr in res:
                if rr is None:
                    continue
                S2, st2 = rr
                seen.setdefault(S2, st2)
                sc = score(st2)
                if sc is None:
                    continue
                nb_below += 1
                if best is None or sc < best[0]:
                    best = (sc, S2, st2)
            sc_cur = score(cur)
            print('round %d: %d moves, %d distinct strict minima seen so far, %d below-line results; best %s (cur %.5f) %.0fs'
                  % (rd, len(moves), len(seen), nb_below, None if best is None else '%.5f' % best[0], sc_cur,
                     time.time() - t0), flush=True)
            if best is None or best[0] >= sc_cur - 1e-9:
                break
            S = best[1]
            cur = best[2]
            q = np.zeros(343)
            rr = polish(np.where(np.isin(np.arange(343), list(S)), 1.0 / len(S), 0.0))
            q = rr[0]
            hist.append({'round': rd, 'S': list(S), **cur})
            print('   -> |S|=%d m-T=%+.3e C1=%.5f Theta=%+.5f q111=%.5f' % (len(S), cur['m'] - T, cur['C1'], cur['Theta'],
                                                                         cur['q111']), flush=True)
    below = [(k, v) for k, v in seen.items() if v['m'] <= T * (1 - 1e-12)]
    if not below:
        allpts = list(seen.items())
        mn = min(allpts, key=lambda kv: kv[1]['m'] - T)
        out = {'s': sys.argv[1], 'T': T, 'objective': OBJ, 'n_seen': len(seen), 'n_below_seen': 0,
               'n_C1_nonpos_all': sum(1 for _, v in allpts if v['C1'] <= 0),
               'closest_to_line': {'S': list(mn[0]), **mn[1]}, 'history': hist}
        OUT.write_text(json.dumps(out, indent=1) + '\n')
        print('seen %d strict minima, none below the line; C1<=0 among them: %d; closest to the line: m-T=%+.3e C1=%.4f |S|=%d'
              % (len(seen), out['n_C1_nonpos_all'], mn[1]['m'] - T, mn[1]['C1'], len(mn[0])), flush=True)
        return
    minC1 = min(below, key=lambda kv: kv[1]['C1'])
    maxq = max(below, key=lambda kv: kv[1]['q111'])
    minTh = min(below, key=lambda kv: kv[1]['Theta'])
    out = {'s': sys.argv[1], 'T': T, 'objective': OBJ, 'n_seen': len(seen), 'n_below_seen': len(below), 'history': hist,
           'min_C1_below': {'S': list(minC1[0]), **minC1[1]}, 'max_q111_below': {'S': list(maxq[0]), **maxq[1]},
           'min_Theta_below': {'S': list(minTh[0]), **minTh[1]},
           'n_C1_nonpos_below': sum(1 for _, v in below if v['C1'] <= 0),
           'n_q111_ge_006_below': sum(1 for _, v in below if v['q111'] >= 0.06)}
    OUT.write_text(json.dumps(out, indent=1) + '\n')
    print('seen %d strict minima (%d below the line): min C1 below %.5f (|S|=%d), max q111 below %.5f (|S|=%d), '
          'min Theta below %+.5f; C1<=0 below: %d; q111>=0.06 below: %d' % (
              len(seen), len(below), minC1[1]['C1'], len(minC1[0]), maxq[1]['q111'], len(maxq[0]), minTh[1]['Theta'],
              out['n_C1_nonpos_below'], out['n_q111_ge_006_below']), flush=True)


if __name__ == '__main__':
    main()
