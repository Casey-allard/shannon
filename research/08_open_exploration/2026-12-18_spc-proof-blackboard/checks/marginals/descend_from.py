#!/usr/bin/env python3
"""Constrained first-improvement descent of C1 (or Theta) from given supports, several random move orders in parallel.

Usage: descend_from.py s out.json objective(C1|Theta) mode(sub|free) n_seeds support_json_file_or_list
mode sub: only strict local minimisers with m <= T = m1 * m2 are accepted (the SPC region).
Full single drop / add / swap neighbourhood, random order, strict local minimisers only (lambda_min(K_T) > 1e-9),
up to 60 steps, then two random 3-swap kicks with re-descent. Every accepted point is recorded.
"""
import json
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from mlib import ADJ, ADJK, W3_of, kkt, lam_min, m1_of, m2_branch  # noqa: E402

s = float(sys.argv[1])
dst, OBJ, MODE, NSEED = Path(sys.argv[2]), sys.argv[3], sys.argv[4], int(sys.argv[5])
arg = sys.argv[6]
SUPS = json.loads(Path(arg).read_text()) if Path(arg).exists() else json.loads(arg)
W = W3_of(s)
T = m1_of(s)[0] * m2_branch(s)[0]


def quick(p):
    S = np.flatnonzero(p > 0)
    ps, Ws = p[S], W[np.ix_(S, S)]
    m = ps @ Ws @ ps
    Q = np.outer(ps, ps) * Ws / m
    Ak = [ADJK[k][np.ix_(S, S)] for k in range(3)]
    Ek = [(Q * a).sum() for a in Ak]
    CC = 2 * sum((Q * Ak[k] * Ak[l]).sum() - Ek[k] * Ek[l] for k, l in ((0, 1), (0, 2), (1, 2)))
    h = (Ws * ADJ[np.ix_(S, S)]) @ ps / m
    E = sum(Ek)
    Vh = (ps * (h - E) ** 2).sum()
    Dd = (Q * (h[:, None] - h[None, :]) ** 2).sum()
    Theta = 2 * Vh + sum(e * e for e in Ek) - CC
    return dict(m=float(m), C1=float(Theta + Dd), Theta=float(Theta), CC=float(CC), Vh=float(Vh), D=float(Dd),
                q111=float((Q * Ak[0] * Ak[1] * Ak[2]).sum()))


def ok(m2):
    return MODE != 'sub' or m2 <= T


def descend(sup, rng, visited, steps=60):
    full, m, sup, _ = kkt(W, sup)
    st = quick(full)
    cur, seen = st[OBJ], {sup}
    for _ in range(steps):
        inside = list(sup)
        outside = [j for j in range(343) if j not in set(sup)]
        moves = [(i, None) for i in inside] + [(None, j) for j in outside] + [(i, j) for i in inside for j in outside]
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
            f2, m2, s2, _ = rr
            if not ok(m2):
                continue
            st2 = quick(f2)
            if st2[OBJ] < cur - 1e-12 and lam_min(f2, W) > 1e-9:
                cur, full, m, sup, st = st2[OBJ], f2, m2, s2, st2
                visited.append({'support': list(sup), **st})
                improved = True
                break
        if not improved:
            break
    return sup, st


def chain(args):
    seed, sup0 = args
    rng = np.random.default_rng(seed)
    visited = []
    best_sup, best = descend(tuple(sup0), rng, visited)
    for _ in range(2):
        base = set(best_sup)
        for _ in range(3):
            base.discard(int(rng.choice(sorted(base))))
            base.add(int(rng.choice([x for x in range(343) if x not in base])))
        r = kkt(W, base)
        if r is None or not ok(r[1]) or lam_min(r[0], W) <= 1e-9:
            continue
        sup2, st2 = descend(r[2], rng, visited)
        if st2[OBJ] < best[OBJ]:
            best_sup, best = sup2, st2
    return {'seed': seed, 'start': quick(kkt(W, sup0)[0]), 'end': best, 'end_support': list(best_sup), 'visited': visited}


if __name__ == '__main__':
    jobs = [(7000 + 97 * j + i, sup) for j, sup in enumerate(SUPS) for i in range(NSEED)]
    with Pool(min(16, len(jobs))) as Pl:
        res = Pl.map(chain, jobs, chunksize=1)
    allv = [v for r in res for v in r['visited']] + [r['start'] for r in res]
    below = [v for v in allv if v['m'] <= T]
    out = {'s': s, 'T': T, 'objective': OBJ, 'mode': MODE, 'chains': res,
           'min_C1_below': min((v['C1'] for v in below), default=None),
           'min_Theta_below': min((v['Theta'] for v in below), default=None)}
    dst.write_text(json.dumps(out) + '\n')
    for r in res:
        print('seed %d: start C1=%.5f Theta=%.5f m-T=%+.2e -> end C1=%.5f Theta=%.5f m-T=%+.2e q111=%.4f |S|=%d' % (
            r['seed'], r['start']['C1'], r['start']['Theta'], r['start']['m'] - T, r['end']['C1'], r['end']['Theta'],
            r['end']['m'] - T, r['end']['q111'], len(r['end_support'])), flush=True)
    print('min C1 below T: %s | min Theta below T: %s' % (out['min_C1_below'], out['min_Theta_below']))
