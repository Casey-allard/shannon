#!/usr/bin/env python3
"""Adversarial test of the separating pair-law statistics over strict local KKT minimisers at n = 3:
maximise CC = 2 sum_{i<j} Cov_q(a_i, a_j) or q(111), or minimise C1 (objective negC1), under a constraint mode:
sub (m <= T = m1 * m2), free (none) or capQ<c> (q(111) <= c, no constraint on m).

Usage: cc_ascent.py stats.json out.json objective(CC|q111|negC1) mode(sub|free|capQ0.06) [n_chains]
First-improvement ascent over the full single drop / add / swap neighbourhood (random order), accepting only strict
local minimisers (lambda_min(K_T) > 1e-9); two random 3-swap kicks per chain. Every accepted point is recorded with
m, C1, CC, q(111), Vh, D, so the run also maps C1 against CC below and above the line.
"""
import json
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from mlib import ADJ, ADJK, W3_of, kkt, lam_min, load_json  # noqa: E402

src, dst, OBJ, MODE = Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3], sys.argv[4]
NCH = int(sys.argv[5]) if len(sys.argv) > 5 else 16
D = load_json(src)
s, T = D['s'], D['T']
W = W3_of(s)


def quick(p):
    S = np.flatnonzero(p > 0)
    ps, Ws = p[S], W[np.ix_(S, S)]
    m = ps @ Ws @ ps
    Q = np.outer(ps, ps) * Ws / m
    Ak = [ADJK[k][np.ix_(S, S)] for k in range(3)]
    Ek = [(Q * a).sum() for a in Ak]
    CC = 2 * sum((Q * Ak[k] * Ak[l]).sum() - Ek[k] * Ek[l] for k, l in ((0, 1), (0, 2), (1, 2)))
    q111 = (Q * Ak[0] * Ak[1] * Ak[2]).sum()
    As = ADJ[np.ix_(S, S)]
    h = (Ws * As) @ ps / m
    E = sum(Ek)
    Vh = (ps * (h - E) ** 2).sum()
    Dd = (Q * (h[:, None] - h[None, :]) ** 2).sum()
    C1 = 2 * Vh + Dd + sum(e * e for e in Ek) - CC          # Bernoulli identity (lc-proof section 3(c))
    return dict(m=float(m), C1=float(C1), CC=float(CC), q111=float(q111), Vh=float(Vh), D=float(Dd))


CAP = float(MODE[4:]) if MODE.startswith('capQ') else None


def score(st):
    return {'CC': st['CC'], 'q111': st['q111'], 'negC1': -st['C1']}[OBJ]


def allowed(m2, st2):
    if MODE == 'sub':
        return m2 <= T
    if CAP is not None:
        return st2['q111'] <= CAP
    return True


def ascend(sup, rng, visited, steps=40):
    r = kkt(W, sup)
    full, m, sup, _ = r
    st = quick(full)
    cur, seen = score(st), {sup}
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
            if MODE == 'sub' and m2 > T:
                continue
            st2 = quick(f2)
            if not allowed(m2, st2):
                continue
            if score(st2) > cur + 1e-12 and lam_min(f2, W) > 1e-9:
                cur, full, m, sup, st = score(st2), f2, m2, s2, st2
                visited.append({'support': list(sup), **st})
                improved = True
                break
        if not improved:
            break
    return sup, st


def chain(args):
    j, sup0 = args
    rng = np.random.default_rng(1000 + j)
    visited = []
    best_sup, best = ascend(tuple(sup0), rng, visited)
    for _ in range(2):
        base = set(best_sup)
        for _ in range(3):
            base.discard(int(rng.choice(sorted(base))))
            base.add(int(rng.choice([x for x in range(343) if x not in base])))
        r = kkt(W, base)
        if r is None or not allowed(r[1], quick(r[0])) or lam_min(r[0], W) <= 1e-9:
            continue
        sup2, st2 = ascend(r[2], rng, visited)
        if score(st2) > score(best):
            best_sup, best = sup2, st2
    start = quick(kkt(W, sup0)[0])
    return {'start': start, 'end': best, 'end_support': list(best_sup), 'visited': visited}


if __name__ == '__main__':
    P = D['points']
    key = {'CC': lambda p: p['CC'], 'q111': lambda p: p['pattern_q']['111'], 'negC1': lambda p: -p['C1']}[OBJ]
    if MODE == 'sub':
        cand = [p for p in P if p['m'] <= T]
    elif CAP is not None:
        cand = [p for p in P if p['pattern_q']['111'] <= CAP]
    else:
        cand = list(P)
    cand.sort(key=key, reverse=True)
    starts = [(j, p['support_list']) for j, p in enumerate(cand[:NCH])]
    with Pool(min(16, NCH)) as Pl:
        res = Pl.map(chain, starts, chunksize=1)
    allv = [v for r in res for v in r['visited']]
    below = [v for v in allv if v['m'] <= T]
    out = {'s': s, 'T': T, 'objective': OBJ, 'mode': MODE, 'chains': res,
           'max_CC_below': max((v['CC'] for v in below), default=None),
           'max_q111_below': max((v['q111'] for v in below), default=None),
           'min_C1_below': min((v['C1'] for v in below), default=None),
           'min_C1_all': min((v['C1'] for v in allv), default=None),
           'max_q111_all': max((v['q111'] for v in allv), default=None),
           'min_m_minus_T_all': min((v['m'] - T for v in allv), default=None)}
    dst.write_text(json.dumps(out) + '\n')
    for r in res:
        print('start CC=%.4f q111=%.4f C1=%.4f m-T=%+.2e -> end CC=%.4f q111=%.4f C1=%.4f m-T=%+.2e' % (
            r['start']['CC'], r['start']['q111'], r['start']['C1'], r['start']['m'] - T,
            r['end']['CC'], r['end']['q111'], r['end']['C1'], r['end']['m'] - T), flush=True)
    print('accepted points: %d (%d below T); max CC below T %s, max q111 below T %s, min C1 below T %s, min C1 overall %s, '
          'max q111 overall %s' % (len(allv), len(below), out['max_CC_below'], out['max_q111_below'], out['min_C1_below'],
                                   out['min_C1_all'], out['max_q111_all']))
