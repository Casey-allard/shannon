#!/usr/bin/env python3
"""Independent float re-analysis (own code) of the marginals seat's pools at s = 0.6 and 0.615.

For every pool support: KKT solve (numpy), strictness check, C1, and the 19 marginal statistics of marginals-3
(gains, relative gains, MI_p, block MI under q, TC_p, prod3 - m, m(p_k), m(p_rest), d_k as min/max/sum),
plus pair-law statistics (X = CC, q(111), kappa / pos).  Checks marginals-3, -7 (pool part), -10, basecases-12.
Usage: v_pools.py   (reads ../checks/marginals/pool_s0600.json.gz and pool_s0615.json.gz read-only)
"""
import gzip
import itertools
import json
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
CH = HERE.parent / 'checks' / 'marginals'
REST = {0: (1, 2), 1: (0, 2), 2: (0, 1)}
STATES = np.array(list(itertools.product(range(7), repeat=3)))


def rel1(a, b):
    d = (a - b) % 7
    return np.where(d == 0, 0, np.where((d == 1) | (d == 6), 1, -1))


R = np.stack([rel1(STATES[:, None, k], STATES[None, :, k]) for k in range(3)])   # 3 x 343 x 343, -1 incompatible
COMP = (R >= 0).all(0)
ACNT = np.where(COMP, (R == 1).sum(0), 0)


def ent(v):
    v = v[v > 0]
    return float(-(v * np.log(v)).sum())


def energy1(mu, s):
    W1 = np.eye(7)
    for i in range(7):
        W1[i, (i + 1) % 7] = W1[i, (i - 1) % 7] = s
    return mu @ W1 @ mu, W1


def analyse(args):
    sup, s, T = args
    S = np.array(sorted(sup))
    Wss = np.where(COMP[np.ix_(S, S)], s ** ACNT[np.ix_(S, S)], 0.0)
    z = np.linalg.solve(Wss, np.ones(len(S)))
    m = 1 / z.sum()
    p = z * m
    Wfull = np.where(COMP[:, S], s ** ACNT[:, S], 0.0)
    sl = Wfull @ p - m
    sl[S] = np.inf
    ev = np.linalg.eigvalsh(Wss)
    strict = bool(p.min() > 0 and sl.min() > -1e-12 and ev[0] > 0)
    Q = np.outer(p, p) * Wss / m
    Ak = [np.where(COMP[np.ix_(S, S)], (R[k][np.ix_(S, S)] == 1).astype(float), 0) for k in range(3)]
    A = Ak[0] + Ak[1] + Ak[2]
    h = (Wss * A) @ p / m
    E = float((Q * A).sum())
    Vh = float(p @ (h - E) ** 2)
    VarA = float((Q * A * A).sum() - E * E)
    r = A - h[:, None] - h[None, :] + E
    C1 = 2 * Vh + E - float((Q * r * r).sum())
    Ek = [float((Q * Ak[k]).sum()) for k in range(3)]
    X = 2 * sum(float((Q * Ak[i] * Ak[j]).sum()) - Ek[i] * Ek[j] for i, j in ((0, 1), (0, 2), (1, 2)))
    q111 = float((Q * Ak[0] * Ak[1] * Ak[2]).sum())
    hk = [(Wss * Ak[k]) @ p / m for k in range(3)]
    kappa = sum(float((Q * Ak[i] * Ak[j]).sum()) - float(p @ (hk[i] * hk[j])) for i in range(3) for j in range(3) if i != j)
    xs = STATES[S]
    # marginals
    full = np.zeros(343)
    full[S] = p
    P3 = full.reshape(7, 7, 7)
    e1, W1 = energy1(np.zeros(7), s)
    W2 = np.kron(W1, W1)
    pk = [P3.sum(axis=tuple(j for j in range(3) if j != k)) for k in range(3)]
    mk = [float(v @ W1 @ v) for v in pk]
    Hp = ent(p)
    gains, rel, MIp, MIq, mr, dk = [], [], [], [], [], []
    for k in range(3):
        pr = P3.sum(axis=k).reshape(49) if True else None
        mrk = float(pr @ W2 @ pr)
        mr.append(mrk)
        gains.append(mk[k] * mrk - m)
        rel.append(1 - m / (mk[k] * mrk))
        MIp.append(ent(pk[k]) + ent(pr) - Hp)
        lab_k = (xs[:, k][:, None] * 7 + xs[:, k][None, :]).ravel()
        rr = REST[k]
        lr = xs[:, rr[0]] * 7 + xs[:, rr[1]]
        lab_r = (lr[:, None] * 49 + lr[None, :]).ravel()
        qk = np.bincount(lab_k, weights=Q.ravel(), minlength=49)
        qr = np.bincount(lab_r, weights=Q.ravel(), minlength=49 * 49)
        MIq.append(ent(qk) + ent(qr) - ent(Q.ravel()))
        dk.append(mk[k] * mrk - T)
    TC = sum(ent(v) for v in pk) - Hp
    feats = {'min gain': min(gains), 'max gain': max(gains), 'sum gain': sum(gains),
             'min rel. gain': min(rel), 'max rel. gain': max(rel),
             'min MI_p': min(MIp), 'max MI_p': max(MIp), 'sum MI_p': sum(MIp),
             'min MI_q(blocks)': min(MIq), 'max MI_q(blocks)': max(MIq), 'sum MI_q(blocks)': sum(MIq),
             'TC_p': TC, 'prod3 - m': mk[0] * mk[1] * mk[2] - m,
             'min m(p_k)': min(mk), 'max m(p_k)': max(mk), 'min m(p_rest)': min(mr), 'max m(p_rest)': max(mr),
             'min deficit d_k': min(dk), 'max deficit d_k': max(dk)}
    pos = C1 + kappa
    return {'m': m, 'C1': C1, 'strict': strict, 'min_slack': float(sl.min()), 'lam_W': float(ev[0]), 'feats': feats,
            'X': X, 'q111': q111, 'kappa': kappa, 'kappa_over_pos': kappa / pos, 'Theta': 2 * Vh - (VarA - E),
            'support': len(S)}


def run(fn):
    d = json.loads(gzip.open(CH / fn).read())
    s, T = d['s'], d['T']
    with Pool(24) as P:
        res = P.map(analyse, [(pt['support'], s, T) for pt in d['points']], chunksize=16)
    m = np.array([r['m'] for r in res])
    C1 = np.array([r['C1'] for r in res])
    strict = np.array([r['strict'] for r in res])
    below = m <= T * (1 + 1e-13)
    neg = np.flatnonzero(C1 < 0)
    out = {'s': s, 'T': T, 'n_points': len(res), 'n_strict': int(strict.sum()), 'n_below': int(below.sum()),
           'neg': [{'m_minus_T': float(m[i] - T), 'C1': float(C1[i]), 'support': res[i]['support']} for i in neg],
           'stats': {}}
    keys = list(res[0]['feats'])
    for k in keys:
        v = np.array([r['feats'][k] for r in res])
        lo, hi = float(v[below].min()), float(v[below].max())
        vals = [float(v[i]) for i in neg]
        sides = ['inside' if lo < x < hi else ('ABOVE' if x >= hi else 'BELOW') for x in vals]
        out['stats'][k] = {'below_min': lo, 'below_max': hi, 'neg': vals, 'sides': sides}
    for k in ('X', 'q111', 'kappa_over_pos', 'Theta'):
        v = np.array([r[k] for r in res])
        out['stats'][k] = {'below_min': float(v[below].min()), 'below_max': float(v[below].max()),
                           'neg': [float(v[i]) for i in neg]}
    g = np.array([[r['feats']['min gain']] for r in res]).ravel()
    out['min_gain_all'] = float(g.min())
    out['n_zero_gain_pts'] = int((g < 1e-14).sum())
    kap = np.array([r['kappa'] for r in res])
    out['corr_kappa_C1_all'] = float(np.corrcoef(kap, C1)[0, 1])
    print('s=%.3f: %d pool points, %d strict (own float check), %d with m <= T, C1<0 points: %s' % (
        s, len(res), strict.sum(), below.sum(), [(round(e['m_minus_T'], 8), round(e['C1'], 5), e['support'])
                                                 for e in out['neg']]))
    for k, v in out['stats'].items():
        print('   %-20s below [%.6g, %.6g]  C1<0 values %s %s' % (k, v['below_min'], v['below_max'],
                                                                  ['%.5g' % x for x in v['neg']], v.get('sides', '')))
    print('   min gain over all points %.3e; points with min gain < 1e-14: %d; corr(kappa, C1) over pool = %.3f' % (
        out['min_gain_all'], out['n_zero_gain_pts'], out['corr_kappa_C1_all']), flush=True)
    return out


if __name__ == '__main__':
    res = [run('pool_s0600.json.gz'), run('pool_s0615.json.gz')]
    (HERE / 'v_pools.json').write_text(json.dumps(res, indent=1) + '\n')
    sys.exit(0)
