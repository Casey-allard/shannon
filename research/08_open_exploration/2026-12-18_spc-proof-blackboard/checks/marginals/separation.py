#!/usr/bin/env python3
"""Does any marginal statistic separate the C1 < 0 points from the below-line points?

Usage: separation.py stats_s0600.json [stats_s0615.json ...]  (writes separation.json next to this script)
For each statistic: its range over the below-line set {m <= T} and its value at every C1 < 0 point.
'inside' means a C1 < 0 point lies within the below-line range, so no one-sided threshold on that statistic
can both exclude the C1 < 0 point and keep every below-line point.
"""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from mlib import load_json  # noqa: E402

HERE = Path(__file__).resolve().parent


def features(P, T):
    g = np.array([p['gain'] for p in P])
    rg = np.array([p['relgain'] for p in P])
    MIp = np.array([p['MI_p'] for p in P])
    MIq = np.array([p['MI_q'] for p in P])
    mk = np.array([p['m_k'] for p in P])
    mr = np.array([p['m_rest'] for p in P])
    dk = mk * mr - T
    Ip = np.array([p['I_pattern_split'] for p in P])
    kap = np.array([p['kappa_split'] for p in P])
    col = lambda key: np.array([p[key] for p in P])
    marginal = {
        'min gain': g.min(1), 'max gain': g.max(1), 'sum gain': g.sum(1),
        'min rel. gain': rg.min(1), 'max rel. gain': rg.max(1),
        'min MI_p': MIp.min(1), 'max MI_p': MIp.max(1), 'sum MI_p': MIp.sum(1),
        'min MI_q(blocks)': MIq.min(1), 'max MI_q(blocks)': MIq.max(1), 'sum MI_q(blocks)': MIq.sum(1),
        'TC_p': col('TC_p'), 'prod3 - m': col('prod3') - col('m'),
        'min m(p_k)': mk.min(1), 'max m(p_k)': mk.max(1), 'min m(p_rest)': mr.min(1), 'max m(p_rest)': mr.max(1),
        'min deficit d_k': dk.min(1), 'max deficit d_k': dk.max(1),
    }
    pairlaw = {
        'CC = 2 sum Cov_q(a_i,a_j)': col('CC'), 'q(111)': np.array([p['pattern_q']['111'] for p in P]),
        'TC of (a_1,a_2,a_3) under q': col('TC_pattern'), 'max I_q(a_k; a_rest)': Ip.max(1),
        'min kappa (split cross term)': kap.min(1), 'Vh': col('Vh'), 'D = E_q(h(X)-h(Y))^2': col('D'),
        'q_x (diagonal mass)': col('q_x'), 'E': col('E'), 'sum E_k^2': col('sumE2'),
    }
    return marginal, pairlaw


def run(path):
    D = load_json(path)
    P, T = D['points'], D['T']
    m = np.array([p['m'] for p in P])
    C1 = np.array([p['C1'] for p in P])
    below = m <= T * (1 + 1e-13)
    neg = np.flatnonzero(C1 < 0)
    marginal, pairlaw = features(P, T)
    res = {'s': D['s'], 'T': T, 'n_points': len(P), 'n_below': int(below.sum()), 'n_neg': int(len(neg)),
           'neg_points': [{'m': float(m[i]), 'm_minus_T': float(m[i] - T), 'C1': float(C1[i]), 'tags': P[i]['tags'],
                           'support': P[i]['support']} for i in neg], 'marginal': {}, 'pairlaw': {}}
    print('s = %.4f: %d strict local minimisers, %d below T, %d with C1 < 0 (all above T: %s)'
          % (D['s'], len(P), below.sum(), len(neg), bool((m[neg] > T).all())))
    for fam, feats in (('marginal', marginal), ('pairlaw', pairlaw)):
        print('  [%s statistics]  %-30s %11s %11s   values at C1<0 points -> verdict' % (fam, '', 'below min', 'below max'))
        for k, v in feats.items():
            lo, hi = float(v[below].min()), float(v[below].max())
            vals = [float(v[i]) for i in neg]
            side = ['inside' if lo <= x <= hi else ('above' if x > hi else 'below') for x in vals]
            verdict = 'separates (%s)' % side[0] if len(set(side)) == 1 and side[0] != 'inside' else \
                ('no' if all(sd == 'inside' for sd in side) else 'mixed')
            res[fam][k] = {'below_min': lo, 'below_max': hi, 'neg_values': vals, 'sides': side, 'verdict': verdict,
                           'corr_with_C1_below': float(np.corrcoef(v[below], C1[below])[0, 1])}
            shown = ', '.join('%.4g' % x for x in vals[:4]) + (' ...' if len(vals) > 4 else '')
            print('  %-47s %11.5g %11.5g   %s -> %s' % (k, lo, hi, shown, verdict))
    return res


if __name__ == '__main__':
    out = [run(p) for p in sys.argv[1:]]
    (HERE / 'separation.json').write_text(json.dumps(out, indent=1) + '\n')
