#!/usr/bin/env python3
"""Linear-separation test in marginal-statistic space.

Usage: hull_test.py stats_s0600.json [stats_s0615.json ...]  (writes hull_test.json)
For each C1 < 0 point and each feature family, decide by LP (HiGHS) whether its feature vector lies in the convex hull
of the below-line feature vectors. Inside the hull means no linear threshold on those features separates it from the
below-line set. Features are coordinate-permutation invariant (sorted split triples). Also reports the nearest
below-line point in standardised feature space and its C1.
"""
import json
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

sys.path.insert(0, str(Path(__file__).resolve().parent))
from mlib import load_json  # noqa: E402

HERE = Path(__file__).resolve().parent


def fam(P, T):
    srt = lambda key: np.sort(np.array([p[key] for p in P]), axis=1)
    g, rg, mi, mq = srt('gain'), srt('relgain'), srt('MI_p'), srt('MI_q')
    mk, mr = srt('m_k'), srt('m_rest')
    col = lambda key: np.array([p[key] for p in P])[:, None]
    d3 = col('prod3') - col('m')
    return {
        'gains (sorted triple) + prod3-m': np.hstack([g, d3]),
        'relative gains (sorted triple)': rg,
        'MI_p (sorted triple) + TC_p': np.hstack([mi, col('TC_p')]),
        'MI_q blocks (sorted triple)': mq,
        'm(p_k), m(p_rest) (sorted triples)': np.hstack([mk, mr]),
        'all of the above (17 features)': np.hstack([g, d3, rg, mi, col('TC_p'), mq, mk, mr]),
        'control: CC, q(111)': np.hstack([col('CC'), np.array([p['pattern_q']['111'] for p in P])[:, None]]),
    }


def in_hull(X, x):
    n = len(X)
    A_eq = np.vstack([X.T, np.ones((1, n))])
    b_eq = np.concatenate([x, [1.0]])
    r = linprog(np.zeros(n), A_eq=A_eq, b_eq=b_eq, bounds=[(0, None)] * n, method='highs')
    return r.status == 0


def run(path):
    D = load_json(path)
    P, T = D['points'], D['T']
    m = np.array([p['m'] for p in P])
    C1 = np.array([p['C1'] for p in P])
    below = np.flatnonzero(m <= T * (1 + 1e-13))
    neg = np.flatnonzero(C1 < 0)
    res = {'s': D['s'], 'families': {}}
    print('s = %.4f: %d below-line points, %d C1<0 points' % (D['s'], len(below), len(neg)))
    for name, X in fam(P, T).items():
        mu, sd = X[below].mean(0), X[below].std(0) + 1e-300
        Z = (X - mu) / sd
        rows = []
        for i in neg:
            inside = in_hull(Z[below], Z[i])
            dist = np.linalg.norm(Z[below] - Z[i], axis=1)
            j = below[np.argmin(dist)]
            rows.append({'inside_hull': bool(inside), 'nearest_below_dist': float(dist.min()), 'nearest_below_C1': float(C1[j]),
                         'nearest_below_m_minus_T': float(m[j] - T)})
        # calibration: leave-one-out, how many below-line points lie outside the hull of the other below-line points,
        # and the median nearest-neighbour distance among below-line points
        loo_out = sum(not in_hull(Z[np.setdiff1d(below, [i])], Z[i]) for i in below)
        nn = [np.sort(np.linalg.norm(Z[below] - Z[i], axis=1))[1] for i in below]
        res['families'][name] = {'neg': rows, 'loo_outside_fraction': loo_out / len(below),
                                 'median_nn_dist_below': float(np.median(nn))}
        print('  %-38s inside hull: %s | LOO below-line outside own hull: %.0f%% | nearest below-line point: dist %s '
              '(median below-line NN dist %.2f), its C1 %s' % (
                  name, [r['inside_hull'] for r in rows], 100 * loo_out / len(below),
                  ['%.2f' % r['nearest_below_dist'] for r in rows], float(np.median(nn)),
                  ['%.3f' % r['nearest_below_C1'] for r in rows]))
    return res


if __name__ == '__main__':
    out = [run(p) for p in sys.argv[1:]]
    (HERE / 'hull_test.json').write_text(json.dumps(out, indent=1) + '\n')
