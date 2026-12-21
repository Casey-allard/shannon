#!/usr/bin/env python3
"""Phase 19: exact known-point Q_C0 intervals, p_outer analytic C_full, common C0 optimum."""
import itertools
import json
import math
import os
import sys
import numpy as np

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(HERE, 'outputs')
sys.path.insert(0, os.path.abspath(os.path.join(HERE, '..', '..', '..', 'phase18', 'pod_s_spectral',
                                                'w3_scan_rj_rfull', 'scripts')))
import seq_lib as S
P = 7; U1 = S.U1


def interval(C, target):
    A = 1.0 - target
    if A - math.log(C) - 1.0 < -1e-15:
        return None
    lo = 1e-12; hi = C
    for _ in range(100):
        mid = math.sqrt(lo * hi)
        if A - math.log(mid) - C / mid < 0: lo = mid
        else: hi = mid
    left = hi
    lo = C; hi = 1e8
    for _ in range(200):
        mid = math.sqrt(lo * hi)
        if A - math.log(mid) - C / mid < 0: hi = mid
        else: lo = mid
    return [left, lo]


def main():
    with open(os.path.abspath(os.path.join(HERE, '..', '..', '..', 'phase8', 'pod_s_spectral',
                                           'w3_extreme_face', 'outputs', '01_face_sampling.json'))) as f:
        d8 = json.load(f)
    p1 = np.array(d8['n1']['best_p']); p2 = np.array(d8['n2']['best_p'])
    H = np.zeros(343)
    for i, x in enumerate(itertools.product(range(P), repeat=3)):
        if (x[0] + 2 * x[1] + 3 * x[2]) % P == 0: H[i] = 1.0 / 49.0
    rH = S.evaluate(H, 3); CH = rH['Cfull']
    pts = {'H': (rH, 3), 'p1': (S.evaluate(p1, 1), 1), 'p2': (S.evaluate(p2, 2), 2),
           'p1cub': (S.evaluate(np.einsum('i,j,k->ijk', p1, p1, p1).ravel(), 3), 3),
           'p1xp2': (S.evaluate(np.kron(p1, p2), 3), 3),
           'uniform3': (S.evaluate(np.ones(343) / 343, 3), 3)}
    # H x H product
    pts['HxH'] = ({'Cfull': CH ** 2, 'target': 2 * rH['target'], 'Rfull': -2 * math.log(CH) - 2 * rH['target']}, 6)
    # p_outer analytic weight enumerator on D6 cap H6
    from collections import Counter
    kvec = (1, 2, 3, 1, 2, 3)
    cnt = Counter()
    for d in itertools.product((-1, 0, 1), repeat=6):
        if sum(kvec[j] * d[j] for j in range(6)) % P == 0:
            w = sum(1 for z in d if z != 0); cnt[w] += 1
    p0 = 1.0 / (7 ** 5); mth = S.TH ** (-6)
    B = p0 ** 2 * sum(c * U1 ** (2 * w) for w, c in cnt.items())
    C = B / mth ** 2
    Sa = p0 * sum(c * w * U1 ** w for w, c in cnt.items())
    target = Sa / mth * math.log(1.0 / U1)
    pts['p_outer'] = ({'Cfull': C, 'target': target, 'Rfull': -math.log(C) - target}, 6)
    rows = {}
    L = 0.0; R = 1e9
    for name, (r, n) in pts.items():
        iv = interval(r['Cfull'], r['target'])
        rows[name] = {'n': n, 'Cfull': r['Cfull'], 'target': r['target'], 'Rfull': r['Rfull'],
                      'interval': iv}
        L = max(L, iv[0]); R = min(R, iv[1])
    # optimize common C0 margin over all known points + scanned vertices/mixtures
    with open(os.path.join(OUT, '01_qc0_scan.json')) as f:
        scan = json.load(f)
    sample_CT = [(r['Cfull'], r['target']) for r in rows.values()]
    for v in scan.get('vertices', []) + scan.get('mixtures', []):
        sample_CT.append((v['Cfull'], v['target']))
    # scan vertices regenerate? scan output vertices includes Cfull/target yes
    def minQ(c):
        return min(1 - math.log(c) - C / c - t for C, t in sample_CT)
    best = (-1, None)
    lo, hi = L, R
    # golden-ish grid then refine ternary (min of concave Q functions is concave? each Q concave, min concave in c)
    for _ in range(120):
        m1 = lo + (hi - lo) / 3; m2 = hi - (hi - lo) / 3
        if minQ(m1) < minQ(m2): lo = m1
        else: hi = m2
    cstar = (lo + hi) / 2
    bestval = minQ(cstar)
    # per known Q at C0 star
    for name, r in rows.items():
        r['Q_at_C0star'] = 1 - math.log(cstar) - r['Cfull'] / cstar - r['target']
        r['Q_at_1'] = 1 - r['Cfull'] - r['target']
    out = {'C0_H': CH, 'known': rows, 'known_interval_intersection': [L, R],
           'C0_star_best': cstar, 'min_Q_over_samples_at_C0star': bestval,
           'min_Q_at_CH_over_scan': scan.get('vertices_summary', {}).get('min_Q_C0H'),
           'pn_outer_weight_counts': dict(cnt),
           'note': 'Q=1-lnC0-C_full/C0-target (normalized tangent; m=theta^-n constant on P_n; equivalently m^2 Q matches task normalization).'}
    with open(os.path.join(OUT, '02_dual_intervals.json'), 'w') as f:
        json.dump(out, f, indent=2)
    print('intervals', {k: [round(x, 8) for x in v['interval']] for k, v in rows.items()})
    print('intersection', L, R, 'C0star', cstar, 'best minQ', bestval)
    print('p_outer C,target,Rfull,Qstar', rows['p_outer'])
    print('H Qstar', rows['H']['Q_at_C0star'], 'H Q1', rows['H']['Q_at_1'], 'HxH Qstar', rows['HxH']['Q_at_C0star'])


if __name__ == '__main__':
    main()
