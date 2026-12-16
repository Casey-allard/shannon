#!/usr/bin/env python3
"""Seat geometry-fourier: discrete Fourier mass profile of exact small-n optima,
and the BCK (signed Fourier) pass-band criterion.
Computation only; writes JSON next to this script."""
import json, math, itertools, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = '/home/callard/shannon/external/c7_proof_bundle/certificates/'
THETA = 3.3176672073940954

def cls(v): return min(v % 7, (-v) % 7)

def load_witness(d):
    if d == 1:
        return [(0,), (2,), (4,)]
    fn = BASE + {2: 'witness_k2_10.json', 3: 'witness_k3_33.json',
                 4: 'witness_k4_108.json', 5: 'witness_k5_367.json'}[d]
    return [tuple(w) for w in json.load(open(fn))['words']]

def verify_independent(S, d):
    bad = 0
    for i in range(len(S)):
        for j in range(i+1, len(S)):
            if all(cls(S[i][k] - S[j][k]) <= 1 for k in range(d)):
                bad += 1
    return bad

def fourier_profile(S, d):
    n = 7**d
    f = np.zeros(n, dtype=np.float64)
    pow7 = [7**i for i in range(d)]
    for w in S:
        f[sum(w[i]*pow7[i] for i in range(d))] = 1.0
    F = np.fft.fftn(f.reshape([7]*d))
    P = np.abs(F)**2
    P = P.ravel()
    M = len(S)
    total = P.sum()
    # digit types: t_i = # coords with |xi|=i (i=0,1,2,3)
    wt = np.zeros(n, dtype=np.int64)
    has3 = np.zeros(n, dtype=bool)
    all3 = np.zeros(n, dtype=bool)   # all nonzero coords have |x|=3  (the '+-3 shell')
    for idx in range(n):
        z = idx; w = 0; h3 = False; a3 = True
        for _ in range(d):
            v = z % 7; z //= 7; a = cls(v)
            if a: w += 1
            if a == 3: h3 = True
            if a and a != 3: a3 = False
        wt[idx] = w; has3[idx] = h3; all3[idx] = a3 and (w > 0)
    p = P / (n * M)   # normalised: sum = 1
    out = {'d': d, 'M': M, 'theta_d': THETA**d, 'M_over_7d': M/n, 'rho': M/THETA**d}
    out['P_pass'] = float(p[~has3].sum())
    out['P_nullcone'] = float(p[has3].sum())
    out['P_3shell_nonzero'] = float(p[all3].sum())
    out['threshold_theta_over_7_d'] = float((THETA/7)**d)
    out['BCK_passband_holds'] = bool(out['P_pass'] > out['threshold_theta_over_7_d'])
    out['by_weight'] = {str(w): float(p[wt == w].sum()) for w in range(d+1)}
    out['P_pass_by_weight'] = {str(w): float(p[(wt == w) & (~has3)].sum()) for w in range(d+1)}
    out['p0'] = float(p[0])
    return out

if __name__ == '__main__':
    res = []
    for d in [1,2,3,4,5]:
        S = load_witness(d)
        bad = verify_independent(S, d)
        r = fourier_profile(S, d)
        r['bad_pairs'] = bad
        res.append(r)
        print(f"d={d} M={r['M']} rho={r['rho']:.4f} bad={bad}")
        print(f"   P_pass={r['P_pass']:.6e}  thresh=(theta/7)^d={r['threshold_theta_over_7_d']:.6e}  holds={r['BCK_passband_holds']}")
        print(f"   P_null={r['P_nullcone']:.6f}  p0={r['p0']:.6e}  P_3shell={r['P_3shell_nonzero']:.6e}")
        print('   by_weight', {k: round(v,5) for k,v in r['by_weight'].items()})
        print('   pass_by_weight', {k: round(v,5) for k,v in r['P_pass_by_weight'].items()})
    json.dump({'theta': THETA, 'results': res}, open(os.path.join(HERE, 'w1_fourier_stats.json'), 'w'), indent=1)
    print('saved', os.path.join(HERE, 'w1_fourier_stats.json'))