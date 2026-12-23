#!/usr/bin/env python3
"""Independent n9 candidate audit utility for Phase90 c7-v-w3.

Usage: python -B audit_candidate_n9.py candidate.json
candidate.json contains {"label": "...", "K": [[...9...], [...], [...]]}.
Computes RREF/rank/pivots, full kernel D in {0,+1,-1}^9, weight hist,
codeword weight distribution, and independent float stats. If candidate
is strictly lower than K_ORDER exact, report additive projections using
cached independent factor stats (see independent_phase90_baselines.json).
Exact Decimal>=180 must be supplied by worker/exact evaluator for strict
final acceptance; this script is independent structural/float audit.
"""
import itertools, json, math, os, sys
import numpy as np

U1 = 0.5549581320873712
LN = math.log(1.0 / U1)

def rref(A):
    A = [[int(x) % 7 for x in r] for r in A]
    m, n = len(A), len(A[0])
    piv = []; r = 0
    for c in range(n):
        p = next((i for i in range(r, m) if A[i][c] % 7), None)
        if p is None:
            continue
        A[r], A[p] = A[p], A[r]
        inv = pow(A[r][c], -1, 7)
        A[r] = [(x * inv) % 7 for x in A[r]]
        for i in range(m):
            if i != r and A[i][c] % 7:
                f = A[i][c]
                A[i] = [(A[i][j] - f * A[r][j]) % 7 for j in range(n)]
        piv.append(c); r += 1
    return A, piv

def kernel_D(K):
    rows = []
    for d in itertools.product((0, 1, 6), repeat=9):
        if all(sum(int(K[i][j]) * d[j] for j in range(9)) % 7 == 0 for i in range(len(K))):
            rows.append(d)
    return np.array(rows, dtype=np.int16)

def phi(C):
    C = max(1.0 / 7.0, min(1.0, C))
    best = float('inf')
    for m in range(1, 8):
        if abs(C - 1.0 / m) < 1e-12:
            best = min(best, math.log(m))
        if m == 1:
            continue
        for k in range(1, m):
            var = C / m - 1.0 / (m * m)
            if var < -1e-14:
                continue
            d = math.sqrt(max(0.0, var) / ((k / m) * (1.0 - k / m)))
            bb = 1.0 / m + (1.0 - k / m) * d
            aa = 1.0 / m - (k / m) * d
            if aa < -1e-12 or bb < -1e-12:
                continue
            aa = max(0.0, aa); bb = max(0.0, bb)
            H = 0.0
            if bb > 0:
                H -= k * bb * math.log(bb)
            if aa > 0:
                H -= (m - k) * aa * math.log(aa)
            if H < best:
                best = H
    return best

def stats(D):
    D = np.asarray(D, dtype=np.int16)
    n = D.shape[1]
    wt = np.sum(D != 0, axis=1)
    raw = np.array([U1 ** int(x) for x in wt], dtype=np.float64)
    Z = float(raw.sum()); w = raw / Z
    Cfull = float(np.sum(w * w))
    Ea = float(np.sum(w * wt)); target = float(Ea * LN)
    code = np.zeros(len(w), dtype=np.int64)
    EC = []; Eneg = []; Ephi = []
    for i in range(n):
        pref = code; digit = D[:, i].astype(np.int64); pair = pref * 7 + digit
        upref, invpref = np.unique(pref, return_inverse=True)
        mp = np.bincount(invpref, weights=w)
        upair, invpair = np.unique(pair, return_inverse=True)
        mq = np.bincount(invpair, weights=w)
        j = np.searchsorted(upref, upair // 7)
        grp = (mq / np.maximum(mp[j], 1e-300)) ** 2
        C = np.bincount(j, weights=grp, minlength=len(upref))
        C = np.clip(C, 1.0 / 7.0, 1.0)
        EC.append(float(np.sum(mp * C)))
        Eneg.append(float(np.sum(mp * (-np.log(C)))))
        Ephi.append(float(np.sum(mp * np.array([phi(float(c)) for c in C]))))
        code = invpair
    return {'D': int(len(D)), 'hist': [int(x) for x in np.bincount(wt, minlength=10)], 'Z': Z,
            'R_phi': float(np.sum(Ephi) - target), 'R2': float(np.sum(Eneg) - target),
            'RJ': float(-np.sum(np.log(EC)) - target), 'R_full': float(-math.log(Cfull) - target),
            'Ea': Ea, 'target': target, 'Cfull': Cfull, 'EC': EC}

def main():
    if len(sys.argv) != 2:
        print(__doc__); sys.exit(2)
    d = json.load(open(sys.argv[1]))
    K = d['K']
    rr, piv = rref(K)
    D = kernel_D(K)
    wts = {}
    for a in itertools.product(range(7), repeat=3):
        c = [sum(a[i] * int(K[i][j]) for i in range(3)) % 7 for j in range(9)]
        w = sum(x != 0 for x in c)
        wts[w] = wts.get(w, 0) + 1
    out = {'label': d.get('label', 'candidate'), 'K': K, 'RREF': rr, 'rank': len(piv),
           'pivots': piv, 'codeword_weight_dist': {str(k): v for k, v in sorted(wts.items())},
           'float_stats': stats(D)}
    out['hist_sum'] = sum(out['float_stats']['hist'])
    print(json.dumps(out, indent=1))
    if d.get('output'):
        json.dump(out, open(d['output'], 'w'), indent=1)

if __name__ == '__main__':
    main()
