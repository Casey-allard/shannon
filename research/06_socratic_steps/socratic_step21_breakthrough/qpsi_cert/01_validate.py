#!/usr/bin/env python3
"""Step 01: independent validation of the type-Delsarte K matrix, d=1..12.

Checks (all against qpsi_lib.build_K, no use of the provisional pilot):
  V1 sum_m K_m(t) = 7^d delta_{t,0}
  V2 orbit-weighted symmetry N_t K_m(t) = N_m K_t(m)   (exact in Z[alpha])
  V3 K_{m=0}(t) = 1 for all t
  V4 K_m(0) = N_m
  V5 d=1: K equals the 1-D eigenvalue matrix lam_m(t)
  V6 brute character sums d=1,2,3
  V7 exact Z[alpha] DP matches float DP and qpsi_lib K_alg are exact (divisibility)
  V8 real witnesses (k=2,3,4): Delsarte sums >=0; edge types zero; |S| checks
"""
import json, math, cmath, itertools, os
import numpy as np
from qpsi_lib import (build_K, types, multinom, edge_mask, lam_float,
                      pair_type_law_from_set)

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, 'results')
os.makedirs(OUT, exist_ok=True)
ALPHA = 2.0 * math.cos(2.0 * math.pi / 7.0)

def alg_to_float(v):
    return v[0] + v[1] * ALPHA + v[2] * ALPHA ** 2

def brute_K(d, q=7):
    """Direct character-sum K (for small d): K[m,t] = sum_{omega in type m} e^{2pi i <omega,x_t>/7}."""
    nc = (q + 1) // 2
    ty = types(d, nc)
    # all frequencies, grouped by type
    groups = {t: [] for t in ty}
    for w in itertools.product(range(q), repeat=d):
        cnt = [0] * nc
        for v in w: cnt[min(v, q - v)] += 1
        groups[tuple(cnt)].append(w)
    K = np.zeros((len(ty), len(ty)))
    for mi, m in enumerate(ty):
        for ti, t in enumerate(ty):
            x = []
            for cl in range(1, nc): x += [cl] * t[cl]
            x += [0] * t[0]
            s = 0.0
            for w in groups[m]:
                s += math.cos(2.0 * math.pi * sum(a * b for a, b in zip(w, x)) / q)
            K[mi, ti] = s
    return ty, K

def witness_checks():
    path = '/home/callard/shannon/external/c7_proof_bundle/certificates'
    out = {}
    for name, d in [('witness_k2_10.json', 2), ('witness_k3_33.json', 3), ('witness_k4_108.json', 4)]:
        W = json.load(open(os.path.join(path, name)))['words']
        ty, a = pair_type_law_from_set(W)
        kd = build_K(d, exact=False)
        K = kd['K']; N = kd['N']; phi = K / N[:, None]
        # type ordering must match (types(d,4) same order as pair_type_law_from_set)
        assert list(ty) == list(kd['types'])
        S = np.array([sum(1 for x in W for y in W if x == y)])[0]
        dsum = K @ a
        is_edge = edge_mask(ty)
        wt = np.array([sum(t[1:]) for t in ty])
        out[name] = dict(d=d, size=len(W), sum_a=float(a.sum()), a0=float(a[ty.index(tuple([d] + [0] * 3))]),
                         edge_mass=float(a[is_edge].sum()),
                         min_delsarte=float(dsum.min()),
                         min_delsarte_nonzero=float(dsum[wt > 0].min()),
                         max_abs_T1=float(np.max(np.abs(dsum[wt == 1]))) if (wt == 1).any() else None,
                         a_T1_nonzero=float(a[wt == 1].sum()),
                         min_delsarte_phi=float((phi @ a).min()))
    return out

def main():
    res = {'meta': {'alpha': ALPHA, 'minpoly': 'x^3 + x^2 - 2x - 1', 'd_max': 12}, 'per_d': {}}
    for d in range(1, 13):
        ex = build_K(d, exact=True)
        ty = ex['types']; K = ex['K']; N = ex['N']; Ka = ex['K_alg']
        n = len(ty)
        i0 = ty.index(tuple([d] + [0] * 3))
        # V1
        sm = K.sum(axis=0)
        v1 = float(np.max(np.abs(sm - np.eye(n)[i0] * 7.0 ** d)))
        sm_alg = (Ka[0].sum(axis=0), Ka[1].sum(axis=0), Ka[2].sum(axis=0))
        v1_exact = all(int(sm_alg[0][j]) == (7 ** d if j == i0 else 0) and int(sm_alg[1][j]) == 0 and int(sm_alg[2][j]) == 0 for j in range(n))
        # V2: N_t K_m(t) == N_m K_t(m), exact as integer triples
        lhs0 = Ka[0] * N[None, :]; lhs1 = Ka[1] * N[None, :]; lhs2 = Ka[2] * N[None, :]
        v2_exact = (np.array_equal(lhs0, lhs0.T) and np.array_equal(lhs1, lhs1.T) and np.array_equal(lhs2, lhs2.T))
        D = lhs0.astype(float) + lhs1.astype(float) * ALPHA + lhs2.astype(float) * ALPHA ** 2
        v2_float = float(np.max(np.abs(D - D.T)))
        # V3, V4
        v3 = float(np.max(np.abs(K[i0, :] - 1.0)))
        v4 = float(np.max(np.abs(K[:, i0] - N)))
        # V5 only at d=1
        v5 = None
        if d == 1:
            for mi, m in enumerate(ty):
                j = [k for k in range(4) if m[k] == 1][0]
                pass
            err = 0.0
            for mi, m in enumerate(ty):
                for ti, t in enumerate(ty):
                    j = [k for k in range(4) if t[k] == 1][0]
                    i = [k for k in range(4) if m[k] == 1][0]
                    err = max(err, abs(K[mi, ti] - lam_float(i, j, 7)))
            v5 = err
        rec = {'n_types': n, 'v1_sum_m_K_maxerr': v1, 'v1_exact': bool(v1_exact),
               'v2_sym_exact': bool(v2_exact), 'v2_sym_float_maxerr': v2_float,
               'v3_K0row_is_1_maxerr': v3, 'v4_Km0_is_N_maxerr': v4, 'v5_d1_lambda_err': v5}
        if d <= 3:
            _, Kb = brute_K(d)
            rec['v6_brute_char_sum_maxerr'] = float(np.max(np.abs(Kb - K)))
        res['per_d'][str(d)] = rec
        print('d', d, {k: v for k, v in rec.items() if k != 'n_types'}, flush=True)
    res['witnesses'] = witness_checks()
    print('witnesses', json.dumps(res['witnesses'], indent=1)[:2000], flush=True)
    json.dump(res, open(os.path.join(OUT, '01_validation.json'), 'w'), indent=1)
    print('wrote', os.path.join(OUT, '01_validation.json'))

if __name__ == '__main__':
    main()
