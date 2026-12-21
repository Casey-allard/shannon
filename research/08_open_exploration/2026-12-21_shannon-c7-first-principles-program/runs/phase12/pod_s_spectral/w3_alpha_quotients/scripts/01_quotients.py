#!/usr/bin/env python3
r"""Phase 12: build the five theta-tight m=4 quotient Cayley graphs Q_H.

Q_H = Cay(F7^4/H, S), S = {pi(d): d in D4\{0}}, D4={0,+-1}^4.
Canonical coset representative = lexicographic minimum of x + m h.
"""
import itertools
import json
import math
import os
import numpy as np

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(HERE, 'outputs')
os.makedirs(OUT, exist_ok=True)
P = 7
D = [tuple(x) for x in itertools.product((-1, 0, 1), repeat=4)]
REPS = {
    'A_0123': [0, 1, 2, 3],
    'B_1112': [1, 1, 1, 2],
    'C_1113': [1, 1, 1, 3],
    'D_1122': [1, 1, 2, 2],
    'E_1123': [1, 1, 2, 3],
}


def canon(x, h):
    x = [z % P for z in x]
    return min(tuple((x[i] + m * h[i]) % P for i in range(4)) for m in range(P))


def build(h):
    S = set()
    for d in D:
        if d == (0, 0, 0, 0):
            continue
        S.add(canon(d, h))
    # all cosets via all group elements
    cosets = sorted({canon(x, h) for x in itertools.product(range(P), repeat=4)})
    assert len(cosets) == 343
    idx = {c: i for i, c in enumerate(cosets)}
    n = len(cosets)
    A = np.zeros((n, n), dtype=np.int8)
    for i, x in enumerate(cosets):
        for s in S:
            y = canon([x[k] + s[k] for k in range(4)], h)
            j = idx[y]
            if j == i:
                raise AssertionError('loop')
            A[i, j] = 1
    assert np.array_equal(A, A.T)
    assert all(A[i, i] == 0 for i in range(n))
    degs = A.sum(axis=1)
    return A, S, cosets


def dual_eigenvalues(h):
    # H^perp = {k in F7^4: k.h=0 mod7}; size 7^3=343
    vals = []
    for k in itertools.product(range(P), repeat=4):
        if sum(k[i] * h[i] for i in range(4)) % P:
            continue
        prod = 1.0
        for i in range(4):
            prod *= 1.0 + 2.0 * math.cos(2.0 * math.pi * k[i] / P)
        vals.append(prod - 1.0)
    return np.array(sorted(vals))


def main():
    out = {'reps': REPS, 'results': {}}
    for name, h in REPS.items():
        A, S, cosets = build(h)
        n = A.shape[0]
        d = int(A.sum() // n)
        edges = int(A.sum() // 2)
        ev = dual_eigenvalues(h)
        evA = np.linalg.eigvalsh(A.astype(float))
        spec_res = float(np.max(np.abs(np.sort(ev) - evA)))
        lam_min = float(ev.min())
        hoffman = n * (-lam_min) / (d - lam_min) if d - lam_min > 0 else None
        nplus = int(np.sum(ev > 1e-8)); nminus = int(np.sum(ev < -1e-8)); nzero = n - nplus - nminus
        rec = dict(h=h, n=n, degree=d, edges=edges, distinct_S=len(S), loops=0,
                   symmetric=True, spectrum_residual_vs_eigvalsh=spec_res,
                   lambda_min=lam_min, lambda_max=float(ev.max()),
                   n_plus=nplus, n_minus=nminus, n_zero=nzero,
                   cvetkovic_min=min(nplus, nminus),
                   hoffman_bound=hoffman,
                   theta_reference=3.3176672073940954 ** 4 / 7.0,
                   alpha_trivial_floor=14.0 / 1.0)
        out['results'][name] = rec
        np.save(os.path.join(OUT, f'A_{name}.npy'), A)
        print(name, 'deg', d, 'edges', edges, '|S|', len(S), 'lam_min', lam_min,
              'Hoffman', hoffman, 'inertia', (nplus, nminus, nzero), flush=True)
    with open(os.path.join(OUT, '01_quotients.json'), 'w') as f:
        json.dump(out, f, indent=2)


if __name__ == '__main__':
    main()
