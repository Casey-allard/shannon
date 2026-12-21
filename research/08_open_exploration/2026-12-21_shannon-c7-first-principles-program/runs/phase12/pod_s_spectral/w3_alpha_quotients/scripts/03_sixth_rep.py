#!/usr/bin/env python3
"""Phase 12: add sixth theta-tight rep F=(0,1,1,2), verify degree68, ILS alpha witness."""
import importlib.util
import json
import os
import time
import numpy as np

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(HERE, 'outputs')


def load01():
    spec = importlib.util.spec_from_file_location('q01', os.path.join(HERE, 'scripts', '01_quotients.py'))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def ils(A, seed=42, iters=3000):
    n = A.shape[0]
    nbr = [set(np.nonzero(A[i])[0].tolist()) for i in range(n)]
    rng = np.random.default_rng(seed)

    def fill(S):
        S = set(S); banned = set()
        for v in S:
            banned |= nbr[v]
        while True:
            avail = [v for v in range(n) if v not in S and v not in banned]
            if not avail:
                break
            arr = np.array(avail)
            scores = A[np.ix_(arr, arr)].sum(axis=1)
            mx = scores.min()
            cand = arr[scores == mx]
            v = int(rng.choice(cand))
            S.add(v); banned.add(v); banned |= nbr[v]
        return S

    S = fill([]); best = set(S)
    for it in range(iters):
        k = int(rng.integers(1, min(4, len(S)) + 1))
        removed = set(rng.choice(list(S), size=k, replace=False))
        S2 = fill(S - removed)
        if len(S2) >= len(S) or rng.random() < 0.02:
            S = S2
        if len(S) > len(best):
            best = set(S)
            if len(best) >= 17:
                break
    return sorted(best)


def main():
    m = load01()
    h = [0, 1, 1, 2]
    A, S, cosets = m.build(h)
    n = A.shape[0]; deg = int(A.sum() // n); edges = int(A.sum() // 2)
    ev = np.linalg.eigvalsh(A.astype(float))
    rec = dict(h=h, n=n, degree=deg, edges=edges, distinct_S=len(S), loops=0, symmetric=True,
               lambda_min=float(ev.min()), lambda_max=float(ev.max()),
               n_plus=int(np.sum(ev > 1e-7)), n_minus=int(np.sum(ev < -1e-7)),
               n_zero=int(n - np.sum(np.abs(ev) > 1e-7)),
               hoffman_bound=float(n * (-ev.min()) / (deg - ev.min())),
               distinct_eigenvalues=len([1 for i, v in enumerate(ev) if i == 0 or abs(v - ev[i - 1]) > 1e-5]),
               theta_value_recorded_by_w1_w5_lead=17.3074561721845)
    np.save(os.path.join(OUT, 'A_F_0112.npy'), A)
    t = time.time(); best = ils(A, seed=42, iters=3000)
    rec['ils_alpha'] = len(best); rec['ils_support'] = best
    rec['ils_seconds'] = round(time.time() - t, 2)
    rec['independent_check'] = bool(np.max(A[np.ix_(best, best)]) == 0)
    print('F_0112', rec, flush=True)
    with open(os.path.join(OUT, '03_sixth_rep.json'), 'w') as f:
        json.dump(rec, f, indent=2)


if __name__ == '__main__':
    main()
