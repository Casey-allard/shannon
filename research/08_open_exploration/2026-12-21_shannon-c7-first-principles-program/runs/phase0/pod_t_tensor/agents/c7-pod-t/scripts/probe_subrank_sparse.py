#!/usr/bin/env python3
"""Probe whether sparse C7-fitting 3-tensors fail to admit a D_4 restriction (diagnostic)."""
import sys, os, json, itertools
sys.dont_write_bytecode = True
os.environ["CUDA_VISIBLE_DEVICES"] = ""
import numpy as np
from scipy.optimize import least_squares

N = 7
SUP = [t for t in itertools.product(range(N), repeat=3)
       if all(t[a] == t[b] or (t[a]-t[b]) % N in (1, N-1)
              for a in range(3) for b in range(a+1, 3))]
OFF = [t for t in SUP if not (t[0] == t[1] == t[2])]

def residual(p, T, m):
    A = p[:N*m].reshape(N, m)
    B = p[N*m:2*N*m].reshape(N, m)
    C = p[2*N*m:].reshape(N, m)
    R = np.einsum('abc,ai,bj,ck->ijk', T, A, B, C)
    res = (R - np.einsum('ijj->ij', np.zeros_like(R)))  # placeholder
    out = R.copy()
    for i in range(m):
        out[i, i, i] -= 1.0
    return out.ravel()

def try_restrict(T, m=4, tries=3, seed=0, maxn=2500):
    rng = np.random.default_rng(seed)
    best = np.inf
    for tr in range(tries):
        p0 = rng.normal(size=3 * N * m)
        try:
            sol = least_squares(residual, p0, args=(T, m), method='trf',
                                max_nfev=maxn, xtol=1e-13, ftol=1e-13)
            val = float(np.max(np.abs(sol.fun)))
        except Exception:
            val = np.inf
        best = min(best, val)
    return best

def rand_fitting_on_support(off_subset, rng, field_mod=None):
    T = np.zeros((N, N, N))
    for v in range(N):
        T[v, v, v] = 1.0
    for t in off_subset:
        if field_mod is None:
            T[t] = rng.normal()
        else:
            T[t] = float(rng.integers(1, field_mod))
    return T

def main():
    rng = np.random.default_rng(20261221)
    out = {}
    # support size scan with random subsets
    for k in [0, 2, 4, 8, 12, 16, 24, 32, 42]:
        vals = []
        for rep in range(6):
            sub = [OFF[i] for i in rng.choice(len(OFF), size=k, replace=False)]
            T = rand_fitting_on_support(sub, rng)
            vals.append(try_restrict(T, 4, tries=2, seed=10*k+rep, maxn=1500))
        out[f'k={k}'] = {'residuals': [float(v) for v in vals], 'min': float(min(vals)), 'max': float(max(vals))}
    # check D5 on full generic tensor
    T = rand_fitting_on_support(OFF, rng)
    out['dense_m5'] = float(try_restrict(T, 5, tries=3, seed=999, maxn=3000))
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'outputs', 'probe_subrank_sparse.json'), 'w') as f:
        json.dump(out, f, indent=1)
    print(json.dumps(out, indent=1))

if __name__ == '__main__':
    main()
