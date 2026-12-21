#!/usr/bin/env python3
"""Probe: is D_4 a restriction of an explicit C7-fitting 3-tensor?  (numerical diagnostic)"""
import sys, os, json
sys.dont_write_bytecode = True
os.environ["CUDA_VISIBLE_DEVICES"] = ""
import numpy as np
from scipy.optimize import least_squares

N = 7

def fitting_support(d=3):
    import itertools
    return [t for t in itertools.product(range(N), repeat=d)
            if all(t[a] == t[b] or (t[a]-t[b]) % N in (1, N-1)
                   for a in range(d) for b in range(a+1, d))]

def tensors_from_fitting_params():
    sup = fitting_support(3)
    return sup

def eval_T(x, sup):
    T = np.zeros((N, N, N))
    for (a, b, c), v in zip(sup, x):
        T[a, b, c] = v
    return T

def make_fitting(rng, diag=1.0, target='random', seed_off=None):
    sup = fitting_support(3)
    x = rng.normal(size=len(sup))
    # normalize diagonal entries: find diag positions
    T = eval_T(x, sup)
    for v in range(N):
        if target == 'clique':
            T[v, v, v] = 1.0
        else:
            T[v, v, v] = 1.0
    # set all diag to 1 by scaling: simpler: rebuild x with diag fixed
    x = x.copy()
    for k, t in enumerate(sup):
        if t[0] == t[1] == t[2]:
            x[k] = 1.0
    return eval_T(x, sup)

def restriction_diag_residual(p, T, m=4):
    A = p[:N*m].reshape(N, m)
    B = p[N*m:2*N*m].reshape(N, m)
    C = p[2*N*m:].reshape(N, m)
    # R[i,j,k] = sum T[a,b,c] A[a,i] B[b,j] C[c,k]
    R = np.einsum('abc,ai,bj,ck->ijk', T, A, B, C)
    # want diagonal: R - diag(diag(R)) = 0 ; also diag must be nonzero (soft target 1)
    res = []
    for i in range(m):
        for j in range(m):
            for k in range(m):
                if i == j == k:
                    res.append(R[i, j, k] - 1.0)
                else:
                    res.append(R[i, j, k])
    return np.array(res)

def try_restrict(T, m=4, tries=8, seed=0):
    rng = np.random.default_rng(seed)
    best = np.inf
    for tr in range(tries):
        p0 = rng.normal(size=3 * N * m)
        sol = least_squares(restriction_diag_residual, p0, args=(T, m),
                            method='trf', max_nfev=3000, xtol=1e-13, ftol=1e-13)
        val = float(np.max(np.abs(sol.fun)))
        best = min(best, val)
        if val < 1e-7:
            return val, tr
    return best, -1

def main():
    rng = np.random.default_rng(12345)
    out = {}
    # T_cov
    T_cov = np.zeros((N, N, N))
    for C in ([0, 1], [2, 3], [4, 5], [6]):
        v = np.zeros(N)
        for x in C:
            v[x] = 1
        T_cov += np.einsum('i,j,k->ijk', v, v, v)
    b, tr = try_restrict(T_cov, 4, tries=8, seed=1)
    out['T_cover_m4'] = {'best_residual': b, 'trial': tr}

    # random fitting tensors
    for s in range(6):
        T = make_fitting(rng)
        b, tr = try_restrict(T, 4, tries=4, seed=100 + s)
        out[f'random_fitting_{s}_m4'] = {'best_residual': b, 'trial': tr}

    # T_clique
    Tcl = make_fitting(rng, target='clique')
    sup = fitting_support(3)
    Tcl = np.zeros((N, N, N))
    for t in sup:
        Tcl[t] = 1.0
    b, tr = try_restrict(Tcl, 4, tries=8, seed=7)
    out['T_clique_m4'] = {'best_residual': b, 'trial': tr}

    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'outputs', 'probe_subrank.json'), 'w') as f:
        json.dump(out, f, indent=1)
    print(json.dumps(out, indent=1))

if __name__ == '__main__':
    main()
