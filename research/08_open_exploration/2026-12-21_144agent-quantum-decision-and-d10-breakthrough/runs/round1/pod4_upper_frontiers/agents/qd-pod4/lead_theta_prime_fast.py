#!/usr/bin/env python3
"""Lead qd-pod4: symmetry-reduced Lovasz theta and Schrijver theta' on C_n^{boxtimes d}.
Translation averaging -> circulant X -> Fourier diagonalisation -> LP."""
import json, math, time, sys
from itertools import product
import numpy as np
from scipy.optimize import linprog


def build(n, d, nonneg):
    verts = list(product(range(n), repeat=d))
    N = len(verts)
    edge = set()
    for delta in product(range(n), repeat=d):
        if all((x == 0 or x == 1 or x == n - 1) for x in delta) and any(x != 0 for x in delta):
            edge.add(delta)
    reps = []
    for delta in product(range(n), repeat=d):
        if delta == (0,) * d or delta in edge:
            continue
        neg = tuple((-x) % n for x in delta)
        if delta < neg:
            reps.append(delta)
    m = len(reps)
    chars = np.array(list(product(range(n), repeat=d)), dtype=np.int64)   # N x d
    R = np.array(reps, dtype=np.int64)                                    # m x d
    dots = (chars @ R.T) % n                                              # N x m
    cos_tab = np.array([math.cos(2.0 * math.pi * k / n) for k in range(n)])
    A = 2.0 * cos_tab[dots]
    f0 = 1.0 / N
    c = -N * A[0, :].copy()
    return dict(n=n, d=d, N=N, m=m, f0=f0, reps=reps, chars=chars, A=A, c=c,
                nonneg=nonneg, edge_count=len(edge))


def solve(n, d, nonneg, save=None):
    t0 = time.time()
    dat = build(n, d, nonneg)
    bounds = [(0.0, None)] * dat['m'] if nonneg else [(None, None)] * dat['m']
    res = linprog(dat['c'], A_ub=-dat['A'], b_ub=np.full(dat['N'], dat['f0']),
                  bounds=bounds, method='highs',
                  options=dict(dual_feasibility_tolerance=1e-10,
                               primal_feasibility_tolerance=1e-10,
                               ipm_optimality_tolerance=1e-12))
    out = dict(n=n, d=d, nonneg=nonneg, N=dat['N'], m=dat['m'],
               edge_diffs=dat['edge_count'], status=int(res.status),
               message=str(res.message), time_s=round(time.time() - t0, 3))
    if res.status == 0:
        x = res.x
        fhat = dat['f0'] + dat['A'] @ x
        out.update(objective=float(dat['N'] * (dat['f0'] + dat['A'][0, :] @ x)),
                   min_fhat=float(fhat.min()), min_x=float(x.min()),
                   n_negative_fhat=int(np.sum(fhat < -1e-9)),
                   n_negative_x=int(np.sum(x < -1e-9)),
                   dual_obj=float(-res.fun))
        if save:
            order = np.argsort(x)[::-1]
            out['top_x'] = [dict(delta=list(dat['reps'][i]), value=float(x[i])) for i in order[:20]]
    print(json.dumps(out), flush=True)
    return out


if __name__ == '__main__':
    out = []
    for (n, d) in [(5, 1), (5, 2), (7, 1), (7, 2), (7, 3)]:
        for nonneg in (False, True):
            out.append(solve(n, d, nonneg, save=True))
    with open(__file__.rsplit('/', 1)[0] + '/lead_theta_prime_output.json', 'w') as fh:
        json.dump(out, fh, indent=2)
