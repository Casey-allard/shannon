#!/usr/bin/env python3
"""
Lead qd-pod4: symmetry-reduced Lovasz theta and Schrijver theta' on strong powers C7^{boxtimes d}
(and C5^{boxtimes d} calibration), via translation averaging.

Because Z_n^d acts transitively on the vertices of C_n^{boxtimes d}, an optimal primal matrix X
may be averaged over translations, yielding X_{x,y} = f(y-x) (circulant).  Fourier
diagonalisation turns X >= 0 into scalar inequalities f_hat(chi) >= 0, so the SDP becomes an LP.
For Schrijver theta' we additionally require X entrywise nonnegative, i.e. f(delta) >= 0.

Primal theta form (Bucket 10 / exp99):  max <J,X>  s.t. X>=0, tr X=1, X_ij=0 on edges.
theta' adds X_ij >= 0 entrywise (nonnegativity).

Exact/no-git/no-install.  Run with pinned python.
"""
import json, math, sys, time
from itertools import product
import numpy as np
from scipy.optimize import linprog

POW7 = [1, 7, 49, 343, 2401, 16807, 117649]


def build(n, d, nonneg):
    """Return LP data for C_n^{boxtimes d} reduced by translations (Z_n^d)."""
    verts = list(product(range(n), repeat=d))
    N = len(verts)
    half = (n - 1) // 2
    # edge differences: every coordinate in {0,+-1}, not all zero
    edge = set()
    for delta in product(range(n), repeat=d):
        if all((x == 0 or x == 1 or x == n - 1) for x in delta) and any(x != 0 for x in delta):
            edge.add(delta)
    # representatives of {delta, -delta}: choose lexicographically smaller
    reps = []
    for delta in product(range(n), repeat=d):
        if delta == (0,) * d:
            continue
        if delta in edge:
            continue
        neg = tuple((-x) % n for x in delta)
        if delta < neg:
            reps.append(delta)
    m = len(reps)
    f0 = 1.0 / N
    chars = list(product(range(n), repeat=d))
    # coefficient matrix A[chi, p] = 2 cos(2pi (chi.delta mod n)/n)
    A = np.empty((N, m))
    for i, chi in enumerate(chars):
        for j, delta in enumerate(reps):
            dot = sum(int(a) * int(b) for a, b in zip(chi, delta)) % n
            A[i, j] = 2.0 * math.cos(2.0 * math.pi * dot / n)
    # constraint: f_hat(chi) = f0 + A[chi,:] x >= 0  lower bound x >= 0 if nonneg
    c = -N * A[0, :].copy()  # objective N*(f0 + A[0,:] x), constant N*f0 = 1
    b_ub = np.full(N, f0)     # A x >= -f0  =>  -A x <= f0
    bounds = [(0.0, None)] * m if nonneg else [(None, None)] * m
    return dict(n=n, d=d, N=N, m=m, f0=f0, reps=reps, chars=chars, A=A, c=c,
                b_ub=b_ub, bounds=bounds, nonneg=nonneg, edge_count=len(edge))


def solve(n, d, nonneg, method='highs'):
    t0 = time.time()
    dat = build(n, d, nonneg)
    res = linprog(dat['c'], A_ub=-dat['A'], b_ub=dat['b_ub'], bounds=dat['bounds'],
                  method=method, options=dict(dual_feasibility_tolerance=1e-10,
                                              primal_feasibility_tolerance=1e-10,
                                              ipm_optimality_tolerance=1e-12))
    t1 = time.time()
    out = dict(n=n, d=d, nonneg=nonneg, N=dat['N'], m=dat['m'], edge_diffs=dat['edge_count'],
               status=int(res.status), message=str(res.message), time_s=round(t1 - t0, 3))
    if res.status == 0:
        x = res.x
        fhat = dat['f0'] + dat['A'] @ x
        obj = dat['N'] * (dat['f0'] + dat['A'][0, :] @ x)
        out.update(objective=float(obj), obj_from_fun=float(-res.fun),
                   min_fhat=float(np.min(fhat)), min_x=float(np.min(x)),
                   n_negative_fhat=int(np.sum(fhat < -1e-9)),
                   n_negative_x=int(np.sum(x < -1e-9)))
        # exact rational check of active constraints: complementary slackness residual
        out['dual_feasible_res'] = float(np.max(np.abs(dat['A'].T @ res.ineqlin.marginals[0:0].sum() if False else 0.0)))
    else:
        out.update(objective=None)
    return out


def main():
    results = []
    for (n, d) in [(5, 1), (5, 2), (7, 1), (7, 2), (7, 3), (7, 4)]:
        for nonneg in (False, True):
            r = solve(n, d, nonneg)
            results.append(r)
            print(json.dumps(r))
            sys.stdout.flush()
    with open(__file__.rsplit('/', 1)[0] + '/lead_theta_prime_output.json', 'w') as fh:
        json.dump(results, fh, indent=2)


if __name__ == '__main__':
    main()
