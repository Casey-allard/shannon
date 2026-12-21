#!/usr/bin/env python3
"""Faster rho_2 SDP: parameterize moment matrix as affine expression in moments mu_U."""
import itertools, time
import numpy as np
import cvxpy as cp


def adj_edges(A):
    n = len(A)
    return [(i, j) for i in range(n) for j in range(i + 1, n) if A[i][j]]


def indep_subsets(n, es, maxsize):
    out = []
    for r in range(0, maxsize + 1):
        for comb in itertools.combinations(range(n), r):
            ok = True
            for a, b in itertools.combinations(comb, 2):
                if (a, b) in es or (b, a) in es:
                    ok = False; break
            if ok:
                out.append(comb)
    return out


def rho2(A, solver='CLARABEL', verbose=False):
    t0 = time.time()
    n = len(A)
    edges = adj_edges(A); es = set(edges)
    le2 = indep_subsets(n, es, 2)
    le4 = indep_subsets(n, es, 4)
    B = len(le2)
    pos = {S: i for i, S in enumerate(le2)}
    moments = [U for U in le4 if len(U) >= 1]
    mu = {U: cp.Variable(name='m' + '_'.join(map(str, U))) for U in moments}
    # build M expression as list of dense matrices
    M = np.zeros((B, B), dtype=object)
    M[:] = 0
    # easier: build constant and coefficient dicts
    coeff = {}
    const = np.zeros((B, B))
    for a in range(B):
        S = le2[a]
        for b in range(a, B):
            T = le2[b]
            U = tuple(sorted(set(S) | set(T)))
            if len(U) == 0:
                const[a, b] = const[b, a] = 1.0
            else:
                if U in mu:
                    coeff.setdefault(U, np.zeros((B, B)))
                    coeff[U][a, b] = coeff[U][b, a] = 1.0
                # else U contains an edge -> 0
    expr = const
    for U, C in coeff.items():
        expr = expr + C * mu[U]
    cons = [expr >> 0]
    obj = cp.Maximize(sum(mu[(i,)] for i in range(n)))
    prob = cp.Problem(obj, cons)
    try:
        prob.solve(solver=solver, verbose=verbose)
    except Exception as e:
        print('first solver fail', e)
        prob.solve(solver='SCS', verbose=verbose)
    return {'value': None if prob.value is None else float(prob.value), 'status': str(prob.status),
            'solver': solver, 'n': n, 'edges': len(edges), 'basis': B,
            'num_moments': len(moments), 'seconds': time.time() - t0}


def cycle(n):
    A = [[0] * n for _ in range(n)]
    for i in range(n):
        A[i][(i + 1) % n] = A[(i + 1) % n][i] = 1
    return A


def strong_product(A, B):
    n, m = len(A), len(B)
    C = [[0] * (n * m) for _ in range(n * m)]
    for i in range(n):
        for j in range(m):
            u = i * m + j
            for i2 in range(n):
                for j2 in range(m):
                    if (i, j) == (i2, j2):
                        continue
                    if ((i == i2) or A[i][i2]) and ((j == j2) or B[j][j2]):
                        C[u][i2 * m + j2] = 1
    return C


if __name__ == '__main__':
    import sys
    for name, A in [('C7', cycle(7)), ('C5sq', strong_product(cycle(5), cycle(5)))]:
        print(name, 'start', flush=True)
        info = rho2(A, solver=(sys.argv[1] if len(sys.argv) > 1 else 'CLARABEL'))
        print(name, info, flush=True)
