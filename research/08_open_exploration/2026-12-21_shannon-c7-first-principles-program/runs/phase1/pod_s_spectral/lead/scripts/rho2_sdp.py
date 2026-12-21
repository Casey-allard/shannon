#!/usr/bin/env python3
"""Lead independent implementation of rho_2 (level-2 Lasserre / degree-4 SOS bound on alpha).

Basis of moment matrix: independent subsets S of V(G) with |S| <= 2.
Variables: mu_U for independent subsets U of V(G) with |U| <= 4 (mu_empty = 1),
with M_{S,T} = mu_{S union T} (0 if S union T contains an edge).
rho_2(G) = max sum_v mu_{v}.
"""
import itertools, json, math, sys
from fractions import Fraction
import numpy as np
import cvxpy as cp


def edges_of(A):
    n = len(A)
    return [(i, j) for i in range(n) for j in range(i + 1, n) if A[i][j]]


def is_independent(subset, edge_set):
    for a, b in itertools.combinations(subset, 2):
        if (a, b) in edge_set or (b, a) in edge_set:
            return False
    return True


def independent_subsets(n, edges, maxsize):
    es = set(edges)
    out = []
    for r in range(0, maxsize + 1):
        for comb in itertools.combinations(range(n), r):
            if is_independent(comb, es):
                out.append(comb)
    return out


def rho2(A, solver='CLARABEL', verbose=False, return_solution=False):
    n = len(A)
    edges = edges_of(A)
    indep_le2 = independent_subsets(n, edges, 2)
    indep_le4 = independent_subsets(n, edges, 4)
    idx = {(): None}
    # variable for each nonempty independent subset size <=4
    vars_ = {}
    for U in indep_le4:
        if len(U) >= 1:
            vars_[U] = cp.Variable(name='mu_' + '_'.join(map(str, U)))
    B = len(indep_le2)
    M = cp.Variable((B, B), symmetric=True)
    cons = [M >> 0]
    # fill constraints M[S,T] = mu_{S union T}
    for a in range(B):
        S = indep_le2[a]
        for b in range(a, B):
            T = indep_le2[b]
            U = tuple(sorted(set(S) | set(T)))
            if len(U) == 0:
                val = 1.0
            elif is_independent(U, set(edges)):
                val = vars_[U]
            else:
                val = 0.0
            cons.append(M[a, b] == val)
    obj = cp.Maximize(sum(vars_[(i,)] for i in range(n)))
    prob = cp.Problem(obj, cons)
    try:
        prob.solve(solver=solver, verbose=verbose)
    except Exception as e:
        prob.solve(solver='SCS')
    val = prob.value
    out = {'value': None if val is None else float(val), 'status': str(prob.status),
           'solver': solver, 'n': n, 'edges': len(edges), 'basis': B}
    if return_solution:
        out['mu'] = {str(U): (float(v.value) if v.value is not None else None) for U, v in vars_.items()}
        out['M'] = None if M.value is None else np.array(M.value).tolist()
    return out if return_solution else (out['value'], out)


# ---- small graph classics (adjacency lists) ----
def cycle(n):
    A = [[0] * n for _ in range(n)]
    for i in range(n):
        A[i][(i + 1) % n] = A[(i + 1) % n][i] = 1
    return A


def path(n):
    A = [[0] * n for _ in range(n)]
    for i in range(n - 1):
        A[i][i + 1] = A[i + 1][i] = 1
    return A


def complete(n):
    A = [[0] * n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            if i != j:
                A[i][j] = 1
    return A


def edgeless(n):
    return [[0] * n for _ in range(n)]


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
                    adjA = (i == i2) or bool(A[i][i2])
                    adjB = (j == j2) or bool(B[j][j2])
                    if adjA and adjB and (i != i2 or j != j2):
                        C[u][i2 * m + j2] = 1
    return C


if __name__ == '__main__':
    tests = {
        'K1': [[0]],
        'K2': complete(2),
        'K3': complete(3),
        'Kbar2': edgeless(2),
        'Kbar3': edgeless(3),
        'P3': path(3),
        'P4': path(4),
        'P5': path(5),
        'P6': path(6),
        'C4': cycle(4),
        'C5': cycle(5),
        'C6': cycle(6),
        'C7': cycle(7),
    }
    out = {}
    for name, A in tests.items():
        v, info = rho2(A)
        out[name] = info
        print(name, info['value'], info['status'], info['basis'])
    print('C5^2 ...')
    v, info = rho2(strong_product(cycle(5), cycle(5)))
    out['C5sq'] = info; print('C5sq', v, info['status'], info['basis'])
    json.dump(out, open('../outputs/lead_rho2_basics.json', 'w'), indent=1)
