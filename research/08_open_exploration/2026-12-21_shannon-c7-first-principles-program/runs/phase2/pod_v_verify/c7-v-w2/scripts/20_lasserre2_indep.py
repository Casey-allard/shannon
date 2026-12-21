#!/usr/bin/env python3
"""Phase-1 independent implementation of the level-2 Lasserre (degree-4 SOS)
upper bound rho_2(G) on alpha(G), for checking Pod S phase-1 claims.

rho_2(G) = max sum_v y_{v}
 s.t. y_empty = 1, y_S = 0 if S is not an independent set,
      M[S,T] = y_{S union T} (0 if S union T contains an edge), M >= 0,
      basis = subsets of V(G) of size <= 2 (all pairs included; edge pairs give zero rows),
      y variables indexed by independent subsets size <= 4.

Usage: python3 -B 20_lasserre2_indep.py <graph> [<graph> ...]
Supported graph names: C5, C7, C5bar, C7bar, K2, K3, P3, C4, E2, E3, C5xC5 (reduced optional).
Also a `--count` mode prints basis/variable counts.
"""
from __future__ import annotations

import itertools
import sys
import time

import numpy as np
import cvxpy as cp


def adj_cycle(n):
    return [{(i + 1) % n, (i - 1) % n} for i in range(n)]


def adj_complete(n):
    return [set(range(n)) - {i} for i in range(n)]


def adj_empty(n):
    return [set() for _ in range(n)]


def adj_complement(adj):
    n = len(adj)
    return [set(range(n)) - {i} - adj[i] for i in range(n)]


def adj_path(n):
    adj = [set() for _ in range(n)]
    for i in range(n - 1):
        adj[i].add(i + 1)
        adj[i + 1].add(i)
    return adj


def adj_strong(A, B):
    nA, nB = len(A), len(B)
    cA = [A[i] | {i} for i in range(nA)]
    cB = [B[j] | {j} for j in range(nB)]
    out = [set() for _ in range(nA * nB)]
    for i in range(nA):
        for j in range(nB):
            u = i * nB + j
            for i2 in cA[i]:
                for j2 in cB[j]:
                    v = i2 * nB + j2
                    if v != u:
                        out[u].add(v)
    return out


def adj_power(A, k):
    out = A
    for _ in range(k - 1):
        out = adj_strong(out, A)
    return out


def build(name):
    if name == "C5":
        return adj_cycle(5)
    if name == "C7":
        return adj_cycle(7)
    if name == "C5bar":
        return adj_complement(adj_cycle(5))
    if name == "C7bar":
        return adj_complement(adj_cycle(7))
    if name == "K2":
        return adj_complete(2)
    if name == "K3":
        return adj_complete(3)
    if name == "P3":
        return adj_path(3)
    if name == "P4":
        return adj_path(4)
    if name == "P5":
        return adj_path(5)
    if name == "P6":
        return adj_path(6)
    if name == "C4":
        return adj_cycle(4)
    if name == "C6":
        return adj_cycle(6)
    if name == "K1":
        return adj_empty(1)
    if name == "Kbar2":
        return adj_empty(2)
    if name == "Kbar3":
        return adj_empty(3)
    if name == "E2":
        return adj_empty(2)
    if name == "E3":
        return adj_empty(3)
    if name == "C5xC5":
        return adj_power(adj_cycle(5), 2)
    if name == "C7xC7":
        return adj_power(adj_cycle(7), 2)
    if name == "C5xC7":
        return adj_strong(adj_cycle(5), adj_cycle(7))
    raise ValueError(name)


def independent(adj, S):
    S = list(S)
    for a in range(len(S)):
        for b in range(a + 1, len(S)):
            if S[b] in adj[S[a]]:
                return False
    return True


def count_only(adj, maxsize=4):
    n = len(adj)
    cnt = {0: 1}
    for k in range(1, maxsize + 1):
        c = 0
        for S in itertools.combinations(range(n), k):
            if independent(adj, S):
                c += 1
        cnt[k] = c
    # basis: 1 + n + all pairs (but zero rows for edge pairs)
    nonedge_pairs = sum(1 for i in range(n) for j in range(i + 1, n) if j not in adj[i])
    return cnt, 1 + n + n * (n - 1) // 2, 1 + n + nonedge_pairs


def rho2(adj, solver="CLARABEL", reduce_zero_rows=True, verbose=False):
    """Level-2 Lasserre bound."""
    n = len(adj)
    t0 = time.time()
    # y variables: independent subsets up to size 4
    ind = {}
    ind[()] = 0
    vars_list = [()]
    for k in range(1, 5):
        for S in itertools.combinations(range(n), k):
            if independent(adj, S):
                ind[tuple(S)] = len(vars_list)
                vars_list.append(tuple(S))
    ny = len(vars_list)
    # monomial basis
    basis = [()] + [(i,) for i in range(n)] + [(i, j) for i in range(n) for j in range(i + 1, n)]
    if reduce_zero_rows:
        # drop pair monomials that are edges (identically zero in moment matrix)
        basis = [b for b in basis if len(b) < 2 or independent(adj, b)]
    nb = len(basis)
    y = cp.Variable(ny)
    cons = [y[0] == 1]
    # vectorized moment-matrix constraints: vec(M) = S y (sparse S, zero rows where union not independent)
    from scipy.sparse import coo_matrix
    rows, cols, vals = [], [], []
    for a in range(nb):
        A = basis[a]
        for b in range(nb):
            U = tuple(sorted(set(A) | set(basis[b])))
            if U in ind:
                rows.append(a * nb + b)
                cols.append(ind[U])
                vals.append(1.0)
    S = coo_matrix((vals, (rows, cols)), shape=(nb * nb, ny)).tocsr()
    M = cp.Variable((nb, nb), symmetric=True)
    cons.append(cp.reshape(M, (nb * nb,), order="C") == S @ y)
    cons.append(M >> 0)
    obj = cp.Maximize(sum(y[ind[(v,)]] for v in range(n)))
    prob = cp.Problem(obj, cons)
    prob.solve(solver=solver, verbose=verbose)
    return {"value": None if prob.value is None else float(prob.value),
            "status": prob.status, "n": n, "basis": nb, "ny": ny,
            "seconds": round(time.time() - t0, 2)}


if __name__ == "__main__":
    args = sys.argv[1:]
    if args and args[0] == "--count":
        for name in args[1:]:
            adj = build(name)
            cnt, bas_all, bas_nz = count_only(adj)
            print(name, "n", len(adj), "indep<=4 counts", cnt, "basis_all", bas_all, "basis_nonzero", bas_nz)
        sys.exit(0)
    solver = "CLARABEL"
    if args and args[0] in ("CLARABEL", "SCS"):
        solver = args[0]
        args = args[1:]
    for name in args:
        adj = build(name)
        r = rho2(adj, solver=solver)
        print(name, r, flush=True)
