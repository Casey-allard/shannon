#!/usr/bin/env python3
"""Independent (no symmetry reduction) SCS check of rho_2(C7^2) using the vectorized
moment-matrix formulation of 20_lasserre2_indep.py.  Heavy: 1030x1030 PSD, 74,971 y vars.
Prints value/status; not needed for legality checks (those use alpha, theta only).
"""
import importlib.util
import os
import sys
import time
import warnings

import cvxpy as cp

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("l2", os.path.join(HERE, "20_lasserre2_indep.py"))
l2 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(l2)
import itertools
import numpy as np
from scipy.sparse import coo_matrix

adj = l2.adj_power(l2.adj_cycle(7), 2)
n = len(adj)
t0 = time.time()
ind = {(): 0}
vars_list = [()]
for k in range(1, 5):
    for S in itertools.combinations(range(n), k):
        if l2.independent(adj, S):
            ind[tuple(S)] = len(vars_list)
            vars_list.append(tuple(S))
ny = len(vars_list)
basis = [()] + [(i,) for i in range(n)] + [(i, j) for i in range(n) for j in range(i + 1, n) if l2.independent(adj, (i, j))]
nb = len(basis)
print(f"C7^2 n={n} basis={nb} ny={ny} built in {time.time()-t0:.1f}s", flush=True)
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
y = cp.Variable(ny)
M = cp.Variable((nb, nb), symmetric=True)
cons = [y[0] == 1, cp.reshape(M, (nb * nb,), order="C") == S @ y, M >> 0]
obj = cp.Maximize(sum(y[ind[(v,)]] for v in range(n)))
prob = cp.Problem(obj, cons)
print(f"problem built in {time.time()-t0:.1f}s; solving SCS ...", flush=True)
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    prob.solve(solver="SCS", eps_abs=1e-5, eps_rel=1e-5, max_iters=100000, verbose=False)
print(f"value={prob.value} status={prob.status} total={time.time()-t0:.1f}s", flush=True)
