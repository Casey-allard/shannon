#!/usr/bin/env python3
"""Exact MILP for a 13-point independent set in Paley(13)^2; saves witness JSON."""
import json, time
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix, csc_matrix

def paley(q):
    residues = sorted({x*x % q for x in range(1, q)})
    A = np.zeros((q, q), dtype=int)
    for i in range(q):
        for j in range(i+1, q):
            if (j-i) % q in residues:
                A[i, j] = A[j, i] = 1
    return A, residues

def strong(A, B):
    n, m = A.shape[0], B.shape[0]
    return ((np.kron(A + np.eye(n, dtype=int), B + np.eye(m, dtype=int))) > 0).astype(int) - np.eye(n*m, dtype=int)

P, residues = paley(13)
A = strong(P, P)
n = A.shape[0]
edges = [(i, j) for i in range(n) for j in range(i+1, n) if A[i, j]]
m = len(edges)
M = lil_matrix((m, n), dtype=float)
for r, (i, j) in enumerate(edges):
    M[r, i] = 1
    M[r, j] = 1
t0 = time.time()
res = milp(c=-np.ones(n), integrality=np.ones(n), bounds=Bounds(0, 1),
           constraints=LinearConstraint(csc_matrix(M), -np.inf, np.ones(m)))
wit = [int(i) for i in range(n) if res.x is not None and res.x[i] > 0.5]
out = {"q": 13, "residues": residues, "n": n, "edges": m,
       "alpha": None if res.fun is None else int(round(-res.fun)),
       "status": int(res.status), "message": str(res.message),
       "witness": wit, "witness_size": len(wit), "seconds": round(time.time()-t0, 2)}
json.dump(out, open("outputs/00_p13sq_witness.json", "w"), indent=2)
print(json.dumps(out), flush=True)
