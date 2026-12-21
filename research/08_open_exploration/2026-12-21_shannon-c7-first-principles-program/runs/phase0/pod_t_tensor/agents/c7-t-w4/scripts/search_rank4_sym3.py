"""Numerical search for symmetric C7-fitting 3-tensors of mode (flattening) rank <= 4.

If T is a symmetric 3-tensor on V=F^7 with mode flattening rank <= 4 then
T_{ijk} = sum_{a,b,c} S_{abc} M_{ia} M_{jb} M_{kc} with S a symmetric 3-tensor on F^4
and M a 7x4 matrix.  We minimise the smallest singular value of the 63x20 evaluation
matrix of the fitting conditions (T=0 on non-clique multisets) over M.
"""
import sys
sys.dont_write_bytecode = True
import numpy as np
from scipy.optimize import minimize
from itertools import combinations_with_replacement, permutations

P = 7
MONOS = list(combinations_with_replacement(range(4), 3))
PERMS = [sorted(set(permutations(m))) for m in MONOS]

def is_clique(vals):
    s = set(vals)
    if len(s) == 1: return True
    if len(s) == 2:
        a, b = tuple(s); return (a - b) % P in (1, 6)
    return False

NC = np.array([t for t in combinations_with_replacement(range(P), 3)
               if not is_clique(t)])
print("nonclique", len(NC), flush=True)

def eval_matrix(M):
    i, j, k = NC[:, 0], NC[:, 1], NC[:, 2]
    Mi, Mj, Mk = M[i], M[j], M[k]   # 63x4
    cols = []
    for perms in PERMS:
        acc = np.zeros(len(NC))
        for (a, b, c) in perms:
            acc += Mi[:, a] * Mj[:, b] * Mk[:, c]
        cols.append(acc)
    return np.stack(cols, axis=1)

def objective(flatM):
    M = flatM.reshape(P, 4)
    norms = np.linalg.norm(M, axis=0)
    if np.min(norms) < 1e-9: return 1.0
    M = M / norms
    E = eval_matrix(M)
    s = np.linalg.svd(E, compute_uv=False)
    return float(s[-1] ** 2) / max(1e-30, float(np.linalg.norm(E) ** 2))

rng = np.random.default_rng(20261221)
best = 1e9
sols = 0
for trial in range(120):
    M0 = rng.normal(size=(P, 4))
    res = minimize(objective, M0.ravel(), method="L-BFGS-B",
                   options={"maxiter": 250, "ftol": 1e-14, "gtol": 1e-11})
    val = res.fun
    if val < best:
        best = val
        print("trial", trial, "new best", val, flush=True)
    if val < 1e-12:
        M = res.x.reshape(P, 4); M = M / np.linalg.norm(M, axis=0)
        E = eval_matrix(M)
        U, s, Vt = np.linalg.svd(E)
        S = Vt[-1]
        diag = np.array([eval_matrix(M)[np.where((NC == (v,v,v)).all(axis=1))[0][0]] @ S
                         if ((NC == (v,v,v)).all(axis=1)).any()
                         else eval_matrix(M).shape for v in range(P)], dtype=float)
        # diagonal: recompute via full permutations on (v,v,v)
        diag = []
        for v in range(P):
            vald = 0.0
            for perms in PERMS:
                for (a,b,c) in perms:
                    vald += M[v][a]*M[v][b]*M[v][c]
            diag.append(vald)
        # Actually S contracts: build full 20 evaluation vector for (v,v,v)
        diag = np.array([ (np.array([sum(M[v][a]*M[v][b]*M[v][c] for (a,b,c) in perms) for perms in PERMS]) @ S) for v in range(P)])
        print("  candidate diag", np.round(diag,4), flush=True)
        if np.all(np.abs(diag) > 1e-4):
            sols += 1
            np.savez(f"outputs/_rank4_sym3_sol_{sols}.npz", M=M, S=S, diag=diag)
            print("FOUND sol", sols, flush=True)
            if sols >= 4: break
print("done best", best, "sols", sols, flush=True)
