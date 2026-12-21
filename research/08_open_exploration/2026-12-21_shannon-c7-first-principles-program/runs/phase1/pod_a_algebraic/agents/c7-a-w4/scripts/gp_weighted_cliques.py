#!/usr/bin/env python3
"""PSD d=2 representations of C7 from weighted fractional clique covers of C7[K2].

Allowed cliques (to keep diag blocks I_2): singletons (v,a) and edges
{(v,a),(w,b)} with v~w in C7 and arbitrary copies a,b in {0,1}.
M(w) = sum_C w_C 1_C 1_C^T, constraints sum_{C ni u} w_C = 1, w_C >= 0.
Each feasible point is a PSD d=2 representation (no nonedge support; diag=I_2).
We minimize sum_i lambda_i(M)^p / 2 over the feasible polytope for a p grid
(analytic gradient, SLSQP + random feasible starts / LP vertices).
"""
import json
import os
import sys
import numpy as np
from scipy.optimize import minimize, linprog

OUT = sys.argv[1] if len(sys.argv) > 1 else None
PS = [0.005, 0.01, 0.02, 0.05, 0.1, 0.15, 0.2, 0.3, 0.4, 0.5, 0.7, 0.9, 0.95]


def cliques():
    cs = []
    for v in range(7):
        for a in range(2):
            cs.append([(v, a)])
    for v in range(7):
        w = (v + 1) % 7
        for a in range(2):
            for b in range(2):
                cs.append([(v, a), (w, b)])
    return cs


def idx(v, a):
    return 2 * v + a


CS = cliques()
NV = 14
NC = len(CS)
# incidence matrix A: 14 x NC
A = np.zeros((NV, NC))
for j, C in enumerate(CS):
    for (v, a) in C:
        A[idx(v, a), j] = 1.0
# clique indicator vectors in R^14
V = np.zeros((NV, NC))
for j, C in enumerate(CS):
    for (v, a) in C:
        V[idx(v, a), j] = 1.0


def M_of(w):
    return (V * w) @ V.T


def obj_grad(w, p, tau=1e-11):
    M = M_of(w)
    lam, U = np.linalg.eigh(M)
    lam = np.maximum(lam, 0.0)
    mask = lam > tau
    val = float(np.sum(lam[mask] ** p)) / 2.0
    c = np.zeros_like(lam)
    c[mask] = p * lam[mask] ** (p - 1.0)
    G = (U * c) @ U.T          # df/dM
    g = (V.T @ G @ V) @ w      # since dM = sum dw_j v_j v_j^T, grad_j = v_j^T G v_j... careful
    # Actually grad_j = v_j^T G v_j, but G depends on M; formula above wrong.
    grad = np.zeros(NC)
    for j in range(NC):
        vj = V[:, j]
        grad[j] = 0.5 * (vj @ G @ vj)
    return val, grad


def val_exact(w, p, tau=1e-11):
    M = M_of(w)
    lam = np.linalg.eigvalsh(M)
    lam = lam[lam > tau]
    return float(np.sum(lam ** p)) / 2.0


def feasible_random(rng):
    # convex combos of perfect matchings/edge covers (vertices of polytope) + singletons
    # start from a valid fractional matching: half-integral extreme points
    # Use LP to find basic feasible solutions: random objective
    c = rng.normal(size=NC)
    res = linprog(c, A_eq=A, b_eq=np.ones(NV), bounds=(0, None), method="highs")
    if not res.success:
        return None
    return res.x


def main():
    rng = np.random.default_rng(17)
    # collect feasible vertices
    verts = []
    for t in range(300):
        c = rng.normal(size=NC)
        res = linprog(c, A_eq=A, b_eq=np.ones(NV), bounds=(0, None), method="highs")
        if res.success:
            verts.append(res.x)
    # also specific perfect matchings
    w = np.zeros(NC)
    for i in range(7):
        C = [(i, 0), ((i + 1) % 7, 1)]
        w[CS.index(C)] = 1.0
    verts.append(w)
    print("n feasible vertices found:", len(verts), flush=True)
    res = {str(p): {"best": None} for p in PS}
    for p in PS:
        best = (np.inf, None)
        for trial in range(40):
            if trial == 0:
                w0 = verts[0]
            elif trial < len(verts) and trial % 2 == 0:
                w0 = verts[trial]
            else:
                w0 = 0.5 * verts[0] + 0.5 * feasible_random(rng) if rng.random() < 0.5 else feasible_random(rng)
            cons = [{"type": "eq", "fun": lambda w: A @ w - np.ones(NV),
                     "jac": lambda w: A}]
            try:
                r = minimize(lambda w: obj_grad(w, p), w0, jac=True, method="SLSQP",
                             bounds=[(0, None)] * NC, constraints=cons,
                             options=dict(maxiter=500, ftol=1e-13))
            except Exception as e:
                continue
            w1 = np.maximum(r.x, 0)
            # project tiny violation? SLSQP should satisfy; recompute
            v = val_exact(w1, p)
            if v < best[0]:
                best = (v, w1.copy())
        res[str(p)] = {"best": float(best[0]),
                       "nonzero": int(np.sum(best[1] > 1e-7)) if best[1] is not None else 0,
                       "w": [float(t) for t in best[1]] if best[1] is not None else None}
        print(f"PSD weighted-clique d=2 p={p}: best G_p <= {best[0]:.6f} "
              f"(nz={res[str(p)]['nonzero']})", flush=True)
    print("compare clique witness: 3.5*2^p =", {p: round(3.5 * 2 ** p, 5) for p in PS})
    if OUT:
        with open(OUT, "w") as f:
            json.dump(res, f)
    print("DONE")


if __name__ == "__main__":
    main()
