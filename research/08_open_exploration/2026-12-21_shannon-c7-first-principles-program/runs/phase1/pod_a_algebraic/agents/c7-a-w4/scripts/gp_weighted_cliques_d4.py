#!/usr/bin/env python3
"""PSD d=4 representations of C7 from weighted fractional clique covers of C7[K4].

Allowed cliques (keep diagonal blocks I_4): singletons (v,a) and copy-distinct
edges {(v,a),(w,b)} with v~w in C7, a,b in [4].  Polytope:
w>=0, sum_{C ni u} w_C = 1 for all 28 vertices.
M(w)=sum_C w_C 1_C1_C^T is a PSD d=4 representation.
Minimize sum_i lambda_i(M)^p / 4 over the polytope (analytic gradient, SLSQP).
"""
import json
import os
import sys
import numpy as np
from scipy.optimize import minimize, linprog

OUT = sys.argv[1] if len(sys.argv) > 1 else None
D = 4
PS = [0.005, 0.02, 0.1, 0.2, 0.5]


def cliques():
    cs = []
    for v in range(7):
        for a in range(D):
            cs.append([(v, a)])
    for v in range(7):
        w = (v + 1) % 7
        for a in range(D):
            for b in range(D):
                cs.append([(v, a), (w, b)])
    return cs


CS = cliques()
NV = 7 * D
NC = len(CS)
A = np.zeros((NV, NC))
V = np.zeros((NV, NC))
for j, C in enumerate(CS):
    for (v, a) in C:
        A[v * D + a, j] = 1.0
        V[v * D + a, j] = 1.0


def M_of(w):
    return (V * w) @ V.T


def obj_grad(w, p, tau=1e-11):
    M = M_of(w)
    lam, U = np.linalg.eigh(M)
    lam = np.maximum(lam, 0.0)
    mask = lam > tau
    val = float(np.sum(lam[mask] ** p)) / D
    c = np.zeros_like(lam)
    c[mask] = p * (lam[mask] ** (p - 1.0)) / D   # G = U diag(c) U^T = df/dM
    G = (U * c) @ U.T
    # grad_j = v_j^T G v_j
    grad = np.einsum('ij,jk,ik->i', V.T, G, V.T)
    # V.T rows are v_j^T? V[:,j]=v_j, so V.T @ G @ V has jj = v_j^T G v_j
    grad = np.diag(V.T @ G @ V)
    return val, grad


def val_exact(w, p, tau=1e-11):
    M = M_of(w)
    lam = np.linalg.eigvalsh(M)
    lam = lam[lam > tau]
    return float(np.sum(lam ** p)) / D


def main():
    rng = np.random.default_rng(23)
    verts = []
    for t in range(120):
        c = rng.normal(size=NC)
        res = linprog(c, A_eq=A, b_eq=np.ones(NV), bounds=(0, None), method="highs")
        if res.success:
            verts.append(res.x)
    print("vertices found:", len(verts), flush=True)
    out = {}
    for p in PS:
        best = (np.inf, None)
        for trial in range(10):
            if trial < len(verts) and trial < 4:
                w0 = verts[trial]
            elif trial % 2 == 0:
                w0 = 0.5 * verts[0] + 0.5 * verts[rng.integers(len(verts))]
            else:
                r = rng.normal(size=NC)
                rr = linprog(r, A_eq=A, b_eq=np.ones(NV), bounds=(0, None), method="highs")
                w0 = rr.x if rr.success else verts[0]
            cons = [{"type": "eq", "fun": lambda w: A @ w - np.ones(NV),
                     "jac": lambda w: A}]
            try:
                res = minimize(lambda w: obj_grad(w, p), w0, jac=True, method="SLSQP",
                               bounds=[(0, None)] * NC, constraints=cons,
                               options=dict(maxiter=300, ftol=1e-12))
            except Exception:
                continue
            w1 = np.maximum(res.x, 0)
            v = val_exact(w1, p)
            if v < best[0]:
                best = (v, w1.copy())
        out[str(p)] = dict(best=float(best[0]), clique_bound=3.5 * 2 ** p,
                           nz=int(np.sum(best[1] > 1e-7)) if best[1] is not None else 0)
        print(f"PSD weighted-clique d=4 p={p}: best {best[0]:.6f} vs clique {3.5*2**p:.6f}", flush=True)
    if OUT:
        with open(OUT, "w") as f:
            json.dump(out, f, indent=1)
    print("DONE")


if __name__ == "__main__":
    main()
