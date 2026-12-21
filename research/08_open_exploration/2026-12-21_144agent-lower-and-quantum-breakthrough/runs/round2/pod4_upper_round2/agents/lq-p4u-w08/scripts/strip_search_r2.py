#!/usr/bin/env python3
"""Round-2 strip-local counterexample search with multi-message PSD effects.

Strip-local problem (after aggregating the two rows of the 2x7 strip into
column effects; every pair of vertices in same/adjacent columns is confusable):

  X_i^b >= 0  (i=1..m, b in Z7)
  sum_b X_i^b <= I_d                    for every message i
  X_i^b X_j^{b'} = 0                    for i!=j and |b-b'|_7 <= 1
  maximize T = (1/d) sum_{i,b} Tr X_i^b.

A configuration with T>3 is a strip-local falsifier of Tr V_P<=3.
"""
import json, time, sys
from pathlib import Path
import numpy as np

OUT = Path(__file__).resolve().parent.parent / "outputs"
OUT.mkdir(exist_ok=True)
RNG = np.random.default_rng(20261221)

def pos_part_grad(S):
    w, U = np.linalg.eigh(0.5 * (S + S.T))
    wp = np.maximum(w - 1.0, 0.0)
    P = (U * wp) @ U.T
    return float(np.sum(wp * wp)), 2.0 * P

def loss_grad(X, lam_sum=4.0, lam_orth=4.0):
    m, nb, d, _ = X.shape
    G = np.zeros_like(X)
    # objective -sum Tr X
    tr = float(np.einsum('ibxx->', X))
    G -= np.eye(d)[None, None, :, :]
    Ps = 0.0
    for i in range(m):
        S = X[i].sum(axis=0)
        p, g = pos_part_grad(S)
        Ps += p
        G[i] += lam_sum * g
    Po = 0.0
    for i in range(m):
        A = X[i]
        A2 = np.matmul(A, A)
        for j in range(i + 1, m):
            for delta in (0, 1, -1):
                idx = (np.arange(nb) + delta) % nb
                B = X[j][idx]           # B[b] = X_j^{b+delta}
                B2 = np.matmul(B, B)
                # f = sum_b Tr(A_b B_b^2 A_b) ; d/dA = B^2 A + A B^2
                Po += float(np.sum(A2 * B2))
                G[i] += np.matmul(B2, A) + np.matmul(A, B2)
                GB = np.matmul(A2, B) + np.matmul(B, A2)
                # scatter GB[b] back to X[j][(b+delta)]
                np.add.at(G[j], idx, GB)
    L = -tr + lam_sum * Ps + lam_orth * Po
    return L, G, tr, Ps, Po

def run(d, m=11, r=None, iters=400, lr=0.02, seed=0, lam_sum=4.0, lam_orth=4.0,
        init=None, init_scale=0.35):
    r = d if r is None else r
    g = np.random.default_rng(seed)
    if init is None:
        V = g.normal(scale=init_scale, size=(m, 7, d, r))
    else:
        V = init.copy()
    mt = np.zeros_like(V); vt = np.zeros_like(V)
    best = (1e30, None, None)
    for it in range(iters):
        X = np.einsum('ibxy,ibzy->ibxz', V, V)
        L, G, tr, Ps, Po = loss_grad(X, lam_sum, lam_orth)
        if L < best[0]:
            best = (L, V.copy(), X.copy(), tr, Ps, Po)
        GV = 2.0 * np.einsum('ibxz,ibzy->ibxy', G, V)
        mt = 0.9 * mt + 0.1 * GV
        vt = 0.999 * vt + 0.001 * GV * GV
        mh = mt / (1 - 0.9 ** (it + 1)); vh = vt / (1 - 0.999 ** (it + 1))
        V = V - lr * mh / (np.sqrt(vh) + 1e-12)
    L, V, X, tr, Ps, Po = best
    # diagnostics
    Smax = 0.0; mineig = 1e9; orthmax = 0.0
    for i in range(m):
        S = X[i].sum(axis=0)
        Smax = max(Smax, float(np.linalg.eigvalsh(0.5*(S+S.T))[-1]))
        for b in range(7):
            mineig = min(mineig, float(np.linalg.eigvalsh(0.5*(X[i,b]+X[i,b].T))[0]))
    for i in range(m):
        for j in range(i+1, m):
            for delta in (0, 1, -1):
                idx = (np.arange(7) + delta) % 7
                P = np.matmul(X[i], X[j][idx])
                orthmax = max(orthmax, float(np.max(np.abs(P))))
    res = {"d": d, "m": m, "r": r, "iters": iters, "seed": seed,
           "loss": float(L), "objective_T": float(tr / d),
           "sum_le_I_max_eig": Smax, "sum_le_I_violation": max(0.0, Smax - 1.0),
           "orthogonality_max_abs": orthmax, "min_eig_X": mineig,
           "penalties": {"sum": float(Ps), "orth": float(Po)}}
    return res, X

def classical_init(d, m=11, r=None):
    """Start from the exact T=3d configuration: messages 0,1,2 get I on columns 0,2,4."""
    r = d if r is None else r
    V = np.zeros((m, 7, d, r))
    for i, b in enumerate((0, 2, 4)):
        V[i, b] = np.eye(d)
    return V

if __name__ == "__main__":
    allres = []
    for d, iters in ((2, 500), (3, 500), (4, 400)):
        for tag, seed, init in (("random", 11 + d, None), ("classical_perturbed", 31 + d, None)):
            t0 = time.time()
            if init is None and tag.startswith("classical"):
                g = np.random.default_rng(seed)
                V0 = classical_init(d) + g.normal(scale=0.05, size=(11, 7, d, d))
                res, X = run(d, iters=iters, seed=seed, init=V0)
            else:
                res, X = run(d, iters=iters, seed=seed)
            res["tag"] = tag; res["seconds"] = time.time() - t0
            allres.append(res)
            print(json.dumps(res), flush=True)
    with open(OUT / "strip_multimessage_search.json", "w") as fh:
        json.dump(allres, fh, indent=2)
