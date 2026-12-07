#!/usr/bin/env python3
"""Wedge B / Track B1: NCBC (non-compact 2x2-block sign colouring) lift kill-switch.

Base graph G0 = C_7^{d0}.  Each base vertex x gets a block U_x in R^{k x 2}
(block Gram M(x,x') = U_x^T U_x' is an arbitrary, generally non-normal / unipotent-type 2x2 matrix).
Lift to G0 ⊠ G0 with a general PSD readout Q_2 = sum_s q_s q_s^T on C^2⊗C^2 (q_s ≅ 2x2 matrix Q_s):
    K((x,y),(x',y')) = sum_s Tr(Q_s^T M(x,x') Q_s M(y,y')^T)
which is the Gram matrix of the features  phi_s(x,y) = U_x Q_s U_y^T  (rank <= r k^2).
A strict colouring of the complement needs cos < 0 on every pair non-adjacent in G0⊠G0, and then
alpha(G0⊠G0) <= rank(K) + 1.  Separable Q_s (rank 1) reduce to scalar Schur products (sign-killed).
Usage: wb_b1_ncbc.py <d0> <k> <r> [restarts] [seed]
"""
import sys, json, time
import numpy as np
from scipy.optimize import minimize


def closed_adj_cycle(n):
    A = np.eye(n, dtype=bool)
    for i in range(n):
        A[i, (i + 1) % n] = A[(i + 1) % n, i] = True
    return A


def closed_pow(d0):
    A = closed_adj_cycle(7)
    B = np.ones((1, 1), bool)
    for _ in range(d0):
        B = np.kron(B, A).astype(bool)
    return B


def setup(d0):
    A0 = closed_pow(d0)
    n0 = len(A0)
    conf = np.kron(A0, A0).astype(bool)  # confusable (equal or adjacent) in G0⊠G0
    nonadj = ~conf
    return n0, nonadj


def unpack(th, n0, k, r):
    U = th[:n0 * k * 2].reshape(n0, k, 2)
    Q = th[n0 * k * 2:].reshape(r, 2, 2)
    return U, Q


def feats(U, Q):
    n0, k, _ = U.shape
    r = Q.shape[0]
    F = np.einsum('xia,sab,yjb->xysij', U, Q, U, optimize=True)
    return F.reshape(n0 * n0, r * k * k)


def loss_grad(th, n0, k, r, mask, margin):
    U, Q = unpack(th, n0, k, r)
    F = feats(U, Q)
    nrm = np.linalg.norm(F, axis=1) + 1e-12
    Fh = F / nrm[:, None]
    C = Fh @ Fh.T
    W = np.where(mask, np.maximum(C + margin, 0.0), 0.0)
    L = 0.5 * (W ** 2).sum()
    GFh = 2.0 * (W @ Fh)
    GF = (GFh - Fh * (GFh * Fh).sum(1, keepdims=True)) / nrm[:, None]
    G = GF.reshape(n0, n0, r, k, k)
    gU = np.einsum('xysij,sab,yjb->xia', G, Q, U, optimize=True)
    gU += np.einsum('zxsij,zia,sab->xjb', G, U, Q, optimize=True)
    gQ = np.einsum('xysij,xia,yjb->sab', G, U, U, optimize=True)
    return L, np.concatenate([gU.ravel(), gQ.ravel()])


def evaluate(th, n0, k, r, mask):
    U, Q = unpack(th, n0, k, r)
    F = feats(U, Q)
    Fh = F / (np.linalg.norm(F, axis=1)[:, None] + 1e-12)
    C = Fh @ Fh.T
    maxc = float(C[mask].max())
    viol = int((C[mask] >= 0).sum()) // 2
    s = np.linalg.svd(F, compute_uv=False)
    rank = int((s > 1e-8 * s[0]).sum())
    return maxc, viol, rank


def main():
    d0 = int(sys.argv[1]); k = int(sys.argv[2]); r = int(sys.argv[3])
    restarts = int(sys.argv[4]) if len(sys.argv) > 4 else 3
    seed = int(sys.argv[5]) if len(sys.argv) > 5 else 0
    n0, mask = setup(d0)
    rng = np.random.default_rng(seed)
    best = None
    t0 = time.time()
    for t in range(restarts):
        th = rng.standard_normal(n0 * k * 2 + r * 4)
        for margin in (0.05, 0.02, 0.005):
            res = minimize(loss_grad, th, args=(n0, k, r, mask, margin), jac=True, method='L-BFGS-B',
                           options={'maxiter': 3000, 'ftol': 1e-15, 'gtol': 1e-10})
            th = res.x
        maxc, viol, rank = evaluate(th, n0, k, r, mask)
        rec = {"restart": t, "loss": float(res.fun), "max_nonadj_cos": maxc, "violated_pairs": viol, "rank": rank}
        if best is None or (viol, maxc) < (best["violated_pairs"], best["max_nonadj_cos"]):
            best = rec
        if viol == 0:
            break
    total_pairs = int(mask.sum()) // 2
    print(json.dumps({"d0": d0, "k": k, "r": r, "features": r * k * k, "nonadj_pairs": total_pairs,
                      "best": best, "secs": round(time.time() - t0, 1)}), flush=True)


if __name__ == "__main__":
    main()
