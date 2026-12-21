#!/usr/bin/env python3
"""Lead: EXACT general-PSD-beta reformulation as a block-frame problem.

For any finite r and any PSD beta_i^u with sum_u beta_i^u = rho:
  - diagonalise rho = diag(lam^2) by a common unitary (kernel/range conditions
    are unitarily invariant and sum_u beta = rho);
  - take N = 49 * r rows indexed (u, k), k=1..r;
  - spectral decomposition beta_i^u = sum_{k=1}^r w_{i,u,k} w_{i,u,k}^* gives
    W_i in C^{N x r} with blocks w_{i,u,k} and W_i^* W_i = rho;
  - writing W_i = Q_i diag(lam) with Q_i^* Q_i = I_r is then exact;
  - (Z) is equivalent to  (MK o (W_i W_j^*)) = 0  for i != j,
    where MK = M (x) ones(r,r) is the vertex-block mask.

So K=r rows per vertex is a COMPLETE parametrisation of the general beta
ensemble at rank r (not a restriction).  K=1 is the baseline one-vector-per-site
restriction.

This is a nonconvex local search (Adam on the complex Stiefel product).  Fo=0
certifies feasibility inside the exact ansatz; nonzero best Fo is numerical
negative evidence only.

Usage:
  python3 -B -W error lead_general_block_search.py --r 3 --steps 400 --seeds 2
Writes outputs/general_block_r{r}.json under this agent dir.
"""
import argparse
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
AGENT = os.path.dirname(HERE)
LOWER = os.path.dirname(os.path.dirname(AGENT))
sys.path.insert(0, os.path.join(LOWER, "common"))
import c7sq  # noqa: E402

OUT = os.path.join(AGENT, "outputs")
os.makedirs(OUT, exist_ok=True)


def orthonormalize(Q):
    U, s, Vh = np.linalg.svd(Q, full_matrices=False)
    return U @ Vh


def stiefel_project(Q, G):
    A = Q.conj().T @ G
    A = 0.5 * (A + A.conj().T)
    return G - Q @ A


def make_mask(r):
    return np.kron(c7sq.M, np.ones((r, r)))


def obj_grad_general(Q, lam, MK):
    m = len(Q)
    r = len(lam)
    W = np.stack([Q[i] * lam[None, :] for i in range(m)])  # (m, N, r)
    Fo = 0.0
    G = np.zeros_like(W)
    for i in range(m):
        for j in range(i + 1, m):
            K = MK * (W[i] @ W[j].conj().T)
            Fo += 2.0 * float(np.sum(np.abs(K) ** 2))
            G[i] += 2.0 * (K @ W[j])
            G[j] += 2.0 * (K.conj().T @ W[i])
    GQ = []
    gl = np.zeros(r)
    for i in range(m):
        GQi = stiefel_project(Q[i], G[i] * lam[None, :])
        GQ.append(GQi)
        gl += 2.0 * np.real(np.diag(Q[i].conj().T @ G[i]))
    return Fo, GQ, gl


def init_Q(m, N, r, seed, kind="complex"):
    rng = np.random.default_rng(seed)
    if kind == "complex":
        Z = [rng.normal(size=(N, r)) + 1j * rng.normal(size=(N, r)) for _ in range(m)]
    else:
        Z = [rng.normal(size=(N, r)) for _ in range(m)]
    return [orthonormalize(z) for z in Z]


def adam(Q0, lam0, MK, steps=400, lr=0.02, log_every=100):
    Q = [q.copy() for q in Q0]
    lam = lam0.copy()
    r = len(lam)
    mQ = [np.zeros_like(q) for q in Q]
    vQ = [np.zeros_like(q) for q in Q]
    ml = np.zeros(r)
    vl = np.zeros(r)
    best = (float("inf"), None, None)
    hist = []
    for t in range(1, steps + 1):
        Fo, GQ, gl = obj_grad_general(Q, lam, MK)
        hist.append(Fo)
        if Fo < best[0]:
            best = (Fo, [q.copy() for q in Q], lam.copy())
        for i in range(len(Q)):
            mQ[i] = 0.9 * mQ[i] + 0.1 * GQ[i]
            vQ[i] = 0.999 * vQ[i] + 0.001 * (np.abs(GQ[i]) ** 2)
            Q[i] = orthonormalize(Q[i] - lr * (mQ[i] / (1 - 0.9 ** t)) /
                                  (np.sqrt(vQ[i] / (1 - 0.999 ** t)) + 1e-12))
        ml = 0.9 * ml + 0.1 * gl
        vl = 0.999 * vl + 0.001 * (gl ** 2)
        lam = lam - lr * (ml / (1 - 0.9 ** t)) / (np.sqrt(vl / (1 - 0.999 ** t)) + 1e-12)
        lam = np.maximum(lam, 1e-8)
        lam = lam / np.sqrt(np.sum(lam ** 2))
        if log_every and (t == 1 or t % log_every == 0 or t == steps):
            print("  t=%d Fo=%.6g" % (t, Fo), flush=True)
    return best[0], best[1], best[2], hist


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--r", type=int, default=3)
    ap.add_argument("--K", type=int, default=0, help="rows per site (0 => K=r, exact general)")
    ap.add_argument("--steps", type=int, default=400)
    ap.add_argument("--seeds", type=int, default=2)
    ap.add_argument("--lr", type=float, default=0.02)
    ap.add_argument("--m", type=int, default=11)
    args = ap.parse_args()
    r = args.r
    K = args.K if args.K > 0 else r
    m = args.m
    N = c7sq.NV * K
    MK = np.kron(c7sq.M, np.ones((K, K)))
    assert MK.shape == (N, N)
    t0 = time.time()
    out = {"agent": "lq-pod4-lower", "m": m, "r": r, "K": K, "N": N,
           "steps": args.steps, "lr": args.lr, "runs": []}
    for s in range(args.seeds):
        seed = 700000 + 100 * r + s
        Q0 = init_Q(m, N, r, seed, "complex")
        lam0 = np.ones(r) / np.sqrt(r)
        t1 = time.time()
        Fo, Qb, lamb, hist = adam(Q0, lam0, MK, steps=args.steps, lr=args.lr)
        # Build W, rho, beta and run the independent ensemble verifier
        W = np.stack([Qb[i] * lamb[None, :] for i in range(m)])
        # sum over rows blocks -> beta_i^u
        betas = np.zeros((m, c7sq.NV, r, r), dtype=np.complex128)
        for i in range(m):
            for u in range(c7sq.NV):
                blk = W[i, u * K:(u + 1) * K, :]
                betas[i, u] = blk.T @ blk.conj()
        rho = betas[0].sum(axis=0)
        res = c7sq.verify_ensemble(rho, betas)
        rec = {"seed": seed, "Fo0": hist[0], "best_Fo": float(Fo),
               "final_Fo": hist[-1], "lam": [float(x) for x in lamb],
               "verify": {k: res[k] for k in (
                   "sum_residual", "cross_product_fro_max", "residual_metric",
                   "min_eig_rho", "min_eig_beta", "feasible_numeric_1e-12")},
               "seconds": round(time.time() - t1, 2), "history_head": hist[:3]}
        out["runs"].append(rec)
        print(json.dumps({"r": r, "K": K, "seed": seed, "best_Fo": rec["best_Fo"],
                          "verify": rec["verify"], "sec": rec["seconds"]}), flush=True)
    out["elapsed_seconds"] = round(time.time() - t0, 2)
    with open(os.path.join(OUT, "general_block_r%d_K%d.json" % (r, K)), "w") as f:
        json.dump(out, f, indent=2)


if __name__ == "__main__":
    main()
