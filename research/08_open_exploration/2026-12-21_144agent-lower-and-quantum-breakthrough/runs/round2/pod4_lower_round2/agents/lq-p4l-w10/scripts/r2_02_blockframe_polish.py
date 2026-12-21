#!/usr/bin/env python3
"""R2-6 / W10: complete general-PSD block-frame polish (K = r) warm-started from
GNS-extracted near-candidates or random frames.

Block-frame parametrisation (complete for general PSD beta at rank r):
  rows indexed (u,k), Nk = 49*r; W_i in C^{Nk x r}; W_i = Q_i diag(lam),
  Q_i^* Q_i = I_r, sum lam^2 = 1, rho = diag(lam^2).
  MK = M kron ones(r,r);  Fo = 2 sum_{i<j} ||MK o (W_i W_j^*)||_F^2.
With A_i^u = W_i[u-block] (r x r) and RAB_i^u = A_i^{u*} A_i^u:
  S_i^u = sum_{v~u} RAB_i^v,  Stot^u = sum_j S_j^u,
  Fo = sum_{i,u} tr(RAB_i^u (Stot^u - S_i^u)),
  grad_{A_i^u} Fo = 2 A_i^u (Stot^u - S_i^u).
Fo = 0  <=>  all confusable cross-message inner products vanish <=> beta_i^u
beta_j^v = 0 (for the rank-one decomposition into rows).

Adam on (Stiefel)^m x positive sphere, exactly as baseline `povm_search.py`.
"""
from __future__ import annotations

import argparse
import json
import math
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
AGENT = os.path.dirname(HERE)
R2ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, os.path.join(R2ROOT, "common"))
import c7sq as C  # noqa: E402

N = 49
M = C.M.astype(float)


def orthonormalize(Q):
    U, s, Vh = np.linalg.svd(Q, full_matrices=False)
    return U @ Vh


def stiefel_project(Q, G):
    A = Q.conj().T @ G
    A = (A + A.conj().T) / 2.0
    return G - Q @ A


def unpack(Q, lam):
    r = len(lam)
    Ws = [q * lam[None, :] for q in Q]
    As = [w.reshape(N, r, r) for w in Ws]
    return Ws, As


def fo_and_grad_blocks(As):
    """As: list of m arrays (N, rK, r) where K=r (square blocks).
    Returns Fo, list of gradient arrays (N, rK, r)."""
    m = len(As)
    RAB = [np.einsum("uka,ukb->uab", A.conj(), A, optimize=True) for A in As]
    # S_j^u = sum_v M[u,v] RAB_j^v
    S = [np.einsum("uv,vab->uab", M, R, optimize=True) for R in RAB]
    Stot = np.sum(S, axis=0)
    Fo = 0.0
    grads = []
    for i in range(m):
        D = Stot - S[i]
        # tr(RAB_i^u D) = sum_{a,b} RAB[a,b] D[b,a]
        Fo += float(np.real(np.einsum("uab,uba->", RAB[i], D, optimize=True)))
        G = 2.0 * np.einsum("uka,uab->ukb", As[i], D, optimize=True)
        grads.append(G.reshape(N * As[i].shape[1], As[i].shape[2]))
    return Fo, grads


def fo_explicit(As):
    m = len(As)
    val = 0.0
    for i in range(m):
        for j in range(i + 1, m):
            for u in range(N):
                for v in range(N):
                    if M[u, v]:
                        Kmat = As[i][u] @ As[j][v].conj().T
                        val += 2.0 * float(np.sum(np.abs(Kmat) ** 2))
    return val


def frame_from_betas(betas, rho):
    """Convert normalized beta ensemble (11,49,r,r) to block-frame (Q,lam)."""
    m = betas.shape[0]
    r = betas.shape[2]
    W = np.zeros((m, N * r, r), dtype=complex)
    for i in range(m):
        for u in range(N):
            b = 0.5 * (betas[i, u] + betas[i, u].conj().T)
            ev, U = np.linalg.eigh(b)
            ev = np.clip(ev, 0.0, None)
            w = U * np.sqrt(ev)[None, :]
            W[i, u * r:(u + 1) * r, :] = np.conj(w).T
    rho_h = 0.5 * (rho + rho.conj().T)
    mu, V = np.linalg.eigh(rho_h)
    mu = np.clip(mu, 1e-15, None)
    W = np.stack([W[i] @ V for i in range(m)])
    lam = np.sqrt(mu)
    Q = [W[i] / lam[None, :] for i in range(m)]
    return Q, lam


def init_random(m, r, seed):
    rng = np.random.default_rng(seed)
    Q = []
    for _ in range(m):
        Z = rng.normal(size=(N * r, r)) + 1j * rng.normal(size=(N * r, r))
        Q.append(orthonormalize(Z))
    lam = np.ones(r) / math.sqrt(r)
    return Q, lam


def betas_from_frame(Q, lam):
    r = len(lam)
    Ws, As = unpack(Q, lam)
    betas = np.zeros((len(Q), N, r, r), dtype=complex)
    for i in range(len(Q)):
        # rows of A are w^*; w_k = conj(row_k), beta = sum_k w_k w_k^* = conj(A)^T A
        for u in range(N):
            A = As[i][u]
            betas[i, u] = np.conj(A).T @ A
    rho = np.diag(lam ** 2).astype(complex)
    return rho, betas


def run(args):
    t0 = time.time()
    m = 11
    r = args.rank
    outdir = os.path.join(AGENT, "outputs", "polish")
    os.makedirs(outdir, exist_ok=True)
    if args.warm.startswith("gns"):
        rr = args.warm[3:]
        npz = os.path.join(AGENT, "outputs", "arrays", "gns_r%s_raw.npz" % rr)
        z = np.load(npz)
        rho0 = z["rho"].astype(complex)
        b0 = z["betas"].astype(complex)
        assert b0.shape[2] == r, (b0.shape, r)
        Q, lam = frame_from_betas(b0, rho0)
        warm_info = {"type": "gns", "npz": os.path.relpath(npz, AGENT)}
    else:
        Q, lam = init_random(m, r, args.seed)
        warm_info = {"type": "random", "seed": args.seed}
    # sanity: Q_i^* Q_i = I
    qerr = max(float(np.max(np.abs(q.conj().T @ q - np.eye(r)))) for q in Q)
    if args.fix_scale is not None:
        lam = np.ones(r) / math.sqrt(r)
    Ws, As = unpack(Q, lam)
    Fo0, _ = fo_and_grad_blocks(As)
    # verify the fast Fo formula against the explicit definition once (small r only)
    formula_err = None
    if r <= 4:
        Fo_exp = fo_explicit(As)
        formula_err = abs(Fo_exp - Fo0)
    hist = []
    mQ = [np.zeros_like(q) for q in Q]
    vQ = [np.zeros_like(q) for q in Q]
    ml = np.zeros(r)
    vl = np.zeros(r)
    best = (Fo0, [q.copy() for q in Q], lam.copy())
    steps = args.steps
    lr = args.lr
    for t in range(1, steps + 1):
        Ws, As = unpack(Q, lam)
        Fo, GW = fo_and_grad_blocks(As)
        if Fo < best[0]:
            best = (Fo, [q.copy() for q in Q], lam.copy())
        if t == 1 or t % args.log_every == 0 or t == steps:
            hist.append({"step": t, "Fo": float(Fo), "best_Fo": float(best[0])})
            print("  step %5d Fo=%.6e best=%.6e lam=%s" % (t, Fo, best[0], np.round(lam, 4)), flush=True)
        GQ = []
        gl = np.zeros(r)
        for i in range(m):
            GQi = stiefel_project(Q[i], GW[i] * lam[None, :])
            GQ.append(GQi)
            gl += np.real(np.diag(Q[i].conj().T @ GW[i]))
        for i in range(m):
            mQ[i] = 0.9 * mQ[i] + 0.1 * GQ[i]
            vQ[i] = 0.999 * vQ[i] + 0.001 * (np.abs(GQ[i]) ** 2)
            Q[i] = orthonormalize(Q[i] - lr * (mQ[i] / (1 - 0.9 ** t)) /
                                  (np.sqrt(vQ[i] / (1 - 0.999 ** t)) + 1e-12))
        gl = 2.0 * gl
        ml = 0.9 * ml + 0.1 * gl
        vl = 0.999 * vl + 0.001 * (gl ** 2)
        lam = lam - lr * (ml / (1 - 0.9 ** t)) / (np.sqrt(vl / (1 - 0.999 ** t)) + 1e-12)
        lam = np.maximum(lam, 1e-8)
        lam = lam / np.sqrt(np.sum(lam ** 2))
    # final evaluation
    Qb, lamb = best[1], best[2]
    Ws, As = unpack(Qb, lamb)
    Fob, _ = fo_and_grad_blocks(As)
    rho, betas = betas_from_frame(Qb, lamb)
    ver = C.verify_ensemble(rho, betas)
    ver_small = {k: ver[k] for k in
                 ("m", "r", "min_eig_rho", "min_eig_beta", "sum_residual",
                  "cross_product_fro_max", "cross_product_fro_rel",
                  "hermiticity_beta_max", "residual_metric", "feasible_numeric_1e-12")}
    rec = {
        "script": "r2_02_blockframe_polish.py", "agent": "lq-p4l-w10",
        "rank": r, "K": r, "steps": steps, "lr": lr, "warm_start": warm_info,
        "initial_Fo": float(Fo0), "best_Fo": float(Fob),
        "final_lam": [float(x) for x in lamb],
        "Q_stiefel_error": float(max(np.max(np.abs(q.conj().T @ q - np.eye(r))) for q in Qb)),
        "fast_Fo_formula_check_error": None if formula_err is None else float(formula_err),
        "verify_ensemble": ver_small,
        "history": hist,
        "runtime_sec": round(time.time() - t0, 2),
    }
    if args.tag:
        tag = args.tag
    else:
        tag = "r%d_%s" % (r, args.warm if not args.warm.startswith("gns") else "gns" + args.warm[3:])
    with open(os.path.join(outdir, tag + ".json"), "w") as fh:
        json.dump(rec, fh, indent=2)
    # save arrays for the best point (near-candidate only; residuals reported honestly)
    if args.save_arrays:
        adir = os.path.join(AGENT, "outputs", "arrays")
        os.makedirs(adir, exist_ok=True)
        npz = os.path.join(adir, "polished_%s.npz" % tag)
        np.savez(npz, rho=rho, betas=betas, Q=np.stack(Qb), lam=lamb)
        rec["arrays"] = {"npz": os.path.relpath(npz, AGENT),
                         "rho": C.hash_array(rho), "betas": C.hash_array(betas)}
        with open(os.path.join(outdir, tag + ".json"), "w") as fh:
            json.dump(rec, fh, indent=2)
    print(json.dumps({k: rec[k] for k in
                      ("rank", "initial_Fo", "best_Fo", "Q_stiefel_error",
                       "verify_ensemble", "runtime_sec")}, indent=2), flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rank", type=int, default=16)
    ap.add_argument("--warm", default="gns16")
    ap.add_argument("--seed", type=int, default=20261221)
    ap.add_argument("--steps", type=int, default=400)
    ap.add_argument("--lr", type=float, default=0.01)
    ap.add_argument("--log-every", type=int, default=100)
    ap.add_argument("--tag", default=None)
    ap.add_argument("--save-arrays", action="store_true")
    ap.add_argument("--fix-scale", type=float, default=None)
    args = ap.parse_args()
    run(args)


if __name__ == "__main__":
    main()
