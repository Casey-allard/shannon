#!/usr/bin/env python3
"""W06 family B: frames covariant under a cyclic translation subgroup H=<t> of
Z7^2 (order 7), with a common diagonal order-7 unitary U=diag(omega^{e_k}).

Canonical form (derived in README):
  vertices u = r_n + m t   (n=0..6 orbit label, m in Z7),
  w_i^u[k] = omega^{e_k m} g_i^n[k],
  W_i[u,k] = conj(w_i^u[k]).
The W_i^*W_i is block diagonal over the eigenspaces of equal exponent:
for a block q of multiplicity d_q (coordinates k with e_k=q),
  (W_i^*W_i)_{block} = 7 (M_i^{(q)*} M_i^{(q)})^T,
where M_i^{(q)} is 7 x d_q with M_i[n, local] = g_i^n[k].
We enforce frame exactness by M_i^{(q)*} M_i^{(q)} = I_{d_q} (Stiefel columns,
requires d_q <= 7), so every message has the same rho = 7 I_r up to block
permutation (in fact 7 I_r in this basis).

Then only Fo = 2 sum_{i<j} ||M o (W_i W_j^*)||_F^2 is minimised.
This is a genuine structured/symmetry-adapted ansatz, a restriction of the
one-vector-per-site frame ansatz (rank-one beta_i^u).
"""
from __future__ import annotations

import argparse
import json
import time

import numpy as np

import structlib as S

w7 = np.exp(2j * np.pi / 7.0)
VCOORD = np.array(S.VERT, dtype=int)

DIRS_ALL = [(1, 0), (0, 1), (1, 1), (1, 2), (1, 3), (1, 4), (1, 5), (1, 6)]


def orbit_decomp(t):
    """Return n_idx (49,), m_idx (49,), reps (7,2) for H=<t>."""
    t = np.array(t, dtype=int) % 7
    seen = {}
    n_idx = np.zeros(49, dtype=int)
    m_idx = np.zeros(49, dtype=int)
    reps = []
    bit = {tuple(u): i for i, u in enumerate(S.VERT)}
    for u in S.VERT:
        if u in seen:
            continue
        n = len(reps)
        reps.append(u)
        cur = np.array(u)
        for m in range(7):
            pt = tuple(int(x) for x in cur)
            seen[pt] = True
            ui = bit[pt]
            n_idx[ui] = n
            m_idx[ui] = m
            cur = (cur + t) % 7
    assert len(reps) == 7
    return n_idx, m_idx, reps


def exponent_list(r):
    """Exponent multiset with one repeated block q=0 of size r-6 (r>=6).
    r=6: all distinct; r=7: all 7 distinct; r=8,9,10: d=2,3,4 plus 6 distinct."""
    if r <= 7:
        return [k % 7 for k in range(r)]
    d = r - 6
    return [0] * d + list(range(1, 7))


def blocks_from_exponents(e):
    vals = sorted(set(e))
    blocks = []
    for q in vals:
        ks = [k for k, x in enumerate(e) if x == q]
        blocks.append(ks)
    return blocks


def polar_columns(Z):
    """Polar projection onto complex Stiefel {M: M^* M = I_d} (7 x d, d<=7)."""
    U, sv, Vh = np.linalg.svd(Z, full_matrices=False)
    return U @ Vh


def build_W(Ms, e, n_idx, m_idx):
    """Ms: list over messages of list over blocks of (7,d) matrices."""
    m = len(Ms)
    r = len(e)
    blocks = blocks_from_exponents(e)
    # phase matrix Ph[u,k] = omega^{-e_k m(u)}
    Ph = w7 ** (-np.outer(m_idx, np.array(e)) % 7)
    W = []
    for i in range(m):
        Gm = np.zeros((7, r), dtype=complex)
        for ks, Mq in zip(blocks, Ms[i]):
            Gm[:, ks] = Mq
        g_nk = Gm[n_idx, :]               # (49,r)
        W.append(Ph * np.conj(g_nk))
    return W


def Fo_and_manifold_grad(Ms, e, n_idx, m_idx, want_grad=True):
    W = build_W(Ms, e, n_idx, m_idx)
    if want_grad:
        Fo, Gw = S.Fo_and_grad(W)
    else:
        Fo = 0.0
        for i in range(len(W)):
            for j in range(i + 1, len(W)):
                K = S.M * (W[i] @ W[j].conj().T)
                Fo += 2.0 * float(np.sum(np.abs(K) ** 2))
        return Fo, None
    r = len(e)
    blocks = blocks_from_exponents(e)
    Ph = w7 ** (-np.outer(m_idx, np.array(e)) % 7)
    gradMs = []
    for i in range(len(W)):
        C = np.zeros((7, r), dtype=complex)
        # C[n,k] = sum_u:n_idx[u]=n conj(G[u,k]) * Ph[u,k]
        contrib = np.conj(Gw[i]) * Ph
        np.add.at(C, n_idx, contrib)
        gblocks = []
        for ks in blocks:
            G_M = C[:, ks]                       # 7 x d
            Mq = Ms[i][blocks.index(ks)]         # 7 x d
            A = Mq.conj().T @ G_M                # d x d
            sym = 0.5 * (A + A.conj().T)
            Gtan = G_M - Mq @ sym
            gblocks.append(Gtan)
        gradMs.append(gblocks)
    return Fo, gradMs


def init_Ms(rng, m, r, e):
    blocks = blocks_from_exponents(e)
    Ms = []
    for i in range(m):
        msg = []
        for ks in blocks:
            d = len(ks)
            Z = rng.normal(size=(7, d)) + 1j * rng.normal(size=(7, d))
            msg.append(polar_columns(Z))
        Ms.append(msg)
    return Ms


def adam_run(Ms0, e, n_idx, m_idx, steps=300, lr=0.02, seed=0,
             log_every=0):
    rng = np.random.default_rng(seed)
    Ms = [[q.copy() for q in msg] for msg in Ms0]
    m = len(Ms)
    blocks = blocks_from_exponents(e)
    # Adam state
    mm = [[np.zeros_like(q) for q in msg] for msg in Ms]
    vv = [[np.zeros_like(q) for q in msg] for msg in Ms]
    Fo0, grad = Fo_and_manifold_grad(Ms, e, n_idx, m_idx)
    best = (Fo0, [[q.copy() for q in msg] for msg in Ms], 0)
    hist = [Fo0]
    b1, b2, eps = 0.9, 0.999, 1e-12
    for t in range(1, steps + 1):
        Fo, grad = Fo_and_manifold_grad(Ms, e, n_idx, m_idx)
        hist.append(Fo)
        if Fo < best[0]:
            best = (Fo, [[q.copy() for q in msg] for msg in Ms], t)
        for i in range(m):
            for bi, (Mq, G) in enumerate(zip(Ms[i], grad[i])):
                mm[i][bi] = b1 * mm[i][bi] + (1 - b1) * G
                vv[i][bi] = b2 * vv[i][bi] + (1 - b2) * (np.abs(G) ** 2)
                mhat = mm[i][bi] / (1 - b1 ** t)
                vhat = vv[i][bi] / (1 - b2 ** t)
                Ms[i][bi] = polar_columns(Mq - lr * mhat / (np.sqrt(vhat) + eps))
        if log_every and (t % log_every == 0):
            print(f"      t={t} Fo={Fo:.6g} best={best[0]:.6g}", flush=True)
    return {"best_Fo": float(best[0]), "best_step": int(best[2]),
            "initial_Fo": float(Fo0), "final_Fo": float(hist[-1]),
            "history": [float(x) for x in hist],
            "best_Ms": best[1]}


def residual_record(Ms, e, n_idx, m_idx):
    W = build_W(Ms, e, n_idx, m_idx)
    rec = S.residuals(W)
    return rec


def _save_best_W(path, W):
    np.savez(path, W=np.asarray(W, dtype=np.complex128))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ranks", default="6,7,8,9,10")
    ap.add_argument("--dirs", default="1,0;0,1;1,1;1,2;1,3;1,4;1,5;1,6")
    ap.add_argument("--steps", type=int, default=250)
    ap.add_argument("--restarts", type=int, default=1)
    ap.add_argument("--lr", type=float, default=0.02)
    ap.add_argument("--seed", type=int, default=20261221)
    ap.add_argument("--maxdirs", type=int, default=8)
    args = ap.parse_args()

    dirs = [tuple(int(x) for x in d.split(",")) for d in args.dirs.split(";")]
    dirs = dirs[:args.maxdirs]
    rng = np.random.default_rng(args.seed)
    t0 = time.time()
    out = {
        "description": "W06 family B: Z7-covariant (cyclic) one-vector-per-site "
                       "frame ansatz with frame-exact Stiefel parametrisation.",
        "status": "numerical structured search; nonzero minima are not impossibility proofs",
        "runs": [],
        "rank_analysis": [{"r": int(r), "exponents": exponent_list(int(r)),
                           "block_sizes": [len(b) for b in blocks_from_exponents(exponent_list(int(r)))]}
                          for r in args.ranks.split(",")],
    }
    for r in [int(x) for x in args.ranks.split(",")]:
        e = exponent_list(r)
        for dvec in dirs:
            n_idx, m_idx, reps = orbit_decomp(dvec)
            for rs in range(args.restarts):
                Ms0 = None
                # deterministic init via rng stream keyed by (r, dir, rs)
                seed = args.seed + 1000 * r + 17 * (dvec[0] * 7 + dvec[1]) + rs
                rngi = np.random.default_rng(seed)
                Ms0 = init_Ms(rngi, 11, r, e)
                res = adam_run(Ms0, e, n_idx, m_idx, steps=args.steps,
                               lr=args.lr, seed=seed)
                Msb = res["best_Ms"]
                Wb = build_W(Msb, e, n_idx, m_idx)
                rr = S.residuals(Wb)
                tag = f"r{r}_d{dvec[0]}{dvec[1]}_s{rs}"
                npz = S.OUTDIR / f"hcov_best_{tag}.npz"
                _save_best_W(npz, Wb)
                rec = {
                    "r": r, "dir": list(dvec), "restart": rs, "seed": seed,
                    "steps": args.steps, "lr": args.lr,
                    "initial_Fo": res["initial_Fo"],
                    "best_Fo": res["best_Fo"], "best_step": res["best_step"],
                    "final_Fo": res["final_Fo"],
                    "history_sample": res["history"][::max(1, len(res["history"]) // 20)],
                    "residuals_best_W": rr,
                    "best_W_npz": npz.name,
                    "best_W_hash": S.c7sq.hash_array(Wb),
                }
                out["runs"].append(rec)
                print(f"r={r} dir={dvec} rs={rs} best_Fo={res['best_Fo']:.6g} "
                      f"cross_max={rr['cross_max_abs']:.3g} frame_max={rr['frame_max_abs']:.3g}",
                      flush=True)
    out["runtime_sec"] = round(time.time() - t0, 2)
    out["best_Fo"] = float(min(x["best_Fo"] for x in out["runs"]))
    S.save_json("hcovariant.json", out)
    print("best_Fo =", out["best_Fo"], "runtime", out["runtime_sec"])


if __name__ == "__main__":
    main()
