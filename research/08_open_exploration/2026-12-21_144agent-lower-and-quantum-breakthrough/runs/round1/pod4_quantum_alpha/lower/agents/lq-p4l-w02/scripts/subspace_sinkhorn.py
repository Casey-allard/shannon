#!/usr/bin/env python3
"""subspace_sinkhorn.py -- Sinkhorn-like matrix scaling and orthogonal-support
subspace construction for the GENERAL PSD beta ensemble on C7^2 (m=11).

Two ingredients:

1. Sinkhorn / alternating matrix scaling with FIXED directions.
   Given PSD blocks A_i^u, ask whether there are scalars alpha_i^u >= 0 with
       sum_u alpha_i^u A_i^u = rho         (same rho for every message i).
   Scalar weights preserve ranges, hence preserve (non)orthogonality.  For
   fixed rho each message is an independent nonnegative least squares problem
   (NNLS on the Frobenius-vectorised Hermitian blocks); rho is updated to the
   mean of the fitted marginals (alternating projection / Sinkhorn analogue).
   A multiplicative IPF variant alpha_i^u <- alpha_i^u * <A_i^u,rho>/<A_i^u,S_i>
   is also provided.  If the residual of this scaling problem is zero, the
   current directions admit a feasible POVM decomposition exactly (still
   needing the cross-product condition, which is range-only).

2. Orthogonal-support construction.
   Alternate
     (a) soft range orthogonalisation (remove the leading forbidden directions
         F_i^u = sum_{j!=i,v~u} B_j^v, as in ap_dr_general.zmap), and
     (b) Sinkhorn/NNLS weight balancing to a common rho,
   starting from random PSD, from a classical m=10 warm start, or from a stored
   block-frame local minimum.  This directly targets uniform/general rho and
   arbitrary-rank PSD effects (rank-one and rank-r blocks alike).

Deterministic CPU only.  Outputs JSON + final .npz.
Usage:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
      scripts/subspace_sinkhorn.py --r 3 --iters 120 --seed 0 --init random_psd \
      --z-top 1 --balancer nnls --out ../outputs/sinkhorn
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time

import numpy as np
from scipy.optimize import nnls

_HERE = os.path.dirname(os.path.abspath(__file__))
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)
import w02lib as L
import ap_dr_general as A


def herm_dim(r):
    return r * r


def herm_vec(M):
    """Vectorise Hermitian matrices (...,r,r) preserving Frobenius inner product."""
    M = np.asarray(M)
    r = M.shape[-1]
    out = np.empty(M.shape[:-2] + (r * r,), dtype=np.float64)
    k = 0
    for a in range(r):
        out[..., k] = np.real(M[..., a, a])
        k += 1
    rt2 = np.sqrt(2.0)
    for a in range(r):
        for b in range(a + 1, r):
            out[..., k] = rt2 * np.real(M[..., a, b])
            k += 1
            out[..., k] = rt2 * np.imag(M[..., a, b])
            k += 1
    return out


def vec_herm_norm(M):
    return float(np.linalg.norm(herm_vec(M)))


def sinkhorn_balance(B, iters=15, mode="nnls", log=False):
    """Find scalar weights alpha_i^u>=0 making all message sums equal a common rho.

    Returns (alpha, balanced_B, rho, residual_history).
    alpha shape (m, NV); balanced_B = alpha[:,:,None,None]*B.
    """
    B = A._herm(B)
    m, nv, r, _ = B.shape
    alpha = np.ones((m, nv), dtype=np.float64)
    Bn = B * alpha[:, :, None, None]
    S = Bn.sum(axis=1)                        # (m,r,r)
    rho = S.mean(axis=0)
    hist = []
    vecs = herm_vec(B)                        # (m,nv,r^2)
    for it in range(iters):
        # fit each message marginal to the current rho
        if mode == "nnls":
            tgt = herm_vec(rho)
            for i in range(m):
                Acols = vecs[i].T                 # (r^2, nv)
                ai, _ = nnls(Acols, tgt, maxiter=200)
                alpha[i] = ai
        elif mode == "multiplicative":
            S = (B * alpha[:, :, None, None]).sum(axis=1)
            # Frobenius pairings
            num = np.real(np.einsum("iukl,kl->iu", B, rho))
            den = np.real(np.einsum("iukl,ikl->iu", B, S))
            ratio = np.where(den > 1e-300, num / np.maximum(den, 1e-300), 1.0)
            alpha = alpha * np.clip(ratio, 0.05, 20.0)
        else:
            raise ValueError(mode)
        Bn = B * alpha[:, :, None, None]
        S = Bn.sum(axis=1)
        rho = S.mean(axis=0)
        tr = float(np.real(np.trace(rho)))
        if tr > 0 and np.isfinite(tr):
            # keep a fixed scale to avoid drift; scale alpha/rho together
            rho = rho / tr
            Bn = Bn / tr
            alpha = alpha / tr
        res = float(max(np.linalg.norm(S[i] / max(tr, 1e-300) - rho)
                        for i in range(m)))
        hist.append(res)
        if log and (it == 0 or it == iters - 1):
            print("    balance it=%d res=%.3e" % (it, res), flush=True)
    return alpha, Bn, rho, hist


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--r", type=int, required=True)
    ap.add_argument("--m", type=int, default=11)
    ap.add_argument("--iters", type=int, default=100)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--init", default="random_psd",
                    choices=["random_psd", "classical_warm", "classical_sym", "npz"])
    ap.add_argument("--npz", default=None)
    ap.add_argument("--z-top", type=int, default=1)
    ap.add_argument("--inner-z", type=int, default=1)
    ap.add_argument("--balance-iters", type=int, default=12)
    ap.add_argument("--balancer", default="nnls", choices=["nnls", "multiplicative"])
    ap.add_argument("--rho", default="free", choices=["free", "uniform"])
    ap.add_argument("--log-every", type=int, default=10)
    ap.add_argument("--out", default=None)
    ap.add_argument("--tag", default=None)
    args = ap.parse_args()

    here_agent = os.path.normpath(os.path.join(_HERE, ".."))
    outdir = args.out or os.path.join(here_agent, "outputs", "sinkhorn")
    if not os.path.isabs(outdir):
        outdir = os.path.normpath(os.path.join(here_agent, outdir))
    os.makedirs(outdir, exist_ok=True)
    tag = args.tag or ("sink_r%d_%s_%s_z%s_s%d" %
                       (args.r, args.init, args.balancer, args.z_top, args.seed))
    t0 = time.time()

    if args.init == "npz":
        with np.load(args.npz) as z:
            B = np.array(z["betas"], dtype=np.complex128)
        assert B.shape == (args.m, L.NV, args.r, args.r)
    else:
        B = A.init_beta(args.r, args.seed, args.init, m=args.m)
    rho_target = (np.eye(args.r, dtype=np.complex128) / args.r
                  if args.rho == "uniform" else None)
    if rho_target is None:
        B, _ = A.normalize(B)
    else:
        B = A.proj_A(B, inner=25, rho_target=rho_target)
    print("[sinkhorn] tag=%s r=%d init=%s balancer=%s z_top=%d rho=%s iters=%d" %
          (tag, args.r, args.init, args.balancer, args.z_top, args.rho, args.iters),
          flush=True)

    history = []
    best_mx = float("inf")
    best_B = B.copy()

    def record(k, Bcur):
        nonlocal best_mx, best_B
        rep = A.state_report(Bcur, rho_target)
        Fo, mx = rep["Fo_beta"], rep["cross_max"]
        if mx < best_mx:
            best_mx = mx
            best_B = Bcur.copy()
        if k == 0 or k % args.log_every == 0 or k == args.iters:
            rep["iter"] = int(k)
            rep["elapsed_sec"] = round(time.time() - t0, 2)
            history.append(rep)
            print("  k=%d Fo=%.6g crossmax=%.6g sumres=%.3e mineig=%.3e" %
                  (k, Fo, mx, rep["sum_residual"], rep["min_eig_beta"]), flush=True)

    record(0, B)
    balance_hist_last = None
    for k in range(1, args.iters + 1):
        # (a) soft range orthogonalisation on PSD parts
        Y = A.zmap(B, inner=args.inner_z, tol=1e-10, z_top=args.z_top)
        Y = A.clip_psd(Y)
        # (b) Sinkhorn / NNLS weight balancing
        alpha, Yb, rho_b, bhist = sinkhorn_balance(
            Y, iters=args.balance_iters, mode=args.balancer)
        balance_hist_last = bhist
        if rho_target is not None:
            # enforce the fixed target by a final convex projection if needed
            Yb = A.proj_A(Yb, inner=15, rho_target=rho_target)
            Yb = A.clip_psd(Yb)
        else:
            Yb, _ = A.normalize(Yb)
        # keep PSD (clip tiny negatives) and equalise sums softly
        Yb = A.clip_psd(Yb)
        B = Yb
        record(k, B)

    rep = A.state_report(B, rho_target)
    rho = A._herm(B[0].sum(axis=0))
    common_verify = L.verify_common(rho, B)
    rec = {
        "tag": tag, "method": "sinkhorn_orthogonal_support", "r": args.r,
        "m": args.m, "iters": args.iters, "seed": args.seed, "init": args.init,
        "balancer": args.balancer, "z_top": args.z_top,
        "rho_mode": args.rho, "final_report": rep,
        "last_balance_history": balance_hist_last,
        "common_verify": common_verify,
        "best_cross_max_seen": best_mx,
        "best_report": A.state_report(best_B, rho_target),
        "history": history, "elapsed_sec": round(time.time() - t0, 2),
        "witness_found": bool(common_verify["feasible_numeric_1e-12"]),
    }
    npz_path = os.path.join(outdir, tag + "_final.npz")
    np.savez_compressed(npz_path, betas=B, rho=rho)
    rec["final_npz"] = os.path.basename(npz_path)
    if rep["cross_max"] < 1e-12 and rep["sum_residual"] < 1e-12 and rep["min_eig_beta"] >= -1e-12:
        cdir = os.path.join(outdir, "CANDIDATE_" + tag)
        man = L.save_best(cdir, "candidate", rho, B,
                          meta={k: v for k, v in rec.items() if k != "history"})
        rec["candidate_dir"] = cdir
        rec["candidate_manifest"] = man
        print("[sinkhorn] CANDIDATE SAVED", cdir, flush=True)
    with open(os.path.join(outdir, tag + ".json"), "w") as fh:
        json.dump(rec, fh, indent=2)


if __name__ == "__main__":
    main()
