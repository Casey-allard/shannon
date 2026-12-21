#!/usr/bin/env python3
"""pgd_polish.py -- R2-6 continuation / polish of general-PSD beta ensembles
on C7 strong-square (m=11) with projected gradient / alternating projections.

State: general PSD beta ensemble B = (beta_i^u) in Herm(r)^{11 x 49}.
Objective (cross-product penalty):
    Fo(B) = 2 * sum_{i<j} sum_{u~v} ||B_i^u B_j^v||_F^2
Gradient (Hermitian, Euclidean):
    G_i^u = 2 * sum_{j!=i} sum_{v~u} ( B_i^u (B_j^v)^2 + (B_j^v)^2 B_i^u )
Projection onto the convex feasible set
    A = { B_i^u >= 0, sum_u B_i^u = rho_target for all i }
is computed by Dykstra alternating projections between the PSD cone
(eigenvalue clipping) and the linear sum-equality subspace.  With
rho_mode=input the target is the input rho (mean marginal, trace normalised);
rho_mode=uniform uses I_r/r; rho_mode=free projects to equal marginals and
rescales to trace 1.

Methods:
  pgd      backtracking projected gradient (same as round-1 PGD, extended)
  ap       soft top-direction range-orthogonalisation AP (zmap from
           ap_dr_general) alternated with Dykstra projection
  hybrid   PGD with a soft zmap kick every --kick-every steps
  gs_pgd   message-wise Gauss-Seidel projected gradient (one message at a
           time, each with a single-message Dykstra projection)

Loads round-1 arrays with keys betas/effects/Y/Q+lam/W.  Saves final and best
arrays, JSON history + residual reports (including scale-invariant alignment).
Only if all residuals < 1e-12 does it call common.save_candidate and create a
candidate manifest.

Usage:
  CUDA_VISIBLE_DEVICES="" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/pgd_polish.py \
    --init-npz ../../../.../pgd_r3_uniform_s0_final.npz \
    --iters 500 --eta0 0.05 --inner-a 20 --rho-mode input \
    --out outputs/runs --tag r3_pgd_uniform_cont
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)
import w02lib as L
import ap_dr_general as A


def load_init_betas(path):
    """Load an ensemble from .npz with betas/effects/Y/Q+lam/W."""
    with np.load(path, allow_pickle=False) as z:
        keys = list(z.keys())
        if "betas" in keys:
            B = np.array(z["betas"], dtype=np.complex128)
        elif "effects" in keys:
            B = np.array(z["effects"], dtype=np.complex128)
        elif "Y" in keys:
            Y = np.array(z["Y"], dtype=np.complex128)  # (m,nv,r,s)
            B = np.einsum("iukl,iurl->iukr", Y, Y.conj())
        elif "Q" in keys and "lam" in keys:
            Q = np.array(z["Q"], dtype=np.complex128)
            lam = np.array(z["lam"], dtype=np.float64)
            m, N, r = Q.shape
            K = N // L.NV
            W = (Q * lam[None, None, :]).reshape(m, L.NV, K, r)
            _, B = L.W_to_betas_rho(W)
        elif "W" in keys:
            W = np.array(z["W"], dtype=np.complex128)
            _, B = L.W_to_betas_rho(W)
        elif "rho" in keys and "A" in keys:
            # W05 saved A = rho^{-1/2} beta rho^{-1/2} possibly; check shape
            raise ValueError("ambiguous keys rho,A in %s: %s" % (path, keys))
        else:
            raise ValueError("no recognised betas key in %s: %s" % (path, keys))
        rho_in = np.array(z["rho"], dtype=np.complex128) if "rho" in keys else None
    B = A._herm(B)
    return B, rho_in


def proj_A_target(B, inner, rho_target):
    return A.proj_A(B, inner=inner, rho_target=rho_target)


def single_message_proj(X, inner, rho_target):
    """Dykstra projection of one message's 49 blocks onto {PSD, sum=rho_target}."""
    X = A._herm(X)
    p = np.zeros_like(X)
    q = np.zeros_like(X)
    for _ in range(inner):
        Y = A.clip_psd(X + p)
        p = X + p - Y
        S = Y.sum(axis=0)
        Z = Y + (rho_target - S) / L.NV
        q = Y + q - Z
        X = Z
    return A._herm(X)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--init-npz", required=True)
    ap.add_argument("--r", type=int, default=0)
    ap.add_argument("--iters", type=int, default=300)
    ap.add_argument("--seed", type=int, default=0, help="used only for free/random perturbation")
    ap.add_argument("--rho-mode", default="input", choices=["input", "uniform", "free"])
    ap.add_argument("--method", default="pgd", choices=["pgd", "ap", "hybrid", "gs_pgd"])
    ap.add_argument("--eta0", type=float, default=0.05)
    ap.add_argument("--eta-grow", type=float, default=1.2)
    ap.add_argument("--eta-max", type=float, default=2.0)
    ap.add_argument("--shrink", type=float, default=0.5)
    ap.add_argument("--halvings", type=int, default=16)
    ap.add_argument("--tol-rel", type=float, default=1e-12)
    ap.add_argument("--tol-abs", type=float, default=0.0)
    ap.add_argument("--inner-a", type=int, default=20)
    ap.add_argument("--z-top", type=int, default=1)
    ap.add_argument("--kick-every", type=int, default=50)
    ap.add_argument("--kick-inner-z", type=int, default=1)
    ap.add_argument("--log-every", type=int, default=10)
    ap.add_argument("--out", default=None)
    ap.add_argument("--tag", default=None)
    ap.add_argument("--no-align-log", action="store_true")
    args = ap.parse_args()

    here_agent = os.path.normpath(os.path.join(_HERE, ".."))
    outdir = args.out or os.path.join(here_agent, "outputs", "runs")
    if not os.path.isabs(outdir):
        outdir = os.path.normpath(os.path.join(here_agent, outdir))
    os.makedirs(outdir, exist_ok=True)
    tag = args.tag or os.path.basename(args.init_npz).replace(".npz", "")
    t0 = time.time()

    if args.init_npz.startswith("random"):
        if not args.r:
            raise SystemExit("--r required for random init")
        rng = np.random.default_rng(args.seed)
        r = args.r
        X = rng.normal(size=(11, L.NV, r, r)) + 1j * rng.normal(size=(11, L.NV, r, r))
        B = np.matmul(X.conj().swapaxes(-1, -2), X)
        rho_in = None
    else:
        B, rho_in = load_init_betas(args.init_npz)
    m, nv, r, _ = B.shape
    if args.r and args.r != r:
        raise SystemExit("r mismatch: --r %d vs array %d" % (args.r, r))
    # normalise trace of mean marginal to 1
    rho_mean = A._herm(B.sum(axis=1).mean(axis=0))
    tr = float(np.real(np.trace(rho_mean)))
    B = B / tr
    rho_mean = rho_mean / tr
    if args.rho_mode == "input":
        rho_target = rho_mean
        free = False
    elif args.rho_mode == "uniform":
        rho_target = np.eye(r, dtype=np.complex128) / r
        free = False
    else:
        rho_target = None
        free = True

    init_rep = A.state_report(B, rho_target if not free else None)
    print("[pgd_polish] tag=%s r=%d m=%d iters=%d method=%s rho=%s eta0=%g inner_a=%d" %
          (tag, r, m, args.iters, args.method, args.rho_mode, args.eta0, args.inner_a),
          flush=True)
    print("  init: Fo=%.6g crossmax=%.6g sumres=%.3e mineig=%.3e" %
          (init_rep["Fo_beta"], init_rep["cross_max"], init_rep["sum_residual"],
           init_rep["min_eig_beta"]), flush=True)

    history = []
    best = {"score": float("inf"), "B": B.copy(), "iter": 0, "Fo": None, "cross_max": None}

    def record(k, Bcur, extra):
        nonlocal best
        rep = A.state_report(Bcur, None if free else rho_target)
        score = max(rep["cross_max"], rep["sum_residual"])
        if score < best["score"]:
            best = {"score": float(score), "B": Bcur.copy(), "iter": int(k),
                    "Fo": rep["Fo_beta"], "cross_max": rep["cross_max"]}
        if k % args.log_every == 0 or k == 0 or k == args.iters:
            entry = {"iter": int(k)}
            entry.update(rep)
            entry.update(extra)
            if not args.no_align_log:
                am = L.alignment_metrics(Bcur)
                entry["worst_align"] = am["worst_align"]
                entry["rms_align"] = am["rms_align"]
            entry["elapsed_sec"] = round(time.time() - t0, 2)
            history.append(entry)
            print("  k=%d Fo=%.8g crossmax=%.6g sumres=%.3e mineig=%.3e align_rms=%s eta=%s %s" %
                  (k, rep["Fo_beta"], rep["cross_max"], rep["sum_residual"],
                   rep["min_eig_beta"],
                   ("%.4g" % entry["rms_align"]) if "rms_align" in entry else "-",
                   ("%.3g" % extra.get("eta", float("nan"))) if "eta" in extra else "-",
                   extra.get("note", "")), flush=True)

    record(0, B, {"eta": args.eta0})

    eta = args.eta0
    prevB = None
    prevG = None
    V = np.zeros_like(B)
    for k in range(1, args.iters + 1):
        note = ""
        if args.method == "ap":
            Y = A.zmap(B, inner=args.kick_inner_z, tol=1e-10, z_top=args.z_top)
            Bn = proj_A_target(Y, args.inner_a, rho_target)
            if free:
                Bn, _ = A.normalize(Bn)
            else:
                Bn = A.clip_psd(Bn)
            B = Bn
            extra = {"note": "ap"}
        elif args.method == "hybrid" and args.kick_every > 0 and k % args.kick_every == 0:
            Y = A.zmap(B, inner=args.kick_inner_z, tol=1e-10, z_top=args.z_top)
            Bn = proj_A_target(Y, args.inner_a, rho_target)
            if free:
                Bn, _ = A.normalize(Bn)
            else:
                Bn = A.clip_psd(Bn)
            B = Bn
            prevB = None
            eta = args.eta0
            extra = {"note": "kick", "eta": eta}
        elif args.method == "gs_pgd":
            F0, _ = A.cross_metric(B)
            G = A.grad_cross(B)
            accepted = False
            for i in range(m):
                Gi = G[i]
                eta_i = eta
                for _try in range(args.halvings):
                    Bi_new = single_message_proj(
                        B[i] - eta_i * Gi, args.inner_a, rho_target)
                    if free:
                        # keep trace scale: normalise this message and rho target not fixed
                        tr_i = float(np.real(np.trace(Bi_new.sum(axis=0))))
                        if tr_i > 0:
                            Bi_new = Bi_new / tr_i
                    Bt = B.copy()
                    Bt[i] = Bi_new
                    if free:
                        Bt, _ = A.normalize(Bt)
                    # evaluate only changes involving message i approximately via full Fo
                    Ft, _ = A.cross_metric(Bt)
                    if Ft < F0 - max(args.tol_abs, args.tol_rel * F0):
                        B = Bt
                        F0 = Ft
                        accepted = True
                        eta_i = min(eta_i * args.eta_grow, args.eta_max)
                        break
                    eta_i *= args.shrink
                eta = eta_i
            extra = {"note": "gs accepted" if accepted else "gs noaccept", "eta": eta}
        else:  # pgd or hybrid normal step
            F0, _ = A.cross_metric(B)
            G = A.grad_cross(B)
            if prevB is not None and prevG is not None and args.method == "hybrid":
                pass
            accepted = False
            eta_try = eta
            for _try in range(args.halvings):
                Bt = proj_A_target(B - eta_try * G, args.inner_a, rho_target)
                if free:
                    Bt, _ = A.normalize(Bt)
                else:
                    Bt = A.clip_psd(Bt)
                Ft, _ = A.cross_metric(Bt)
                if Ft < F0 - max(args.tol_abs, args.tol_rel * F0):
                    accepted = True
                    break
                eta_try *= args.shrink
            if accepted:
                B = Bt
                eta = min(eta_try * args.eta_grow, args.eta_max)
                note = "acc"
            else:
                note = "reject"
                eta = eta_try
            extra = {"eta": eta, "note": note}
            prevB = B
            prevG = G
        record(k, B, extra)

    rep = A.state_report(B, None if free else rho_target)
    am = L.alignment_metrics(B)
    best_B = best["B"]
    rep_best = A.state_report(best_B, None if free else rho_target)
    am_best = L.alignment_metrics(best_B)
    rho_final = A._herm(B[0].sum(axis=0))
    rho_best = A._herm(best_B[0].sum(axis=0))

    # save final + best arrays (plain .npz; receipt JSON, not a candidate manifest)
    final_path = os.path.join(outdir, tag + "_final.npz")
    np.savez_compressed(final_path, betas=B, rho=rho_final)
    best_path = os.path.join(outdir, tag + "_best.npz")
    np.savez_compressed(best_path, betas=best_B, rho=rho_best)

    # common verifier on final and best
    cv_final = L.verify_common(rho_final, B)
    if best["iter"] != args.iters:
        cv_best = L.verify_common(rho_best, best_B)
    else:
        cv_best = cv_final
    witness = bool(cv_final["feasible_numeric_1e-12"] or cv_best["feasible_numeric_1e-12"])

    rec = {
        "tag": tag, "r": int(r), "m": int(m), "iters": args.iters,
        "method": args.method, "rho_mode": args.rho_mode, "seed": args.seed,
        "eta0": args.eta0, "eta_grow": args.eta_grow, "eta_max": args.eta_max,
        "shrink": args.shrink, "inner_a": args.inner_a,
        "z_top": args.z_top if args.method in ("ap", "hybrid") else None,
        "init_npz": os.path.abspath(args.init_npz),
        "initial_report": init_rep,
        "final_report": rep, "final_alignment": am,
        "best_iter": best["iter"], "best_report": rep_best,
        "best_alignment": am_best,
        "final_eta": eta,
        "common_verify_final": cv_final,
        "common_verify_best": cv_best,
        "witness_found": witness,
        "history": history,
        "elapsed_sec": round(time.time() - t0, 2),
        "final_npz": os.path.basename(final_path),
        "best_npz": os.path.basename(best_path),
    }

    # Only create a candidate manifest if ALL residuals < 1e-12.
    cand = rep if cv_final["feasible_numeric_1e-12"] else (
        rep_best if cv_best["feasible_numeric_1e-12"] else None)
    if cand is not None:
        useB = B if cv_final["feasible_numeric_1e-12"] else best_B
        use_rho = rho_final if cv_final["feasible_numeric_1e-12"] else rho_best
        cdir = os.path.join(outdir, "CANDIDATE_" + tag)
        man = L.save_best(cdir, "candidate", use_rho, useB,
                          meta={kk: vv for kk, vv in rec.items() if kk != "history"})
        rec["candidate_dir"] = cdir
        rec["candidate_manifest"] = man
        print("[pgd_polish] CANDIDATE SAVED", cdir, flush=True)
    else:
        rec["candidate_manifest"] = None
        rec["note"] = "no manifest: residuals not < 1e-12 (numerical near-candidate only)"

    with open(os.path.join(outdir, tag + ".json"), "w") as fh:
        json.dump(rec, fh, indent=2)
    print("[pgd_polish] done tag=%s final crossmax=%.6g sumres=%.3e mineig=%.3e | best@%d crossmax=%.6g Fo=%.8g align_rms=%.4g elapsed=%.1fs" %
          (tag, rep["cross_max"], rep["sum_residual"], rep["min_eig_beta"],
           best["iter"], rep_best["cross_max"], rep_best["Fo_beta"],
           am_best["rms_align"], rec["elapsed_sec"]), flush=True)


if __name__ == "__main__":
    main()
