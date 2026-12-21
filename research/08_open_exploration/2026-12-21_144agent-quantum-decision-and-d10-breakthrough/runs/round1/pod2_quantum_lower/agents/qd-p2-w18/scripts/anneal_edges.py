#!/usr/bin/env python3
"""Edge-weight annealing homotopy on C7^2, m=11, local dimension d.

Continuation from the empty confusability graph (diagonal-only mask, where
the diagonal-feasible partition ensembles are exact, residual 0) to the full
C7 strong-square mask:

    Mw(w) = I + w * (M - I),   w: 0 -> 1

At each stage we minimize
    F_w(Q,theta) = 2 sum_{i<j} sum_{u,v} Mw(w)[u,v] Tr(beta_i^u beta_j^v) >= 0
over Q on a product of Stiefel manifolds (exact-sum PSD block-frame, K=d
complete) and rho=diag(softmax(theta)).  The full verify_ensemble residual is
audited independently at every stage end.
"""
from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import homotopy_lib as H


def make_schedule(kind, n, power=2.0):
    xs = np.arange(1, n + 1) / n
    if kind == "linear":
        ws = xs
    elif kind == "quad":
        ws = xs ** 2
    elif kind == "cubic":
        ws = xs ** 3
    elif kind == "cosine":
        ws = 0.5 * (1 - np.cos(np.pi * xs))
    elif kind == "sqrt":
        ws = np.sqrt(xs)
    else:
        raise ValueError(kind)
    ws[-1] = 1.0
    return [float(x) for x in ws]


def run(args):
    H.ensure_dirs()
    t0 = time.time()
    tag = args.tag or f"anneal_d{args.d}_K{args.K}_{args.mode}_s{args.seed}"
    print(f"=== {tag}: d={args.d} K={args.K} mode={args.mode} seed={args.seed} "
          f"lam={args.lam_kind} schedule={args.schedule} stages={args.stages} "
          f"steps={args.steps} lr={args.lr} ===", flush=True)
    if args.mode == "rotated":
        Q, theta = H.init_rotated(m=11, d=args.d, K=args.K, seed=args.seed,
                                   lam_kind=args.lam_kind)
    else:
        Q, theta = H.init_diagonal(m=11, d=args.d, K=args.K, seed=args.seed,
                                   mode=args.mode, lam_kind=args.lam_kind)
    ws = make_schedule(args.schedule, args.stages)
    obj_fun = H.objective_grad_sq if args.objective == "sq" else H.objective_grad
    init_audit = H.audit(Q, theta)
    stages_out = []
    best = None
    print(f"  init: F_diag={obj_fun(Q, theta, H.IDENT, need_grad=False)[0]:.3e} "
          f"cross={init_audit['cross_product_fro_max']:.4e} "
          f"sum={init_audit['sum_residual']:.2e}", flush=True)
    for si, w in enumerate(ws, 1):
        Mw = H.mask_from_w(w)
        st = args.steps if w < 1.0 else args.final_steps
        lr = args.lr if w < 1.0 else args.final_lr
        F_start = obj_fun(Q, theta, Mw, need_grad=False)[0]
        res = H.adam_stage(Q, theta, Mw, steps=st, lr=lr,
                           lr_final=(args.lr_final if w < 1.0 else args.final_lr_final),
                           beta1=args.beta1, beta2=args.beta2, eps=args.eps,
                           freeze_theta=args.freeze_theta,
                           log_every=args.log_every, verbose=args.verbose,
                           eval_audit_every=0, kind=args.objective)
        Q, theta = res["Q_best"], res["theta_best"]
        au = H.audit(Q, theta)
        rec = {
            "stage": si, "w": float(w), "steps": int(st), "lr": float(lr),
            "Fw_start": float(F_start), "Fw_end": float(res["F_end"]),
            "Fw_best": float(res["F_best"]),
            "sum_residual": float(au["sum_residual"]),
            "cross_product_fro_max": float(au["cross_product_fro_max"]),
            "Fo_trace": float(au["Fo_trace"]),
            "G_sq_full": float(H.objective_grad_sq(Q, theta, H.M, need_grad=False)[0]),
            "residual_metric": float(au["residual_metric"]),
            "min_eig_beta": float(au["min_eig_beta"]),
            "min_eig_rho": float(au["min_eig_rho"]),
            "lam": [float(x) for x in au["lam"]],
            "elapsed_stage_sec": float(res["elapsed_sec"]),
            "history": res["history"],
        }
        stages_out.append(rec)
        print(f"  stage {si:2d}/{len(ws)} w={w:.5f} Fw {F_start:.4e}->{res['F_best']:.4e} "
              f"cross={au['cross_product_fro_max']:.4e} Fo_trace={au['Fo_trace']:.4e} "
              f"sum={au['sum_residual']:.1e} min_eig_beta={au['min_eig_beta']:.1e} "
              f"[{res['elapsed_sec']:.1f}s]", flush=True)
        if best is None or rec["residual_metric"] < best["rec"]["residual_metric"]:
            best = {"stage": si, "w": float(w), "Q": Q.copy(), "theta": theta.copy(),
                    "rec": rec}
        if rec["residual_metric"] <= 1e-12:
            print("  *** residual < 1e-12 at stage", si, "w=", w, flush=True)
            break
    # final audit/save of best residual point and final point
    bQ, bth = best["Q"], best["theta"]
    baudit = H.audit(bQ, bth)
    # unweighted Fo at final iterate
    final_audit = H.audit(Q, theta)
    out = {
        "tag": tag, "d": args.d, "K": args.K, "mode": args.mode, "seed": args.seed,
        "objective": args.objective,
        "lam_kind": args.lam_kind, "schedule": args.schedule,
        "stages_planned": args.stages, "steps": args.steps,
        "lr": args.lr, "final_steps": args.final_steps, "final_lr": args.final_lr,
        "init_audit": {k: init_audit[k] for k in
                       ("sum_residual", "cross_product_fro_max", "Fo_trace",
                        "residual_metric", "min_eig_beta", "min_eig_rho")},
        "best_stage": best["stage"], "best_w": best["w"],
        "best_audit": {k: baudit[k] for k in
                       ("sum_residual", "cross_product_fro_max", "Fo_trace",
                        "residual_metric", "min_eig_beta", "min_eig_rho",
                        "feasible_numeric_1e-12", "lam")},
        "final_audit": {k: final_audit[k] for k in
                        ("sum_residual", "cross_product_fro_max", "Fo_trace",
                         "residual_metric", "min_eig_beta", "min_eig_rho",
                         "feasible_numeric_1e-12", "lam")},
        "stages": stages_out,
        "total_sec": float(time.time() - t0),
    }
    H.write_json(H.TRAJ_DIR / f"{tag}.json", out)
    if args.save:
        H.save_solution(tag + "_best", bQ, bth,
                        meta={"tag": tag, "stage": best["stage"], "w": best["w"],
                              "audit": out["best_audit"], "method": "edge_annealing"})
        H.save_solution(tag + "_final", Q, theta,
                        meta={"tag": tag, "audit": out["final_audit"],
                              "method": "edge_annealing"})
    print(f"=== {tag} done in {out['total_sec']:.1f}s best residual "
          f"{out['best_audit']['residual_metric']:.6e} at stage {best['stage']} "
          f"(w={best['w']:.5f}) ===", flush=True)
    return out


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--d", type=int, default=3)
    p.add_argument("--K", type=int, default=None)
    p.add_argument("--mode", default="same")
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--lam_kind", default="uniform")
    p.add_argument("--schedule", default="quad")
    p.add_argument("--stages", type=int, default=10)
    p.add_argument("--steps", type=int, default=60)
    p.add_argument("--lr", type=float, default=0.02)
    p.add_argument("--lr_final", type=float, default=None)
    p.add_argument("--final_steps", type=int, default=120)
    p.add_argument("--final_lr", type=float, default=None)
    p.add_argument("--final_lr_final", type=float, default=None)
    p.add_argument("--beta1", type=float, default=0.9)
    p.add_argument("--beta2", type=float, default=0.999)
    p.add_argument("--eps", type=float, default=1e-12)
    p.add_argument("--log_every", type=int, default=0)
    p.add_argument("--verbose", action="store_true")
    p.add_argument("--freeze_theta", action="store_true")
    p.add_argument("--save", action="store_true")
    p.add_argument("--tag", default=None)
    p.add_argument("--objective", choices=["fo", "sq"], default="fo")
    args = p.parse_args()
    if args.K is None:
        args.K = args.d
    if args.lr_final is None:
        args.lr_final = args.lr * 0.2
    if args.final_lr is None:
        args.final_lr = args.lr
    run(args)


if __name__ == "__main__":
    main()
