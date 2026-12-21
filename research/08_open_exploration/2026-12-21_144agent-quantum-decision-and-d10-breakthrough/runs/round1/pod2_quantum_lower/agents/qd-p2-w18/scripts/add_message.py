#!/usr/bin/env python3
"""Continuation (a): exact m=10 classical code + random 11th message, then
full-mask optimization of all 11 messages in the exact-sum block frame."""
import argparse, sys, time
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import homotopy_lib as H

INDEP = np.array([0, 2, 12, 15, 17, 26, 29, 31, 41, 46], dtype=int)
POL = H.OUT_DIR / "polish"


def classical_m10_Q(d, K=None):
    if K is None:
        K = d
    Q = np.zeros((10, H.NV, K, d), dtype=np.complex128)
    for i in range(10):
        for j in range(d):
            u = int(INDEP[(i + j) % 10])
            Q[i, u, 0, j] = 1.0
    return Q


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--d", type=int, default=7)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--steps", type=int, default=200)
    ap.add_argument("--lr", type=float, default=0.02)
    ap.add_argument("--lr_final", type=float, default=0.003)
    ap.add_argument("--objective", choices=["fo", "sq"], default="sq")
    ap.add_argument("--save", action="store_true")
    args = ap.parse_args()
    H.ensure_dirs(); POL.mkdir(parents=True, exist_ok=True)
    d = args.d; K = d; m = 11
    Q10 = classical_m10_Q(d, K)
    # verify m=10 code exact
    au10 = H.audit(Q10, np.zeros(d))
    rng = np.random.default_rng(args.seed)
    Z = rng.normal(size=(1, H.NV * K, d)) + 1j * rng.normal(size=(1, H.NV * K, d))
    U, s, Vh = np.linalg.svd(Z, full_matrices=False)
    Q11 = (U @ Vh).reshape(1, H.NV, K, d)
    Q = np.concatenate([Q10, Q11], axis=0)
    theta = np.zeros(d)
    a0 = H.audit(Q, theta)
    F0 = (H.objective_grad_sq if args.objective == "sq" else H.objective_grad)(Q, theta, H.M, need_grad=False)[0]
    print(f"=== addmsg d={d} seed={args.seed} obj={args.objective}: m10 code sum={au10['sum_residual']:.1e} cross={au10['cross_product_fro_max']:.1e}; init m11 cross={a0['cross_product_fro_max']:.4e} Fo={a0['Fo_trace']:.4f} F={F0:.4e} ===", flush=True)
    t0 = time.time()
    res = H.adam_stage(Q, theta, H.M, steps=args.steps, lr=args.lr, lr_final=args.lr_final,
                       kind=args.objective, log_every=max(1, args.steps // 10), verbose=True,
                       eval_audit_every=25)
    cands = {"best_F": (res["Q_best"], res["theta_best"], res["F_best"]),
             "end": (res["Q"], res["theta"], res["F_end"])}
    aud = {}
    for nm, (Qc, thc, Fc) in cands.items():
        au = H.audit(Qc, thc)
        aud[nm] = {"F": float(Fc), "residual_metric": float(au["residual_metric"]),
                   "cross": float(au["cross_product_fro_max"]),
                   "sum": float(au["sum_residual"]), "Fo_trace": float(au["Fo_trace"]),
                   "min_eig_beta": float(au["min_eig_beta"]),
                   "G_sq_full": float(H.objective_grad_sq(Qc, thc, H.M, need_grad=False)[0])}
        print(f"  {nm}: residual={au['residual_metric']:.6e} cross={au['cross_product_fro_max']:.6e} Fo={au['Fo_trace']:.4f} G_sq={aud[nm]['G_sq_full']:.4e}", flush=True)
    best_nm = min(aud, key=lambda k: aud[k]["residual_metric"])
    Qb, thb, Fb = cands[best_nm]
    out = {"tag": f"addmsg_{args.objective}_d{d}_s{args.seed}", "d": d, "K": K,
           "seed": args.seed, "objective": args.objective, "steps": args.steps,
           "lr": args.lr, "lr_final": args.lr_final,
           "m10_audit": {k: au10[k] for k in ("residual_metric", "cross_product_fro_max",
                                              "sum_residual", "Fo_trace")},
           "init_audit": {k: a0[k] for k in ("residual_metric", "cross_product_fro_max",
                                            "sum_residual", "Fo_trace", "min_eig_beta")},
           "start_obj": float(F0), "candidates": aud, "chosen": best_nm,
           "history": res["history"], "total_sec": float(time.time() - t0)}
    H.write_json(POL / f"addmsg_{args.objective}_d{d}_s{args.seed}.json", out)
    if args.save:
        H.save_solution(f"addmsg_{args.objective}_d{d}_s{args.seed}_{best_nm}",
                        Qb, thb, meta={"tag": out["tag"], "method": "add_message_continuation",
                                       "chosen": best_nm, "audit": aud[best_nm]})
    print(f"=== addmsg done in {out['total_sec']:.1f}s best residual {aud[best_nm]['residual_metric']:.6e} ===", flush=True)


if __name__ == "__main__":
    main()
