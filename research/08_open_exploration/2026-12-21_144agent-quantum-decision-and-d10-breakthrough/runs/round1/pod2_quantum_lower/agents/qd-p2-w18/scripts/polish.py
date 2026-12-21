#!/usr/bin/env python3
"""Full-mask continuation polish of a saved block-frame candidate."""
import argparse
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import homotopy_lib as H

POL_DIR = H.OUT_DIR / "polish"


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--src", required=True, help="array prefix in outputs/arrays")
    p.add_argument("--tag", required=True)
    p.add_argument("--objective", choices=["fo", "sq"], default="sq")
    p.add_argument("--steps", type=int, default=200)
    p.add_argument("--lr", type=float, default=0.02)
    p.add_argument("--lr_final", type=float, default=0.003)
    p.add_argument("--log_every", type=int, default=20)
    p.add_argument("--save", action="store_true")
    args = p.parse_args()
    H.ensure_dirs()
    POL_DIR.mkdir(parents=True, exist_ok=True)
    z = np.load(H.ARRAY_DIR / (args.src + ".npz"))
    Q, theta = z["Q"], z["theta"]
    obj_fun = H.objective_grad_sq if args.objective == "sq" else H.objective_grad
    t0 = time.time()
    a0 = H.audit(Q, theta)
    F0 = obj_fun(Q, theta, H.M, need_grad=False)[0]
    print(f"=== polish {args.src} -> {args.tag} obj={args.objective} steps={args.steps} "
          f"lr={args.lr}->{args.lr_final} ===", flush=True)
    print(f"  start residual={a0['residual_metric']:.6e} cross={a0['cross_product_fro_max']:.6e} "
          f"Fo={a0['Fo_trace']:.4f} obj={F0:.6e}", flush=True)
    res = H.adam_stage(Q, theta, H.M, steps=args.steps, lr=args.lr,
                       lr_final=args.lr_final, kind=args.objective,
                       log_every=args.log_every, verbose=True, eval_audit_every=50)
    # choose the better of final / best-by-objective, audit both
    cand = {"best_F": (res["Q_best"], res["theta_best"], res["F_best"]),
            "end": (res["Q"], res["theta"], res["F_end"])}
    aud = {}
    for nm, (Qc, thc, Fc) in cand.items():
        au = H.audit(Qc, thc)
        aud[nm] = {"F": float(Fc), "residual_metric": float(au["residual_metric"]),
                   "cross": float(au["cross_product_fro_max"]),
                   "sum": float(au["sum_residual"]),
                   "Fo_trace": float(au["Fo_trace"]),
                   "G_sq_full": float(H.objective_grad_sq(Qc, thc, H.M, need_grad=False)[0]),
                   "lam": [float(x) for x in au["lam"]],
                   "min_eig_beta": float(au["min_eig_beta"])}
        print(f"  {nm}: F={Fc:.6e} residual={au['residual_metric']:.6e} "
              f"cross={au['cross_product_fro_max']:.6e} Fo={au['Fo_trace']:.4f} "
              f"G_sq={aud[nm]['G_sq_full']:.6e}", flush=True)
    # pick candidate with smallest residual_metric
    best_name = min(aud, key=lambda k: aud[k]["residual_metric"])
    Qb, thb, Fb = cand[best_name]
    out = {"tag": args.tag, "src": args.src, "objective": args.objective,
           "steps": args.steps, "lr": args.lr, "lr_final": args.lr_final,
           "start": {k: a0[k] for k in ("residual_metric", "cross_product_fro_max",
                                        "sum_residual", "Fo_trace", "min_eig_beta")},
           "start_obj": float(F0), "candidates": aud, "chosen": best_name,
           "history": res["history"], "total_sec": float(time.time() - t0)}
    H.write_json(POL_DIR / f"{args.tag}.json", out)
    if args.save:
        H.save_solution(args.tag + "_best", Qb, thb,
                        meta={"tag": args.tag, "src": args.src, "method": "polish_" + args.objective,
                              "audit": {k: aud[best_name][k] for k in
                                        ("residual_metric", "cross", "sum", "Fo_trace",
                                         "G_sq_full", "lam")}})
    print(f"=== polish {args.tag} done: chosen {best_name} residual "
          f"{aud[best_name]['residual_metric']:.6e} in {out['total_sec']:.1f}s ===", flush=True)


if __name__ == "__main__":
    main()
