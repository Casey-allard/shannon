#!/usr/bin/env python3
"""W11 direct PSD-effect optimisation with smooth penalties (mission brief).

Mode A: A_i^u = X_i^u X_i^{u*}; rho = Y Y^*/Tr(Y Y^*);
   P = w_sum sum_i ||sum_u A_i^u - I||_F^2
       + w_orth sum_{i<j,u~v} ||A_i^u rho A_j^v||_F^2.
Mode B: beta_i^u = X_i^u X_i^{u*}; rho = Y Y^*/Tr(Y Y^*);
   P = w_sum sum_i ||sum_u beta_i^u - rho||_F^2
       + w_orth sum_{i<j,u~v} ||beta_i^u beta_j^v||_F^2.
PSD is enforced by construction.  Adam with a ramped w_sum schedule and LR
decay.  Also audits the trivial uniform local minimum (all beta_i^u ~ rho/49).

Initialisations: random (uniform / non-uniform rho), and m=10-warm from the
exact block-frame classical code (converted to A or beta factors).
"""
from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import w11lib as L


def warm_penalty_init(r, seed, theta_kind="uniform"):
    """Return (Xw for mode A, Xb for mode B, Y, lam) from block-frame m=10+11."""
    Q, th = L.blockframe_warm_init(r, K=r, seed=seed, theta_kind=theta_kind)
    lam = L.softmax(th)
    Xw = np.swapaxes(Q.conj(), 2, 3)  # (m,NV,r,r) = (Q_i^u)^*
    sl = np.sqrt(lam).astype(np.complex128)
    Xb = sl[None, None, :, None] * Xw
    Y = np.diag(sl)
    return Xw, Xb, Y, lam


def eff_A_from_beta(beta, rho):
    """A = rho^{-1/2} beta rho^{-1/2} with a spectral floor."""
    vals, vecs = np.linalg.eigh(0.5 * (rho + rho.conj().T))
    vals = np.clip(vals, 1e-14, None)
    rinv = (vecs / np.sqrt(vals)) @ vecs.conj().T
    return np.einsum("ab,mubc,cd->muad", rinv, beta, rinv, optimize=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--r", type=int, required=True)
    ap.add_argument("--steps", type=int, default=800)
    ap.add_argument("--lr", type=float, default=0.01)
    ap.add_argument("--lr-final", type=float, default=0.001)
    ap.add_argument("--seedbase", type=int, default=20261221)
    args = ap.parse_args()
    r = args.r
    L.ensure_dirs()
    out_path = L.OUT_DIR / f"penalty_sweep_r{r}.json"
    records = []
    best_by_cfg = {}
    log = open(L.LOG_DIR / f"penalty_r{r}.log", "a")

    def emit(rec=None):
        if rec is not None:
            records.append(rec)
        L.write_json(out_path, {
            "description": "W11 direct smooth-penalty PSD effects (A / beta forms)",
            "r": r, "steps": args.steps, "lr": args.lr, "lr_final": args.lr_final,
            "w_sum_schedule": [[0.1, 1.0], [0.3, 10.0], [0.6, 100.0], [1.0, 1000.0]],
            "runs": records,
            "best_by_cfg": {str(k): v for k, v in best_by_cfg.items()},
            "updated": time.time(),
        })

    configs = [
        ("random_uniform", "uniform"),
        ("random_nonuniform", "diag_random"),
        ("warm_uniform", "uniform"),
        ("warm_nonuniform", "nonuniform"),
    ]
    for mode in ("A", "B"):
        for cname, rho_kind in configs:
            seed = args.seedbase + 3000 * r + (100 if mode == "B" else 0) + len(records)
            t0 = time.time()
            if cname.startswith("random"):
                X0, Y0 = L.penalty_init(11, r, seed=seed, rho_kind=rho_kind)
                renormalize = True
            else:
                theta_kind = "uniform" if cname.endswith("uniform") else "random"
                Xw, Xb, Y0, lam = warm_penalty_init(r, seed, theta_kind=theta_kind)
                X0 = Xw if mode == "A" else Xb
                renormalize = False
            res = L.penalty_adam(
                X0, Y0, mode=mode, steps=args.steps, lr=args.lr,
                lr_final=args.lr_final,
                w_sum_schedule=[(0.1, 1.0), (0.3, 10.0), (0.6, 100.0), (1.0, 1000.0)],
                w_orth=1.0, track_every=max(args.steps // 4, 1),
                renorm_Y=renormalize,
            )
            rho = res["rho"]
            rho = 0.5 * (rho + rho.conj().T)
            AorB = res["A_or_beta"]
            if mode == "A":
                Aeff = AorB
                betas = L.A_to_betas(Aeff, rho)
                Xfin = res["X"]
            else:
                betas = AorB
                Aeff = eff_A_from_beta(betas, rho)
                Xfin = res["X"]
            bm = L.beta_metrics(betas, rho, compute_cross=True)
            # trivial-uniform reference: rho/49 per site
            unif_dev = float(np.mean([np.linalg.norm(betas[i, u] - rho / 49.0) for i in range(11) for u in range(L.NV)]))
            rec = {
                "r": r, "mode": mode, "cfg": cname, "seed": int(seed),
                "steps": args.steps, "elapsed_sec": float(time.time() - t0),
                "initial_P": float(res["initial_P"]), "best_P": float(res["best_P"]),
                "P_end": float(res["P_end"]),
                "w_sum_final": float(res["w_sum_final"]),
                "P_sum_raw": float(res["diag_finalw"]["P_sum_raw"]),
                "P_orth_raw": float(res["diag_finalw"]["O_raw"]),
                "beta": bm,
                "rho_eig": [float(x) for x in np.linalg.eigvalsh(rho)],
                "mean_dist_to_uniform_rho_over_49": unif_dev,
                "history": res["history"],
            }
            key = f"{mode}_{cname}"
            is_best = key not in best_by_cfg or rec["beta"]["cross_prod_fro_max"] < best_by_cfg[key]["cross"]
            if is_best:
                prefix = f"penalty_{mode}_r{r}_{cname}_seed{seed}"
                meta = {
                    "method": f"penalty-{mode} Adam, {cname}",
                    "r": r, "mode": mode, "cfg": cname, "seed": int(seed),
                    "steps": args.steps, "lr": args.lr, "lr_final": args.lr_final,
                    "w_sum_schedule": [[0.1, 1.0], [0.3, 10.0], [0.6, 100.0], [1.0, 1000.0]],
                    "beta_metrics": bm, "rho_eig": rec["rho_eig"],
                }
                if mode == "B" and np.max(np.abs(Aeff.sum(axis=1) - np.eye(r))) > 1e-3:
                    # rho too singular for stable A conversion: save beta via c7sq
                    prefix2 = prefix + "_beta"
                    npz = L.ARRAY_DIR / (prefix2 + ".npz")
                    np.savez(npz, rho=rho, betas=betas)
                    vc = L.c7sq.verify_ensemble(rho, betas)
                    man = {"prefix": prefix2, "npz": str(npz),
                           "arrays": {"rho": L.c7sq.hash_array(rho), "betas": L.c7sq.hash_array(betas)},
                           "meta": meta, "common_verify_betas": vc}
                    L.write_json(L.ARRAY_DIR / (prefix2 + ".manifest.json"), man)
                    rec["prefix"] = prefix2
                else:
                    man = L.save_arrays(prefix, rho, Aeff, meta, use_betas=True)
                    rec["prefix"] = prefix
                rec["manifest"] = str(L.ARRAY_DIR / (rec["prefix"] + ".manifest.json"))
                best_by_cfg[key] = {"cross": float(bm["cross_prod_fro_max"]),
                                    "prefix": rec["prefix"], "Fo_trace": float(bm["Fo_trace"]),
                                    "sum_res": float(bm["sum_residual_max_abs"])}
                log.write(f"    saved {rec['prefix']} common_metric="
                          f"{man['common_verify_betas']['residual_metric']:.3e}\n")
            emit(rec)
            msg = (f"penalty-{mode} r={r} {cname:<17} seed={seed} bestP={res['best_P']:.3e} "
                   f"sum={bm['sum_residual_max_abs']:.3e} cross={bm['cross_prod_fro_max']:.3e} "
                   f"Fo={bm['Fo_trace']:.4g} unifdev={unif_dev:.3e} eig={np.round(rec['rho_eig'],3)} "
                   f"t={rec['elapsed_sec']:.1f}s")
            print(msg, flush=True)
            log.write(msg + "\n")
            log.flush()
    log.write(f"done penalty r={r}\n")
    log.close()


if __name__ == "__main__":
    main()
