#!/usr/bin/env python3
"""qd-p2-w03 step 5: L-BFGS-B high-precision polish in the exact-sum PSD POVM
parameterisation (analytic gradients, verified by finite differences).

Usage:
  python3 -B -W error scripts/s05_lbfgs_polish.py --seed gc_d4 --maxiter 300
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

sys.path.insert(0, str(Path(__file__).resolve().parent))
import w03lib as L


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seed", required=True, choices=["gc_d4", "gc_d5", "gc_d6",
                                                     "polished_d4", "polished_d5", "polished_d6"])
    ap.add_argument("--maxiter", type=int, default=200)
    ap.add_argument("--maxcor", type=int, default=15)
    ap.add_argument("--maxfun", type=int, default=100000)
    ap.add_argument("--gtol", type=float, default=1e-16)
    ap.add_argument("--log-every", type=int, default=1)
    ap.add_argument("--tag", default=None)
    ap.add_argument("--save-every", type=int, default=10)
    ap.add_argument("--init-ckpt", default=None,
                    help="optional ckpt npz to resume p from (overrides seed p0)")
    args = ap.parse_args()

    tag = args.tag or args.seed
    z = np.load(L.ARRAYS / f"seed_{args.seed}.npz")
    p0 = np.asarray(z["p"], dtype=np.float64)
    U = np.asarray(z["U"], dtype=np.complex128)
    if args.init_ckpt is not None:
        zc = np.load(args.init_ckpt)
        p0 = np.asarray(zc["p"], dtype=np.float64)
        U = np.asarray(zc["U"], dtype=np.complex128)
    r = U.shape[0]
    P = L.ExactSumPOVM(11, r)
    assert p0.size == P.n, (p0.size, P.n)

    state = {"evals": 0, "t0": time.time(), "best_F": np.inf, "best_p": None,
             "best_iter": -1, "last": None, "history": [], "niter": 0}
    logf = open(L.LOGS / f"s05_lbfgs_{tag}.log", "w")

    def log(msg):
        print(msg, flush=True)
        logf.write(msg + "\n")
        logf.flush()

    def fun(p):
        F, g, fw = P.objective_grad(p, True)
        state["evals"] += 1
        state["last"] = (F, g, fw)
        return float(F), g

    def metrics_from_fw(fw):
        beta = fw["beta"]
        fm = L.fast_metrics(beta)
        return {
            "F": fm["F"],
            "cross_product_fro_max": fm["cross_product_fro_max"],
            "sum_residual": fm["sum_residual"],
            "residual_metric": fm["residual_metric"],
            "worst_key": fm["worst_key"],
            "lam_min": float(fw["lam"].min()),
            "lam_max": float(fw["lam"].max()),
        }

    def callback(xk):
        state["niter"] += 1
        k = state["niter"]
        # evaluate forward at accepted xk (cost ~ forward only)
        fw_x = P.forward(xk)
        F_x = L.obj_value(fw_x["beta"])
        met = metrics_from_fw(fw_x)
        gnorm = None
        if k % args.log_every == 0:
            _, g_x, _ = P.objective_grad(xk, True)
            gnorm = float(np.linalg.norm(g_x))
        improved = F_x < state["best_F"]
        if improved:
            state["best_F"] = F_x
            state["best_p"] = xk.copy()
            state["best_iter"] = k
        rec = {"iter": k, "evals": state["evals"], "F": F_x, "grad_norm": gnorm,
               "elapsed_s": round(time.time() - state["t0"], 2), **met}
        state["history"].append(rec)
        if k % args.log_every == 0 or improved:
            log(f"[{tag}] it={k} evals={state['evals']} F={F_x:.8e} "
                f"cross={met['cross_product_fro_max']:.6e} sum={met['sum_residual']:.1e} "
                f"lammin={met['lam_min']:.2e} |g|={gnorm if gnorm is not None else 'NA'} "
                f"t={rec['elapsed_s']}s")
        if k % args.save_every == 0:
            # save best-so-far checkpoint (parameters + metadata, no big arrays)
            ck = L.ARRAYS / f"ckpt_{tag}.npz"
            np.savez(ck, p=state["best_p"].astype(np.float64), U=U.astype(np.complex128),
                     best_F=np.float64(state["best_F"]), best_iter=np.int64(state["best_iter"]),
                     cross=np.float64(met["cross_product_fro_max"]),
                     residual_metric=np.float64(met["residual_metric"]))

    log(f"[{tag}] start: n={P.n} r={r} maxiter={args.maxiter} maxcor={args.maxcor} "
        f"evals_start={state['evals']}")
    F0 = L.obj_value(P.forward(p0)["beta"])
    state["best_F"] = F0
    state["best_p"] = p0.copy()
    state["best_iter"] = 0
    fw0 = P.forward(p0)
    met0 = metrics_from_fw(fw0)
    log(f"[{tag}] initial F={F0:.8e} cross={met0['cross_product_fro_max']:.6e} "
        f"sum={met0['sum_residual']:.2e} lam_min={met0['lam_min']:.2e}")

    t_opt = time.time()
    res = minimize(fun, p0, jac=True, method="L-BFGS-B", callback=callback,
                   options={"maxiter": args.maxiter, "maxfun": args.maxfun,
                            "maxcor": args.maxcor, "ftol": 0.0, "gtol": args.gtol,
                            "maxls": 50})
    t_opt = time.time() - t_opt
    log(f"[{tag}] minimize done: nit={res.nit} nfev={res.nfev} status={res.status} "
        f"message={res.message} fun={res.fun:.8e} opt_time={t_opt:.1f}s "
        f"best_F={state['best_F']:.8e} best_iter={state['best_iter']}")

    # choose the best among res.x and saved best_p
    p_fin = state["best_p"]
    fw = P.forward(p_fin)
    beta_rot = fw["beta"]
    rho_rot = np.diag(fw["lam"]).astype(np.complex128)
    beta_orig = np.einsum("ab,iubc,cd->iuad", U, beta_rot, U.conj().T, optimize=True)
    rho_orig = U @ rho_rot @ U.conj().T
    beta_orig = L.herm(beta_orig)
    rho_orig = L.herm(rho_orig)
    fm = L.fast_metrics(beta_orig)
    t0 = time.time()
    ver = L.c7sq.verify_ensemble(rho_orig, beta_orig)
    ver_s = time.time() - t0
    log(f"[{tag}] BEST F={state['best_F']:.10e} cross_from_p={fm['cross_product_fro_max']:.10e} "
        f"verify: cross={ver['cross_product_fro_max']:.10e} sum={ver['sum_residual']:.3e} "
        f"mineig_beta={ver['min_eig_beta']:.3e} mineig_rho={ver['min_eig_rho']:.3e} "
        f"feasible_1e-12={ver['feasible_numeric_1e-12']} verify_s={ver_s:.2f}")
    out = {
        "agent": "qd-p2-w03", "step": "lbfgs_polish", "seed": args.seed, "tag": tag,
        "r": r, "n_params": P.n, "maxiter": args.maxiter, "maxcor": args.maxcor,
        "options": {"ftol": 0.0, "gtol": args.gtol, "maxls": 50},
        "initial": {"F": F0, **met0},
        "final": {"F": state["best_F"], "best_iter": state["best_iter"], **fm,
                  "verify_ensemble": ver},
        "scipy_result": {"nit": int(res.nit), "nfev": int(res.nfev),
                         "status": int(res.status), "message": str(res.message),
                         "fun": float(res.fun), "opt_seconds": round(t_opt, 2)},
        "evals": state["evals"],
        "elapsed_seconds": round(time.time() - state["t0"], 2),
        "history": state["history"],
    }
    L.write_json(L.REPORTS / f"s05_lbfgs_{tag}.json", out)
    npz = L.ARRAYS / f"lbfgs_{tag}.npz"
    np.savez_compressed(npz, rho=rho_orig.astype(np.complex128),
                        betas=beta_orig.astype(np.complex128),
                        p=state["best_p"].astype(np.float64), U=U.astype(np.complex128))
    # manifest via c7sq.save_candidate in the outputs/candidates dir
    cand_dir = L.OUT / "candidates" / f"lbfgs_{tag}"
    man = L.c7sq.save_candidate(cand_dir, rho_orig, beta_orig, meta={
        "agent": "qd-p2-w03", "seed": args.seed, "method": "L-BFGS-B exact-sum POVM",
        "best_F": state["best_F"], "residual_metric": fm["residual_metric"],
        "witness": False, "note": "numerical near-candidate only; not <1e-12 in general",
    }, prefix=f"lbfgs_{tag}_candidate")
    log(f"[{tag}] saved {npz} and manifest {man['npz']}")
    logf.close()


if __name__ == "__main__":
    main()
