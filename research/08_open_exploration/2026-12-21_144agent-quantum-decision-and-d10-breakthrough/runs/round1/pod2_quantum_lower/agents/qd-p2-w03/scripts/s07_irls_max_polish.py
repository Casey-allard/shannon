#!/usr/bin/env python3
"""qd-p2-w03 step 7: max-focused IRLS / smooth-max L-BFGS-B polish of Gc seeds.

At each outer IRLS round we build weights on the ordered confusable pair
squares T_{ij}^{uv}=||beta_i^u beta_j^v||_F^2 and minimise the weighted
quartic F_W with analytic gradients in the exact-sum PSD parameterisation:
  mode 'lse'  : w ~ exp(focus*(T-Tmax)/Tmax)  (gradient of smooth max)
  mode 'power': w ~ (T/Tmax)^power, normalised to sum 1.
The actual residual metric (verify_ensemble-compatible max, not the weighted
objective) is tracked and the best state saved.

Also includes a finite-difference check of the weighted gradient on r=3.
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


def make_W4(Tlist, mode, focus=2.0, power=2.0, m=11):
    W4 = np.zeros((m, m, L.NV, L.NV), dtype=np.float64)
    allT = np.concatenate([t for _, _, t in Tlist])
    Tmax = float(allT.max()) if allT.size else 0.0
    for (i, j, Tc) in Tlist:
        if mode == "lse":
            w = np.exp(focus * (Tc - Tmax) / max(Tmax, 1e-300))
        elif mode == "power":
            w = (Tc / max(Tmax, 1e-300)) ** power
        else:
            raise ValueError(mode)
        s = float(w.sum())
        if s <= 0 or not np.isfinite(s):
            w = np.ones_like(Tc) / Tc.size
        else:
            w = w / s
        Wm = np.zeros((L.NV, L.NV))
        Wm[L.CONF_U, L.CONF_V] = w
        W4[i, j] = Wm
        W4[j, i] = Wm.T
    return W4, Tmax


def fd_check_weighted():
    rng = np.random.default_rng(7)
    r = 3
    P = L.ExactSumPOVM(11, r)
    p = 0.1 * rng.standard_normal(P.n)
    fw = P.forward(p)
    beta = fw["beta"]
    Tlist = L.pair_T_arrays(beta)
    W4, Tmax = make_W4(Tlist, "lse", focus=2.0)
    F0, g, _ = P.objective_grad(p, True, W4)
    # consistency: weighted objective == sum W*T
    Fcheck = 0.0
    for (i, j, Tc) in Tlist:
        Fcheck += float(np.sum(W4[i, j][L.CONF_U, L.CONF_V] * Tc))
    checks = []
    for k in range(4):
        d = rng.standard_normal(P.n)
        d /= np.linalg.norm(d)
        eps = 1e-6
        Fp = P.objective_grad(p + eps * d, False, W4)[0]
        Fm = P.objective_grad(p - eps * d, False, W4)[0]
        fd = (Fp - Fm) / (2 * eps)
        an = float(np.dot(g, d))
        checks.append({"dir": k, "analytic": an, "fd": fd,
                       "rel_err": abs(an - fd) / max(abs(an), abs(fd), 1e-300)})
    return {"F_analytic": F0, "F_check_sumW_T": Fcheck,
            "abs_obj_diff": abs(F0 - Fcheck), "Tmax": Tmax, "dirs": checks}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seed", required=True, choices=["gc_d4", "gc_d5", "gc_d6"])
    ap.add_argument("--mode", default="lse", choices=["lse", "power"])
    ap.add_argument("--focus", type=float, default=2.0)
    ap.add_argument("--power", type=float, default=2.0)
    ap.add_argument("--max-outer", type=int, default=6)
    ap.add_argument("--inner", type=int, default=25)
    ap.add_argument("--tag", default=None)
    args = ap.parse_args()
    tag = args.tag or f"irls_{args.mode}_{args.seed}"

    report = {"agent": "qd-p2-w03", "step": "irls_max_polish", "seed": args.seed,
              "mode": args.mode, "focus": args.focus, "power": args.power,
              "max_outer": args.max_outer, "inner": args.inner}
    report["fd_check_weighted"] = fd_check_weighted()
    print("FD weighted:", json.dumps(report["fd_check_weighted"], indent=1)[:600], flush=True)

    z = np.load(L.ARRAYS / f"seed_{args.seed}.npz")
    p = np.asarray(z["p"], dtype=np.float64)
    U = np.asarray(z["U"], dtype=np.complex128)
    r = U.shape[0]
    P = L.ExactSumPOVM(11, r)
    t_start = time.time()
    logf = open(L.LOGS / f"s07_{tag}.log", "w")

    def log(msg):
        print(msg, flush=True)
        logf.write(msg + "\n")
        logf.flush()

    def metrics_at(pv):
        fw = P.forward(pv)
        beta = fw["beta"]
        fm = L.fast_metrics(beta)
        rho = np.diag(fw["lam"]).astype(np.complex128)
        unif = rho[None, None, :, :] / 49.0
        dev_rel = float(np.linalg.norm(beta - unif) / np.linalg.norm(beta))
        return fw, fm, {"dev_rel": dev_rel, "lam_min": float(fw["lam"].min())}

    best = {"residual_metric": np.inf}
    fw0, fm0, extra0 = metrics_at(p)
    log(f"[{tag}] initial residual_metric={fm0['residual_metric']:.8e} cross={fm0['cross_product_fro_max']:.8e} "
        f"F={fm0['F']:.8e} dev_rel={extra0['dev_rel']:.3e}")
    history = []
    cur_p = p.copy()
    for outer in range(1, args.max_outer + 1):
        fw, fm, extra = metrics_at(cur_p)
        beta = fw["beta"]
        Tlist = L.pair_T_arrays(beta)
        W4, Tmax = make_W4(Tlist, args.mode, args.focus, args.power)
        state = {"best_p": cur_p.copy(), "best_rm": fm["residual_metric"], "evals": 0}

        def fun(pv):
            F, g, _ = P.objective_grad(pv, True, W4)
            state["evals"] += 1
            return float(F), g

        def cb(xk):
            fwx, fmx, extrax = metrics_at(xk)
            if fmx["residual_metric"] < state["best_rm"]:
                state["best_rm"] = fmx["residual_metric"]
                state["best_p"] = xk.copy()
            if fmx["residual_metric"] < best["residual_metric"]:
                best.update({"residual_metric": fmx["residual_metric"], "p": xk.copy(),
                             "fast": fmx, "extra": extrax, "outer": outer})

        res = minimize(fun, cur_p, jac=True, method="L-BFGS-B", callback=cb,
                       options={"maxiter": args.inner, "maxcor": 20, "ftol": 0.0,
                                "gtol": 1e-30, "maxls": 50, "maxfun": 100000})
        # evaluate weighted result and best actual result
        fwx, fmx, extrax = metrics_at(res.x)
        fwb, fmb, extrab = metrics_at(state["best_p"])
        rec = {"outer": outer, "Tmax_sq": Tmax, "nit": int(res.nit),
               "weighted_result": {"residual_metric": fmx["residual_metric"],
                                   "cross": fmx["cross_product_fro_max"],
                                   "F": fmx["F"], "dev_rel": extrax["dev_rel"]},
               "best_actual": {"residual_metric": fmb["residual_metric"],
                               "cross": fmb["cross_product_fro_max"],
                               "F": fmb["F"], "dev_rel": extrab["dev_rel"]},
               "elapsed_s": round(time.time() - t_start, 1)}
        history.append(rec)
        log(f"[{tag}] outer={outer} Tmax={Tmax:.4e} nit={res.nit} "
            f"weighted→rm={fmx['residual_metric']:.6e} cross={fmx['cross_product_fro_max']:.6e} "
            f"dev={extrax['dev_rel']:.3e} | best_actual rm={fmb['residual_metric']:.6e} "
            f"dev={extrab['dev_rel']:.3e} t={rec['elapsed_s']}s")
        cur_p = state["best_p"]
    # final save best actual
    p_fin = best["p"]
    fw = P.forward(p_fin)
    beta_rot = fw["beta"]
    beta = L.herm(np.einsum("ab,iubc,cd->iuad", U, beta_rot, U.conj().T, optimize=True))
    rho = L.herm(U @ np.diag(fw["lam"]) @ U.conj().T)
    fm = L.fast_metrics(beta)
    ver = L.c7sq.verify_ensemble(rho, beta)
    report["history"] = history
    report["best"] = {"fast": fm, "verify_ensemble": ver,
                      "dev_rel": best["extra"]["dev_rel"], "outer": best["outer"]}
    report["elapsed_seconds"] = round(time.time() - t_start, 1)
    L.write_json(L.REPORTS / f"s07_{tag}.json", report)
    npz = L.ARRAYS / f"irls_{tag}.npz"
    np.savez_compressed(npz, rho=rho.astype(np.complex128),
                        betas=beta.astype(np.complex128), p=p_fin.astype(np.float64),
                        U=U.astype(np.complex128))
    cand_dir = L.OUT / "candidates" / f"irls_{tag}"
    L.c7sq.save_candidate(cand_dir, rho, beta, meta={
        "agent": "qd-p2-w03", "method": "IRLS smooth-max L-BFGS-B", "seed": args.seed,
        "residual_metric": fm["residual_metric"], "witness": False}, prefix=f"irls_{tag}_candidate")
    log(f"[{tag}] FINAL best residual_metric={ver['cross_product_fro_max']:.8e} "
        f"cross={ver['cross_product_fro_max']:.8e} sum={ver['sum_residual']:.2e} "
        f"mineig_beta={ver['min_eig_beta']:.2e} dev_rel={best['extra']['dev_rel']:.3e}")
    logf.close()


if __name__ == "__main__":
    main()
