#!/usr/bin/env python3
"""qd-p2-w03 step 8: escape / second-order tests around the uniform attractor.

(A) full-r=16 finite-difference gradient check at a real seed point.
(B) multi-start L-BFGS-B from symmetry-breaking perturbations of the uniform
    r=16 state and of the Gc d4 seed.
(C) SLSQP and trust-constr minimisation of F on a 24-dim random feasible
    subspace through the exact uniform r=16 state (starts at a random small w).
Records whether any start achieves F below the exact uniform floor
F_uniform = 24255/(r^3 * 2401^2) for r=16.
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

sys.path.insert(0, str(Path(__file__).resolve().parent))
import w03lib as L


def uniform_state(r):
    """Exact rational uniform ensemble in the exact-sum parameterisation."""
    rho = np.eye(r, dtype=np.complex128) / r
    beta = np.eye(r, dtype=np.complex128)[None, None] / (49.0 * r)
    betas = np.broadcast_to(beta, (11, 49, r, r)).copy()
    return rho, betas


def eval_state(P, p):
    fw = P.forward(p)
    beta = fw["beta"]
    fm = L.fast_metrics(beta)
    rho = np.diag(fw["lam"]).astype(np.complex128)
    unif = rho[None, None, :, :] / 49.0
    dev = float(np.linalg.norm(beta - unif) / max(np.linalg.norm(beta), 1e-300))
    return fm, dev, fw


def main():
    report = {"agent": "qd-p2-w03", "step": "escape_tests"}
    r = 16
    P = L.ExactSumPOVM(11, r)
    rng = np.random.default_rng(12345)
    t0 = time.time()

    # exact uniform state in parameter space
    rho_u, beta_u = uniform_state(r)
    p_unif, info_u, U_u = P.pack_betas(beta_u, rho_u)
    fm_u, dev_u, fw_u = eval_state(P, p_unif)
    floor_cross = 1.0 / (r ** 1.5 * 2401.0)
    floor_F = 24255.0 * floor_cross ** 2
    report["uniform_r16"] = {
        "fast": fm_u, "dev_from_uniform": dev_u,
        "analytic_floor_cross": floor_cross, "analytic_floor_F": floor_F,
        "F_ratio_to_floor": fm_u["F"] / floor_F,
        "pack_info": {k: v for k, v in info_u.items() if k != "rho_eigvals"},
    }
    print("uniform r16:", json.dumps(report["uniform_r16"], default=str)[:500], flush=True)

    # (A) FD gradient check at r=16 on the Gc d4 seed point
    zs = np.load(L.ARRAYS / "seed_gc_d4.npz")
    p_gc = np.asarray(zs["p"], dtype=np.float64)
    F0, g0, _ = P.objective_grad(p_gc, True)
    fd_res = []
    for k in range(2):
        d = rng.standard_normal(P.n)
        d /= np.linalg.norm(d)
        eps = 1e-6 * max(1.0, float(np.linalg.norm(p_gc)))
        Fp = P.objective_grad(p_gc + eps * d, False)[0]
        Fm = P.objective_grad(p_gc - eps * d, False)[0]
        fd = (Fp - Fm) / (2 * eps)
        an = float(np.dot(g0, d))
        fd_res.append({"dir": k, "analytic": an, "fd": fd,
                       "rel_err": abs(an - fd) / max(abs(an), abs(fd), 1e-300)})
    report["fd_r16"] = fd_res
    print("FD r16:", json.dumps(fd_res), flush=True)

    # (B) multi-start L-BFGS-B from perturbations
    starts = []
    # perturbations of uniform state
    for eps in (1e-2, 1e-1, 3e-1):
        d = rng.standard_normal(P.n)
        d /= np.linalg.norm(d)
        starts.append((f"uniform_pert_eps{eps}", p_unif + eps * np.linalg.norm(p_unif) * d))
    # perturbations of Gc d4 state
    for eps, sd in ((0.02, 1), (0.1, 2), (0.3, 3)):
        rr = np.random.default_rng(1000 + sd)
        d = rr.standard_normal(P.n)
        d /= np.linalg.norm(d)
        starts.append((f"gc_d4_pert_eps{eps}", p_gc + eps * np.linalg.norm(p_gc) * d))

    report["multistart"] = {}
    for name, p_start in starts:
        fm_s, dev_s, _ = eval_state(P, p_start)
        t1 = time.time()
        st = {"best_F": np.inf, "best_p": p_start.copy(), "evals": 0}

        def fun(pv):
            F, g, _ = P.objective_grad(pv, True)
            st["evals"] += 1
            if F < st["best_F"]:
                st["best_F"] = F
                st["best_p"] = pv.copy()
            return float(F), g

        res = minimize(fun, p_start, jac=True, method="L-BFGS-B",
                       options={"maxiter": 120, "maxcor": 20, "ftol": 0.0,
                                "gtol": 1e-14, "maxls": 50, "maxfun": 100000})
        fm_e, dev_e, _ = eval_state(P, st["best_p"])
        rec = {"start_F": fm_s["F"], "start_cross": fm_s["cross_product_fro_max"],
               "start_dev": dev_s, "nit": int(res.nit), "nfev": int(res.nfev),
               "final_F": fm_e["F"], "final_cross": fm_e["cross_product_fro_max"],
               "final_dev": dev_e, "F_over_floor": fm_e["F"] / floor_F,
               "below_floor": bool(fm_e["F"] < floor_F * (1 - 1e-8)),
               "seconds": round(time.time() - t1, 1)}
        report["multistart"][name] = rec
        print(f"[multistart] {name}: start F={fm_s['F']:.4e} dev={dev_s:.2e} -> "
              f"final F={fm_e['F']:.6e} cross={fm_e['cross_product_fro_max']:.6e} "
              f"dev={dev_e:.3e} F/floor={rec['F_over_floor']:.6f} t={rec['seconds']}s", flush=True)

    # (C) SLSQP / trust-constr on a 24-dim random subspace through uniform
    K = 24
    D = rng.standard_normal((P.n, K))
    Q, _ = np.linalg.qr(D)
    scale = 0.05 * float(np.linalg.norm(p_unif)) / np.sqrt(K)
    w0 = rng.standard_normal(K)
    w0 = w0 / np.linalg.norm(w0) * 1.0  # multiply by scale inside

    def fun_w(w):
        p = p_unif + scale * (Q @ w)
        F, g, _ = P.objective_grad(p, True)
        return float(F), Q.T @ g * scale

    def obj_w(w):
        p = p_unif + scale * (Q @ w)
        return float(L.obj_value(P.forward(p)["beta"]))

    f_init = obj_w(w0)
    fm_i, dev_i, _ = eval_state(P, p_unif + scale * (Q @ w0))
    report["subspace"] = {"dim": K, "scale": scale, "w0_norm": float(np.linalg.norm(w0)),
                          "initial_F": f_init,
                          "initial_cross": fm_i["cross_product_fro_max"],
                          "initial_dev": dev_i}
    print(f"[subspace] dim={K} initial F={f_init:.6e} dev={dev_i:.3e}", flush=True)
    # SLSQP
    t1 = time.time()
    res_s = minimize(fun_w, w0, jac=True, method="SLSQP",
                     options={"maxiter": 120, "ftol": 1e-22, "disp": False})
    p_s = p_unif + scale * (Q @ res_s.x)
    fm_s, dev_s, _ = eval_state(P, p_s)
    report["subspace"]["SLSQP"] = {
        "nit": int(res_s.nit), "nfev": int(res_s.nfev), "success": bool(res_s.success),
        "message": str(res_s.message), "final_F": fm_s["F"],
        "final_cross": fm_s["cross_product_fro_max"], "final_dev": dev_s,
        "F_over_floor": fm_s["F"] / floor_F,
        "below_floor": bool(fm_s["F"] < floor_F * (1 - 1e-8)),
        "seconds": round(time.time() - t1, 1)}
    print("[subspace] SLSQP:", json.dumps(report["subspace"]["SLSQP"]), flush=True)
    # trust-constr
    t1 = time.time()
    res_t = minimize(fun_w, w0, jac=True, method="trust-constr",
                     options={"maxiter": 120, "gtol": 1e-14, "xtol": 1e-16,
                              "barrier_tol": 1e-14, "verbose": 0})
    p_t = p_unif + scale * (Q @ res_t.x)
    fm_t, dev_t, _ = eval_state(P, p_t)
    report["subspace"]["trust-constr"] = {
        "nit": int(res_t.nit), "nfev": int(res_t.nfev), "success": bool(res_t.success),
        "message": str(res_t.message), "final_F": fm_t["F"],
        "final_cross": fm_t["cross_product_fro_max"], "final_dev": dev_t,
        "F_over_floor": fm_t["F"] / floor_F,
        "below_floor": bool(fm_t["F"] < floor_F * (1 - 1e-8)),
        "seconds": round(time.time() - t1, 1)}
    print("[subspace] trust-constr:", json.dumps(report["subspace"]["trust-constr"]), flush=True)

    # (D) random-direction second variation of F at exact uniform
    curv = []
    for k in range(8):
        d = rng.standard_normal(P.n)
        d /= np.linalg.norm(d)
        eps = 1e-3 * float(np.linalg.norm(p_unif))
        Fp = L.obj_value(P.forward(p_unif + eps * d)["beta"])
        Fm = L.obj_value(P.forward(p_unif - eps * d)["beta"])
        curv.append({"dir": k, "F_plus": Fp, "F_minus": Fm,
                     "mean_minus_floor": 0.5 * (Fp + Fm) - floor_F,
                     "asym": Fp - Fm})
    report["uniform_random_curvature"] = curv
    report["elapsed_seconds"] = round(time.time() - t0, 1)
    L.write_json(L.REPORTS / "s08_escape_tests.json", report)
    print("done", report["elapsed_seconds"], "s", flush=True)


if __name__ == "__main__":
    main()
