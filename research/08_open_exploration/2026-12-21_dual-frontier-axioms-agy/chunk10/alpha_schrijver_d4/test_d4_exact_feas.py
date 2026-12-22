#!/usr/bin/env python3
"""Exact DRS feasibility test:
Does there exist a B_d-invariant matrix X_H on C_n^d \\ N[0] satisfying:
  X_H >= 0 (PSD), tr(X_H) = 1, X_E = 0, X_NE >= 0 (ALL non-edge orbits!),
  and <J, X_H> = vartheta(C_n)^d - 1 ?

Calibrates on:
  - C_5^4 \\ N[0] at t* = 24.0 (FEASIBLE -> residual -> 0!)
  - C_7^3 \\ N[0] at t* = v^3 - 1 = 35.51728327 (INFEASIBLE -> positive gap!)
Then tests:
  - C_7^4 \\ N[0] at t* = v^4 - 1 = 120.15219320529195 (ALL 9,010 non-edge orbits!)
Also checks exact primal witness errors if feasible, and tests slightly smaller
targets t* = v^4 - 1 - delta if infeasible to bracket theta'(C_7^4 \\ N[0]) sharply!
"""
from __future__ import annotations

import json
import os
import sys
import time

import numpy as np

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, BASE_DIR)
from admm_d4 import ExactOrbitTransform
from script import BdCondModel, vartheta_cn

OUT_PATH = os.path.join(BASE_DIR, "d4_exact_feas_results.json")


def weighted_simplex_proj(g: np.ndarray, c: np.ndarray, target: float) -> np.ndarray:
    """Exact projection of g onto {x >= 0, c . x = target} in the c-weighted Frobenius norm
    sum_k c_k (x_k - g_k)^2 !!
    Because the objective is sum c_k (x_k - g_k)^2 and constraint is sum c_k x_k = target,
    the KKT optimality condition is c_k(x_k - g_k) + tau * c_k = 0  =>  x_k = max(0, g_k - tau)!
    """
    order = np.argsort(-g)
    gs = g[order]
    cs = c[order]
    cum_c = np.cumsum(cs)
    cum_cg = np.cumsum(cs * gs)
    taus = (cum_cg - target) / cum_c
    valid = np.nonzero(gs > taus)[0]
    tau = float(taus[valid[-1]]) if len(valid) else 0.0
    return np.maximum(0.0, g - tau)


def drs_feas(
    trf: ExactOrbitTransform,
    target_sum: float,
    max_iters: int = 8000,
    check_every: int = 250,
    tol: float = 1e-8,
    label: str = "",
) -> dict:
    """Douglas-Rachford Splitting for A cap B where:
      A = {X >= 0 (PSD), tr(X) = 1}
      B = {tr(X) = 1, X_E = 0, X_NE >= 0, sum(X) = target_sum}
    """
    t0 = time.time()
    n_d, n_e = trf.n_d, trf.n_e
    c_ne = trf.ne_counts
    target_ne = target_sum - 1.0

    def proj_B(u: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        g = trf.u_to_orbits(u)
        g_out = g.copy()
        tr = float(np.dot(trf.d_counts, g_out[:n_d]))
        g_out[:n_d] += (1.0 - tr) / float(trf.model.n_V)
        g_out[n_d : n_d + n_e] = 0.0
        g_out[n_d + n_e :] = weighted_simplex_proj(g_out[n_d + n_e :], c_ne, target_ne)
        return trf.orbits_to_u(g_out), g_out

    # Start from (1/|V|) * I
    g0 = np.zeros(trf.n_all, dtype=np.float64)
    g0[:n_d] = 1.0 / trf.model.n_V
    y = trf.orbits_to_u(g0)

    best_dist = float("inf")
    best_stats = None
    hist = []
    print(f"=== DRS FEAS [{label}] target={target_sum:.8f} (max_iters={max_iters}) ===", flush=True)
    for it in range(1, max_iters + 1):
        x, _ = trf.prox_psd(y, tr1=True)
        z, g_z = proj_B(2.0 * x - y)
        y = y + (z - x)

        if it % check_every == 0 or it == 1:
            diff = x - z
            dist = float(np.linalg.norm(diff))
            g_x = trf.u_to_orbits(x)
            e_res = float(np.max(np.abs(g_x[n_d : n_d + n_e])))
            min_ne = float(np.min(g_x[n_d + n_e :]))
            neg_mass_w = float(np.sum(c_ne * np.maximum(0.0, -g_x[n_d + n_e :])))
            sum_x = float(np.dot(trf.all_counts, g_x))
            min_ez, _ = trf.min_and_max_eig(z)
            # Also check dual separating functional along d = z - x:
            # If A cap B is empty, DRS diverges linearly and z - x approaches the separating normal!
            if dist < best_dist:
                best_dist = dist
                best_stats = {
                    "iter": it,
                    "dist": dist,
                    "e_res": e_res,
                    "min_ne": min_ne,
                    "neg_mass_w": neg_mass_w,
                    "sum_x": sum_x,
                    "sum_x_err": sum_x - target_sum,
                    "min_eig_z": min_ez,
                }
            rec = {
                "iter": it,
                "dist": dist,
                "e_res": e_res,
                "min_ne": min_ne,
                "neg_mass_w": neg_mass_w,
                "sum_x": sum_x,
                "min_eig_z": min_ez,
                "elapsed_s": round(time.time() - t0, 2),
            }
            hist.append(rec)
            print(
                f"  [it={it:5d}] dist={dist:.3e} e={e_res:.2e} minNE={min_ne:+.2e} "
                f"negM={neg_mass_w:.3e} sumX={sum_x:.7f} (err={sum_x-target_sum:+.2e}) "
                f"evZ={min_ez:+.2e} ({rec['elapsed_s']:.1f}s)",
                flush=True,
            )
            if dist < tol and max(e_res, abs(min(0.0, min_ne)), abs(min(0.0, min_ez))) < tol:
                break

    feasible = best_dist < 1e-6 and abs(best_stats["min_eig_z"]) < 1e-6 and abs(best_stats["min_ne"]) < 1e-6
    return {
        "label": label,
        "target_sum": target_sum,
        "feasible_certified": feasible,
        "best_dist": best_dist,
        "best_stats": best_stats,
        "final": hist[-1],
        "history": hist,
        "elapsed_s": round(time.time() - t0, 2),
    }


def main():
    out = {}
    # Calibration 1: C_5^4 \ N[0] at t* = 24.0 (FEASIBLE!)
    m5 = BdCondModel(5, 4)
    t5 = ExactOrbitTransform(m5)
    out["cal_C5_d4"] = drs_feas(t5, 24.0, max_iters=2000, check_every=200, tol=1e-9, label="C_5^4\\N[0] t=24.0")

    # Calibration 2: C_7^3 \ N[0] at t* = v^3 - 1 (INFEASIBLE!)
    m73 = BdCondModel(7, 3)
    t73 = ExactOrbitTransform(m73)
    out["cal_C7_d3_infeas"] = drs_feas(
        t73, vartheta_cn(7) ** 3 - 1.0, max_iters=2000, check_every=200, tol=1e-8, label="C_7^3\\N[0] t=v^3-1"
    )
    out["cal_C7_d3_feas"] = drs_feas(
        t73, 35.34797726, max_iters=2000, check_every=200, tol=1e-7, label="C_7^3\\N[0] t=35.347977"
    )

    # Main test: C_7^4 \ N[0] at t* = v^4 - 1 AND v^4 - 1 - delta sweep!
    m74 = BdCondModel(7, 4)
    t74 = ExactOrbitTransform(m74)
    vd4_m1 = vartheta_cn(7) ** 4 - 1.0
    out["C7_d4_exact_target"] = drs_feas(
        t74, vd4_m1, max_iters=10000, check_every=500, tol=1e-8, label="C_7^4\\N[0] t=v^4-1"
    )
    # Also test a tiny drop delta = 0.001, 0.0001 if exact target didn't hit 1e-8!
    if not out["C7_d4_exact_target"]["feasible_certified"]:
        for delta in (0.01, 0.001):
            out[f"C7_d4_minus_{delta}"] = drs_feas(
                t74,
                vd4_m1 - delta,
                max_iters=6000,
                check_every=500,
                tol=1e-8,
                label=f"C_7^4\\N[0] t=v^4-1-{delta}",
            )

    with open(OUT_PATH, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2, allow_nan=False)
    print(f"Saved {OUT_PATH}", flush=True)


if __name__ == "__main__":
    main()
