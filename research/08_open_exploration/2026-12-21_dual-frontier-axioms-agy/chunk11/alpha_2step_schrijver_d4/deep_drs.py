#!/usr/bin/env python3
"""Deep exact DRS feasibility test on C_7^4 \\ (N[0] U N[u]) at target t*
with full IEEE-754 shifted witness vector & all residual components saved on disk.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time

import numpy as np

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, BASE_DIR)
from goal_a_2step_d4 import rigorous_primal_lb, weighted_simplex_proj
from sym_transform import ExactGeneralOrbitTransform, vartheta_cn


def run_deep_drs(n: int, u: tuple[int, ...], target: float, max_iters: int, check_every: int, tol: float, out_path: str):
    t0 = time.time()
    trf = ExactGeneralOrbitTransform(n, u)
    n_d, n_e = trf.n_d, trf.n_e
    c_ne = trf.ne_counts
    target_ne = target - 1.0

    def proj_B(v: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        g = trf.u_to_orbits(v)
        g_out = g.copy()
        tr = float(np.dot(trf.d_counts, g_out[:n_d]))
        g_out[:n_d] += (1.0 - tr) / float(trf.m)
        g_out[n_d : n_d + n_e] = 0.0
        g_out[n_d + n_e :] = weighted_simplex_proj(g_out[n_d + n_e :], c_ne, target_ne)
        return trf.orbits_to_u(g_out), g_out

    g0 = np.zeros(trf.n_all, dtype=np.float64)
    g0[:n_d] = 1.0 / float(trf.m)
    y = trf.orbits_to_u(g0)

    best_dist = float("inf")
    best_lb = -float("inf")
    best_stats = None
    best_g_z = None
    best_lb_info = None
    hist = []
    label = f"DEEP_DRS C_{n}^{len(u)} u={u} t={target:.8f}"
    print(f"=== {label} (max_iters={max_iters}) ===", flush=True)
    for it in range(1, max_iters + 1):
        x, _ = trf.prox_psd(y, tr1=True)
        z, g_z = proj_B(2.0 * x - y)
        y = y + (z - x)
        if it % check_every == 0 or it == 1 or it == max_iters:
            dist = float(np.linalg.norm(x - z))
            g_x = trf.u_to_orbits(x)
            e_res = float(np.max(np.abs(g_x[n_d : n_d + n_e])))
            min_ne = float(np.min(g_x[n_d + n_e :]))
            neg_mass_w = float(np.sum(c_ne * np.maximum(0.0, -g_x[n_d + n_e :])))
            sum_x = float(np.dot(trf.all_counts, g_x))
            min_ez, _ = trf.min_and_max_eig(z)
            lb_info = rigorous_primal_lb(trf, g_z, min_ez, enforce_ne=True)
            if lb_info["rigorous_LB"] > best_lb:
                best_lb = lb_info["rigorous_LB"]
                best_lb_info = {"iter": it, **lb_info}
                best_g_z = g_z.copy()
            if dist < best_dist:
                best_dist = dist
                best_stats = {
                    "iter": it,
                    "dist": dist,
                    "e_res": e_res,
                    "min_ne": min_ne,
                    "neg_mass_w": neg_mass_w,
                    "sum_x": sum_x,
                    "sum_x_err": sum_x - target,
                    "min_eig_z": min_ez,
                    "rigorous_LB": lb_info["rigorous_LB"],
                    "eps_shift": lb_info["eps_shift"],
                }
            rec = {
                "iter": it,
                "dist": dist,
                "e_res": e_res,
                "min_ne": min_ne,
                "neg_mass_w": neg_mass_w,
                "sum_x": sum_x,
                "sum_x_err": sum_x - target,
                "min_eig_z": min_ez,
                "rigorous_LB": lb_info["rigorous_LB"],
                "elapsed_s": round(time.time() - t0, 2),
            }
            hist.append(rec)
            print(
                f"  [it={it:5d}] dist={dist:.3e} e={e_res:.2e} minNE={min_ne:+.2e} "
                f"negM={neg_mass_w:.3e} sumX={sum_x:.7f} (err={sum_x-target:+.2e}) "
                f"evZ={min_ez:+.2e} LB={lb_info['rigorous_LB']:.7f} ({rec['elapsed_s']:.1f}s)",
                flush=True,
            )
            if dist < tol and max(e_res, abs(min(0.0, min_ne)), abs(min(0.0, min_ez))) < tol:
                break

    # Verify shifted matrix Z_tilde = (Z_clean + eps*I)/(tr + eps*|V|) directly on ALL blocks!
    eps = best_lb_info["eps_shift"]
    g_clean = best_g_z.copy()
    g_clean[n_d : n_d + n_e] = 0.0
    g_clean[n_d + n_e :] = np.maximum(0.0, g_clean[n_d + n_e :])
    g_tilde = g_clean.copy()
    g_tilde[:n_d] += eps
    tr_t = float(np.dot(trf.d_counts, g_tilde[:n_d]))
    g_tilde /= tr_t
    u_tilde = trf.orbits_to_u(g_tilde)
    ev_min_t, ev_max_t = trf.min_and_max_eig(u_tilde)
    sum_t = float(np.dot(trf.all_counts, g_tilde))
    e_res_t = float(np.max(np.abs(g_tilde[n_d : n_d + n_e])))
    min_ne_t = float(np.min(g_tilde[n_d + n_e :]))
    tr_t_check = float(np.dot(trf.d_counts, g_tilde[:n_d]))
    print(
        f"  [VERIFIED Z_tilde] LB={sum_t:.9f} tr={tr_t_check:.15f} e={e_res_t:.2e} "
        f"minNE={min_ne_t:+.2e} min_eig={ev_min_t:+.3e} max_eig={ev_max_t:.6f}",
        flush=True,
    )
    assert ev_min_t >= -1e-14 and e_res_t == 0.0 and min_ne_t >= 0.0 and abs(tr_t_check - 1.0) < 1e-13

    out = {
        "label": label,
        "build": trf.build_stats,
        "target_sum": target,
        "v_d_minus_2": vartheta_cn(n) ** len(u) - 2.0,
        "best_dist": best_dist,
        "best_stats": best_stats,
        "best_rigorous_LB": best_lb,
        "verified_Z_tilde": {
            "inner_J": sum_t,
            "trace": tr_t_check,
            "e_res": e_res_t,
            "min_ne": min_ne_t,
            "min_eig": ev_min_t,
            "max_eig": ev_max_t,
            "eps_shift": eps,
            "iter": best_lb_info["iter"],
        },
        "witness_z_tilde_orbits": [float(v) for v in g_tilde],
        "history": hist,
        "elapsed_s": round(time.time() - t0, 2),
    }
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2, allow_nan=False)
    print(f"Saved {out_path}", flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=7)
    ap.add_argument("--u", type=str, required=True)
    ap.add_argument("--target", type=float, default=-1.0)
    ap.add_argument("--max_iters", type=int, default=12000)
    ap.add_argument("--check_every", type=int, default=500)
    ap.add_argument("--tol", type=float, default=1e-9)
    ap.add_argument("--out", type=str, required=True)
    args = ap.parse_args()
    u = tuple(int(x) for x in args.u.split(","))
    target = args.target if args.target > 0 else (vartheta_cn(args.n) ** len(u) - 2.0)
    run_deep_drs(args.n, u, target, args.max_iters, args.check_every, args.tol, args.out)


if __name__ == "__main__":
    main()
