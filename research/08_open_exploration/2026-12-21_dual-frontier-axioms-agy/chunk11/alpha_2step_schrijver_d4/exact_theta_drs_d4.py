#!/usr/bin/env python3
"""Exact DRS solver for Lovasz theta(H_u) (NO nonnegativity constraint: enforce_ne=False)
AND rigorous lower-bound certifier for C_7^4 \\ (N[0] U N[u])!
Because the feasible set is purely affine {tr(X)=1, X_E=0} intersected with {X>=0, tr(X)=1},
DRS converges much faster than ADMM without nonnegativity and gives exact theta(H_u) +
exact negative-entry anatomy (min_ne, n_viol, neg_mass_w) of the Lovasz optimum!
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
from goal_a_2step_d4 import rigorous_primal_lb
from sym_transform import ExactGeneralOrbitTransform, vartheta_cn


def drs_theta_feas(n: int, u: tuple[int, ...], target: float, max_iters: int = 2500, check_every: int = 250) -> dict:
    """DRS feasibility for {X >= 0, tr(X) = 1} cap {tr(X) = 1, X_E = 0, sum(X) = target}
    (NO nonnegativity constraint!).
    """
    t0 = time.time()
    trf = ExactGeneralOrbitTransform(n, u)
    n_d, n_e = trf.n_d, trf.n_e
    c_ne = trf.ne_counts
    c_ne_sq = float(np.sum(c_ne))
    target_ne = target - 1.0

    def proj_B_affine(v: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        g = trf.u_to_orbits(v)
        g_out = g.copy()
        tr = float(np.dot(trf.d_counts, g_out[:n_d]))
        g_out[:n_d] += (1.0 - tr) / float(trf.m)
        g_out[n_d : n_d + n_e] = 0.0
        # Weighted projection onto {c_ne . x = target_ne} (NO x >= 0 constraint!):
        # min sum c_k (x_k - g_k)^2 s.t. sum c_k x_k = target_ne
        # => x_k = g_k - tau, tau = (sum c_k g_k - target_ne) / sum c_k!
        s_ne = float(np.dot(c_ne, g_out[n_d + n_e :]))
        tau = (s_ne - target_ne) / c_ne_sq
        g_out[n_d + n_e :] -= tau
        return trf.orbits_to_u(g_out), g_out

    g0 = np.zeros(trf.n_all, dtype=np.float64)
    g0[:n_d] = 1.0 / float(trf.m)
    y = trf.orbits_to_u(g0)
    hist = []
    best_lb = -float("inf")
    best_info = None
    best_dist = float("inf")
    print(f"=== DRS_THETA (no X>=0) C_{n}^{len(u)} u={u} target={target:.8f} ===", flush=True)
    for it in range(1, max_iters + 1):
        x, _ = trf.prox_psd(y, tr1=True)
        z, g_z = proj_B_affine(2.0 * x - y)
        y = y + (z - x)
        if it % check_every == 0 or it == 1 or it == max_iters:
            dist = float(np.linalg.norm(x - z))
            g_x = trf.u_to_orbits(x)
            e_res = float(np.max(np.abs(g_x[n_d : n_d + n_e])))
            min_ne = float(np.min(g_x[n_d + n_e :]))
            n_viol = int(np.sum(g_x[n_d + n_e :] < -1e-7))
            neg_m = float(np.sum(c_ne * np.maximum(0.0, -g_x[n_d + n_e :])))
            sum_x = float(np.dot(trf.all_counts, g_x))
            min_ez, _ = trf.min_and_max_eig(z)
            lb_info = rigorous_primal_lb(trf, g_z, min_ez, enforce_ne=False)
            if lb_info["rigorous_LB"] > best_lb:
                best_lb = lb_info["rigorous_LB"]
                best_info = {"iter": it, **lb_info, "min_ne_x": min_ne, "n_viol_x": n_viol, "neg_m_x": neg_m}
            if dist < best_dist:
                best_dist = dist
            rec = {
                "iter": it,
                "dist": dist,
                "e_res": e_res,
                "min_ne": min_ne,
                "n_viol": n_viol,
                "neg_m": neg_m,
                "sum_x": sum_x,
                "min_eig_z": min_ez,
                "rigorous_LB": lb_info["rigorous_LB"],
                "elapsed_s": round(time.time() - t0, 2),
            }
            hist.append(rec)
            print(
                f"  [it={it:5d}] dist={dist:.3e} e={e_res:.2e} minNE={min_ne:+.2e}({n_viol}) "
                f"negM={neg_m:.3e} evZ={min_ez:+.2e} LB={lb_info['rigorous_LB']:.7f} ({rec['elapsed_s']:.1f}s)",
                flush=True,
            )
            if dist < 1e-8 and max(e_res, abs(min(0.0, min_ez))) < 1e-8:
                break
    return {
        "u": list(u),
        "target": target,
        "best_dist": best_dist,
        "best_rigorous_LB": best_lb,
        "best_info": best_info,
        "final": hist[-1],
        "history": hist,
        "elapsed_s": round(time.time() - t0, 2),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--u", type=str, required=True)
    ap.add_argument("--target", type=float, required=True)
    ap.add_argument("--max_iters", type=int, default=2500)
    ap.add_argument("--check_every", type=int, default=250)
    ap.add_argument("--out", type=str, required=True)
    args = ap.parse_args()
    u = tuple(int(x) for x in args.u.split(","))
    res = drs_theta_feas(7, u, args.target, args.max_iters, args.check_every)
    with open(args.out, "w", encoding="utf-8") as f:
        json.dump(res, f, indent=2, allow_nan=False)
    print(f"Saved {args.out}", flush=True)


if __name__ == "__main__":
    main()
