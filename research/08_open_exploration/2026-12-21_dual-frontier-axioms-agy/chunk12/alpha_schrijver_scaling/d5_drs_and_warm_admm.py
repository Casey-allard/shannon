#!/usr/bin/env python3
"""Targeted C_7^5 \\ (N[0] U N[u]) DRS feasibility probes at t* = vartheta(C_7)^5 - 2
AND properly scaled ADMM (rho_init = 2500, optional warm-start from DRS) with
FULL raw witness saving and independent verification.

Why DRS first on d=5 (|V|=16,321)?
  - ADMM from z = I/|V| at rho=400 spends hundreds of iterations crawling from
    p=16,321 down to ~400.
  - DRS projects directly onto {tr=1, X_E=0, (X_NE>=0), sum(X)=t*} on iteration 1!
  - And ADMM with rho_init=2500 keeps ||j_hat/rho|| ~ 6.5 (matching d=4's optimal
    ratio!) and drops UB from 16,310 straight to ~400 in ~200 iterations!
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
from run_goal_b_d5 import install_fast_maps
from solvers import (
    certify_primal_shift,
    project_orbits_affine_ne,
    quick_primal_lb,
    rigorous_dual_ub,
    verify_dual_witness,
    verify_primal_witness,
    weighted_simplex_proj,
)
from sym_lib import ExactOrbitTransform, vartheta_cn


def run_drs_d5(trf: ExactOrbitTransform, target: float, enforce_ne: bool, max_iters: int, check_every: int, label: str) -> dict:
    t0 = time.time()
    n_d, n_e = trf.n_d, trf.n_e
    c_ne = trf.ne_counts
    c_ne_sum = float(np.sum(c_ne))
    target_ne = target - 1.0

    def proj_B(u: np.ndarray):
        g = trf.u_to_orbits(u)
        g_out = g.copy()
        tr = float(np.dot(trf.d_counts, g_out[:n_d]))
        g_out[:n_d] += (1.0 - tr) / float(trf.m)
        g_out[n_d : n_d + n_e] = 0.0
        if enforce_ne:
            g_out[n_d + n_e :] = weighted_simplex_proj(g_out[n_d + n_e :], c_ne, target_ne)
        else:
            s_ne = float(np.dot(c_ne, g_out[n_d + n_e :]))
            g_out[n_d + n_e :] -= (s_ne - target_ne) / c_ne_sum
        return trf.orbits_to_u(g_out), g_out

    # Start from uniform non-edge mass summing to target!
    g0 = np.zeros(trf.n_all, dtype=np.float64)
    g0[:n_d] = 1.0 / float(trf.m)
    g0[n_d + n_e :] = target_ne / c_ne_sum
    y = trf.orbits_to_u(g0)

    best_lb = -float("inf")
    best_g_z = None
    best_dist = float("inf")
    hist = []
    mode = "theta'" if enforce_ne else "theta"
    print(f"=== D5 DRS {mode} [{label}] target={target:.8f} (iters={max_iters}) ===", flush=True)
    for it in range(1, max_iters + 1):
        x, _ = trf.prox_psd(y, tr1=True)
        z, g_z = proj_B(2.0 * x - y)
        y = y + (z - x)
        if it % check_every == 0 or it == 1 or it == 10 or it == 50 or it == max_iters:
            dist = float(np.linalg.norm(x - z))
            g_x = trf.u_to_orbits(x)
            e_res = float(np.max(np.abs(g_x[n_d : n_d + n_e])))
            min_ne = float(np.min(g_x[n_d + n_e :]))
            n_viol = int(np.sum(g_x[n_d + n_e :] < -1e-7))
            neg_m = float(np.sum(c_ne * np.maximum(0.0, -g_x[n_d + n_e :])))
            sum_x = float(np.dot(trf.all_counts, g_x))
            min_ez, _ = trf.min_and_max_eig(z)
            lb = quick_primal_lb(trf, g_z, min_ez, enforce_ne=enforce_ne)
            if lb > best_lb:
                best_lb = lb
                best_g_z = g_z.copy()
            if dist < best_dist:
                best_dist = dist
            rec = {
                "iter": it, "dist": dist, "e_res": e_res, "min_ne": min_ne,
                "n_viol": n_viol, "neg_mass": neg_m, "sum_x": sum_x,
                "min_eig_z": float(min_ez), "rigorous_LB": lb,
                "elapsed_s": round(time.time() - t0, 2),
            }
            hist.append(rec)
            print(
                f"  [it={it:4d}] dist={dist:.3e} e={e_res:.2e} minNE={min_ne:+.2e}({n_viol}) "
                f"negM={neg_m:.3e} evZ={min_ez:+.2e} sumX={sum_x:.4f} LB={lb:.6f} ({rec['elapsed_s']:.1f}s)",
                flush=True,
            )
            if dist < 1e-8 and max(e_res, abs(min(0.0, min_ez))) < 1e-8:
                break

    cert_p = certify_primal_shift(trf, best_g_z, enforce_ne=enforce_ne)
    return {
        "label": label, "mode": mode, "target_sum": target,
        "best_dist": best_dist, "best_rigorous_LB": cert_p["rigorous_LB"],
        "certified_primal_residuals": {k: v for k, v in cert_p.items() if k != "g_tilde"},
        "final": hist[-1], "history": hist, "elapsed_s": round(time.time() - t0, 2),
        "witness_z_tilde_orbits": [float(v) for v in cert_p["g_tilde"]],
    }


def run_admm_d5(trf: ExactOrbitTransform, enforce_ne: bool, max_iters: int, rho: float, check_every: int, label: str, target_ref: float, init_g: np.ndarray | None = None) -> dict:
    t0 = time.time()
    n_d, n_e = trf.n_d, trf.n_e
    j_hat = trf.j_hat
    tot = trf.tot_vars
    alpha = 1.8

    if init_g is not None:
        z = trf.orbits_to_u(init_g)
    else:
        g0 = np.zeros(trf.n_all, dtype=np.float64)
        g0[:n_d] = 1.0 / float(trf.m)
        z = trf.orbits_to_u(g0)
    w = np.zeros(tot, dtype=np.float64)

    best_ub = float("inf")
    best_lb = -float("inf")
    best_w_e = None
    best_y_ne = None
    best_g_z = None
    hist = []
    mode = "theta'" if enforce_ne else "theta"
    print(f"=== D5 ADMM {mode} [{label}] rho={rho:.1f} iters={max_iters} ref={target_ref:.6f} ===", flush=True)
    for it in range(1, max_iters + 1):
        x, _ = trf.prox_psd(z - w + j_hat / rho, tr1=True)
        x_hat = alpha * x + (1.0 - alpha) * z
        z_prev = z
        g_in = trf.u_to_orbits(x_hat + w)
        g_z = project_orbits_affine_ne(trf, g_in, enforce_ne=enforce_ne)
        z = trf.orbits_to_u(g_z)
        w = w + (x_hat - z)
        if it % check_every == 0 or it == 1 or it == 50 or it == max_iters:
            dual_g = rho * trf.u_to_orbits(w)
            cert = rigorous_dual_ub(trf, dual_g, enforce_ne=enforce_ne)
            ub = cert["rigorous_UB"]
            min_ez, _ = trf.min_and_max_eig(z)
            lb = quick_primal_lb(trf, g_z, min_ez, enforce_ne=enforce_ne)
            g_x = trf.u_to_orbits(x)
            tr_x = float(np.dot(trf.d_counts, g_x[:n_d]))
            p_val = float(np.dot(j_hat, x)) / tr_x
            e_res = float(np.max(np.abs(g_x[n_d : n_d + n_e])))
            min_ne = float(np.min(g_x[n_d + n_e :]))
            n_viol = int(np.sum(g_x[n_d + n_e :] < -1e-7))
            rp = float(np.linalg.norm(x - z))
            rd = float(rho * np.linalg.norm(z - z_prev))
            if ub < best_ub:
                best_ub = ub
                best_w_e = cert["w_e"]
                best_y_ne = cert["y_ne"]
            if lb > best_lb:
                best_lb = lb
                best_g_z = g_z.copy()
            rec = {
                "iter": it, "p_val": p_val, "rigorous_UB": ub, "rigorous_LB": lb,
                "best_gap": best_ub - best_lb, "e_res": e_res, "min_ne": min_ne,
                "n_viol": n_viol, "min_eig_z": float(min_ez), "rp": rp, "rd": rd,
                "rho": float(rho), "y_max": cert["y_max"], "n_y_gt_1e3": cert["n_y_gt_1e3"],
                "sum_y_w": cert["sum_y_w"], "elapsed_s": round(time.time() - t0, 2),
            }
            hist.append(rec)
            print(
                f"  [it={it:4d}] p={p_val:.5f} UB={ub:.5f} LB={lb:.5f} e={e_res:.2e} "
                f"minNE={min_ne:+.2e}({n_viol}) evZ={min_ez:+.2e} rp={rp:.2e} rd={rd:.2e} "
                f"rho={rho:.0f} y>1e-3={cert['n_y_gt_1e3']} sumY={cert['sum_y_w']:.1f} ({rec['elapsed_s']:.1f}s)",
                flush=True,
            )
            if it >= 100 and it <= max_iters // 2:
                if rp > 10.0 * rd and rho < 1e6:
                    rho *= 2.0; w /= 2.0
                elif rd > 10.0 * rp and rho > 1.0:
                    rho /= 2.0; w *= 2.0
    cert_p = certify_primal_shift(trf, best_g_z, enforce_ne=enforce_ne)
    nz_y = np.nonzero(best_y_ne > 0.0)[0]
    return {
        "label": label, "mode": mode, "rho_final": float(rho),
        "best_rigorous_UB": float(best_ub), "best_rigorous_LB": float(cert_p["rigorous_LB"]),
        "UB_minus_ref": float(best_ub - target_ref),
        "certified_primal_residuals": {k: v for k, v in cert_p.items() if k != "g_tilde"},
        "final": hist[-1], "history": hist, "elapsed_s": round(time.time() - t0, 2),
        "witness_w_e": [float(v) for v in best_w_e],
        "witness_y_ne_nonzero": [[int(k), float(best_y_ne[k])] for k in nz_y],
        "witness_z_tilde_orbits": [float(v) for v in cert_p["g_tilde"]],
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", choices=["00003", "00002", "33333", "22222"], required=True)
    ap.add_argument("--mode", choices=["drs", "admm", "both"], default="both")
    ap.add_argument("--enforce_ne", action="store_true")
    ap.add_argument("--target", type=float, default=0.0)
    ap.add_argument("--drs_iters", type=int, default=400)
    ap.add_argument("--admm_iters", type=int, default=800)
    ap.add_argument("--rho", type=float, default=2500.0)
    ap.add_argument("--check_every", type=int, default=100)
    ap.add_argument("--out", type=str, required=True)
    args = ap.parse_args()
    u_map = {
        "00003": (0, 0, 0, 0, 3),
        "00002": (0, 0, 0, 0, 2),
        "33333": (3, 3, 3, 3, 3),
        "22222": (2, 2, 2, 2, 2),
    }
    v7 = vartheta_cn(7)
    ref = v7 ** 5 - 2.0
    target = args.target if args.target > 0 else ref
    trf = ExactOrbitTransform(7, ((0, 0, 0, 0, 0), u_map[args.tag]), verbose=True)
    fm_err = install_fast_maps(trf)
    print(f"  [FAST MAP {args.tag}] err={fm_err:.2e}", flush=True)
    out = {
        "tag": args.tag, "n": 7, "d": 5, "k_step": 2,
        "u": list(u_map[args.tag]), "v_d_minus_2": ref,
        "build": trf.build_stats, "fast_map_err": fm_err,
    }
    init_g = None
    if args.mode in ("drs", "both"):
        r_drs = run_drs_d5(trf, target, args.enforce_ne, args.drs_iters, args.check_every, f"D5_{args.tag}_{'tp' if args.enforce_ne else 't'}")
        out["drs"] = r_drs
        init_g = np.array(r_drs["witness_z_tilde_orbits"], dtype=np.float64)
        # Save checkpoint immediately!
        with open(args.out, "w", encoding="utf-8") as f:
            json.dump(out, f, allow_nan=False)
        print(f"  [CKPT {args.out}] DRS LB={r_drs['best_rigorous_LB']:.6f} dist={r_drs['best_dist']:.3e}", flush=True)
    if args.mode in ("admm", "both"):
        r_admm = run_admm_d5(trf, args.enforce_ne, args.admm_iters, args.rho, args.check_every, f"D5_{args.tag}_{'tp' if args.enforce_ne else 't'}", ref, init_g=init_g)
        out["admm"] = r_admm
        d_chk = verify_dual_witness(trf, r_admm["witness_w_e"], r_admm["witness_y_ne_nonzero"])
        p_chk = verify_primal_witness(trf, r_admm["witness_z_tilde_orbits"], args.enforce_ne)
        out["verified"] = {"dual_UB": d_chk["recomputed_UB"], "primal_LB": p_chk["recomputed_LB"], "dual": d_chk, "primal": p_chk}
        with open(args.out, "w", encoding="utf-8") as f:
            json.dump(out, f, allow_nan=False)
        print(f"=== SAVED {args.out} UB={d_chk['recomputed_UB']:.6f} LB={p_chk['recomputed_LB']:.6f} drop={d_chk['recomputed_UB']-ref:+.6f} ===", flush=True)


if __name__ == "__main__":
    main()
