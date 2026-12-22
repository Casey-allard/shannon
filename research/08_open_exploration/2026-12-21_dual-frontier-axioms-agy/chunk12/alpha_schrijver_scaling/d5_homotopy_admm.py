#!/usr/bin/env python3
"""Fast rho-homotopy ADMM for C_7^5 \\ (N[0] U N[u]) (|V| ~ 16,321).

Why homotopy?
  At rho = 400 or 1000, ||j_hat / rho|| >> 1 clamps x to J/|V| so UB crawls down
  linearly at ~0.026 * rho per iteration (650+ wasted iters at rho=1000!).
  Starting at rho = |V| (~16,321) keeps ||j_hat / rho|| = 1.0, plunging UB from
  16,321 straight to ~400 in ~50 iterations (verified 8-10x faster on C_7^3!).
  Then stepping rho down (16321 -> 3000 -> 800 -> 450) converges tightly at ~400.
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
)
from sym_lib import ExactOrbitTransform, vartheta_cn


def run_homotopy_admm(tag: str, u: tuple[int, ...], enforce_ne: bool, max_iters: int, check_every: int, out_path: str) -> dict:
    t0 = time.time()
    v7 = vartheta_cn(7)
    ref = v7 ** 5 - 2.0
    trf = ExactOrbitTransform(7, ((0, 0, 0, 0, 0), u), verbose=True)
    fm_err = install_fast_maps(trf)
    print(f"  [FAST MAP {tag}] err={fm_err:.2e}", flush=True)

    n_d, n_e = trf.n_d, trf.n_e
    j_hat = trf.j_hat
    tot = trf.tot_vars
    alpha = 1.8

    # UB-triggered rho homotopy: keep rho = |V| (actually check every 25 iters!)
    # until UB drops close to target ~400, then step smoothly down to 450!
    rho = float(trf.m)
    stage = 0  # 0: rho=|V| until UB<600; 1: rho=3000 until UB<450; 2: rho=1000 until UB<415; 3: rho=450
    ref_scale = ref  # ~399.94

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
    print(f"=== D5 HOMOTOPY ADMM {mode} [{tag}] rho0={rho:.0f} iters={max_iters} ref={ref:.6f} ===", flush=True)

    for it in range(1, max_iters + 1):
        x, _ = trf.prox_psd(z - w + j_hat / rho, tr1=True)
        x_hat = alpha * x + (1.0 - alpha) * z
        z_prev = z
        g_in = trf.u_to_orbits(x_hat + w)
        g_z = project_orbits_affine_ne(trf, g_in, enforce_ne=enforce_ne)
        z = trf.orbits_to_u(g_z)
        w = w + (x_hat - z)

        if it % check_every == 0 or it in (1, 25, 50, 75, 100) or it == max_iters:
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
                f"  [it={it:4d}] rho={rho:6.0f} p={p_val:.4f} UB={ub:.6f} LB={lb:.4f} "
                f"e={e_res:.2e} minNE={min_ne:+.2e}({n_viol}) evZ={min_ez:+.2e} "
                f"y>1e-3={cert['n_y_gt_1e3']} sumY={cert['sum_y_w']:.1f} ({rec['elapsed_s']:.1f}s)",
                flush=True,
            )
            # Save live checkpoint every check once UB < 600!
            if best_ub < 600.0 and (it % check_every == 0 or it == max_iters):
                cert_p = certify_primal_shift(trf, best_g_z, enforce_ne=enforce_ne)
                nz_y = np.nonzero(best_y_ne > 0.0)[0]
                ckpt = {
                    "tag": tag, "n": 7, "d": 5, "k_step": 2, "u": list(u),
                    "v_d_minus_2": ref, "build": trf.build_stats, "fast_map_err": fm_err,
                    "admm": {
                        "label": f"D5_HOMO_{tag}_{'tp' if enforce_ne else 't'}",
                        "mode": mode, "rho_final": float(rho),
                        "best_rigorous_UB": float(best_ub),
                        "best_rigorous_LB": float(cert_p["rigorous_LB"]),
                        "UB_minus_ref": float(best_ub - ref),
                        "certified_primal_residuals": {k: v for k, v in cert_p.items() if k != "g_tilde"},
                        "final": hist[-1], "history": hist, "elapsed_s": round(time.time() - t0, 2),
                        "witness_w_e": [float(v) for v in best_w_e],
                        "witness_y_ne_nonzero": [[int(k), float(best_y_ne[k])] for k in nz_y],
                        "witness_z_tilde_orbits": [float(v) for v in cert_p["g_tilde"]],
                    },
                }
                with open(out_path, "w", encoding="utf-8") as f:
                    json.dump(ckpt, f, allow_nan=False)

            # UB-triggered rho step-down (only after checking UB!)
            if stage == 0 and best_ub < 1.5 * ref_scale:
                rho_new = 3000.0; w *= (rho / rho_new); rho = rho_new; stage = 1
            elif stage == 1 and best_ub < 1.15 * ref_scale:
                rho_new = 1000.0; w *= (rho / rho_new); rho = rho_new; stage = 2
            elif stage == 2 and best_ub < 1.04 * ref_scale:
                rho_new = 450.0; w *= (rho / rho_new); rho = rho_new; stage = 3

    cert_p = certify_primal_shift(trf, best_g_z, enforce_ne=enforce_ne)
    nz_y = np.nonzero(best_y_ne > 0.0)[0]
    out = {
        "tag": tag, "n": 7, "d": 5, "k_step": 2, "u": list(u),
        "v_d_minus_2": ref, "build": trf.build_stats, "fast_map_err": fm_err,
        "admm": {
            "label": f"D5_HOMO_{tag}_{'tp' if enforce_ne else 't'}",
            "mode": mode, "rho_final": float(rho),
            "best_rigorous_UB": float(best_ub),
            "best_rigorous_LB": float(cert_p["rigorous_LB"]),
            "UB_minus_ref": float(best_ub - ref),
            "certified_primal_residuals": {k: v for k, v in cert_p.items() if k != "g_tilde"},
            "final": hist[-1], "history": hist, "elapsed_s": round(time.time() - t0, 2),
            "witness_w_e": [float(v) for v in best_w_e],
            "witness_y_ne_nonzero": [[int(k), float(best_y_ne[k])] for k in nz_y],
            "witness_z_tilde_orbits": [float(v) for v in cert_p["g_tilde"]],
        },
    }
    d_chk = verify_dual_witness(trf, out["admm"]["witness_w_e"], out["admm"]["witness_y_ne_nonzero"])
    p_chk = verify_primal_witness(trf, out["admm"]["witness_z_tilde_orbits"], enforce_ne)
    out["verified"] = {"dual_UB": d_chk["recomputed_UB"], "primal_LB": p_chk["recomputed_LB"], "dual": d_chk, "primal": p_chk}
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(out, f, allow_nan=False)
    print(f"=== SAVED {out_path} UB={d_chk['recomputed_UB']:.6f} LB={p_chk['recomputed_LB']:.6f} drop={d_chk['recomputed_UB']-ref:+.6f} ===", flush=True)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", choices=["00003", "00002", "33333", "22222"], required=True)
    ap.add_argument("--enforce_ne", action="store_true")
    ap.add_argument("--max_iters", type=int, default=600)
    ap.add_argument("--check_every", type=int, default=50)
    ap.add_argument("--out", type=str, required=True)
    args = ap.parse_args()
    u_map = {
        "00003": (0, 0, 0, 0, 3),
        "00002": (0, 0, 0, 0, 2),
        "33333": (3, 3, 3, 3, 3),
        "22222": (2, 2, 2, 2, 2),
    }
    run_homotopy_admm(args.tag, u_map[args.tag], args.enforce_ne, args.max_iters, args.check_every, args.out)


if __name__ == "__main__":
    main()
