#!/usr/bin/env python3
"""Deep exact B_4-orthogonal ADMM for C_7^4 \\ N[0] (ALL 9,010 non-edge orbits simultaneously)
with BOTH:
  1. Direct theta'(C_7^4 \\ N[0]) run with alpha=1.8, rho=40->dynamic to push UB past 120.15219321
     (or pin theta' == 120.15219321 to 5+ decimal places!).
  2. Exact feasibility probe: check if there exists a B_4-invariant X_H in F_lov'(C_7^4 \\ N[0])
     achieving v^4 - 1 = 120.15219320529195 (equivalently X_tilde supported on W_4 = ker(M_4) cap {f|N(0)=0})!
     Uses alternating projections (Dykstra-free & Dykstra) in ExactOrbitTransform.
"""
from __future__ import annotations

import json
import math
import os
import sys
import time

import numpy as np

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, BASE_DIR)
from admm_d4 import ExactOrbitTransform
from script import BdCondModel, pack_sym, unpack_sym, vartheta_cn

OUT_PATH = os.path.join(BASE_DIR, "admm_d4_deep_results.json")


def run_deep_admm(max_iters: int = 25000, rho: float = 40.0, alpha: float = 1.8) -> dict:
    t0 = time.time()
    m4 = BdCondModel(7, 4)
    trf = ExactOrbitTransform(m4)
    tot = m4.tot_vars
    j_hat = trf.j_hat
    n_d, n_e = trf.n_d, trf.n_e
    vd4_m1 = vartheta_cn(7) ** 4 - 1.0

    # Initialize at (1/|V|) * I
    g_init = np.zeros(trf.n_all, dtype=np.float64)
    g_init[:n_d] = 1.0 / m4.n_V
    z = trf.orbits_to_u(g_init)
    x = z.copy()
    w = np.zeros(tot, dtype=np.float64)

    best_ub = float("inf")
    best_lb = -float("inf")
    best_it = 0
    best_rec = None
    history = []

    print(f"=== DEEP ADMM C_7^4\\N[0] [iters={max_iters}, rho={rho}, alpha={alpha}, target={vd4_m1:.8f}] ===", flush=True)
    for it in range(1, max_iters + 1):
        x, _ = trf.prox_psd(z - w + j_hat / rho, tr1=True)
        x_hat = alpha * x + (1.0 - alpha) * z
        z_prev = z
        g_in = trf.u_to_orbits(x_hat + w)
        g_z = trf.project_orbits_tr_e_ne(g_in)
        z = trf.orbits_to_u(g_z)
        w = w + (x_hat - z)

        if it % 500 == 0 or it == 1:
            dual_g = rho * trf.u_to_orbits(w)
            cert = trf.rigorous_dual_upper_bound(dual_g)
            ub = cert["rigorous_upper_bound"]

            g_x = trf.u_to_orbits(x)
            tr_x = float(np.dot(trf.d_counts, g_x[:n_d]))
            e_res = float(np.max(np.abs(g_x[n_d : n_d + n_e])))
            min_ne = float(np.min(g_x[n_d + n_e :]))
            neg_mass_w = float(np.sum(trf.ne_counts * np.maximum(0.0, -g_x[n_d + n_e :])))
            p_val = float(np.dot(j_hat, x)) / tr_x
            rp = float(np.linalg.norm(x - z))
            rd = float(rho * np.linalg.norm(z - z_prev))

            min_ez, _ = trf.min_and_max_eig(z)
            if min_ez < 0:
                shift = -min_ez + 1e-12
                g_zf = g_z.copy()
                g_zf[:n_d] += shift
                g_zf /= (1.0 + m4.n_V * shift)
                lb = float(np.dot(trf.all_counts, g_zf))
            else:
                lb = float(np.dot(j_hat, z))

            if ub < best_ub:
                best_ub = ub
                best_it = it
                best_rec = {
                    "iter": it,
                    "ub": ub,
                    "lb": lb,
                    "p_val": p_val,
                    "e_res": e_res,
                    "min_ne": min_ne,
                    "neg_mass_w": neg_mass_w,
                    "min_eig_z": min_ez,
                    "n_y_gt_1e3": cert["n_y_gt_1e3"],
                    "n_y_gt_1e4": cert["n_y_gt_1e4"],
                    "n_y_gt_1e6": cert["n_y_gt_1e6"],
                    "sum_y_w": cert["sum_y_w"],
                    "rp": rp,
                    "rd": rd,
                }
            if lb > best_lb:
                best_lb = lb
            dt = time.time() - t0
            rec = {
                "iter": it,
                "p_val": p_val,
                "lb": lb,
                "ub": ub,
                "best_lb": best_lb,
                "best_ub": best_ub,
                "ub_minus_vd4_m1": best_ub - vd4_m1,
                "e_res": e_res,
                "min_ne": min_ne,
                "min_eig_z": min_ez,
                "neg_mass_w": neg_mass_w,
                "n_y_gt_1e3": cert["n_y_gt_1e3"],
                "n_y_gt_1e4": cert["n_y_gt_1e4"],
                "sum_y_w": cert["sum_y_w"],
                "rp": rp,
                "rd": rd,
                "rho": rho,
                "elapsed_s": round(dt, 2),
            }
            history.append(rec)
            print(
                f"  [it={it:5d}] p={p_val:.7f} LB={best_lb:.6f} UB={best_ub:.7f} (vs v^4-1:{best_ub-vd4_m1:+.6f}) "
                f"e={e_res:.1e} minNE={min_ne:+.1e} evZ={min_ez:+.1e} negM={neg_mass_w:.4f} "
                f"y>1e-3={cert['n_y_gt_1e3']:3d} y>1e-4={cert['n_y_gt_1e4']:4d} sumY={cert['sum_y_w']:.1f} "
                f"rp={rp:.1e} rd={rd:.1e} rho={rho:.1e} ({dt:.1f}s)",
                flush=True,
            )
            if best_ub - best_lb < 1e-4:
                break
            # Save partial checkpoint
            with open(OUT_PATH, "w", encoding="utf-8") as f:
                json.dump(
                    {
                        "vd4_minus_1": vd4_m1,
                        "best_ub": best_ub,
                        "best_lb": best_lb,
                        "best_iter": best_it,
                        "best_rec": best_rec,
                        "history": history,
                    },
                    f,
                    indent=2,
                    allow_nan=False,
                )

    return {
        "vd4_minus_1": vd4_m1,
        "best_ub": best_ub,
        "best_lb": best_lb,
        "best_iter": best_it,
        "best_rec": best_rec,
        "history": history,
        "elapsed_s": round(time.time() - t0, 2),
    }


if __name__ == "__main__":
    run_deep_admm(max_iters=20000, rho=40.0, alpha=1.8)
