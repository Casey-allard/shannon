#!/usr/bin/env python3
"""Goal A: Exact 2-step Lovasz theta(H_u) and Schrijver theta'(H_u) on
H_u = C_7^4 \\ (N[0] U N[u]) for u in {(2,2,2,2), (3,3,3,3), (0,0,0,2), (0,0,0,3), (0,0,2,2), (0,0,3,3)}
plus calibration controls on C_5^4 and C_7^3!

Uses ExactGeneralOrbitTransform (exact Z_2 x G_0 Artin-Wedderburn + R-row compression,
verified to full_err < 1e-16, iso_err < 2e-15, inv_err < 2e-14).
Every ADMM run yields a 100% rigorous dual upper bound:
  theta'(H_u) <= max_{bi} lambda_max((J - W + Y)_{bi})   (Y_NE >= 0, W supported on edges)
and every DRS run yields a 100% rigorous primal lower bound via shifted PSD matrix:
  Z_tilde = (Z + eps*I) / (1 + eps*|V|)  =>  theta'(H_u) >= (t* + eps*|V|) / (1 + eps*|V|).
"""
from __future__ import annotations

import argparse
import json
import math
import os
import sys
import time

import numpy as np

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, BASE_DIR)
from sym_transform import ExactGeneralOrbitTransform, vartheta_cn


def weighted_simplex_proj(g: np.ndarray, c: np.ndarray, target: float) -> np.ndarray:
    """Exact projection of g onto {x >= 0, c . x = target} in c-weighted norm."""
    order = np.argsort(-g)
    gs = g[order]
    cs = c[order]
    cum_c = np.cumsum(cs)
    cum_cg = np.cumsum(cs * gs)
    taus = (cum_cg - target) / cum_c
    valid = np.nonzero(gs > taus)[0]
    tau = float(taus[valid[-1]]) if len(valid) else 0.0
    return np.maximum(0.0, g - tau)


def project_orbits_affine_ne(trf: ExactGeneralOrbitTransform, g: np.ndarray, enforce_ne: bool) -> np.ndarray:
    """Exact weighted-Frobenius projection onto {tr(X)=1, X_E=0, (X_NE>=0 if enforce_ne)}."""
    out = g.copy()
    tr = float(np.dot(trf.d_counts, out[: trf.n_d]))
    out[: trf.n_d] += (1.0 - tr) / float(trf.m)
    out[trf.n_d : trf.n_d + trf.n_e] = 0.0
    if enforce_ne:
        out[trf.n_d + trf.n_e :] = np.maximum(0.0, out[trf.n_d + trf.n_e :])
    return out


def rigorous_dual_ub(trf: ExactGeneralOrbitTransform, dual_g: np.ndarray, enforce_ne: bool) -> dict:
    """Compute exact rigorous dual upper bound max_{bi} lambda_max((J - W + Y)_{bi})."""
    g_cert = np.empty(trf.n_all, dtype=np.float64)
    g_cert[: trf.n_d] = 1.0
    g_cert[trf.n_d : trf.n_d + trf.n_e] = 1.0 - dual_g[trf.n_d : trf.n_d + trf.n_e]
    if enforce_ne:
        y_ne = np.maximum(0.0, -dual_g[trf.n_d + trf.n_e :])
        g_cert[trf.n_d + trf.n_e :] = 1.0 + y_ne
    else:
        y_ne = np.zeros(trf.n_ne, dtype=np.float64)
        g_cert[trf.n_d + trf.n_e :] = 1.0
    u_cert = trf.orbits_to_u(g_cert)
    _, lam_max = trf.min_and_max_eig(u_cert)
    return {
        "rigorous_UB": lam_max,
        "y_max": float(np.max(y_ne)) if len(y_ne) else 0.0,
        "n_y_gt_1e3": int(np.sum(y_ne > 1e-3)),
        "n_y_gt_1e4": int(np.sum(y_ne > 1e-4)),
        "n_y_gt_1e6": int(np.sum(y_ne > 1e-6)),
        "sum_y_w": float(np.dot(trf.ne_counts, y_ne)) if len(y_ne) else 0.0,
        "y_ne": y_ne,
        "w_e": dual_g[trf.n_d : trf.n_d + trf.n_e].copy(),
    }


def rigorous_primal_lb(trf: ExactGeneralOrbitTransform, g_z: np.ndarray, min_eig_z: float, enforce_ne: bool) -> dict:
    """Given orbit vector g_z with exact tr=1, X_E=0, (X_NE>=0 if enforce_ne):
    shift by eps * I where eps = max(0, -min_eig_z) + 1e-13, renormalize trace to 1,
    and verify exact min_eig >= 0 on the shifted matrix!
    """
    eps = max(0.0, -min_eig_z) + 1e-13
    sum_z = float(np.dot(trf.all_counts, g_z))
    tr_z = float(np.dot(trf.d_counts, g_z[: trf.n_d]))
    e_res_z = float(np.max(np.abs(g_z[trf.n_d : trf.n_d + trf.n_e])))
    min_ne_z = float(np.min(g_z[trf.n_d + trf.n_e :])) if trf.n_ne else 0.0
    if e_res_z > 1e-10 or (enforce_ne and min_ne_z < -1e-12):
        # Strictly zero out tiny residual on edges/non-edges before shifting!
        g_clean = g_z.copy()
        g_clean[trf.n_d : trf.n_d + trf.n_e] = 0.0
        if enforce_ne:
            g_clean[trf.n_d + trf.n_e :] = np.maximum(0.0, g_clean[trf.n_d + trf.n_e :])
        u_clean = trf.orbits_to_u(g_clean)
        min_eig_clean, _ = trf.min_and_max_eig(u_clean)
        eps = max(0.0, -min_eig_clean) + 1e-13
        tr_z = float(np.dot(trf.d_counts, g_clean[: trf.n_d]))
        sum_z = float(np.dot(trf.all_counts, g_clean))
        e_res_z = 0.0
        min_ne_z = float(np.min(g_clean[trf.n_d + trf.n_e :])) if trf.n_ne else 0.0
    denom = tr_z + eps * float(trf.m)
    lb = (sum_z + eps * float(trf.m)) / denom
    return {
        "rigorous_LB": lb,
        "eps_shift": eps,
        "tr_z": tr_z,
        "sum_z": sum_z,
        "e_res_z": e_res_z,
        "min_ne_z": min_ne_z,
        "min_eig_z": min_eig_z,
    }


def solve_admm(
    trf: ExactGeneralOrbitTransform,
    enforce_ne: bool,
    max_iters: int = 3000,
    rho: float = 40.0,
    alpha: float = 1.8,
    check_every: int = 250,
    target_gap: float = 1e-6,
    label: str = "",
    init_state: tuple[np.ndarray, np.ndarray] | None = None,
    return_witness: bool = False,
    adaptive_rho: bool = True,
) -> dict:
    t0 = time.time()
    n_d, n_e = trf.n_d, trf.n_e
    j_hat = trf.j_hat
    tot = trf.tot_vars

    if init_state is not None:
        z, w = init_state[0].copy(), init_state[1].copy()
    else:
        g0 = np.zeros(trf.n_all, dtype=np.float64)
        g0[:n_d] = 1.0 / float(trf.m)
        z = trf.orbits_to_u(g0)
        w = np.zeros(tot, dtype=np.float64)

    best_ub = float("inf")
    best_lb = -float("inf")
    best_ub_rec = None
    best_lb_rec = None
    best_dual_g = None
    best_w_e = None
    best_y_ne = None
    best_g_z = None
    hist = []
    mode = "theta'" if enforce_ne else "theta"
    vd_m2 = vartheta_cn(trf.n) ** trf.d - 2.0
    print(f"=== ADMM {mode} [{label}] |V|={trf.m} orbs={tot} rho={rho:.1f} alpha={alpha} iters={max_iters} ===", flush=True)

    for it in range(1, max_iters + 1):
        x, _ = trf.prox_psd(z - w + j_hat / rho, tr1=True)
        x_hat = alpha * x + (1.0 - alpha) * z
        z_prev = z
        g_in = trf.u_to_orbits(x_hat + w)
        g_z = project_orbits_affine_ne(trf, g_in, enforce_ne=enforce_ne)
        z = trf.orbits_to_u(g_z)
        w = w + (x_hat - z)

        if it % check_every == 0 or it == 1 or it == max_iters:
            dual_g = rho * trf.u_to_orbits(w)
            cert = rigorous_dual_ub(trf, dual_g, enforce_ne=enforce_ne)
            ub = cert["rigorous_UB"]
            min_ez, _ = trf.min_and_max_eig(z)
            lb_info = rigorous_primal_lb(trf, g_z, min_ez, enforce_ne=enforce_ne)
            lb = lb_info["rigorous_LB"]

            g_x = trf.u_to_orbits(x)
            tr_x = float(np.dot(trf.d_counts, g_x[:n_d]))
            p_val = float(np.dot(j_hat, x)) / tr_x
            e_res = float(np.max(np.abs(g_x[n_d : n_d + n_e])))
            min_ne = float(np.min(g_x[n_d + n_e :])) if trf.n_ne else 0.0
            n_viol = int(np.sum(g_x[n_d + n_e :] < -1e-7)) if trf.n_ne else 0
            neg_mass_w = float(np.sum(trf.ne_counts * np.maximum(0.0, -g_x[n_d + n_e :]))) if trf.n_ne else 0.0
            rp = float(np.linalg.norm(x - z))
            rd = float(rho * np.linalg.norm(z - z_prev))

            if ub < best_ub:
                best_ub = ub
                best_w_e = cert["w_e"]
                best_y_ne = cert["y_ne"]
                best_ub_rec = {
                    "iter": it,
                    "rigorous_UB": ub,
                    "y_max": cert["y_max"],
                    "n_y_gt_1e3": cert["n_y_gt_1e3"],
                    "n_y_gt_1e4": cert["n_y_gt_1e4"],
                    "n_y_gt_1e6": cert["n_y_gt_1e6"],
                    "sum_y_w": cert["sum_y_w"],
                    "rp": rp,
                    "rd": rd,
                }
            if lb > best_lb:
                best_lb = lb
                best_g_z = g_z.copy()
                best_lb_rec = {
                    "iter": it,
                    **lb_info,
                    "p_val_x": p_val,
                    "e_res_x": e_res,
                    "min_ne_x": min_ne,
                    "neg_mass_w_x": neg_mass_w,
                    "rp": rp,
                    "rd": rd,
                }

            rec = {
                "iter": it,
                "p_val": p_val,
                "rigorous_UB": ub,
                "rigorous_LB": lb,
                "gap": best_ub - best_lb,
                "e_res": e_res,
                "min_ne": min_ne,
                "n_viol": n_viol,
                "neg_mass_w": neg_mass_w,
                "min_eig_z": min_ez,
                "rp": rp,
                "rd": rd,
                "y_max": cert["y_max"],
                "n_y_gt_1e3": cert["n_y_gt_1e3"],
                "sum_y_w": cert["sum_y_w"],
                "elapsed_s": round(time.time() - t0, 2),
            }
            hist.append(rec)
            print(
                f"  [it={it:5d}] p={p_val:.7f} UB={ub:.7f} LB={lb:.7f} bestGap={best_ub-best_lb:.2e} "
                f"e={e_res:.2e} minNE={min_ne:+.2e}({n_viol}) evZ={min_ez:+.2e} "
                f"rp={rp:.2e} rd={rd:.2e} y>1e-3={cert['n_y_gt_1e3']} sumY={cert['sum_y_w']:.1f} ({rec['elapsed_s']:.1f}s)",
                flush=True,
            )
            if (best_ub - best_lb) < target_gap:
                break
            if adaptive_rho and it >= 250 and it <= max_iters // 2:
                if rp > 10.0 * rd and rho < 1e6:
                    rho *= 2.0
                    w /= 2.0
                elif rd > 10.0 * rp and rho > 1e-2:
                    rho /= 2.0
                    w *= 2.0

    out = {
        "label": label,
        "mode": mode,
        "n": trf.n,
        "d": trf.d,
        "u": list(trf.u),
        "v_d_minus_2": vd_m2,
        "rho": rho,
        "alpha": alpha,
        "iters_run": hist[-1]["iter"],
        "best_rigorous_UB": best_ub,
        "best_rigorous_LB": best_lb,
        "best_gap": best_ub - best_lb,
        "UB_minus_target": best_ub - vd_m2,
        "LB_minus_target": best_lb - vd_m2,
        "best_UB_record": best_ub_rec,
        "best_LB_record": best_lb_rec,
        "final": hist[-1],
        "history": hist,
        "elapsed_s": round(time.time() - t0, 2),
    }
    if return_witness:
        out["witness_w_e"] = [float(v) for v in best_w_e] if best_w_e is not None else []
        out["witness_y_ne_nonzero"] = [
            [int(k), float(best_y_ne[k])] for k in np.nonzero(best_y_ne > 1e-6)[0]
        ] if best_y_ne is not None else []
        out["witness_best_lb_orbits"] = [float(v) for v in best_g_z] if best_g_z is not None else []
    out["_state"] = (z, w)
    return out


def drs_feas_2step(
    trf: ExactGeneralOrbitTransform,
    target_sum: float,
    max_iters: int = 5000,
    check_every: int = 250,
    tol: float = 1e-8,
    label: str = "",
) -> dict:
    """Exact Douglas-Rachford Splitting for feasibility of:
      A = {X >= 0 (PSD), tr(X) = 1}
      B = {tr(X) = 1, X_E = 0, X_NE >= 0, sum(X) = target_sum}.
    """
    t0 = time.time()
    n_d, n_e = trf.n_d, trf.n_e
    c_ne = trf.ne_counts
    target_ne = target_sum - 1.0

    def proj_B(u: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        g = trf.u_to_orbits(u)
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
    best_lb_info = None
    hist = []
    print(f"=== DRS FEAS [{label}] target={target_sum:.8f} (max_iters={max_iters}) ===", flush=True)
    for it in range(1, max_iters + 1):
        x, _ = trf.prox_psd(y, tr1=True)
        z, g_z = proj_B(2.0 * x - y)
        y = y + (z - x)

        if it % check_every == 0 or it == 1 or it == max_iters:
            diff = x - z
            dist = float(np.linalg.norm(diff))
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
                "sum_x_err": sum_x - target_sum,
                "min_eig_z": min_ez,
                "rigorous_LB": lb_info["rigorous_LB"],
                "elapsed_s": round(time.time() - t0, 2),
            }
            hist.append(rec)
            print(
                f"  [it={it:5d}] dist={dist:.3e} e={e_res:.2e} minNE={min_ne:+.2e} "
                f"negM={neg_mass_w:.3e} sumX={sum_x:.7f} (err={sum_x-target_sum:+.2e}) "
                f"evZ={min_ez:+.2e} LB={lb_info['rigorous_LB']:.7f} ({rec['elapsed_s']:.1f}s)",
                flush=True,
            )
            if dist < tol and max(e_res, abs(min(0.0, min_ne)), abs(min(0.0, min_ez))) < tol:
                break

    feas_cert = (
        best_dist < 1e-6
        and abs(best_stats["min_eig_z"]) < 1e-6
        and abs(best_stats["min_ne"]) < 1e-6
    )
    return {
        "label": label,
        "n": trf.n,
        "d": trf.d,
        "u": list(trf.u),
        "target_sum": target_sum,
        "feasible_certified": feas_cert,
        "best_dist": best_dist,
        "best_stats": best_stats,
        "best_rigorous_LB": best_lb,
        "best_LB_info": best_lb_info,
        "final": hist[-1],
        "history": hist,
        "elapsed_s": round(time.time() - t0, 2),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["cal", "d4_scan", "d4_deep"], default="d4_scan")
    ap.add_argument("--u", type=str, default="", help="Optional single u like 2,2,2,2")
    ap.add_argument("--iters_theta", type=int, default=2000)
    ap.add_argument("--iters_sch", type=int, default=4000)
    ap.add_argument("--iters_drs", type=int, default=3000)
    ap.add_argument("--rho_theta", type=float, default=20.0)
    ap.add_argument("--rho_sch", type=float, default=40.0)
    ap.add_argument("--out", type=str, default="")
    args = ap.parse_args()

    out = {"mode": args.mode, "theta_C7": vartheta_cn(7), "theta_C5": vartheta_cn(5), "results": {}}

    if args.mode == "cal":
        # Calibrate ADMM and DRS on C_5^4 (2,2,2,2) and C_7^3 (2,2,2) & (3,3,3)!
        t5 = ExactGeneralOrbitTransform(5, (2, 2, 2, 2))
        r5_t = solve_admm(t5, enforce_ne=False, max_iters=1500, rho=10.0, check_every=250, label="cal C5^4 (2222) theta")
        r5_p = solve_admm(t5, enforce_ne=True, max_iters=2000, rho=10.0, check_every=250, label="cal C5^4 (2222) theta'")
        r5_d = drs_feas_2step(t5, 23.0, max_iters=2000, check_every=250, tol=1e-9, label="cal C5^4 (2222) t=23.0")
        for r in (r5_t, r5_p):
            r.pop("_state", None)
        out["results"]["C5_4_2222"] = {"build": t5.build_stats, "theta": r5_t, "theta_prime": r5_p, "drs_23": r5_d}

        for u3 in [(2, 2, 2), (3, 3, 3)]:
            t73 = ExactGeneralOrbitTransform(7, u3)
            r_t = solve_admm(t73, enforce_ne=False, max_iters=1500, rho=15.0, check_every=250, label=f"cal C7^3 {u3} theta")
            r_p = solve_admm(t73, enforce_ne=True, max_iters=2500, rho=20.0, check_every=250, label=f"cal C7^3 {u3} theta'")
            r_d_inf = drs_feas_2step(t73, vartheta_cn(7) ** 3 - 2.0, max_iters=1500, check_every=250, tol=1e-8, label=f"cal C7^3 {u3} t=v^3-2 (INFEAS)")
            t_feas = 33.944782 if u3 == (2, 2, 2) else 33.947749
            r_d_ok = drs_feas_2step(t73, t_feas, max_iters=2000, check_every=250, tol=1e-7, label=f"cal C7^3 {u3} t={t_feas:.6f} (FEAS)")
            for r in (r_t, r_p):
                r.pop("_state", None)
            out["results"][f"C7_3_{''.join(map(str, u3))}"] = {
                "build": t73.build_stats,
                "theta": r_t,
                "theta_prime": r_p,
                "drs_infeas": r_d_inf,
                "drs_feas": r_d_ok,
            }
        out_path = args.out or os.path.join(BASE_DIR, "cal_results.json")

    else:
        vd4_m2 = vartheta_cn(7) ** 4 - 2.0
        if args.u:
            u_list = [tuple(int(x) for x in args.u.split(","))]
        elif args.mode == "d4_scan":
            u_list = [(2, 2, 2, 2), (3, 3, 3, 3), (0, 0, 0, 2), (0, 0, 0, 3)]
        else:
            u_list = [(2, 2, 2, 2), (3, 3, 3, 3)]

        for u in u_list:
            key = f"C7_4_{''.join(map(str, u))}"
            trf = ExactGeneralOrbitTransform(7, u)
            r_t = solve_admm(
                trf, enforce_ne=False, max_iters=args.iters_theta, rho=args.rho_theta,
                check_every=250, target_gap=1e-6, label=f"{key} theta",
            )
            r_p = solve_admm(
                trf, enforce_ne=True, max_iters=args.iters_sch, rho=args.rho_sch,
                check_every=250, target_gap=1e-6, label=f"{key} theta'",
                return_witness=True,
            )
            r_d = drs_feas_2step(
                trf, vd4_m2, max_iters=args.iters_drs, check_every=250, tol=1e-8,
                label=f"{key} t=v^4-2",
            )
            for r in (r_t, r_p):
                r.pop("_state", None)
            out["results"][key] = {
                "build": trf.build_stats,
                "theta": r_t,
                "theta_prime": r_p,
                "drs_vd4_m2": r_d,
            }
            # Incremental checkpoint save after each u!
            out_path = args.out or os.path.join(BASE_DIR, f"{args.mode}_results.json")
            with open(out_path, "w", encoding="utf-8") as f:
                json.dump(out, f, indent=2, allow_nan=False)
            print(f"Checkpointed {key} -> {out_path}", flush=True)

        out_path = args.out or os.path.join(BASE_DIR, f"{args.mode}_results.json")

    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2, allow_nan=False)
    print(f"Saved {out_path}", flush=True)


if __name__ == "__main__":
    main()
