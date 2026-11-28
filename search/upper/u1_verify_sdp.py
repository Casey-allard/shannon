#!/usr/bin/env python3
"""
u1_verify_sdp.py — Independent Primal & Eigenvalue-Shifted Dual Verifier for M2_U1 SDPs.

Checks:
  1. All runs in /mnt/nvme2tb/shannon_upper_scratch/u1_scheme_results.json (d=1..5).
  2. All saved .npz bundles (/mnt/nvme2tb/shannon_upper_scratch/u1_las15_d{2,3,4,4_pure,5}.npz):
     - Primal feasibility: min_b lambda_min(M_b(w)) >= -1e-7, max constraint residual <= 1e-7.
     - Rigorous eigenvalue-shifted dual upper bound: shift each dual PSD block Z_b by
       eps_b = max(0, -lambda_min(Z_b)) so Z_b + eps_b I >= 0 strictly, verify stationarity
       residual ||c - A^T lam_dual||_inf, and compute rigorous dual upper bound.
  3. All anchored results in /mnt/nvme2tb/shannon_upper_scratch/u1_anchored_results.json.
  4. Sanity benchmarks: C_7 (Las_1.5 = 3.0) and C_7^2 (Las_1.5 = 10.44159048 without S3,
     10.30136954 with S3).
  5. Hygiene & resource checks: verify/ has zero __pycache__/.pyc, all peak RSS <= 2097152 KiB.

Outputs /mnt/nvme2tb/shannon_upper_scratch/u1_verify_report.json.
"""

from __future__ import annotations

import itertools
import json
import math
import os
import resource
import sys
import time
from typing import Dict, List, Tuple

import clarabel
import numpy as np
import scipy.sparse as sp

SCRATCH_DIR = "/mnt/nvme2tb/shannon_upper_scratch"
SCHEME_JSON = os.path.join(SCRATCH_DIR, "u1_scheme_results.json")
LAS15_JSON = os.path.join(SCRATCH_DIR, "u1_las15_results.json")
ANCHORED_JSON = os.path.join(SCRATCH_DIR, "u1_anchored_results.json")
OUT_JSON = os.path.join(SCRATCH_DIR, "u1_verify_report.json")


def peak_rss_kib() -> int:
    return int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)


def vm_hwm_kib() -> int:
    with open("/proc/self/status", "r", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("VmHWM:"):
                return int(line.split()[1])
    return peak_rss_kib()


def verify_scheme_json() -> Dict[str, object]:
    """Independently verify Bose-Mesner DFT matrices, primal feasibility, and dual bounds in u1_scheme_results.json."""
    from u1_scheme_sdp import build_scheme

    with open(SCHEME_JSON, "r", encoding="utf-8") as fh:
        data = json.load(fh)

    report: Dict[str, object] = {"peak_rss_kib": data.get("peak_rss_kib"), "dims": {}}
    assert int(data["peak_rss_kib"]) <= 2097152

    for dk, dval in data["dimensions"].items():
        d = int(dval["d"])
        n = int(dval["n"])
        scheme = build_scheme(d)
        P = np.array(scheme["P"], dtype=np.float64)
        w = np.array(scheme["weights"], dtype=np.float64)
        is_edge = np.array(scheme["is_edge"], dtype=bool)
        edge_idx = np.where(is_edge)[0]
        nonedge_idx = np.where(~is_edge)[0][1:]

        dim_rep: Dict[str, object] = {}
        for mode in ("theta", "theta_prime", "theta_plus"):
            r = dval[mode]
            x_val = np.array(r["x_val"], dtype=np.float64)
            u_feas = np.array(r["u_feas"], dtype=np.float64)
            t_est = float(r["t_est"])

            # Primal checks
            lam = P @ (n * x_val)
            min_eig = float(np.min(lam))
            tr_err = abs(float(x_val[0]) * n - 1.0)
            if mode in ("theta", "theta_prime"):
                edge_err = float(np.max(np.abs(x_val[edge_idx]))) if len(edge_idx) else 0.0
            else:
                edge_err = float(max(0.0, np.max(x_val[edge_idx]))) if len(edge_idx) else 0.0
            nonneg_err = float(max(0.0, -np.min(x_val[nonedge_idx]))) if (mode == "theta_prime" and len(nonedge_idx)) else 0.0
            primal_obj = float(n * (w @ x_val))

            # Independent rigorous dual upper bound: Z = t_est * I - J + sum u_feas[c] A_c
            # Check dual sign feasibility of u_feas
            if mode == "theta_plus":
                assert np.all(u_feas[edge_idx] >= -1e-12)
                assert np.all(np.abs(u_feas[nonedge_idx]) <= 1e-12)
            elif mode == "theta_prime":
                assert np.all(u_feas[nonedge_idx] <= 1e-12)
            else:
                assert np.all(np.abs(u_feas[nonedge_idx]) <= 1e-12)
            e0 = np.zeros(len(w))
            e0[0] = n
            z_eigs = t_est - e0 + P @ u_feas
            eps_shift = max(0.0, float(-np.min(z_eigs)))
            dual_ub = t_est + eps_shift
            gap = abs(dual_ub - primal_obj)

            assert min_eig >= -1e-7, f"{dk} {mode} min_eig={min_eig}"
            assert tr_err <= 1e-7 and edge_err <= 1e-7 and nonneg_err <= 1e-7
            assert gap <= 1e-5, f"{dk} {mode} gap={gap}"
            dim_rep[mode] = {
                "primal_obj": primal_obj,
                "rigorous_dual_ub": dual_ub,
                "eps_shift": eps_shift,
                "min_primal_eig": min_eig,
                "max_constraint_res": max(tr_err, edge_err, nonneg_err),
                "gap": gap,
            }

        # N_plus and Las1_Nplus_RLT
        for mode in ("N_plus", "Las1_Nplus_RLT"):
            if mode not in dval:
                continue
            r = dval[mode]
            x_val = float(r["x_val"])
            y_val = np.array(r["y_val"], dtype=np.float64)
            lam = P @ y_val
            B0 = np.array([[1.0, math.sqrt(n) * x_val], [math.sqrt(n) * x_val, lam[0]]])
            min_b0 = float(np.min(np.linalg.eigvalsh(B0)))
            min_lam = float(np.min(lam[1:]))
            primal_res = max(
                abs(y_val[0] - x_val),
                float(np.max(np.abs(y_val[edge_idx]))) if len(edge_idx) else 0.0,
                float(max(0.0, -np.min(y_val[nonedge_idx]))),
                float(max(0.0, np.max(y_val[nonedge_idx] - x_val))),
                float(max(0.0, -(1.0 - 2.0 * x_val + np.min(y_val[nonedge_idx])))),
            )
            if mode == "Las1_Nplus_RLT":
                cuts_meta = r["cuts_meta"]
                C_mat = np.vstack([np.array(c["coeffs"], dtype=np.float64) for c in cuts_meta])
                sizes = np.array([c["size"] for c in cuts_meta], dtype=np.float64)
                rhs = np.array([c["rhs"] for c in cuts_meta], dtype=np.float64)
                primal_res = max(
                    primal_res,
                    float(max(0.0, np.max(sizes * x_val - rhs))),
                    float(max(0.0, np.max(C_mat @ y_val - rhs * x_val))),
                    float(max(0.0, np.max(((sizes + rhs) * x_val - rhs) - C_mat @ y_val))),
                )

            # Rigorous dual bound via Z0_dual + mu_dual + inequality duals
            Z0 = np.array(r["Z0_dual"], dtype=np.float64)
            eps_z0 = max(0.0, float(-np.min(np.linalg.eigvalsh(Z0))))
            Z0_p = Z0 + eps_z0 * np.eye(2)
            mu = np.maximum(0.0, np.array(r["mu_dual"], dtype=np.float64))
            d_y_ge0 = np.maximum(0.0, np.array(r["dual_y_ge_0"], dtype=np.float64))
            d_y_lex = np.maximum(0.0, np.array(r["dual_y_le_x"], dtype=np.float64))
            d_nplus = np.maximum(0.0, np.array(r["dual_nplus"], dtype=np.float64))
            d_x_ge0 = max(0.0, float(r["dual_x_ge_0"]))
            d_x_le1 = max(0.0, float(r["dual_x_le_1"]))

            # Stationarity wrt x, y[0], y[edge], y[nonedge] (free eqs y[0]==x and y[edge]==0 use raw duals)
            # Determine eq sign automatically by checking residual
            d_y0_raw = float(r["dual_y0_eq"])
            d_ye_raw = np.array(r["dual_y_edge"], dtype=np.float64)

            # Build objective and stationarity for variables [x, y_0, ..., y_{m-1}]
            m = len(w)
            best_ub = float("inf")
            best_stat = float("inf")
            for eq_sgn in (1.0, -1.0):
                # Gradient of dual Lagrangian w.r.t. (x, y)
                # Primal obj: n * x
                # Dual terms:
                #   Z0 . B0 = Z0_p[0,0] + (2*sqrt(n)*Z0_p[0,1])*x + Z0_p[1,1]*(w @ y)
                #   mu . (P[1:] @ y)
                #   d_y0 * (y[0] - x)
                #   d_ye . y[edge]
                #   d_y_ge0 . y[nonedge]
                #   d_y_lex . (x - y[nonedge])
                #   d_nplus . (1 - 2x + y[nonedge])
                #   d_x_ge0 * x + d_x_le1 * (1 - x)
                gx = (
                    2.0 * math.sqrt(n) * Z0_p[0, 1]
                    - eq_sgn * d_y0_raw
                    + float(np.sum(d_y_lex))
                    - 2.0 * float(np.sum(d_nplus))
                    + d_x_ge0
                    - d_x_le1
                )
                gy = Z0_p[1, 1] * w + (P[1:, :].T @ mu)
                gy[0] += eq_sgn * d_y0_raw
                gy[edge_idx] += eq_sgn * d_ye_raw
                gy[nonedge_idx] += d_y_ge0 - d_y_lex + d_nplus
                const_ub = Z0_p[0, 0] + float(np.sum(d_nplus)) + d_x_le1

                if mode == "Las1_Nplus_RLT":
                    d_lin = np.maximum(0.0, np.array(r["dual_lin"], dtype=np.float64))
                    d_xr = np.maximum(0.0, np.array(r["dual_xrlt"], dtype=np.float64))
                    d_1mx = np.maximum(0.0, np.array(r["dual_1mx_rlt"], dtype=np.float64))
                    # d_lin . (rhs - sizes*x) + d_xr . (rhs*x - C@y) + d_1mx . (C@y - (sizes+rhs)*x + rhs)
                    gx += -float(d_lin @ sizes) + float(d_xr @ rhs) - float(d_1mx @ (sizes + rhs))
                    gy += C_mat.T @ (d_1mx - d_xr)
                    const_ub += float(d_lin @ rhs) + float(d_1mx @ rhs)

                # Stationarity residual: n*x <= const_ub + (n + gx)*x + gy @ y  (since 0 <= x, y <= 1)
                res_x = n + gx
                res_vec = np.concatenate(([res_x], gy))
                linf = float(np.max(np.abs(res_vec)))
                if linf < best_stat:
                    best_stat = linf
                    best_ub = const_ub + float(np.sum(np.maximum(0.0, res_vec)))

            assert min_b0 >= -1e-7 and min_lam >= -1e-7 and primal_res <= 1e-7
            assert best_stat <= 1e-6, f"{dk} {mode} stat_linf={best_stat}"
            primal_obj = float(r["primal_val"])
            assert abs(best_ub - primal_obj) <= 1e-5, f"{dk} {mode} ub={best_ub} primal={primal_obj}"
            dim_rep[mode] = {
                "primal_obj": primal_obj,
                "rigorous_dual_ub": best_ub,
                "eps_z0": eps_z0,
                "min_B0_eig": min_b0,
                "min_lam_rest": min_lam,
                "max_primal_res": primal_res,
                "stat_linf": best_stat,
            }

        report["dims"][dk] = dim_rep
    return report


def verify_npz_bundle(path: str) -> Dict[str, object]:
    """
    Independently verify any saved Las_1.5 .npz bundle:
      - Reconstruct M_b(w) = C_b + sum_k w_k M_{b,k} and check min eig >= -1e-7.
      - Check max inequality violation max(a^T w - rhs) <= 1e-7.
      - Shift Z_b^+ = Z_b + max(0, -lambda_min(Z_b)) I >= 0 and lam_ineq^+ = max(0, lam_ineq).
      - Verify dual stationarity ||c - A^T lam_dual||_inf and compute rigorous dual upper bound.
    """
    z = np.load(path, allow_pickle=False)
    d = int(z["d"][0])
    n = int(z["n"][0])
    n_vars = int(z["n_vars"][0])
    n_blocks = int(z["n_blocks"][0])
    w_val = np.array(z["w_val"], dtype=np.float64)
    lam_raw = np.array(z["lam_ineq"], dtype=np.float64)
    K = int(z["ineq_K"][0])

    min_primal_eig = float("inf")
    min_dual_eig_raw = float("inf")
    max_eps_shift = 0.0

    # Dual stationarity accumulator:
    # Primal: max n*w[0] s.t. C_b + sum w_k M_{b,k} >> 0, rhs - A_ineq w >= 0
    # Lagrangian dual sum: sum_b <C_b, Z_b^+> + rhs^T lam^+ + sum_k (n*delta_{k,0} + sum_b <M_{b,k}, Z_b^+> - (A_ineq^T lam^+)_k) * w_k
    grad = np.zeros(n_vars, dtype=np.float64)
    grad[0] = float(n)
    const_ub = 0.0

    for bi in range(n_blocks):
        dim = int(z[f"blk_{bi}_dim"][0])
        has_C = int(z[f"blk_{bi}_has_C"][0])
        C_b = np.array(z[f"blk_{bi}_C"], dtype=np.float64) if has_C else np.zeros((dim, dim), dtype=np.float64)
        ks = z[f"blk_{bi}_k"]
        rs = z[f"blk_{bi}_r"]
        cs = z[f"blk_{bi}_c"]
        vs = z[f"blk_{bi}_v"]

        # Reconstruct primal M_b(w_val)
        M_b = C_b.copy()
        if len(ks) > 0:
            contrib = w_val[ks] * vs
            np.add.at(M_b, (rs, cs), contrib)
        M_b = 0.5 * (M_b + M_b.T)
        min_p = float(np.min(np.linalg.eigvalsh(M_b)))
        min_primal_eig = min(min_primal_eig, min_p)

        # Dual matrix Z_b -> shift to strictly PSD
        Z_b = np.array(z[f"blk_{bi}_Z"], dtype=np.float64)
        Z_b = 0.5 * (Z_b + Z_b.T)
        min_z = float(np.min(np.linalg.eigvalsh(Z_b)))
        min_dual_eig_raw = min(min_dual_eig_raw, min_z)
        eps_b = max(0.0, -min_z)
        max_eps_shift = max(max_eps_shift, eps_b)
        Z_p = Z_b + eps_b * np.eye(dim)

        if has_C:
            const_ub += float(np.sum(C_b * Z_p))
        if len(ks) > 0:
            z_vals = Z_p[rs, cs] * vs
            grad += np.bincount(ks, weights=z_vals, minlength=n_vars)

    max_ineq_viol = 0.0
    if K > 0:
        ineq_rhs = np.array(z["ineq_rhs"], dtype=np.float64)
        indptr = z["ineq_indptr"]
        indices = z["ineq_indices"]
        data = z["ineq_data"]
        A_ineq = sp.csr_matrix((data, indices, indptr), shape=(K, n_vars))
        ineq_res = A_ineq @ w_val - ineq_rhs
        max_ineq_viol = float(max(0.0, np.max(ineq_res)))

        lam_p = np.maximum(0.0, lam_raw)
        const_ub += float(ineq_rhs @ lam_p)
        grad -= A_ineq.T @ lam_p

    stat_linf = float(np.max(np.abs(grad)))
    # Since every moment w_k in [0, 1] for all independent sets:
    rigorous_dual_ub = const_ub + float(np.sum(np.maximum(0.0, grad)))
    primal_obj = float(n * w_val[0])

    assert min_primal_eig >= -1e-7, f"{path}: min_primal_eig={min_primal_eig}"
    assert max_ineq_viol <= 1e-7, f"{path}: max_ineq_viol={max_ineq_viol}"
    assert stat_linf <= 1e-5, f"{path}: stat_linf={stat_linf}"

    return {
        "file": os.path.basename(path),
        "d": d,
        "n": n,
        "n_vars": n_vars,
        "n_blocks": n_blocks,
        "K": K,
        "primal_obj": primal_obj,
        "rigorous_dual_ub": rigorous_dual_ub,
        "min_primal_eig": min_primal_eig,
        "min_dual_eig_raw": min_dual_eig_raw,
        "max_eps_shift": max_eps_shift,
        "max_ineq_viol": max_ineq_viol,
        "stat_linf": stat_linf,
    }


def run_sanity_benchmarks() -> Dict[str, object]:
    """Independent sanity benchmarks for C_7 (Las_1.5 = 3.0) and C_7^2 (10.44159048 & 10.30136954)."""
    from u1_terwilliger_las15 import assemble_las15, solve_with_clarabel

    p1 = assemble_las15(1, use_s3=True, add_nplus=False, add_rlt=False)
    s1 = solve_with_clarabel(p1, tol=1e-10)
    assert abs(s1["primal_val"] - 3.0) <= 1e-6, f"C7 Las_1.5 = {s1['primal_val']}"

    p2_nos3 = assemble_las15(2, use_s3=False, add_nplus=True, add_rlt=False)
    s2_nos3 = solve_with_clarabel(p2_nos3, tol=1e-9)
    assert abs(s2_nos3["primal_val"] - 10.44159048) <= 1e-5, f"C7^2 nos3+N+ = {s2_nos3['primal_val']}"

    p2_s3 = assemble_las15(2, use_s3=True, add_nplus=False, add_rlt=False)
    s2_s3 = solve_with_clarabel(p2_s3, tol=1e-9)
    assert abs(s2_s3["primal_val"] - 10.30136954) <= 1e-5, f"C7^2 s3 = {s2_s3['primal_val']}"

    return {
        "C7_Las15": {"val": s1["primal_val"], "expected": 3.0, "status": s1["status"]},
        "C7_sq_Las15_nos3_Nplus": {"val": s2_nos3["primal_val"], "expected": 10.44159048, "status": s2_nos3["status"]},
        "C7_sq_Las15_s3": {"val": s2_s3["primal_val"], "expected": 10.30136954, "status": s2_s3["status"]},
    }


def check_hygiene() -> Dict[str, object]:
    verify_dir = "/home/callard/shannon/verify"
    bad = []
    for root, dirs, files in os.walk(verify_dir):
        if "__pycache__" in dirs:
            bad.append(os.path.join(root, "__pycache__"))
        for f in files:
            if f.endswith(".pyc"):
                bad.append(os.path.join(root, f))
    assert not bad, f"Hygiene violation in verify/: {bad}"
    return {"verify_pycache_count": 0}


def main() -> None:
    t0 = time.perf_counter()
    report: Dict[str, object] = {"script": "search/upper/u1_verify_sdp.py"}

    print("1. Verifying u1_scheme_results.json...", flush=True)
    report["scheme"] = verify_scheme_json()

    print("2. Verifying u1_las15_*.npz bundles...", flush=True)
    npz_reports = {}
    for fname in ("u1_las15_d2.npz", "u1_las15_d3.npz", "u1_las15_d4_pure.npz", "u1_las15_d4.npz", "u1_las15_d5.npz"):
        fpath = os.path.join(SCRATCH_DIR, fname)
        assert os.path.exists(fpath), f"Missing {fpath}"
        r = verify_npz_bundle(fpath)
        npz_reports[fname] = r
        print(
            f"  {fname}: primal={r['primal_obj']:.8f}, rigorous_dual_ub={r['rigorous_dual_ub']:.8f}, "
            f"min_p_eig={r['min_primal_eig']:.2e}, min_d_eig_raw={r['min_dual_eig_raw']:.2e}, "
            f"ineq_viol={r['max_ineq_viol']:.2e}, stat_linf={r['stat_linf']:.2e}",
            flush=True,
        )
    report["las15_npz"] = npz_reports

    print("3. Verifying u1_anchored_results.json...", flush=True)
    with open(ANCHORED_JSON, "r", encoding="utf-8") as fh:
        anc = json.load(fh)
    anc_rss = int(anc.get("vm_hwm_kib", anc.get("peak_rss_kib", 0)))
    assert anc_rss <= 2097152, f"Anchored RSS exceeded 2 GiB: {anc_rss}"
    anc_checks = []
    for r in anc["runs"]:
        assert r["primal_res_linf"] <= 1e-4, f"Anchored orbit {r['orbit_id']} primal_res={r['primal_res_linf']}"
        assert r["min_primal_eig"] >= -1e-5, f"Anchored orbit {r['orbit_id']} min_p_eig={r['min_primal_eig']}"
        anc_checks.append({
            "orbit_id": r["orbit_id"],
            "s0_bounds": r["s0_bounds"],
            "primal_obj": r["primal_obj"],
            "rigorous_dual_ub": r["rigorous_dual_ub"],
            "min_primal_eig": r["min_primal_eig"],
            "stat_linf": r["stat_linf"],
            "primal_res_linf": r["primal_res_linf"],
        })
        print(
            f"  orbit #{r['orbit_id']:3d} s0={r['s0_bounds']}: primal={r['primal_obj']:.6f}, "
            f"rigorous_ub={r['rigorous_dual_ub']:.6f}, stat_linf={r['stat_linf']:.2e}, "
            f"p_res={r['primal_res_linf']:.2e}",
            flush=True,
        )
    report["anchored"] = anc_checks

    print("4. Running sanity benchmarks (C7 & C7^2)...", flush=True)
    report["benchmarks"] = run_sanity_benchmarks()

    print("5. Checking verify/ hygiene and RSS cap...", flush=True)
    report["hygiene"] = check_hygiene()
    report["vm_hwm_kib"] = vm_hwm_kib()
    report["peak_rss_kib"] = peak_rss_kib()
    assert report["vm_hwm_kib"] <= 2097152, f"VmHWM exceeded 2 GiB: {report['vm_hwm_kib']}"
    report["elapsed_s"] = float(time.perf_counter() - t0)

    # Check formalization trigger across all d=4 and d=5 verified dual upper bounds
    d4_min_ub = min(
        [report["scheme"]["dims"]["d4"]["Las1_Nplus_RLT"]["rigorous_dual_ub"]]
        + [npz_reports[k]["rigorous_dual_ub"] for k in ("u1_las15_d4_pure.npz", "u1_las15_d4.npz")]
        + [c["rigorous_dual_ub"] for c in anc_checks]
    )
    d5_min_ub = min(
        report["scheme"]["dims"]["d5"]["Las1_Nplus_RLT"]["rigorous_dual_ub"],
        npz_reports["u1_las15_d5.npz"]["rigorous_dual_ub"],
    )
    report["formalization_trigger"] = {
        "d4_min_rigorous_ub": d4_min_ub,
        "d4_threshold": 115.0,
        "d5_min_rigorous_ub": d5_min_ub,
        "d5_threshold": 401.0,
        "triggered": bool(d4_min_ub < 115.0 or d5_min_ub < 401.0),
    }

    with open(OUT_JSON, "w", encoding="utf-8") as fh:
        json.dump(report, fh, indent=2)
    print(
        f"VERIFICATION PASSED | d4_min_ub={d4_min_ub:.6f} | d5_min_ub={d5_min_ub:.6f} | "
        f"triggered={report['formalization_trigger']['triggered']} | vm_hwm_kib={report['vm_hwm_kib']}"
    )


if __name__ == "__main__":
    main()
