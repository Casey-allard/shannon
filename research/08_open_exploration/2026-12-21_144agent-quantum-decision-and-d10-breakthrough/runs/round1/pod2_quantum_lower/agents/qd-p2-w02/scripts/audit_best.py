#!/usr/bin/env python3
"""Independent audit of all saved best arrays with PRIOR/common/c7sq.py.

For each d=4,5,6 loads outputs/best/rlbfgs_d{d}_best.npz, calls the shared
read-only `verify_ensemble(rho, betas)`, records residual metric, cross-product
Frobenius max, sum residual, min eig rho/beta, PSD flags, traces, file hashes and
array hashes.  Also checks the non-uniform rho (distinct from I/r), and reports
explicitly whether any candidate is a <1e-12 numeric feasible witness.
"""
from __future__ import annotations

import time

import numpy as np

import common_paths as CP
import engine as E


def main():
    out = {"agent": "qd-p2-w02", "verifier": str(CP.COMMON),
           "verifier_sha256": CP.sha_file(CP.COMMON),
           "threshold": 1e-12,
           "candidates": {}}
    us = np.array([u for u in range(CP.NV) for w in range(CP.NV)
                   if CP.M[u, w] > 0], dtype=int)
    vs = np.array([w for u in range(CP.NV) for w in range(CP.NV)
                   if CP.M[u, w] > 0], dtype=int)
    best_names = {4: "rlbfgs_d4_best", 5: "rlbfgs_d5_best",
                  6: "rlbfgs_d6_best", 7: "rlbfgs_d7_r49_best"}
    for d, base in best_names.items():
        path = CP.OUT / "best" / f"{base}.npz"
        arrpath = CP.OUT / "best" / f"{base}_arrays.npz"
        if not path.exists():
            print(f"d={d}: missing {path.name}, skipped")
            continue
        z = np.load(path)
        rho = np.asarray(z["rho"], dtype=np.complex128)
        betas = np.asarray(z["betas"], dtype=np.complex128)
        z2 = np.load(arrpath)
        assert np.max(np.abs(z2["rho"] - rho)) == 0.0
        assert np.max(np.abs(z2["betas"] - betas)) == 0.0
        t = time.time()
        v = CP.c7sq.verify_ensemble(rho, betas)
        dt = time.time() - t
        rho_h = 0.5 * (rho + rho.conj().T)
        evr = np.linalg.eigvalsh(rho_h)
        evb = np.linalg.eigvalsh(0.5 * (betas + betas.conj().swapaxes(-1, -2)))
        # residual distribution over all ordered confusable pairs / message pairs
        vals = []
        for i in range(11):
            for j in range(i + 1, 11):
                P = betas[i][us] @ betas[j][vs]
                vals.append(np.linalg.norm(P, axis=(1, 2)))
        vals = np.concatenate(vals)
        # non-uniformity of rho
        nonuniform = float(np.max(np.abs(rho - np.eye(rho.shape[0]) / rho.shape[0])))
        # state consistency if L, Vs present
        state_cons = None
        if "L" in z.files and "Vs" in z.files:
            L = z["L"]
            Vs = z["Vs"]
            rho_from_L = L @ L.conj().T
            F_e, mc_e, gL_e, gVs_e, b_e = E.obj_grad(L, Vs, need_mc=True)
            gnorm_e = float(np.sqrt(np.linalg.norm(gL_e) ** 2
                                    + np.linalg.norm(gVs_e) ** 2))
            state_cons = {
                "rho_vs_LLdag_max_abs": float(np.max(np.abs(rho - rho_from_L))),
                "betas_vs_engine_max_abs": float(np.max(np.abs(betas - b_e))),
                "L_fro": float(np.linalg.norm(L)),
                "stiefel_max_err": float(max(E.v_stiefel_residual(Vs[i])
                                             for i in range(Vs.shape[0]))),
                "F_engine": float(F_e),
                "mc_engine": float(mc_e),
                "grad_norm_engine": gnorm_e,
            }
        rec = {
            "d": int(d), "r": int(d * d),
            "npz": str(path.relative_to(CP.AGENT)),
            "npz_sha256": CP.sha_file(path),
            "arrays_npz": str(arrpath.relative_to(CP.AGENT)),
            "arrays_npz_sha256": CP.sha_file(arrpath),
            "rho_hash": CP.c7sq.hash_array(rho),
            "betas_hash": CP.c7sq.hash_array(betas),
            "verify_ensemble": v,
            "verify_seconds": round(dt, 2),
            "rho_eig_min": float(evr[0]),
            "rho_eig_max": float(evr[-1]),
            "rho_trace": float(np.trace(rho_h).real),
            "beta_eig_min": float(evb.min()),
            "beta_eig_max": float(evb.max()),
            "cross_fro_distribution": {
                "n": int(vals.size),
                "min": float(vals.min()),
                "median": float(np.median(vals)),
                "max": float(vals.max()),
                "p99": float(np.percentile(vals, 99)),
            },
            "nonuniformity_max_abs_rho_minus_I_over_r": nonuniform,
            "rho_is_uniform_I_over_r": bool(nonuniform < 1e-6),
            "state_consistency": state_cons,
            "is_exact_m11_witness": bool(v["feasible_numeric_1e-12"]
                                         and v["residual_metric"] < 1e-12),
            "status": "numerical near-candidate only (NOT a code/certificate)"
                      if v["residual_metric"] >= 1e-12 else "candidate <1e-12 (needs exact lift)",
        }
        out["candidates"][str(d)] = rec
        print(f"d={d}: residual_metric={v['residual_metric']:.6e} cross={v['cross_product_fro_max']:.6e} "
              f"sum_res={v['sum_residual']:.2e} mineig_beta={v['min_eig_beta']:.3e} "
              f"mineig_rho={v['min_eig_rho']:.3e} rho_nonuniform={nonuniform:.3e} "
              f"witness={rec['is_exact_m11_witness']}", flush=True)
    CP.write_json(CP.OUT / "best_audit.json", out)
    print("wrote outputs/best_audit.json")


if __name__ == "__main__":
    main()
