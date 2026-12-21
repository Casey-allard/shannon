#!/usr/bin/env python3
"""qd-p2-w03 step 4: repair Gc / polished seeds to exact PSD + equal-sum,
add tiny PD regularization, pack into exact-sum POVM parameters."""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import w03lib as L

DELTA = 1e-9


def main():
    report = {"agent": "qd-p2-w03", "step": "prepare_seeds", "delta": DELTA}
    seeds = {}
    for d in (4, 5, 6):
        z = np.load(L.ARRAYS / f"gc_d{d}_r{d*d}.npz")
        seeds[f"gc_d{d}"] = (np.asarray(z["rho"], dtype=np.complex128),
                             np.asarray(z["betas"], dtype=np.complex128))
    for d in (4, 5, 6):
        z = np.load(L.W06_ARRAYS / f"polished_d{d}.npz")
        seeds[f"polished_d{d}"] = (np.asarray(z["rho"], dtype=np.complex128),
                                   np.asarray(z["betas"], dtype=np.complex128))
    report["seeds"] = {}
    for name, (rho0, b0) in seeds.items():
        t0 = time.time()
        r = b0.shape[2]
        dyk = 14 if name.startswith("gc") else 8
        rho_r, b_r = L.repair_seed(rho0, b0, dykstra_iters=dyk, delta=DELTA)
        trep = time.time() - t0
        fm_rep = L.fast_metrics(b_r)
        dm_rep = L.diag_metrics(b_r, rho_r)
        P = L.ExactSumPOVM(11, r)
        t0 = time.time()
        p, info, U = P.pack_betas(b_r, rho_r)
        tpack = time.time() - t0
        t0 = time.time()
        F, g, fw = P.objective_grad(p, True)
        teval = time.time() - t0
        brec = fw["beta"]
        brot = np.einsum("ab,iubc,cd->iuad", U.conj().T, b_r, U, optimize=True)
        rec_err = float(np.max(np.abs(brec - brot)))
        fm_p = L.fast_metrics(brec)
        dm_p = L.diag_metrics(brec, np.diag(fw["lam"]).astype(np.complex128))
        # absolute metric after rotating back to original frame
        b_orig = np.einsum("ab,iubc,cd->iuad", U, brec, U.conj().T, optimize=True)
        rho_orig = U @ np.diag(fw["lam"]) @ U.conj().T
        fm_o = L.fast_metrics(b_orig)
        npz = L.ARRAYS / f"seed_{name}.npz"
        np.savez_compressed(npz, p=p.astype(np.float64), U=U.astype(np.complex128),
                            rho_reg=rho_r.astype(np.complex128),
                            betas_reg=b_r.astype(np.complex128),
                            rho_rep=rho0.astype(np.complex128),
                            betas_rep=b0.astype(np.complex128))
        rec = {
            "r": r, "n_params": P.n,
            "repair_seconds": round(trep, 2), "pack_seconds": round(tpack, 2),
            "eval_seconds": round(teval, 2),
            "fm_after_repair": fm_rep, "diag_after_repair": dm_rep,
            "pack_info": info,
            "F_from_p": F,
            "F_after_repair": fm_rep["F"],
            "cross_from_p": fm_p["cross_product_fro_max"],
            "cross_after_repair": fm_rep["cross_product_fro_max"],
            "sum_after_repair": fm_rep["sum_residual"],
            "sum_from_p": fm_p["sum_residual"],
            "cross_orig_frame_from_p": fm_o["cross_product_fro_max"],
            "sum_orig_frame_from_p": fm_o["sum_residual"],
            "forward_beta_vs_rotated_seed_maxabs": rec_err,
            "grad_norm": float(np.linalg.norm(g)),
            "grad_maxabs": float(np.max(np.abs(g))),
            "grad_norm_over_F": float(np.linalg.norm(g) / max(F, 1e-300)),
            "rho_min_eig_reg": float(np.linalg.eigvalsh(rho_r).min()),
            "beta_min_eig_reg": float(np.linalg.eigvalsh(L.herm(b_r)).min()),
            "seed_npz": str(npz),
            "seed_npz_sha256": L.sha256_file(npz),
        }
        report["seeds"][name] = rec
        print(f"{name} r={r}: F={F:.6e} cross={fm_p['cross_product_fro_max']:.6e} "
              f"grad|.|={rec['grad_norm']:.3e} rel={rec['grad_norm_over_F']:.3e} "
              f"rep_err={rec_err:.2e} rho_min={rec['rho_min_eig_reg']:.2e} "
              f"pack={tpack:.1f}s eval={teval:.2f}s", flush=True)
    L.write_json(L.REPORTS / "s04_prepare_seeds.json", report)


if __name__ == "__main__":
    main()
