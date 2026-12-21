#!/usr/bin/env python3
"""qd-p2-w03 step 6: reconstruct final arrays from an L-BFGS checkpoint and
independently verify them with common/c7sq.verify_ensemble."""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import w03lib as L


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ckpt", required=True, help="path to ckpt_*.npz")
    ap.add_argument("--tag", required=True)
    ap.add_argument("--seed", default=None)
    args = ap.parse_args()
    ck = np.load(args.ckpt)
    p = np.asarray(ck["p"], dtype=np.float64)
    U = np.asarray(ck["U"], dtype=np.complex128)
    r = U.shape[0]
    P = L.ExactSumPOVM(11, r)
    fw = P.forward(p)
    beta_rot = fw["beta"]
    rho_rot = np.diag(fw["lam"]).astype(np.complex128)
    beta = L.herm(np.einsum("ab,iubc,cd->iuad", U, beta_rot, U.conj().T, optimize=True))
    rho = L.herm(U @ rho_rot @ U.conj().T)
    fm = L.fast_metrics(beta)
    dm = L.diag_metrics(beta, rho)
    t0 = time.time()
    ver = L.c7sq.verify_ensemble(rho, beta)
    ver_s = time.time() - t0
    # uniform-family diagnostics
    er = np.linalg.eigvalsh(rho)
    unif = rho[None, None, :, :] / 49.0
    dev_abs = float(np.max(np.abs(beta - unif)))
    dev_rel = float(np.linalg.norm(beta - unif) / np.linalg.norm(beta))
    rho2 = rho @ rho
    cross_uniform_at_rho = float(np.linalg.norm(rho2, "fro") / 2401.0)
    # full-rank uniform floor I/r -> beta = I/(49 r)
    floor_cross = 1.0 / (r ** 1.5 * 2401.0)
    floor_F = 24255.0 * floor_cross ** 2
    rec = {
        "agent": "qd-p2-w03", "step": "finalize_checkpoint", "tag": args.tag,
        "seed": args.seed, "ckpt": str(args.ckpt),
        "ckpt_best_F": float(ck.get("best_F", np.nan)),
        "ckpt_best_iter": int(ck.get("best_iter", -1)),
        "r": r, "n_params": P.n,
        "fast": fm, "diag": dm,
        "verify_ensemble": ver, "verify_seconds": round(ver_s, 2),
        "uniform_diagnostics": {
            "maxabs_beta_minus_rho_over_49": dev_abs,
            "rel_nonuniformity_norm_beta_minus_uniform_over_norm_beta": dev_rel,
            "cross_uniform_at_current_rho": cross_uniform_at_rho,
            "cross_actual": fm["cross_product_fro_max"],
            "F_uniform_at_current_rho": 24255.0 * cross_uniform_at_rho ** 2,
            "F_actual": fm["F"],
            "full_rank_uniform_floor_cross_1_over_r15_2401": floor_cross,
            "full_rank_uniform_floor_F": floor_F,
            "rho_min_eig": float(er.min()),
            "rho_max_eig": float(er.max()),
            "rho_eigs": er.astype(float).tolist(),
        },
        "witness_below_1e-12": bool(ver.get("feasible_numeric_1e-12", False)),
    }
    # save arrays + manifest
    npz = L.ARRAYS / f"lbfgs_{args.tag}.npz"
    np.savez_compressed(npz, rho=rho.astype(np.complex128),
                        betas=beta.astype(np.complex128),
                        p=p.astype(np.float64), U=U.astype(np.complex128))
    rec["npz"] = str(npz)
    rec["npz_sha256"] = L.sha256_file(npz)
    cand_dir = L.OUT / "candidates" / f"lbfgs_{args.tag}"
    man = L.c7sq.save_candidate(cand_dir, rho, beta, meta={
        "agent": "qd-p2-w03", "seed": args.seed, "method": "L-BFGS-B exact-sum POVM (resumed checkpoint)",
        "residual_metric": fm["residual_metric"], "witness": False,
        "note": "numerical near-candidate only; converges to trivial uniform rho/49 family",
    }, prefix=f"lbfgs_{args.tag}_candidate")
    rec["manifest"] = man
    L.write_json(L.REPORTS / f"s06_resume_{args.tag}.json", rec)
    print(f"[{args.tag}] r={r} best_iter={rec['ckpt_best_iter']} "
          f"F={fm['F']:.10e} cross={ver['cross_product_fro_max']:.10e} "
          f"sum={ver['sum_residual']:.3e} mineig_beta={ver['min_eig_beta']:.3e} "
          f"mineig_rho={ver['min_eig_rho']:.3e} feasible_1e-12={ver['feasible_numeric_1e-12']} "
          f"dev_from_uniform_abs={dev_abs:.3e} rel={dev_rel:.3e} "
          f"uniform_floor_cross={floor_cross:.10e} actual={fm['cross_product_fro_max']:.10e}")
    L.write_json(L.REPORTS / f"s06_resume_{args.tag}_raw_uniform.json", {
        "tag": args.tag, "r": r,
        "uniform": rec["uniform_diagnostics"], "fast": fm, "verify": ver,
    })
    print("saved", npz)


if __name__ == "__main__":
    main()
