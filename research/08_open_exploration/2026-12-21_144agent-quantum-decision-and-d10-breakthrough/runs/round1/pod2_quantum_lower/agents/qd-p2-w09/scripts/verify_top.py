#!/usr/bin/env python3
"""Independent verification of selected full candidate arrays with prior common.verify_ensemble."""
from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import c7sq
import engine as E

OUT = HERE.parent / "outputs"
ARRAYDIR = OUT / "arrays"

TOP = [
    "best_r8_K8_cplx_random_adam_cross_s1081",
    "best_r8_K8_cplx_prior_from5_eps0.01_s1280",
    "best_r8_K8_cplx_dft_random_s1180",
    "best_r8_K1_cplx_weyl_random_s401",
    "best_r8_K1_cplx_dft_random_s301",
    "best_r8_K4_cplx_prior_from4_eps0.01_s1640",
    "best_r8_K8_real_random_s2008",
    "best_r8_K1_real_random_s2001",
    "best_r7_K7_cplx_prior_from5_eps0.01_s3304",
    "best_r6_K6_cplx_prior_from5_eps0.01_s3703",
]


def sha256_file(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    results = []
    for pref in TOP:
        p = ARRAYDIR / (pref + ".npz")
        if not p.exists():
            results.append({"prefix": pref, "error": "missing"})
            continue
        with np.load(p) as z:
            keys = list(z.files)
            rho = np.asarray(z["rho"], dtype=np.complex128)
            betas = np.asarray(z["betas"], dtype=np.complex128)
            Q = np.asarray(z["Q"], dtype=np.complex128)
            lam = np.asarray(z["lam"], dtype=np.float64)
        vc = c7sq.verify_ensemble(rho, betas, tol=1e-12)
        # frame consistency: reconstruct rho/betas from Q,lam
        rho2, betas2 = E.frame_to_betas(Q, lam)
        r = rho.shape[0]
        Qf = Q.reshape(11, -1, r)
        orth_err = float(np.max(np.abs(np.einsum("mka,mkb->mab", Qf.conj(), Qf) - np.eye(r)[None])))
        frame_rho_err = float(np.max(np.abs(rho2 - rho)))
        frame_beta_err = float(np.max(np.abs(betas2 - betas)))
        res = {
            "prefix": pref,
            "path": str(p),
            "sha256_file": sha256_file(p),
            "r": int(r),
            "K": int(Q.shape[2]),
            "keys": keys,
            "verify_ensemble": vc,
            "frame_checks": {
                "Q_orth_err": orth_err,
                "rho_vs_frame_err": frame_rho_err,
                "beta_vs_frame_err": frame_beta_err,
                "trace_rho": float(np.trace(rho).real),
            },
            "feasible_numeric_1e-12": bool(vc["feasible_numeric_1e-12"]),
            "note": "numerical near-candidate only; NOT an exact cyclotomic certificate",
        }
        results.append(res)
        print(f"{pref}: residual_metric={vc['residual_metric']:.6e} "
              f"cross={vc['cross_product_fro_max']:.6e} sum={vc['sum_residual']:.2e} "
              f"min_eig_beta={vc['min_eig_beta']:.2e} feasible={vc['feasible_numeric_1e-12']}",
              flush=True)
    out = {"verifier": "scripts/c7sq.py (exact copy of prior campaign common/c7sq.py)",
           "results": results}
    with open(OUT / "verification_top.json", "w") as f:
        json.dump(out, f, indent=2)


if __name__ == "__main__":
    main()
