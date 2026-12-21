#!/usr/bin/env python3
"""qd-p2-w03 step 3: validate exact-sum POVM gradients by finite differences
and check pack_betas round-trip quality on all seeds."""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import w03lib as L


def main():
    report = {"agent": "qd-p2-w03", "step": "pack_gradcheck"}
    rng = np.random.default_rng(20261221)

    # ---- 1. finite-difference gradient check on small r (r=3) -----------
    r = 3
    P = L.ExactSumPOVM(11, r)
    p = 0.1 * rng.standard_normal(P.n)
    t0 = time.time()
    F0, g, fw = P.objective_grad(p, True)
    print("small r=3 F0=%.6e |g|=%.3e eval=%.3fs n=%d" % (F0, np.linalg.norm(g), time.time() - t0, P.n), flush=True)
    checks = []
    for k in range(5):
        d = rng.standard_normal(P.n)
        d /= np.linalg.norm(d)
        eps = 1e-6
        Fp = P.objective_grad(p + eps * d, False)[0]
        Fm = P.objective_grad(p - eps * d, False)[0]
        fd = (Fp - Fm) / (2 * eps)
        an = float(np.dot(g, d))
        checks.append({"dir": k, "analytic": an, "fd": fd, "abs_err": abs(an - fd),
                       "rel_err": abs(an - fd) / max(abs(an), abs(fd), 1e-300)})
    report["fd_r3"] = checks
    print("FD r3:", json.dumps(checks, indent=1), flush=True)

    # second check along structured directions: theta coordinates and a few L entries
    for idx in [P.nL, P.nL + 1, 0, 1, 2, P.n - 1]:
        eps = 1e-6
        e = np.zeros(P.n)
        e[idx] = 1.0
        Fp = P.objective_grad(p + eps * e, False)[0]
        Fm = P.objective_grad(p - eps * e, False)[0]
        fd = (Fp - Fm) / (2 * eps)
        report.setdefault("fd_r3_coords", []).append(
            {"idx": int(idx), "analytic": float(g[idx]), "fd": float(fd),
             "rel_err": abs(g[idx] - fd) / max(abs(g[idx]), abs(fd), 1e-300)})
    print("FD r3 coords:", json.dumps(report["fd_r3_coords"], indent=1), flush=True)

    # ---- 2. pack_betas round-trip on all seeds ---------------------------
    report["packs"] = {}
    seeds = {}
    for d in (4, 5, 6):
        z = np.load(L.ARRAYS / f"gc_d{d}_r{d*d}.npz")
        seeds[f"gc_d{d}"] = (np.asarray(z["rho"], dtype=np.complex128),
                             np.asarray(z["betas"], dtype=np.complex128))
    for d in (4, 5, 6):
        z = np.load(L.W06_ARRAYS / f"polished_d{d}.npz")
        seeds[f"polished_d{d}"] = (np.asarray(z["rho"], dtype=np.complex128),
                                   np.asarray(z["betas"], dtype=np.complex128))
    for name, (rho0, b0) in seeds.items():
        r = b0.shape[2]
        P = L.ExactSumPOVM(11, r)
        t0 = time.time()
        p, info = P.pack_betas(b0, rho0)
        tpack = time.time() - t0
        t0 = time.time()
        F, g, fw = P.objective_grad(p, True)
        teval = time.time() - t0
        brec = fw["beta"]
        rec = L.fast_metrics(brec)
        orig = L.fast_metrics(b0)
        dm_rec = L.diag_metrics(brec, np.diag(fw["lam"]).astype(np.complex128))
        report["packs"][name] = {
            "r": r, "n_params": P.n, "pack_seconds": round(tpack, 2),
            "eval_seconds": round(teval, 2),
            "info": info,
            "F_from_p": F, "F_orig": orig["F"],
            "cross_from_p": rec["cross_product_fro_max"],
            "cross_orig": orig["cross_product_fro_max"],
            "sum_from_p": rec["sum_residual"],
            "sum_orig": orig["sum_residual"],
            "beta_maxabs_diff": float(np.max(np.abs(brec - b0))),
            "beta_fro_rel_diff": float(np.linalg.norm(brec - b0) / np.linalg.norm(b0)),
            "diag_from_p": dm_rec,
            "grad_norm": float(np.linalg.norm(g)),
            "grad_maxabs": float(np.max(np.abs(g))),
        }
        print(name, json.dumps({k: report["packs"][name][k] for k in (
            "r", "pack_seconds", "eval_seconds", "F_from_p", "F_orig",
            "cross_from_p", "cross_orig", "sum_from_p", "beta_maxabs_diff",
            "beta_fro_rel_diff", "grad_norm")}, indent=1), flush=True)
        print("  info:", json.dumps(info)[:500], flush=True)

    L.write_json(L.REPORTS / "s03_pack_gradcheck.json", report)
    print("done", flush=True)


if __name__ == "__main__":
    main()
