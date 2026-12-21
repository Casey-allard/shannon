#!/usr/bin/env python3
"""Independent audit of every saved candidate .npz with PRIOR/common/c7sq.py.

Recomputes rho/betas from the saved (Q,lam) block frame, checks agreement with
the saved explicit arrays, and reports the authoritative verify_ensemble
residuals (residual_metric = max(sum_residual, cross_product_fro_max))."""
from __future__ import annotations

import glob
import json
import os
import time

import numpy as np

import searchlib as S


def main():
    t0 = time.time()
    files = sorted(glob.glob(str(S.ARRAYS / "*.npz")))
    entries = []
    for f in files:
        try:
            z = S.load_npz_arrays(f)
        except Exception as exc:  # noqa: BLE001
            entries.append({"file": os.path.basename(f),
                            "error": type(exc).__name__ + ": " + str(exc)})
            continue
        if not all(k in z for k in ("rho", "betas")):
            entries.append({"file": os.path.basename(f), "skipped": "no rho/betas"})
            continue
        rho = np.asarray(z["rho"], dtype=np.complex128)
        betas = np.asarray(z["betas"], dtype=np.complex128)
        r = int(rho.shape[0])
        e = {
            "file": os.path.basename(f),
            "sha256": S.sha256_file(f),
            "r": r,
            "rho_shape": list(rho.shape), "betas_shape": list(betas.shape),
        }
        if "Q" in z and "lam" in z:
            Q = np.asarray(z["Q"], dtype=np.complex128)
            lam = np.asarray(z["lam"], dtype=np.float64)
            rho2, betas2 = S.ensemble_from_Q(Q, lam)
            e["K"] = int(Q.shape[2])
            e["frame_rho_max_abs_diff"] = float(np.max(np.abs(rho2 - rho)))
            e["frame_betas_max_abs_diff"] = float(np.max(np.abs(betas2 - betas)))
            # column orthonormality of Q per message
            Qf = Q.reshape(Q.shape[0], -1, r)
            Gr = np.matmul(np.conj(np.swapaxes(Qf, -1, -2)), Qf)
            e["Q_orthonormality_err"] = float(np.max(np.abs(Gr - np.eye(r)[None])))
        v = S.c7sq.verify_ensemble(rho, betas)
        e["official"] = {k: v[k] for k in (
            "m", "r", "dim", "rho_fro", "hermiticity_rho",
            "hermiticity_beta_max", "min_eig_rho", "min_eig_beta",
            "sum_residual", "sum_residual_rel", "cross_product_fro_max",
            "cross_product_fro_rel", "trace_product_abs_max_nontrivial",
            "residual_metric", "feasible_numeric_1e-12")}
        entries.append(e)
    good = [e for e in entries if "official" in e]
    good.sort(key=lambda x: x["official"]["residual_metric"])
    out = {
        "agent": "qd-p2-w19", "pod": "pod2_quantum_lower",
        "auditor": "independent recomputation via PRIOR/common/c7sq.verify_ensemble",
        "n_files": len(files), "n_audited": len(good),
        "seconds": time.time() - t0,
        "n_feasible_numeric_1e-12": int(sum(
            1 for e in good if e["official"]["feasible_numeric_1e-12"])),
        "best_residual_metric": (good[0]["official"]["residual_metric"]
                                 if good else None),
        "best_file": good[0]["file"] if good else None,
        "best_10": good[:10],
        "all": good,
        "other_entries": [e for e in entries if "official" not in e],
    }
    S.write_json(S.OUT / "audit.json", out)
    print("audited", len(good), "of", len(files), "files in",
          round(time.time() - t0, 2), "s")
    print("feasible <1e-12:", out["n_feasible_numeric_1e-12"])
    for e in good[:10]:
        o = e["official"]
        print(f"  {e['file']:38s} r={e['r']:2d} K={e.get('K','?'):>2} "
              f"resid={o['residual_metric']:.4e} sum={o['sum_residual']:.2e} "
              f"minbeta={o['min_eig_beta']:.2e} Qerr={e.get('Q_orthonormality_err', -1):.1e}")


if __name__ == "__main__":
    main()
