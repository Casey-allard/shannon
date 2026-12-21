#!/usr/bin/env python3
"""Independent re-audit of every saved qd-p2-w14 best candidate d=7,8.

Recomputes c7sq.verify_ensemble from the saved rho/betas arrays, checks the
manifest hashes, re-derives betas from the saved frame Q/lam, and compares
rank-one s=1 floors with s>=2 floors.  Read-only on outputs; writes
outputs/audit/final_audit.json.
"""
from __future__ import annotations
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import c7sq
import engine as E

OUT = HERE.parent / "outputs"
ARRAYS = OUT / "arrays"
AUD = OUT / "audit"
AUD.mkdir(exist_ok=True)


def main():
    recs = []
    files = sorted(ARRAYS.glob("d*_s*_best.npz"))
    for p in files:
        stem = p.stem.replace("_best", "")
        d, s = map(int, stem.replace("d", "").split("_s"))
        with np.load(p) as z:
            rho = np.asarray(z["rho"], dtype=np.complex128)
            betas = np.asarray(z["betas"], dtype=np.complex128)
        v = c7sq.verify_ensemble(rho, betas)
        manp = p.with_name(p.name.replace(".npz", ".manifest.json"))
        hash_ok = None
        if manp.exists():
            with open(manp) as f:
                man = json.load(f)
            hash_ok = (man["rho"] == c7sq.hash_array(rho)
                       and man["betas"] == c7sq.hash_array(betas))
        # frame cross-check
        fp = ARRAYS / "frames" / f"d{d}_s{s}_frame.npz"
        frame_err = None
        if fp.exists():
            with np.load(fp) as z:
                Q = np.asarray(z["Q"])
                lam = np.asarray(z["lam"])
            rho2, beta2, _ = E.frame_to_ensemble(Q, lam)
            frame_err = float(max(np.max(np.abs(rho2 - rho)), np.max(np.abs(beta2 - betas))))
        recs.append({
            "d": d, "s": s, "npz": str(p.relative_to(OUT)),
            "manifest_hash_ok": hash_ok,
            "frame_reconstruction_err": frame_err,
            "verify_ensemble": v,
            "residual_metric": v["residual_metric"],
            "cross_product_fro_max": v["cross_product_fro_max"],
            "sum_residual": v["sum_residual"],
            "min_eig_beta": v["min_eig_beta"],
            "min_eig_rho": v["min_eig_rho"],
            "rho_trace_re": float(np.trace(rho).real),
        })
    recs.sort(key=lambda r: (r["d"], r["s"]))
    with open(AUD / "final_audit.json", "w") as f:
        json.dump({"n_candidates": len(recs),
                   "any_residual_below_1e-12": any(r["residual_metric"] < 1e-12 for r in recs),
                   "any_feasible_numeric_1e-12": any(
                       r["verify_ensemble"]["feasible_numeric_1e-12"] for r in recs),
                   "candidates": recs}, f, indent=2)
    print(f"audited {len(recs)} saved candidates")
    for r in recs:
        print(f" d={r['d']} s={r['s']} metric={r['residual_metric']:.6e} "
              f"Fo? cross={r['cross_product_fro_max']:.6e} "
              f"sum={r['sum_residual']:.2e} minEigB={r['min_eig_beta']:.2e} "
              f"hash_ok={r['manifest_hash_ok']} frame_err={r['frame_reconstruction_err']:.1e}")
    # floor comparison
    comp = {}
    for d in (7, 8):
        sub = [r for r in recs if r["d"] == d]
        if not sub:
            continue
        base = min(sub, key=lambda r: r["s"] if r["s"] == 1 else 10**9)
        b1 = next(r for r in sub if r["s"] == 1)
        comp[str(d)] = {
            "s1_metric": b1["residual_metric"], "s1_Fo_placeholder": None,
            "best_metric_over_s": min(r["residual_metric"] for r in sub),
            "s_of_best_metric": min(sub, key=lambda r: r["residual_metric"])["s"],
            "metrics_by_s": {str(r["s"]): r["residual_metric"] for r in sub},
        }
    with open(AUD / "floor_comparison.json", "w") as f:
        json.dump(comp, f, indent=2)
    print(json.dumps(comp, indent=2))


if __name__ == "__main__":
    main()
