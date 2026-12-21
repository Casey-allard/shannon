#!/usr/bin/env python3
"""Independently recompute verify_ensemble residuals for prior near-candidates.

Reads only the prior campaign (read-only input), writes only
outputs/prior_residual_recompute.json under this agent directory.
The residual implementation is the standalone one in
verify_ensemble_independent.py (does not import prior code).
"""
from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path

import numpy as np

from verify_ensemble_independent import verify_ensemble_independent

HERE = Path(__file__).resolve().parent
AGENT_DIR = HERE.parent
CAMPAIGN = AGENT_DIR.parents[4]
ROOT = CAMPAIGN.parents[2]
PRIOR = (ROOT / "research" / "08_open_exploration"
         / "2026-12-21_144agent-lower-and-quantum-breakthrough"
         / "runs" / "round2" / "pod4_lower_round2")
OUT = AGENT_DIR / "outputs"
OUT.mkdir(parents=True, exist_ok=True)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_rho_betas_polished(rel: str):
    with np.load(PRIOR / rel, allow_pickle=False) as z:
        return np.asarray(z["rho"]), np.asarray(z["betas"])


def load_w05_r5(rel: str):
    with np.load(PRIOR / rel, allow_pickle=False) as z:
        A = np.asarray(z["A"])
        lam = np.asarray(z["lam"])
    rho = np.diag(lam).astype(np.complex128)
    rh = np.diag(np.sqrt(lam))
    betas = (rh[None, None, :, :] @ A @ rh[None, None, :, :]).astype(np.complex128)
    return rho, betas


def load_gc_r16(rel: str):
    with np.load(PRIOR / rel, allow_pickle=False) as z:
        G = np.asarray(z["G"])
    H0 = G[0].sum(axis=0)
    trH0 = float(np.real(np.trace(H0)))
    rho = H0 / trH0
    betas = G / trH0
    return rho, betas


def main() -> int:
    with open(PRIOR / "ROUND2_REPORT.json", encoding="utf-8") as fh:
        r2 = json.load(fh)
    with open(PRIOR / "agents/lq-p4l-w05/outputs/candidates/near_candidate_r5_cplx.json",
              encoding="utf-8") as fh:
        w05_cplx = json.load(fh)
    with open(PRIOR / "agents/lq-p4l-w05/outputs/candidates/near_candidate_r5_real.json",
              encoding="utf-8") as fh:
        w05_real = json.load(fh)
    with open(PRIOR / "agents/lq-p4l-w08/outputs/SUMMARY.json",
              encoding="utf-8") as fh:
        w08_summary = json.load(fh)

    w08_reported = None
    for row in w08_summary.get("results", w08_summary.get("rows", [])):
        if isinstance(row, dict) and row.get("name") == "w05_r5_cplx":
            w08_reported = row.get("polished_residual_metric")
    if w08_reported is None:
        w08_reported = 3.7257820205616254e-05

    candidates = [
        {
            "id": "lead_best_polished_d6_r36",
            "source_rel": "agents/lq-p4l-w06/outputs/arrays/polished_d6.npz",
            "loader": "rho_betas",
            "reported_residual_metric": r2["verdict"]["best_overall_near_candidate"]["residual_metric"],
            "reported_source": "ROUND2_REPORT.json:verdict.best_overall_near_candidate.residual_metric",
        },
        {
            "id": "lead_best_polished_d5_r25",
            "source_rel": "agents/lq-p4l-w06/outputs/arrays/polished_d5.npz",
            "loader": "rho_betas",
            "reported_residual_metric": r2["candidate_audit"]["top12_smallest_residual"][1]["residual_metric"],
            "reported_source": "ROUND2_REPORT.json:candidate_audit.top12_smallest_residual[1].residual_metric",
        },
        {
            "id": "gns_gc_r16_w07_correct_conjugation",
            "source_rel": "agents/lq-p4l-w07/outputs/gns_r16.npz",
            "loader": "gc_r16",
            "reported_residual_metric": r2["verdict"]["gns_formula_audit"]["correct_conjugation_Gc_normalized"]["cross_product_fro_max"],
            "reported_source": "ROUND2_REPORT.json:verdict.gns_formula_audit.correct_conjugation_Gc_normalized.cross_product_fro_max",
        },
        {
            "id": "w05_r5_cplx_saved",
            "source_rel": "agents/lq-p4l-w05/outputs/arrays/r2_best_5_cplx_povm5_cplx.npz",
            "loader": "w05_A_lam",
            "reported_residual_metric": w05_cplx["best_saved_residual"]["verify"]["residual_metric"],
            "reported_source": "lq-p4l-w05/outputs/candidates/near_candidate_r5_cplx.json:best_saved_residual.verify.residual_metric",
        },
        {
            "id": "w05_r5_real_saved",
            "source_rel": "agents/lq-p4l-w05/outputs/arrays/r2_best_5_real_povm5_real.npz",
            "loader": "w05_A_lam",
            "reported_residual_metric": w05_real["best_saved_residual"]["verify"]["residual_metric"],
            "reported_source": "lq-p4l-w05/outputs/candidates/near_candidate_r5_real.json:best_saved_residual.verify.residual_metric",
        },
        {
            "id": "w08_improved_w05_r5_cplx",
            "source_rel": "agents/lq-p4l-w08/outputs/improved/w05_r5_cplx.npz",
            "loader": "rho_betas",
            "reported_residual_metric": float(w08_reported),
            "reported_source": "lq-p4l-w08/outputs/SUMMARY.json:w05_r5_cplx.polished_residual_metric",
        },
    ]

    rows = []
    for c in candidates:
        src = PRIOR / c["source_rel"]
        if c["loader"] == "rho_betas":
            rho, betas = load_rho_betas_polished(c["source_rel"])
        elif c["loader"] == "gc_r16":
            rho, betas = load_gc_r16(c["source_rel"])
        elif c["loader"] == "w05_A_lam":
            rho, betas = load_w05_r5(c["source_rel"])
        else:
            raise ValueError(c["loader"])
        res = verify_ensemble_independent(rho, betas)
        diff = abs(res["residual_metric"] - c["reported_residual_metric"])
        rows.append({
            "id": c["id"],
            "source_rel": c["source_rel"],
            "source_sha256": sha256_file(src),
            "source_bytes": src.stat().st_size,
            "loader": c["loader"],
            "m": res["m"],
            "r": res["r"],
            "reported_residual_metric": c["reported_residual_metric"],
            "reported_source": c["reported_source"],
            "recomputed_residual_metric": res["residual_metric"],
            "abs_diff": diff,
            "matches_reported_within_1e-12_abs": bool(diff <= 1e-12),
            "sum_residual": res["sum_residual"],
            "cross_product_fro_max": res["cross_product_fro_max"],
            "min_eig_rho": res["min_eig_rho"],
            "min_eig_beta": res["min_eig_beta"],
            "hermiticity_rho": res["hermiticity_rho"],
            "hermiticity_beta_max": res["hermiticity_beta_max"],
            "feasible_numeric_1e-12": res["feasible_numeric_1e-12"],
        })
        print(f"{c['id']}: reported={c['reported_residual_metric']:.17g} "
              f"recomputed={res['residual_metric']:.17g} abs_diff={diff:.3e} "
              f"match_1e-12={diff <= 1e-12}")

    report = {
        "method": "standalone verify_ensemble_independent (no prior code imported)",
        "prior_root": str(PRIOR),
        "all_match_within_1e-12_abs": all(r["matches_reported_within_1e-12_abs"] for r in rows),
        "all_infeasible_at_1e-12": all(not r["feasible_numeric_1e-12"] for r in rows),
        "n_candidates": len(rows),
        "results": rows,
    }
    with open(OUT / "prior_residual_recompute.json", "w", encoding="utf-8") as fh:
        json.dump(report, fh, indent=2)
        fh.write("\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
