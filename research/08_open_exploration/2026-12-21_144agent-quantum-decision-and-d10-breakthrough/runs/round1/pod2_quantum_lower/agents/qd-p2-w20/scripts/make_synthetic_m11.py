#!/usr/bin/env python3
"""Package prior m=11 near-candidates as synthetic povm_m11_code manifests.

These are deliberately NEGATIVE controls: they are schema-complete, pass PSD /
completeness / trace checks, but have orthogonality residual >> 1e-12, so the
shared verifier must reject them. They are never claims of a code.

Synthetic manifests produced:
  1. synthetic_m11_gc_r16: from prior W07 correct-conjugation Gc r=16 GNS arrays
     (residual 3.263580081073688e-05); rho full rank 16, fails only orthogonality.
  2. synthetic_m11_w05_r5_cplx: from prior W05 r=5 complex saved arrays
     (residual 4.7420892310100066e-05); rho full rank 5, fails only orthogonality.
  3. synthetic_m11_best_d6: from prior best polished_d6 r=36 arrays
     (residual 2.5093447466420672e-06); fails orthogonality AND the verifier's
     rho.numeric_rank_equals_rank check (numeric rank 33 in dimension 36).
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np

from manifest_builder import (
    canonical_sites, save_povm_arrays, build_povm_manifest,
    write_manifest, validate_manifest_basics,
)
from verify_ensemble_independent import (
    verify_ensemble_independent, povm_metrics_independent,
)

HERE = Path(__file__).resolve().parent
AGENT_DIR = HERE.parent
CAMPAIGN = AGENT_DIR.parents[4]
ROOT = CAMPAIGN.parents[2]
PRIOR = (ROOT / "research" / "08_open_exploration"
         / "2026-12-21_144agent-lower-and-quantum-breakthrough"
         / "runs" / "round2" / "pod4_lower_round2")
OUT = AGENT_DIR / "outputs"
ARRAYS = OUT / "arrays"
MANIFESTS = OUT / "manifests"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> int:
    ARRAYS.mkdir(parents=True, exist_ok=True)
    MANIFESTS.mkdir(parents=True, exist_ok=True)
    sites = canonical_sites()
    rows = []

    def add_synthetic(name: str, rho, betas, source_rel: str, rank_declared: int,
                      note: str):
        rho = np.asarray(rho, dtype=np.complex128)
        betas = np.asarray(betas, dtype=np.complex128)
        r = rho.shape[0]
        assert r == rank_declared
        res = verify_ensemble_independent(rho, betas)
        pm = povm_metrics_independent(rho, betas)
        npz = ARRAYS / f"synthetic_m11_{name}.npz"
        rec = save_povm_arrays(npz, rho, effects=betas)
        man = build_povm_manifest(
            claim_id=f"qd-p2-w20-synthetic-m11-{name}",
            claim_type="povm_m11_code",
            m=11, rank=r, local_dimension=r, sites=sites,
            data_path=npz, manifest_dir=MANIFESTS,
            claim=("SYNTHETIC NEGATIVE CONTROL ONLY: prior numerical near-candidate "
                   "packaged as povm_m11_code; expected REJECTED by shared verifier "
                   "(orthogonality residual >> 1e-12). Not a code."),
            extra={"notes": note})
        mp = MANIFESTS / f"synthetic_m11_{name}.manifest.json"
        write_manifest(man, mp)
        probs = validate_manifest_basics(man, base_dir=MANIFESTS)
        assert not probs, probs
        row = {
            "id": f"synthetic_m11_{name}",
            "claim_id": man["claim_id"],
            "claim_type": man["claim_type"],
            "m": 11, "rank": r, "local_dimension": r,
            "source_rel": source_rel,
            "source_sha256": sha256_file(PRIOR / source_rel),
            "npz_rel": str(npz.relative_to(AGENT_DIR)),
            "manifest_rel": str(mp.relative_to(AGENT_DIR)),
            "npz_sha256": rec["npz_sha256"],
            "manifest_sha256": sha256_file(mp),
            "verifier_ensemble": res,
            "povm_metrics": pm,
            "expected_verifier_failures": [],
            "note": note,
        }
        rows.append(row)
        return row

    # 1. Gc r16 (full rank 16)
    with np.load(PRIOR / "agents/lq-p4l-w07/outputs/gns_r16.npz",
                 allow_pickle=False) as z:
        G = np.asarray(z["G"])
    H0 = G[0].sum(axis=0)
    trH0 = float(np.real(np.trace(H0)))
    rho_gc = H0 / trH0
    betas_gc = G / trH0
    row = add_synthetic(
        "gc_r16", rho_gc, betas_gc,
        "agents/lq-p4l-w07/outputs/gns_r16.npz", 16,
        "Gc correct conjugation normalized rho=H0/Tr(H0), betas=G/Tr(H0); full rank 16.")
    row["expected_verifier_failures"] = ["orthogonality.confusable_pairs_zero"]

    # 2. W05 r5 cplx (full rank 5)
    with np.load(PRIOR / "agents/lq-p4l-w05/outputs/arrays/r2_best_5_cplx_povm5_cplx.npz",
                 allow_pickle=False) as z:
        A = np.asarray(z["A"])
        lam = np.asarray(z["lam"])
    rho5 = np.diag(lam).astype(np.complex128)
    rh5 = np.diag(np.sqrt(lam))
    betas5 = (rh5[None, None, :, :] @ A @ rh5[None, None, :, :]).astype(np.complex128)
    row = add_synthetic(
        "w05_r5_cplx", rho5, betas5,
        "agents/lq-p4l-w05/outputs/arrays/r2_best_5_cplx_povm5_cplx.npz", 5,
        "W05 r=5 complex: rho=diag(lam), betas=sqrt(lam) A sqrt(lam); full rank 5.")
    row["expected_verifier_failures"] = ["orthogonality.confusable_pairs_zero"]

    # 3. Best prior polished_d6 (trace 1 but numeric rank 33 in dimension 36)
    with np.load(PRIOR / "agents/lq-p4l-w06/outputs/arrays/polished_d6.npz",
                 allow_pickle=False) as z:
        rho6 = np.asarray(z["rho"])
        betas6 = np.asarray(z["betas"])
    row = add_synthetic(
        "best_d6", rho6, betas6,
        "agents/lq-p4l-w06/outputs/arrays/polished_d6.npz", 36,
        "Prior best polished_d6: trace 1, min eig rho ~3.46e-17 (3 eigenvalues <1e-9), "
        "numeric rank 33 in declared dimension 36; expected extra rank-schema failure.")
    row["expected_verifier_failures"] = [
        "rho.numeric_rank_equals_rank", "orthogonality.confusable_pairs_zero"]

    report = {
        "purpose": "synthetic m=11 near-candidate negative controls; NOT codes and NOT claims",
        "prior_root": str(PRIOR),
        "synthetics": rows,
        "summary": {
            "all_infeasible_at_1e-12": all(
                not r["verifier_ensemble"]["feasible_numeric_1e-12"] for r in rows),
            "min_residual_metric": min(
                r["verifier_ensemble"]["residual_metric"] for r in rows),
            "max_residual_metric": max(
                r["verifier_ensemble"]["residual_metric"] for r in rows),
            "expected_all_rejected": True,
        },
    }
    with open(OUT / "synthetic_m11_report.json", "w", encoding="utf-8") as fh:
        json.dump(report, fh, indent=2)
        fh.write("\n")
    print(json.dumps(report["summary"], indent=2))
    for r in rows:
        print(r["id"], "residual=", r["verifier_ensemble"]["residual_metric"],
              "numeric_rank=", r["povm_metrics"]["numeric_rank_rho_gt_1e-9"],
              "dim=", r["rank"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
