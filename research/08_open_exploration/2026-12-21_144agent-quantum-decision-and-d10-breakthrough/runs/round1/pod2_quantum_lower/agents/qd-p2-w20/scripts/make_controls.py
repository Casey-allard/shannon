#!/usr/bin/env python3
"""Construct genuine exact m=10 zero-error POVM/projective controls on C7⊠².

Two exact controls:
  rank1: classical 10-code from a maximum independent set; rho=[[1]],
         effects=beta=1 at the 10 independent sites (with rank-one vectors).
  rank7: commuting projective construction with rho=I_7/7 and full-rank
         (rank 7) effects A_i^{u_i}=rho at the 10 independent sites,
         all other effects zero; no vectors array (effects rank 7, not rank 1).

Saves arrays, manifests (claim_type povm_control), and independent metrics.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from manifest_builder import (
    canonical_sites, save_povm_arrays, build_povm_manifest,
    write_manifest, validate_manifest_basics,
)
from verify_ensemble_independent import (
    confusable, verify_ensemble_independent, povm_metrics_independent, M,
)

HERE = Path(__file__).resolve().parent
AGENT_DIR = HERE.parent
OUT = AGENT_DIR / "outputs"
ARRAYS = OUT / "arrays"
MANIFESTS = OUT / "manifests"

# Known maximum independent 10-set of C7⊠² (same set as verifier selftest).
INDEP = [(0, 0), (0, 2), (1, 5), (2, 1), (2, 3),
         (3, 5), (4, 1), (4, 3), (5, 6), (6, 4)]


def check_proper_7_coloring() -> bool:
    """Sanity: c(x,y)=x+2y mod 7 properly colors all 196 confusable edges."""
    colors = {(x, y): (x + 2 * y) % 7 for x in range(7) for y in range(7)}
    ok = True
    for u in range(49):
        for v in range(u + 1, 49):
            if M[u, v] > 0:
                a = (u // 7, u % 7)
                b = (v // 7, v % 7)
                if colors[a] == colors[b]:
                    ok = False
    return ok


def main() -> int:
    ARRAYS.mkdir(parents=True, exist_ok=True)
    MANIFESTS.mkdir(parents=True, exist_ok=True)
    sites = canonical_sites()
    assert sites == [[u // 7, u % 7] for u in range(49)]
    assert len(INDEP) == 10
    assert len({(x * 7 + y) for x, y in INDEP}) == 10
    assert all(not confusable(a, b)
               for i, a in enumerate(INDEP) for b in INDEP[i + 1:])
    independent_u = [x * 7 + y for x, y in INDEP]

    rows = []

    # ---- rank-1 classical projective control ----
    rho1 = np.array([[1.0 + 0j]], dtype=np.complex128)
    eff1 = np.zeros((10, 49, 1, 1), dtype=np.complex128)
    vec1 = np.zeros((10, 49, 1), dtype=np.complex128)
    for i, u in enumerate(independent_u):
        eff1[i, u, 0, 0] = 1.0
        vec1[i, u, 0] = 1.0
    betas1 = eff1.copy()
    res1 = verify_ensemble_independent(rho1, betas1)
    pm1 = povm_metrics_independent(rho1, eff1)

    npz1 = ARRAYS / "control_m10_rank1.npz"
    rec1 = save_povm_arrays(npz1, rho1, effects=eff1, vectors=vec1)
    man1 = build_povm_manifest(
        claim_id="qd-p2-w20-control-m10-rank1",
        claim_type="povm_control",
        m=10, rank=1, local_dimension=1, sites=sites,
        data_path=npz1, manifest_dir=MANIFESTS,
        claim=("Exact m=10 zero-error classical/projective POVM control on C7⊠²: "
               "rank-1 commuting projective measurement supported on the 10 known "
               "independent vertices; not an m=11 certificate."),
        extra={"notes": "control only; alpha*(C7⊠²)=11 is NOT claimed"})
    mp1 = MANIFESTS / "control_m10_rank1.manifest.json"
    write_manifest(man1, mp1)
    probs1 = validate_manifest_basics(man1, base_dir=MANIFESTS)
    assert not probs1, probs1
    rows.append({
        "id": "control_m10_rank1",
        "claim_id": man1["claim_id"],
        "claim_type": man1["claim_type"],
        "m": 10, "rank": 1, "local_dimension": 1,
        "independent_set": [list(p) for p in INDEP],
        "independent_site_indices_u_x7_plus_y": independent_u,
        "npz_rel": str(npz1.relative_to(AGENT_DIR)),
        "manifest_rel": str(mp1.relative_to(AGENT_DIR)),
        "npz_sha256": rec1["npz_sha256"],
        "manifest_sha256": None,
        "verifier_ensemble": res1,
        "povm_metrics": pm1,
        "exact_structure": "rho=[[1]], effects[i,u_i]=1, sum_u effects=1; rho=effects PSD exact",
    })

    # ---- rank-7 exact commuting projective control (full-rank effects) ----
    rho7 = np.eye(7, dtype=np.complex128) / 7.0
    eff7 = np.zeros((10, 49, 7, 7), dtype=np.complex128)
    for i, u in enumerate(independent_u):
        eff7[i, u] = rho7
    betas7 = eff7.copy()
    res7 = verify_ensemble_independent(rho7, betas7)
    pm7 = povm_metrics_independent(rho7, eff7)

    npz7 = ARRAYS / "control_m10_rank7.npz"
    rec7 = save_povm_arrays(npz7, rho7, effects=eff7)
    man7 = build_povm_manifest(
        claim_id="qd-p2-w20-control-m10-rank7",
        claim_type="povm_control",
        m=10, rank=7, local_dimension=7, sites=sites,
        data_path=npz7, manifest_dir=MANIFESTS,
        claim=("Exact m=10 zero-error commuting projective POVM control on C7⊠²: "
               "rho=I_7/7, rank-7 effects A_i^{u_i}=rho at 10 independent vertices, "
               "zero elsewhere; not an m=11 certificate."),
        extra={"notes": "control only; alpha*(C7⊠²)=11 is NOT claimed"})
    mp7 = MANIFESTS / "control_m10_rank7.manifest.json"
    write_manifest(man7, mp7)
    probs7 = validate_manifest_basics(man7, base_dir=MANIFESTS)
    assert not probs7, probs7
    rows.append({
        "id": "control_m10_rank7",
        "claim_id": man7["claim_id"],
        "claim_type": man7["claim_type"],
        "m": 10, "rank": 7, "local_dimension": 7,
        "independent_set": [list(p) for p in INDEP],
        "independent_site_indices_u_x7_plus_y": independent_u,
        "npz_rel": str(npz7.relative_to(AGENT_DIR)),
        "manifest_rel": str(mp7.relative_to(AGENT_DIR)),
        "npz_sha256": rec7["npz_sha256"],
        "manifest_sha256": None,
        "verifier_ensemble": res7,
        "povm_metrics": pm7,
        "exact_structure": "rho=I_7/7, effects[i,u_i]=rho, sum_u effects=rho; effects rank 7 exact",
    })

    import hashlib
    for row in rows:
        mp = AGENT_DIR / row["manifest_rel"]
        h = hashlib.sha256()
        with open(mp, "rb") as fh:
            h.update(fh.read())
        row["manifest_sha256"] = h.hexdigest()

    report = {
        "graph": "C7⊠² (strong product C7 x C7)",
        "site_order": "canonical [[x,y] for x in 0..6 for y in 0..6], u=x*7+y",
        "proper_7_coloring_c_xy_eq_x_plus_2y_mod7_verified": check_proper_7_coloring(),
        "controls": rows,
        "summary": {
            "all_controls_exact_residual_zero": all(
                r["verifier_ensemble"]["residual_metric"] == 0.0 for r in rows),
            "all_controls_feasible_numeric_1e-12": all(
                r["verifier_ensemble"]["feasible_numeric_1e-12"] for r in rows),
            "all_controls_povm_orthogonality_zero": all(
                r["povm_metrics"]["orthogonality_frobenius_max"] == 0.0 for r in rows),
            "claim": "m=10 controls only; no m=11 code and no alpha* claim",
        },
    }
    with open(OUT / "controls_report.json", "w", encoding="utf-8") as fh:
        json.dump(report, fh, indent=2)
        fh.write("\n")
    print(json.dumps(report["summary"], indent=2))
    for r in rows:
        print(r["id"], "residual_metric=", r["verifier_ensemble"]["residual_metric"],
              "min_eig_rho=", r["povm_metrics"]["min_eig_rho"],
              "completeness=", r["povm_metrics"]["completeness_frobenius_max"],
              "ortho=", r["povm_metrics"]["orthogonality_frobenius_max"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
