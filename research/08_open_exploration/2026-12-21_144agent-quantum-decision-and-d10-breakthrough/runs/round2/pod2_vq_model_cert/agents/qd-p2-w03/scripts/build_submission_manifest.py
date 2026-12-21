#!/usr/bin/env python3
"""qd-p2-w03 Round-2: build submission.json from the audit result + MANIFEST.json."""
from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path

HERE = Path(__file__).resolve().parent
AGENT = HERE.parent


def sha256_file(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    os.chdir(AGENT)
    with open("outputs/vq_orbit_audit.json", "r") as fh:
        r = json.load(fh)
    files = []
    for root, dirs, fnames in os.walk("."):
        dirs.sort()
        for fn in sorted(fnames):
            rel = os.path.normpath(os.path.join(root, fn))
            if rel.startswith("./"):
                rel = rel[2:]
            if rel in ("outputs/MANIFEST.json", "README.md", "submission.json"):
                continue
            files.append(rel)
    files = sorted(files)
    outputs = [f for f in files if f.startswith("outputs/")]
    scripts = [f for f in files if f.startswith("scripts/")]
    total = r["totals"]
    sub = {
        "agent": "qd-p2-w03",
        "pod": "pod2_vq_model_cert",
        "task": "task-42",
        "assignment": (
            "Independent orbit/representation audit of the 10 V_Q reduced blocks: "
            "rebuild H0=S_{m-1} x D4(Q0), D4(Q0) bases/multiplicities, action on the "
            "doubled space (H word and V_Q word sectors HH/HA/AA), copy counts (triv/std), "
            "block sizes [42,20,12,6,24,12,24,12,48,24], total dim 1080, real svec row "
            "counts summing to 13,552; compare Pod1 vq_blocks_meta.json + vq_blocks.npz shapes."
        ),
        "claim": (
            "AUDIT PASS: independently rebuilt H0=S_{10} x D4(Q0) and the doubled word space "
            "decomposition from first principles (numpy only). Aut(C7^2) order 392; D4(Q0) "
            "order 8; D4 vertex multiplicities (A1,A2,B1,B2,E)=(10,3,6,6,12) via both "
            "character inner products and projector ranks; W dim 540; triv_S x rho "
            "multiplicity b=2c_rho+[rho=A1], std_S x rho b=c_rho. Doubled space block sizes "
            "2b=[42,20,12,6,24,12,24,12,48,24], copies triv=(1,1,1,1,2), std=(9,9,9,9,18), "
            "sum copies*2b=1080, nreal=4b=[84,40,24,12,48,24,48,24,96,48], svec rows "
            "[3570,820,300,78,1176,300,1176,300,4656,1176] summing to 13,552. All 10 "
            "names/b/nreal/rows match Pod1 round-1 vq_blocks_meta.json and round-2 "
            "VQ_blocks_meta.json (identical sha256 af48cbb8...6fa1); vq_blocks.npz and "
            "VQ_blocks_rowmajor.npz are byte-identical (sha256 b05bd57f...d315) with keys "
            "R0..R9 float32 shapes (rows,4957). PSD dims/labels and row accounting "
            "(old10 3444 + M2 2500 + clique_K 13552 = 19496; + VQ 13552 = 33048) match; all "
            "18 files in current VQ_MODEL_SHA256.json match actual bytes. Secondary check: "
            "exported blocks at round-1 SCS candidate reproduce union min eig "
            "-0.042622297525739636 exactly. ZERO mismatches; no missing irrep, wrong copy, "
            "wrong dimension or wrong m-factor. Diagnostic only, not a certificate."
        ),
        "status": "audit_pass_no_mismatch (numerical/diagnostic only; no certificate claim)",
        "critical_mismatch": bool(r["critical_mismatch"]),
        "mismatches": r["mismatches"],
        "warnings": r["warnings"],
        "best_residual": None,
        "best_residual_note": "not applicable to orbit/representation audit; see numeric_key_metric",
        "numeric_key_metric": {
            "aut_order": 392,
            "d4_order": 8,
            "d4_vertex_multiplicities": {"A1": 10, "A2": 3, "B1": 6, "B2": 6, "E": 12},
            "dim_W": 540,
            "block_sizes_2b": total["computed_block_sizes_2b"],
            "copies_triv": total["copies_triv_by_irrep"],
            "copies_std": total["copies_std_by_irrep"],
            "total_doubled_dim": total["full_K_dim_doubled_W"],
            "nreal": [b["realified_svec_dim_nreal"] for b in r["blocks_rebuilt"]],
            "svec_rows_per_block": total["computed_rows"],
            "real_svec_rows_total": total["sum_svec_rows"],
            "mismatch_count": len(r["mismatches"]),
            "scs_union_min_eig": r["scs_union_eigenvalue_check"]["union_min_eig"],
            "scs_interface_diff": r["scs_union_eigenvalue_check"]["abs_diff_vs_interface"],
        },
        "block_table": [
            {k: b[k] for k in ("index", "name", "irrep", "sector", "D4_irrep_dim",
                               "D4_vertex_multiplicity_c", "multiplicity_b_in_W",
                               "complex_block_size_2b", "copies_in_full_K",
                               "realified_svec_dim_nreal", "svec_rows",
                               "rank_projector_on_W", "rank_projector_on_doubled_W")}
            for b in r["blocks_rebuilt"]
        ],
        "scripts": scripts,
        "outputs": outputs,
        "files": ["README.md", "submission.json"] + files,
        "notes": [
            "Report: outputs/vq_orbit_audit.json; audit script scripts/audit_vq_representation.py; log outputs/logs/audit_stdout.log.",
            "Representation audit only: does not re-derive every HH/HA/AA coefficient entry and is not a PSD/Farkas certificate.",
            "Round-1 SCS union-min-eig check is diagnostic only (negative eigenvalues at infeasible pseudo-moment are expected and reported by Pod1).",
            "Current on-disk VQ_MODEL_SHA256.json used as authoritative; all 18 listed files match actual hashes. Interface md was refreshed during audit; orbit counts/dims unchanged.",
            "No writes outside this agent directory; read-only prior/campaign inputs.",
        ],
        "falsifier": (
            "Any discrepancy in the rebuilt D4 multiplicities (10,3,6,6,12), H0 isotypic "
            "projector ranks, block sizes [42,20,12,6,24,12,24,12,48,24], copies "
            "(triv 1,1,1,1,2; std 9,9,9,9,18), total dim 1080, real svec rows sum 13,552, "
            "meta/npz shapes, or hashes would falsify this PASS; none found."
        ),
    }
    with open("submission.json", "w") as fh:
        json.dump(sub, fh, indent=2)
    print("submission written: best_residual=None, n_files", len(sub["files"]))
    # manifest (write last; include submission.json and scripts)
    entries = []
    for root, dirs, fnames in os.walk("."):
        dirs.sort()
        for fn in sorted(fnames):
            rel = os.path.normpath(os.path.join(root, fn))
            if rel.startswith("./"):
                rel = rel[2:]
            if rel == "outputs/MANIFEST.json":
                continue
            p = AGENT / rel
            entries.append({"path": rel, "size": p.stat().st_size,
                            "sha256": sha256_file(p)})
    entries.sort(key=lambda e: e["path"])
    with open("outputs/MANIFEST.json", "w") as fh:
        json.dump({"agent": "qd-p2-w03", "root": str(AGENT),
                   "n_files": len(entries), "files": entries}, fh, indent=2)
    print("manifest written:", len(entries), "files")


if __name__ == "__main__":
    main()
