#!/usr/bin/env python3
"""make_templates.py (qd-p4-w19) -- build ready-to-fill V_Q-shape rational_farkas
system templates from the read-only Pod1 Round-2 model metadata, plus a
manifest field reference.  The produced shape templates contain PLACEHOLDER
zero coefficients: they are parser/format fixtures only, NOT the V_Q model.
"""
from __future__ import annotations
import json, os, sys
from pathlib import Path

sys.dont_write_bytecode = True
os.environ.setdefault("PYTHONDONTWRITEBYTECODE", "1")
os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

HERE = Path(__file__).resolve().parent
CAMP = HERE.parents[4]
POD1_MODEL = CAMP / "runs" / "round2" / "pod1_quantum_upper_vq" / "model"
sys.path.insert(0, str(HERE))
from build_rational_manifest import canonical_json, canonical_sha256, sha256_bytes, system_hashes, validate_system_basic  # noqa: E402


def main():
    outdir = HERE / "templates"
    outdir.mkdir(exist_ok=True)
    info = {}
    labels_path = POD1_MODEL / "VQ_psd_labels.json"
    if labels_path.exists():
        lab = json.loads(labels_path.read_text())
        labels, dims = lab["labels"], lab["dims"]
        info["source"] = str(labels_path)
        info["source_sha256"] = sha256_bytes(labels_path.read_bytes())
        info["n_blocks"] = len(labels)
        info["dims"] = dims
    else:
        # fallback constants documented in VQ_MODEL_INTERFACE.md
        labels = [f"block{i}" for i in range(32)]
        dims = [42, 20, 12, 6, 24, 12, 24, 12, 48, 24, 50, 49, 84, 40, 24, 12, 48, 24, 48, 24, 96, 48,
                84, 40, 24, 12, 48, 24, 48, 24, 96, 48]
        info["source"] = "hard-coded fallback (VQ_psd_labels.json absent)"
    assert len(labels) == len(dims) == 32
    assert sum(d * (d + 1) // 2 for d in dims) == 33048

    # full 32-block V_Q-shape template, L=1 placeholder equation, rhs 0
    blocks = [{"name": nm, "size": int(d), "constraint_coeffs": [{"sparse": []}]}
              for nm, d in zip(labels, dims)]
    system_full = {"psd_blocks": blocks, "rhs": ["0"], "free_variables": []}
    validate_system_basic(system_full)
    p_full = outdir / "VQ_full_shape_TEMPLATE.json"
    p_full.write_text(canonical_json(system_full) + "\n", encoding="utf-8")
    h_full = system_hashes(system_full)
    info["VQ_full_shape_TEMPLATE"] = {
        "path": str(p_full.name), "raw_file_sha256": sha256_bytes(p_full.read_bytes()),
        "canonical_hashes": h_full,
        "note": "PLACEHOLDER zero coefficients, L=1, rhs 0; replace with exact rational V_Q model before any certification",
    }

    # 10 V_Q blocks only
    vq_blocks = [b for b in blocks if b["name"].startswith("VQ:")]
    system_vq = {"psd_blocks": vq_blocks, "rhs": ["0"], "free_variables": []}
    validate_system_basic(system_vq)
    p_vq = outdir / "VQ_ten_blocks_shape_TEMPLATE.json"
    p_vq.write_text(canonical_json(system_vq) + "\n", encoding="utf-8")
    info["VQ_ten_blocks_shape_TEMPLATE"] = {
        "path": str(p_vq.name), "raw_file_sha256": sha256_bytes(p_vq.read_bytes()),
        "canonical_hashes": system_hashes(system_vq),
        "nblocks": len(vq_blocks),
        "total_svec_rows": sum(d * (d + 1) // 2 for d in [b["size"] for b in vq_blocks]),
    }

    # manifest field reference (placeholders as strings; NOT a verifier-valid manifest)
    field_ref = {
        "manifest_kind": "rational_farkas",
        "claim_id": "<unique-id>",
        "claim_type": "exclusion_certificate | feasibility_certificate | diagnostic",
        "system": {"path": "<optional-external-system.json>", "sha256": "<RAW-FILE-sha256-hex64>"},
        "certificate": {
            "kind": "infeasibility_farkas | feasibility_primal",
            "y": ["<optional full y, must equal map @ reduced_y>"],
            "claimed_dual_objective": "<optional exact = y.rhs, must be < 0 for acceptance>",
            "claimed_margin": "<optional exact = -y.rhs > 0>",
            "psd_factors": {"<block_name>": {"weights": ["<w_j>=0"], "vectors": [["<v_j,i>"]]}},
            "blocks": {"<block_name>": "<dense or {sparse:[[i,j,rat],...]}> (primal only)"},
            "free_values": ["<optional, length = #free variables; default []>"],
        },
        "reconstruction": {
            "map": [["<L x R rational matrix; R>=1>"]],
            "reduced_y": ["<length R rational vector>"],
            "system_sha256": "<canonical sha256 of system object>",
            "blocks_sha256": "<canonical sha256 of system.psd_blocks>",
            "equations_sha256": "<canonical sha256 of {rhs, free_variables}>",
            "reduced_system_sha256": "<only if reduced_system present>",
        },
        "target": "<optional metadata object, not validated>",
        "source": "<optional metadata object, not validated>",
    }
    (outdir / "manifest_field_reference.json").write_text(json.dumps(field_ref, indent=1) + "\n")
    (outdir / "TEMPLATE_README.md").write_text(TEMPLATE_README, encoding="utf-8")
    (HERE / "outputs" / "templates_build.json").write_text(json.dumps(info, indent=1, sort_keys=True) + "\n")
    print(json.dumps(info, indent=1, sort_keys=True))


TEMPLATE_README = """# V_Q rational_farkas templates (qd-p4-w19)

These files are FORMAT TEMPLATES, not model data and not certificates.

- `VQ_full_shape_TEMPLATE.json` — 32 PSD blocks with the exact Round-2 V_Q
  model labels/sizes (`old:*` 12, `clique_K:*` 10, `VQ:*` 10; total svec rows
  33,048). `constraint_coeffs` are placeholder empty sparse matrices, L=1,
  `rhs=["0"]`, `free_variables=[]`. Replace with the exact rational V_Q
  system once Pod1 exports `VQ_exact_rational_*` (VQ_MODEL_INTERFACE §6).
- `VQ_ten_blocks_shape_TEMPLATE.json` — the 10 V_Q Gram blocks only
  (`VQ:A1_triv` ... `VQ:E_std`, svec rows 13,552).
- `manifest_field_reference.json` — field skeleton (placeholders; not valid
  JSON rationals on purpose).

Working accepted/rejected example manifests are generated by
`../test_parser_roundtrip.py` into `../fixtures/` (canonical hashes in
`../outputs/roundtrip_summary.json`).  For a real certificate, build with
`../build_rational_manifest.py --system <VQ_exact_system.json> --mode farkas
--reduced-y <...> --map <...> --reference-system --claim-type
exclusion_certificate --target sign_binding_metadata.json --verify
--require-accepted`.

## CRITICAL SIGN BUG (Round-2 lead/w12/w08 confirmed)

The published Pod1 Round-2 VQ export has PSD rows 19496..33048 (the 10 V_Q
Gram blocks, 13,552 svec rows) with **+R instead of -R** in the conic form
`A x + s = b`; it therefore enforces `K_V <= 0` and is INVALID.  Any rational
dual manifest MUST be bound to the **CORRECTED-SIGN** exact rational system
(VQ rows negated: `A_vq = -Rstack`, 13,552 rows negated), NOT the published
sign.  Pin `reconstruction.system_sha256` (and raw file sha256 if referenced)
to that corrected exact system; carry `sign_binding_metadata.json` in the
manifest `target`/`source` metadata and run `../sign_binding_check.py`.  A
manifest hashing an uncorrected model system must be rejected in handoff,
even if `verify_rational_farkas.py` returns accepted for that system.
"""


if __name__ == "__main__":
    main()
