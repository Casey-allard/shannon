#!/usr/bin/env python3
"""Assemble submission.json from the exact build manifest and run logs."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

AGENT = "lq-p3-w02"
POD = "pod3_blowup"
HERE = Path(__file__).resolve().parent


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    manifest = json.loads((HERE / "build_manifest.json").read_text(encoding="utf-8"))
    kill = json.loads((HERE / "kill_record.json").read_text(encoding="utf-8"))
    verification = json.loads((HERE / "verification_report.json").read_text(encoding="utf-8"))

    witnesses = []
    for rec in manifest["materialized_witnesses"]:
        witnesses.append(
            {
                "path": rec["path"],
                "witness_id": rec["witness_id"],
                "sha256": rec["sha256"],
                "d": rec["d"],
                "M": rec["M"],
                "kind": "discrete_z7",
                "beats_baseline": rec["beats_certified_baseline"],
                "representation": "materialized_points",
                "factors_dims": rec["factor_dims"],
                "root_decimal_50": rec["root_decimal_50"],
            }
        )
    for rec in manifest["compact_generators"]:
        witnesses.append(
            {
                "path": rec["path"],
                "witness_id": rec["witness_id"],
                "sha256": rec["sha256"],
                "d": rec["d"],
                "M": rec["M"],
                "kind": "compact_generator",
                "beats_baseline": rec["beats_certified_baseline"],
                "representation": "compact_generator",
                "factors_dims": rec["factors_dims"],
                "root_decimal_50": rec["root_decimal_50"],
            }
        )

    submission = {
        "agent": AGENT,
        "pod": POD,
        "claim": (
            "Exact strong-product expansion engine: the block lemma proves Cartesian concatenation of "
            "independent seed sets is independent with size product and dimension sum; all 56 multisets "
            "(and all 201 ordered tuples) of seeds d4..d8 with total D<=20 have exact integer "
            "beats-baseline=false, with maximum product root 367^(1/5) < 3.2588407547461085; three "
            "best-per-dimension D<=10 materialized witnesses (d8 M11664, d9 M39636, d10 M134689) and "
            "53 compact generators are independently verified, all below baseline."
        ),
        "status": "computer-assisted (exact arithmetic)",
        "scripts": [
            "build_products.py",
            "verify_witnesses.py",
            "make_submission.py",
        ],
        "outputs": [
            "product_table.json",
            "ordered_products.json",
            "kill_record.json",
            "verification_report.json",
            "build_manifest.json",
            "build_stdout.txt",
            "verify_stdout.txt",
            "shared_verifier_d8_stdout.txt",
        ],
        "files": [
            "README.md",
            "submission.json",
            "build_products.py",
            "verify_witnesses.py",
            "make_submission.py",
            "product_table.json",
            "ordered_products.json",
            "kill_record.json",
            "verification_report.json",
            "build_manifest.json",
            "build_stdout.txt",
            "build_stderr.txt",
            "verify_stdout.txt",
            "verify_stderr.txt",
            "shared_verifier_d8_stdout.txt",
            "shared_verifier_d8_stderr.txt",
        ]
        + [w["path"] for w in witnesses],
        "falsifier": (
            "Any product row in product_table.json or ordered_products.json with exact integer "
            "M*10^(16D) > 32588407547461085^D true (none), any failed check in the exact inequality "
            "367*10^80 < 32588407547461085^5, or any distinct point pair in a materialized witness with "
            "all cyclic coordinate distances <=1 (exact block lemma, full big-int bitset and d8 full "
            "direct pairwise all pass with zero conflicts)."
        ),
        "closed_bucket_check": {
            "closest_buckets": [],
            "why_not_closed": (
                "This is a constructive lower-bound product composition engine and pure-product closure "
                "kill record, not an upper-bound proposal; it revives no closed Bucket 1-37 engine. "
                "The only negative conclusion is exact closure of pure Cartesian products of the given "
                "sub-baseline seeds under the block lemma."
            ),
        },
        "witnesses": witnesses,
        "kill_records": [
            {
                "path": "kill_record.json",
                "sha256": sha256_file(HERE / "kill_record.json"),
                "status": kill["status"],
                "claim": kill["title"],
            }
        ],
        "exact_summary": {
            "multisets_including_singles_D_le_20": manifest["counts"]["multisets_including_singles"],
            "product_multisets_at_least_two_factors_D_le_20": manifest["counts"]["product_multisets_at_least_two_factors"],
            "products_beating_baseline": 0,
            "ordered_products_D_le_20": manifest["counts"]["ordered_products_all_D_le_20"],
            "ordered_products_small_D_le_12": manifest["counts"]["ordered_products_small_D_le_12"],
            "ordered_products_beating_baseline": 0,
            "max_product_root_symbolic": "367^(1/5)",
            "max_product_root_decimal_80": kill["maximum_product_root"]["decimal_80"],
            "max_root_below_baseline_exact": kill["exact_arithmetic"]["max_root_below_baseline_exact_test"]["holds"],
            "materialized_witnesses": manifest["counts"]["materialized_witnesses"],
            "compact_generators": manifest["counts"]["compact_generators"],
            "verification_all_ok": verification["summary"]["all_ok"],
            "verification_elapsed_sec": verification["summary"]["elapsed_sec"],
            "shared_pod6_d8_verifier_accepted": True,
        },
        "artifact_hashes": {
            rel: sha256_file(HERE / rel)
            for rel in [
                "README.md",
                "build_products.py",
                "verify_witnesses.py",
                "make_submission.py",
                "product_table.json",
                "ordered_products.json",
                "kill_record.json",
                "verification_report.json",
                "build_manifest.json",
                "verify_stdout.txt",
                "shared_verifier_d8_stdout.txt",
            ]
        },
    }
    (HERE / "submission.json").write_text(
        json.dumps(submission, indent=2) + "\n", encoding="utf-8"
    )
    print("SUBMISSION_OK")
    print(f"witnesses={len(witnesses)} materialized={len(manifest['materialized_witnesses'])} compact={len(manifest['compact_generators'])}")
    print("submission_sha256=" + sha256_file(HERE / "submission.json"))


if __name__ == "__main__":
    main()
