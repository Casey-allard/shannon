#!/usr/bin/env python3
"""Probe documented edge behaviours of checks/verify_rational_farkas.py v1.0.1.

Writes deterministic JSON on stdout.  Every case is a real call into the
verifier module's ``verify_manifest_obj`` (no shared code with the builder).
"""
from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[5]
sys.path.insert(0, str(ROOT / "checks"))
import verify_rational_farkas as v  # noqa: E402


def sha_canon(obj):
    return hashlib.sha256(json.dumps(obj, sort_keys=True, separators=(",", ":"),
                                     ensure_ascii=True, allow_nan=False)
                          .encode("utf-8")).hexdigest()


def rec(system, map_rows, reduced_y):
    return {"map": map_rows, "reduced_y": reduced_y,
            "system_sha256": sha_canon(system),
            "blocks_sha256": sha_canon(system["psd_blocks"]),
            "equations_sha256": sha_canon({"rhs": system["rhs"],
                                           "free_variables": system["free_variables"]})}


def run(obj):
    r = v.verify_manifest_obj(obj, "<probe>")
    return {"ok": r.get("ok"), "accepted": r.get("accepted"),
            "failed_checks": [c["name"] for c in r.get("checks", []) if not c["ok"]],
            "summary": r.get("summary", {})}


def main():
    out = {"verifier_version": v.VERSION,
           "verifier_sha256": hashlib.sha256((ROOT / "checks" /
                                              "verify_rational_farkas.py").read_bytes()).hexdigest()}

    # 1. sparse symmetric certificate block in a feasibility_primal certificate
    sys1 = {"psd_blocks": [{"name": "M", "size": 2,
                            "constraint_coeffs": [{"sparse": [[0, 0, 1], [1, 1, 1]]}]}],
            "rhs": [2], "free_variables": []}
    m1 = {"manifest_kind": "rational_farkas", "claim_id": "sparse-primal",
          "claim_type": "feasibility_certificate", "system": sys1,
          "certificate": {"kind": "feasibility_primal",
                          "blocks": {"M": {"sparse": [[0, 0, 1], [1, 1, 1]]}}},
          "reconstruction": rec(sys1, [[1]], [0])}
    out["sparse_certificate_block_accepted"] = run(m1)

    # 2. non-reduced rational strings are parsed by value but change hashes
    #    system: 2x = -1/2, x >= 0  -> infeasible; y = 1/2 gives S = 1 >= 0,
    #    y.rhs = -1/4 < 0.
    sys_a = {"psd_blocks": [{"name": "x", "size": 1, "constraint_coeffs": [[[2]]]}],
             "rhs": ["-1/2"], "free_variables": []}
    sys_b = json.loads(json.dumps(sys_a))
    sys_b["rhs"] = ["-2/4"]
    out["non_reduced_rational_accepted"] = run(
        {"manifest_kind": "rational_farkas", "claim_id": "nonreduced",
         "claim_type": "exclusion_certificate", "system": sys_a,
         "certificate": {"kind": "infeasibility_farkas",
                         "claimed_dual_objective": "-1/4"},
         "reconstruction": rec(sys_a, [[1]], ["1/2"])})
    out["hash_encoding_sensitive"] = {
        "rhs_1_over_2_hash": sha_canon(sys_a), "rhs_2_over_4_hash": sha_canon(sys_b),
        "hashes_differ": sha_canon(sys_a) != sha_canon(sys_b),
        "note": "Canonical JSON normalises key order/whitespace but NOT rational string spelling."}

    # 3. "+5", "007", "1/02" are accepted by the rational regex/parser
    accepted_forms = {}
    for s in ["+5", "007", "1/02", "2/4", "-0/3"]:
        try:
            accepted_forms[s] = str(v.parse_rational(s, "probe"))
        except Exception as exc:
            accepted_forms[s] = f"REJECTED: {exc}"
    out["rational_string_forms"] = accepted_forms

    # 4. float in unused metadata still passes v1.0.1
    sys4 = {"psd_blocks": [{"name": "x", "size": 1, "constraint_coeffs": [[[-1]]]}],
            "rhs": [1], "free_variables": []}
    m4 = {"manifest_kind": "rational_farkas", "claim_id": "meta-float",
          "claim_type": "exclusion_certificate", "system": sys4,
          "certificate": {"kind": "infeasibility_farkas"},
          "reconstruction": rec(sys4, [[1]], [-1]),
          "unused": {"float": 0.5}, "target": {"threshold": 2.5}}
    out["float_in_unused_metadata"] = run(m4)

    # 5. target/source recorded only when dicts; strings silently not echoed
    m5 = json.loads(json.dumps(m4))
    m5.pop("unused")
    m5["target"] = "a string target"
    r5 = v.verify_manifest_obj(m5, "<probe>")
    out["non_dict_target_ignored"] = {"ok": r5.get("ok"), "accepted": r5.get("accepted"),
                                      "target_in_result": "target" in r5}

    # 6. sparse lower triangle rejected; duplicate pair rejected
    bads = {}
    for name, sparse in [("lower", [[1, 0, -1]]), ("dup", [[0, 0, 1], [0, 0, 1]]),
                         ("index_out", [[0, 2, 1]])]:
        sb = {"psd_blocks": [{"name": "X", "size": 2,
                              "constraint_coeffs": [{"sparse": sparse}]}],
              "rhs": [1], "free_variables": []}
        mb = {"manifest_kind": "rational_farkas", "claim_id": "bad-" + name,
              "claim_type": "exclusion_certificate", "system": sb,
              "certificate": {"kind": "infeasibility_farkas"},
              "reconstruction": rec(sb, [[1]], [-1])}
        bads[name] = run(mb)
    out["sparse_invalid_rejected"] = bads

    # 7. empty free_values vs explicit null, and missing certificate.blocks
    out["free_values_null_rejected"] = run(
        {"manifest_kind": "rational_farkas", "claim_id": "null-fv",
         "claim_type": "feasibility_certificate",
         "system": {"psd_blocks": [{"name": "x", "size": 1,
                                    "constraint_coeffs": [[[1]]]}],
                    "rhs": [1], "free_variables": []},
         "certificate": {"kind": "feasibility_primal", "blocks": {"x": [[1]]},
                         "free_values": None},
         "reconstruction": rec({"psd_blocks": [{"name": "x", "size": 1,
                                               "constraint_coeffs": [[[1]]]}],
                                "rhs": [1], "free_variables": []}, [[1]], [0])})
    print(json.dumps(out, indent=1, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
