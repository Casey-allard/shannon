#!/usr/bin/env python3
"""Static source audit of the copied verifier v1.1.0 (read-only).

Records the exact hash/version, function line spans, acceptance lines, unused
pin constants, fixed tolerances/limits, CLI flags, and path-resolution logic.
Writes only evidence/source_audit.json.
"""
from __future__ import annotations

import ast
import hashlib
import json
import re
import sys
from pathlib import Path

EXPECTED_SHA = "da0a578ab9c4e7b9eba15d3b1648eb1ca47b11d320d665013e7b367023a2764d"


def find_campaign_root(start: Path) -> Path:
    for cand in (start, *start.parents):
        if (cand / "checks" / "verify_lower_and_quantum.py").is_file() and (cand / "COMMON_BRIEF.md").is_file():
            return cand
    raise SystemExit(f"cannot locate campaign root from {start}")


def main() -> int:
    here = Path(__file__).resolve().parent
    agent_dir = here.parent
    root = find_campaign_root(here)
    path = root / "checks" / "verify_lower_and_quantum.py"
    raw = path.read_bytes()
    src = raw.decode("utf-8")
    tree = ast.parse(src)

    def span(node):
        return [node.lineno, getattr(node, "end_lineno", node.lineno)]

    funcs = {n.name: span(n) for n in tree.body if isinstance(n, (ast.FunctionDef, ast.AsyncFunctionDef))}
    classes = {n.name: span(n) for n in tree.body if isinstance(n, ast.ClassDef)}
    assigns = {}
    for n in tree.body:
        if isinstance(n, ast.Assign) and len(n.targets) == 1 and isinstance(n.targets[0], ast.Name):
            try:
                val = ast.literal_eval(n.value)
            except Exception:
                val = None
            assigns[n.targets[0].id] = {"line": n.lineno, "value": val if isinstance(val, (int, float, str, bool, type(None))) else "<expr>"}

    def occ(name):
        return len(re.findall(r"(?<![A-Za-z0-9_])" + re.escape(name) + r"(?![A-Za-z0-9_])", src))

    pin_constants = {}
    for name in ("LEAN_PINNED_SHA256", "LEAN_EXPECTED_COMMIT", "LEAN_VERSION_REQUIRED",
                 "NPA_LEVEL", "NPA_GAP_TOL", "NPA_RESIDUAL_TOL", "NPA_PSD_TOL",
                 "NPA_EIG_MATCH_TOL", "NPA_MIN_MARGIN", "POVM_TRACE_TOL", "POVM_HERM_TOL",
                 "POVM_PSD_TOL", "POVM_COMPLETE_TOL", "POVM_GRAM_TOL", "POVM_ORTHO_TOL",
                 "POVM_RANK_TOL", "BASELINE_STR"):
        pin_constants[name] = {"occurrences": occ(name), "assigned": assigns.get(name)}

    flags = sorted(set(re.findall(r'parser\.add_argument\("(--[a-z0-9-]+)"', src)))
    schema_cli = sorted(set(re.findall(r'"(--[a-z0-9-]+)"', src)))

    acceptance_lines = []
    for i, line in enumerate(src.splitlines(), 1):
        if ("accepted = " in line or "accepted=True" in line or "accepted = True" in line
                or "chk.add(\"schema.claim_type\"" in line
                or "status_norm in (" in line):
            acceptance_lines.append({"line": i, "text": line.strip()})

    finding_anchors = {
        "npa_matrices_optional": {"lines": [1177, 1187], "if_line": 1178},
        "npa_self_declared_floats": {"lines": [1096, 1111]},
        "npa_eigenvalue_list_receipt": {"lines": [1208, 1220]},
        "npa_threshold_default_11": {"lines": [1251, 1258]},
        "npa_residual_token_test": {"lines": [1141, 1149]},
        "npa_status_decisive": {"lines": [1052, 1054]},
        "npa_float_conversion_sites": [],
        "povm_data_gated_block": {"lines": [1353, 1521]},
        "povm_acceptance": {"lines": [1521, 1523]},
        "lean_rerun_optional": {"lines": [2236, 2268]},
        "lean_capture_parse": {"lines": [2227, 2233]},
        "lean_pinned_finder": funcs.get("_find_pinned_lean"),
        "resolve_existing_ancestor_walk": funcs.get("_resolve_existing"),
        "scan_dir_gate": {"lines": [2583, 2591]},
        "scan_dir_walk": {"lines": [2592, 2619]},
        "explicit_paths_no_gate": {"lines": [2568, 2571]},
        "verify_loaded_object": funcs.get("verify_loaded_object"),
        "verify_paths": funcs.get("verify_paths"),
        "verify_npa": funcs.get("verify_npa"),
        "verify_povm": funcs.get("verify_povm"),
        "verify_lean": funcs.get("verify_lean"),
        "verify_discrete": funcs.get("verify_discrete"),
        "verify_torus": funcs.get("verify_torus"),
    }
    for i, line in enumerate(src.splitlines(), 1):
        if "float(primal)" in line or "float(threshold)" in line or "float(claimed" in line:
            finding_anchors["npa_float_conversion_sites"].append({"line": i, "text": line.strip()})

    limits = {
        "discrete_torus_d_range": "1..16 (lines 333, 340, 782; schema_witness_format)",
        "npa_required_level": 4,
        "torus_direct_fraction_switch": {"pairs_le": 120000, "line": 834,
                                         "schema_doc_claim": "Fraction direct for pairs*d <= 2e6"},
        "resolve_existing_ancestor_walks": 8,
        "lean_version_pin": "4.32.2 regex match line 2184-2187",
        "scan_suffix": ".json only",
        "selftest_wrapper_min_total": ">=60 (checks/test_verify_lower_and_quantum.py)",
    }

    out = {
        "tool": "source_audit_static.py",
        "verifier_path": "checks/verify_lower_and_quantum.py",
        "verifier_sha256": hashlib.sha256(raw).hexdigest(),
        "expected_sha256": EXPECTED_SHA,
        "sha256_matches": hashlib.sha256(raw).hexdigest() == EXPECTED_SHA,
        "bytes": len(raw),
        "lines": len(src.splitlines()),
        "tool_name": assigns.get("TOOL", {}).get("value"),
        "version": assigns.get("VERSION", {}).get("value"),
        "counts": {"functions": len(funcs), "classes": len(classes)},
        "selected_functions": {k: funcs.get(k) for k in (
            "loads_strict", "verify_discrete", "verify_torus", "verify_npa", "verify_povm",
            "verify_lean", "_verify_lean_legacy", "_find_pinned_lean", "_resolve_existing",
            "verify_paths", "verify_loaded_object", "exact_bound_certificate", "main")},
        "pin_and_tolerance_constants": pin_constants,
        "unused_pin_constants": [n for n in ("LEAN_PINNED_SHA256", "LEAN_EXPECTED_COMMIT")
                                 if pin_constants[n]["occurrences"] <= 1],
        "dead_legacy_lean_verifier": {"name": "_verify_lean_legacy",
                                      "occurrences": occ("_verify_lean_legacy"),
                                      "call_sites": 0 if occ("_verify_lean_legacy") == 1 else None},
        "cli_flags_from_parser": flags,
        "cli_flags_mentioned_in_source": schema_cli,
        "acceptance_and_status_lines": acceptance_lines,
        "finding_anchors": finding_anchors,
        "fixed_tolerances": {k: assigns[k]["value"] for k in assigns
                             if k.startswith(("NPA_", "POVM_"))},
        "limits": limits,
    }
    dst = agent_dir / "evidence" / "source_audit.json"
    dst.write_text(json.dumps(out, sort_keys=True, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(f"sha_matches={out['sha256_matches']} version={out['version']} lines={out['lines']} "
          f"functions={len(funcs)} unused_pin_constants={out['unused_pin_constants']} "
          f"legacy_lean_occurrences={occ('_verify_lean_legacy')}")
    print(f"report: {dst}")
    return 0 if out["sha256_matches"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
