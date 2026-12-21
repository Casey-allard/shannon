#!/usr/bin/env python3
"""Validate lq-p6-w08 compliance-matrix integrity; write VALIDATION.json only here."""
from __future__ import annotations
from fractions import Fraction
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[7]
JSON_PATH = HERE / "COMPLIANCE_MATRIX.json"
MD_PATH = HERE / "COMPLIANCE_MATRIX.md"
SUBMISSION_PATH = HERE / "submission.json"
VAL_PATH = HERE / "VALIDATION.json"
CHECKS = []


def check(name, condition, detail=""):
    CHECKS.append({"check": name, "pass": bool(condition), "detail": detail})


raw = JSON_PATH.read_bytes()
md = MD_PATH.read_text(encoding="utf-8")
m = json.loads(raw)
check("json_parses_and_schema", m.get("schema") == "lq-p6-w08-compliance-matrix-v1", m.get("schema"))

# Read-only source integrity (the five mandated documents + templates + seeds README).
source_ok = True
source_details = []
for s in m["read_only_inputs"]:
    p = REPO / s["repo_relative_path"]
    got = hashlib.sha256(p.read_bytes()).hexdigest() if p.is_file() else "MISSING"
    ok = got == s["sha256"]
    source_ok &= ok
    source_details.append({"path": s["repo_relative_path"], "pass": ok, "sha256": got})
check("normative_source_hashes_unchanged", source_ok, source_details)

# Exact baseline and all d=1..16 minimal thresholds.
base = Fraction("3.2588407547461085")
expected = {}
for d in range(1, 17):
    p = base ** d
    expected[d] = p.numerator // p.denominator + 1
th = {x["d"]: x["min_M_to_beat"] for x in m["baseline"]["thresholds_d1_to_d16"]}
check("exact_baseline_reduced", m["baseline"]["certified_lower_fraction_reduced"] == f"{base.numerator}/{base.denominator}", f"{base.numerator}/{base.denominator}")
check("exact_thresholds_d1_d16", th == expected, expected)
check("table_thresholds_d5_d16", all(th[d] == v for d, v in {5: 368, 6: 1198, 7: 3904, 8: 12721, 9: 41455, 10: 135093, 11: 440246, 12: 1434689, 13: 4675422, 14: 15236456, 15: 49653182, 16: 161811813}.items()), th)
check("subbaseline_intermediates_fail", all(Fraction(x) <= base ** d for d, x in {6: 1186, 7: 3865, 8: 12596, 4: 108}.items()), "1186,3865,12596,108")
check("d5_368_beats", Fraction(368) > base ** 5 and Fraction(367) <= base ** 5, "368 > baseline^5 >= 367")

# Requirement/test cross-reference and coverage.
reqs = m["requirements"]
tests = m["tests"]
rids = [r["id"] for r in reqs]
tids = [t["id"] for t in tests]
check("requirement_ids_unique", len(rids) == len(set(rids)), len(rids))
check("test_ids_unique", len(tids) == len(set(tids)), len(tids))
check("all_requirements_mandatory", all(r["mandatory"] is True for r in reqs))
check("every_requirement_has_existing_test", all(r["test_ids"] and set(r["test_ids"]) <= set(tids) for r in reqs))
check("every_test_maps_to_existing_requirement", all(t["requirement_ids"] and set(t["requirement_ids"]) <= set(rids) for t in tests))
req_test_map = {r["id"]: set(r["test_ids"]) for r in reqs}
check("reverse_test_mapping_complete", all(t["id"] in req_test_map[rid] for t in tests for rid in t["requirement_ids"]))
check("test_pass_fail_present", all(t["pass"].strip() and t["fail"].strip() and t["procedure"].strip() for t in tests))
check("amb_all_resolve", all(a["acceptance_test_ids"] and set(a["acceptance_test_ids"]) <= set(tids) for a in m["ambiguities_and_resolutions"]), len(m["ambiguities_and_resolutions"]))
check("all_44_test_families_core_present", {"ST-DISC-METHODS-01", "ST-TOR-PASS-01", "ST-TOR-BADDENOM-01", "ST-Q-DUAL-01", "ST-Q-POVM-GRAM-01", "ST-Q-POVM-ORTH-01", "ST-LEAN-AXIOM-01", "ST-DETERMINISM-01", "AUD-PATH-01", "SYNC01-01", "SYNC02-01"} <= set(tids))

# Closed catalogue: exact 1..37 plus extra named lines.
b_ids = [b["bucket"] for b in m["closed_buckets"]]
check("buckets_exact_1_to_37", b_ids == list(range(1, 38)), b_ids[:2] + b_ids[-2:])
check("all_buckets_closed", all(b["status"] == "closed" and b["closure_anchor"] and b["reject_if"] for b in m["closed_buckets"]))
extra_ids = {e["id"] for e in m["extra_closed_or_inadmissible"]}
check("extra_closures_present", {"POD1C", "T4-SHEARER-TC-1118", "P3-SINGLE-VERTEX-LOCAL-FIELD-VARIANCE", "OLD-DEGREE3-SCS-PSEUDOMOMENT"} <= extra_ids, sorted(extra_ids))
check("three_gate_filter_present", len(m["closed_bucket_audit"]["three_gate_filter"]) == 3)

# Protected/old-tournament path audit contract and case coverage.
pa = m["path_audit"]
must_protected = {"ShannonC7/", "papers/", "research/02_discovery_stages/", "research/05_exact_theta_stages/"}
check("protected_prefixes_exact", must_protected <= set(pa["protected_prefixes"]) and "RESULTS.md" in pa["protected_exact_files"])
check("old_tournament_prefix_exact", pa["old_tournament_prefix"] == "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/")
check("path_cases_17", len(pa["test_cases"]) == 17 and pa["test_id"] == "AUD-PATH-01")
check("path_requires_rename_and_symlink", "source" in pa["rename_copy_rule"] and "resolve" in pa["symlink_rule"] and "default-deny" in pa["allowed_change_set"]["root"].lower())
check("path_zero_forbidden_pass_condition", all(x in pa["pass_condition"] for x in ["protected_hits == []", "old_tournament_hits == []", "outside_allowed_scope_hits == []"]))

# Markdown mirror contains every ID and key table content.
md_ids_ok = all(rid in md for rid in rids) and all(tid in md for tid in tids) and all(a["id"] in md for a in m["ambiguities_and_resolutions"])
check("markdown_contains_all_requirement_test_ambiguity_ids", md_ids_ok)
check("markdown_contains_all_bucket_titles", all(b["title"] in md for b in m["closed_buckets"]))
check("markdown_mentions_key_resolutions", all(s in md for s in ["AMB-012", "AMB-013", "OLD-DEGREE3-SCS-PSEUDOMOMENT", "FAIL_PATH_AUDIT"]))

# Submission schema (if already written).
sub_ok = False
if SUBMISSION_PATH.is_file():
    s = json.loads(SUBMISSION_PATH.read_text(encoding="utf-8"))
    need = {"agent", "pod", "claim", "status", "scripts", "outputs", "files", "falsifier", "closed_bucket_check"}
    allowed = set(m["status_semantics"]["submission_status_enum"])
    sub_ok = need <= set(s) and s.get("agent") == "lq-p6-w08" and s.get("pod") == "pod6_verifier" and s.get("status") in allowed
    sub_ok &= all((HERE / p).is_file() or p == "VALIDATION.json" for p in s["scripts"] + s["outputs"] + s["files"])
    sub_ok &= isinstance(s["closed_bucket_check"], dict) and "closest_buckets" in s["closed_bucket_check"] and bool(s["closed_bucket_check"].get("why_not_closed"))
check("submission_json_schema_and_paths", sub_ok, str(SUBMISSION_PATH.name))

artifacts = {}
for p in [JSON_PATH, MD_PATH, HERE / "build_compliance_matrix.py", HERE / "validate_compliance_matrix.py"]:
    if p.is_file():
        artifacts[p.name] = {"bytes": p.stat().st_size, "sha256": hashlib.sha256(p.read_bytes()).hexdigest()}
if SUBMISSION_PATH.is_file():
    artifacts[SUBMISSION_PATH.name] = {"bytes": SUBMISSION_PATH.stat().st_size, "sha256": hashlib.sha256(SUBMISSION_PATH.read_bytes()).hexdigest()}

all_pass = all(c["pass"] for c in CHECKS)
result = {
    "validator": "validate_compliance_matrix.py",
    "artifact_schema": m["schema"],
    "all_pass": all_pass,
    "checks_total": len(CHECKS),
    "checks_passed": sum(c["pass"] for c in CHECKS),
    "checks": CHECKS,
    "artifact_hashes": artifacts,
    "summary": m["summary"],
}
VAL_PATH.write_text(json.dumps(result, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
print(json.dumps({k: result[k] for k in ["artifact_schema", "all_pass", "checks_total", "checks_passed", "artifact_hashes"]}, indent=2))
raise SystemExit(0 if all_pass else 1)
