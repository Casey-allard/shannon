#!/usr/bin/env python3
"""check_selftest_report.py -- independent contract checker for the JSON
summary report emitted by `checks/verify_lower_and_quantum.py --selftest`.

Owner: lq-pod6/lq-p6-w13 (Task w13).
Scope : research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/
        runs/round1/pod6_verifier/agents/lq-p6-w13/

The checker is standalone (Python standard library only) and deterministic.
It validates a *future* selftest report against:
  * selftest_matrix.json (the normative case matrix and tolerances), and
  * selftest_report.schema.json (the formal report schema; the same
    structural rules are enforced in-process so no third-party package is
    needed).

Usage:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
      check_selftest_report.py REPORT.json [--matrix MATRIX.json] \
      [--verifier PATH/TO/verify_lower_and_quantum.py] [--allow-fail]
  ... check_selftest_report.py --selfcheck
  ... check_selftest_report.py A.json --compare B.json

Checker exit codes:
  0  report conforms AND overall_status == "pass" and exit_code == 0
     (with --allow-fail: report merely conforms), or --selfcheck passed,
     or --compare reports determinism-equivalent reports
  1  report conforms but the selftest gate failed
     (overall_status == "fail" or exit_code != 0), or --compare differs,
     or --selfcheck failed
  2  usage / I/O error
  3  report or matrix violates the schema / selftest contract
"""
from __future__ import annotations

import argparse
import copy
import hashlib
import json
import re
import sys
from pathlib import Path
from typing import Any

HEX64_RE = re.compile(r"^[0-9a-f]{64}$")
CODE_RE = re.compile(r"^[A-Z][A-Z0-9_]*$")
CASE_ID_RE = re.compile(r"^(DISC|TORUS|NPA|POVM|LEAN)-(POS|NEG)-[A-Za-z0-9-]+$")
VERIFIER_PATH_RE = re.compile(r"^(.*/)?verify_lower_and_quantum\.py$")

ALLOWED_METHODS = (
    "bigint_bitmask",
    "direct_cyclic_chebyshev",
    "fraction_cyclic_linf",
    "npa_clarabel_receipt",
    "povm_gram_check",
    "povm_frame_consistency",
    "povm_orthogonality_check",
    "lean_static_scan",
    "lean_axiom_log",
)
AREA_ORDER = (
    "discrete",
    "torus",
    "npa_clarabel",
    "povm_gram_orthogonality",
    "lean_static_axioms",
)
TOLERANCE_KEYS = (
    "npa_residual_tol",
    "npa_gap_tol",
    "npa_psd_tol",
    "npa_dual_margin_min",
    "povm_residual_tol",
    "povm_psd_tol",
    "povm_rank_tol",
)
ENV_KEYS = (
    "python_version",
    "clarabel_version",
    "cvxpy_version",
    "numpy_version",
    "scipy_version",
)
TOP_KEYS = (
    "schema_version",
    "report_kind",
    "campaign",
    "verifier",
    "matrix",
    "environment",
    "tolerances",
    "overall_status",
    "exit_code",
    "summary",
    "areas",
    "cases",
)
SUMMARY_KEYS = (
    "total",
    "passed",
    "failed",
    "positive_total",
    "positive_passed",
    "negative_total",
    "negative_passed",
    "areas_total",
    "areas_passed",
)
AREA_KEYS = ("area_id", "total", "passed", "failed", "status")
CASE_KEYS = (
    "case_id",
    "area_id",
    "fixture_kind",
    "expected_verdict",
    "observed_verdict",
    "expected_primary_code",
    "observed_codes",
    "status",
    "methods",
)
METHOD_KEYS = ("method", "verdict", "codes")


class CheckError(Exception):
    """Schema or selftest-contract violation (checker exit code 3)."""


def canonical_bytes(obj: Any) -> bytes:
    return json.dumps(
        obj, sort_keys=True, separators=(",", ":"), ensure_ascii=False
    ).encode("utf-8")


def sha256_canonical(obj: Any) -> str:
    return hashlib.sha256(canonical_bytes(obj)).hexdigest()


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def is_int(x: Any) -> bool:
    return type(x) is int  # excludes bool


def is_nonneg_int(x: Any) -> bool:
    return is_int(x) and x >= 0


def check_no_floats(obj: Any, where: str = "$") -> None:
    """Deterministic reports contain no floating-point JSON numbers."""
    if isinstance(obj, float):
        raise CheckError(
            f"{where}: floating-point JSON number {obj!r} is forbidden; "
            "use fixed decimal strings for real measurements"
        )
    if isinstance(obj, dict):
        for k, v in obj.items():
            check_no_floats(v, f"{where}.{k}")
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            check_no_floats(v, f"{where}[{i}]")


def require_dict(obj: Any, where: str) -> dict:
    if type(obj) is not dict:
        raise CheckError(f"{where}: expected object, got {type(obj).__name__}")
    return obj


def require_list(obj: Any, where: str) -> list:
    if type(obj) is not list:
        raise CheckError(f"{where}: expected array, got {type(obj).__name__}")
    return obj


def require_str(obj: Any, where: str) -> str:
    if type(obj) is not str:
        raise CheckError(f"{where}: expected string, got {type(obj).__name__}")
    return obj


def require_exact_keys(obj: Any, keys: tuple[str, ...], where: str) -> dict:
    d = require_dict(obj, where)
    got = set(d.keys())
    want = set(keys)
    missing = sorted(want - got)
    extra = sorted(got - want)
    if missing or extra:
        raise CheckError(
            f"{where}: key mismatch (missing={missing}, extra={extra})"
        )
    return d


def check_codes(codes: Any, where: str) -> list[str]:
    arr = require_list(codes, where)
    out: list[str] = []
    for i, c in enumerate(arr):
        s = require_str(c, f"{where}[{i}]")
        if not CODE_RE.match(s):
            raise CheckError(f"{where}[{i}]: invalid failure code {s!r}")
        out.append(s)
    if len(set(out)) != len(out):
        raise CheckError(f"{where}: duplicate failure codes")
    if out != sorted(out):
        raise CheckError(f"{where}: codes must be sorted lexicographically")
    return out


def validate_matrix(matrix: Any) -> dict:
    m = require_dict(matrix, "matrix")
    for key in ("matrix_id", "matrix_version", "schema_version", "campaign"):
        if key not in m or type(m[key]) is not str or not m[key]:
            raise CheckError(f"matrix.{key}: missing or invalid string")
    if m["matrix_id"] != "lq-p6-w13-selftest-matrix-v1":
        raise CheckError(f"matrix.matrix_id: unexpected {m['matrix_id']!r}")
    tols = require_dict(m.get("tolerances"), "matrix.tolerances")
    if set(tols.keys()) != set(TOLERANCE_KEYS):
        raise CheckError(
            f"matrix.tolerances: keys {sorted(tols.keys())} != {sorted(TOLERANCE_KEYS)}"
        )
    for k in TOLERANCE_KEYS:
        if type(tols[k]) is not str or not tols[k]:
            raise CheckError(f"matrix.tolerances.{k}: expected decimal string")
    allowed_axioms = m.get("allowed_lean_axioms")
    if allowed_axioms != ["Classical.choice", "Quot.sound", "propext"]:
        raise CheckError("matrix.allowed_lean_axioms: unexpected allow-list")
    areas = require_list(m.get("areas"), "matrix.areas")
    if len(areas) != len(AREA_ORDER):
        raise CheckError(f"matrix.areas: expected {len(AREA_ORDER)} areas")
    seen_ids: set[str] = set()
    seen_area_ids: list[str] = []
    for ai, area in enumerate(areas):
        a = require_dict(area, f"matrix.areas[{ai}]")
        aid = a.get("area_id")
        if aid != AREA_ORDER[ai]:
            raise CheckError(
                f"matrix.areas[{ai}].area_id: expected {AREA_ORDER[ai]!r}, got {aid!r}"
            )
        seen_area_ids.append(aid)
        cases = require_list(a.get("cases"), f"matrix.areas[{ai}].cases")
        if not cases:
            raise CheckError(f"matrix.areas[{ai}].cases: empty")
        pos = neg = 0
        for ci, case in enumerate(cases):
            w = f"matrix.areas[{ai}].cases[{ci}]"
            c = require_dict(case, w)
            cid = c.get("case_id")
            if type(cid) is not str or not CASE_ID_RE.match(cid):
                raise CheckError(f"{w}.case_id: invalid {cid!r}")
            if cid in seen_ids:
                raise CheckError(f"{w}.case_id: duplicate {cid!r}")
            seen_ids.add(cid)
            kind = c.get("fixture_kind")
            if kind not in ("positive", "negative"):
                raise CheckError(f"{w}.fixture_kind: invalid {kind!r}")
            exp_verdict = "accept" if kind == "positive" else "reject"
            if c.get("expected_verdict") != exp_verdict:
                raise CheckError(f"{w}.expected_verdict: inconsistent with kind")
            primary = c.get("expected_primary_code")
            allowed = c.get("allowed_codes")
            methods = c.get("required_methods")
            if type(methods) is not list or any(
                not isinstance(x, str) or x not in ALLOWED_METHODS for x in methods
            ):
                raise CheckError(f"{w}.required_methods: invalid")
            if len(set(methods)) != len(methods):
                raise CheckError(f"{w}.required_methods: duplicates")
            if kind == "positive":
                pos += 1
                if primary is not None or allowed != []:
                    raise CheckError(
                        f"{w}: positive case must have primary=null and allowed_codes=[]"
                    )
                if not methods:
                    raise CheckError(f"{w}: positive case needs >=1 required method")
            else:
                neg += 1
                if type(primary) is not str or not CODE_RE.match(primary):
                    raise CheckError(f"{w}.expected_primary_code: invalid")
                if type(allowed) is not list or primary not in allowed:
                    raise CheckError(f"{w}.allowed_codes: must include primary code")
                if any(type(x) is not str or not CODE_RE.match(x) for x in allowed):
                    raise CheckError(f"{w}.allowed_codes: invalid code")
                if len(set(allowed)) != len(allowed):
                    raise CheckError(f"{w}.allowed_codes: duplicates")
        if pos < 1 or neg < 1:
            raise CheckError(
                f"matrix.areas[{ai}] ({aid}): needs at least one positive and one negative case"
            )
    if seen_area_ids != list(AREA_ORDER):
        raise CheckError("matrix.areas: area order mismatch")
    return m


def expected_case_lookup(matrix: dict) -> list[dict]:
    out: list[dict] = []
    for area in matrix["areas"]:
        for c in area["cases"]:
            out.append(
                {
                    "case_id": c["case_id"],
                    "area_id": area["area_id"],
                    "fixture_kind": c["fixture_kind"],
                    "expected_verdict": c["expected_verdict"],
                    "expected_primary_code": c["expected_primary_code"],
                    "allowed_codes": c["allowed_codes"],
                    "required_methods": c["required_methods"],
                }
            )
    return out


def expected_case_status(entry: dict, report_case: dict) -> bool:
    """Semantic pass condition for one selftest case."""
    observed = report_case["observed_verdict"]
    codes = report_case["observed_codes"]
    methods = report_case["methods"]
    allowed = set(entry["allowed_codes"])
    primary = entry["expected_primary_code"]
    # Accepted fixtures can never carry failure codes.
    if observed == "accept" and codes != []:
        return False
    for m in methods:
        if m["verdict"] == "accept" and m["codes"] != []:
            return False
        if m["verdict"] != observed:
            return False
        if entry["fixture_kind"] == "negative":
            if m["verdict"] != "reject":
                return False
            if not (set(m["codes"]) <= allowed and primary in m["codes"]):
                return False
        else:
            if m["verdict"] != "accept" or m["codes"] != []:
                return False
    if entry["fixture_kind"] == "positive":
        return observed == "accept" and codes == []
    return (
        observed == "reject"
        and set(codes) <= allowed
        and primary in codes
    )


def validate_report(
    report: Any, matrix: dict, *, verifier_path: Path | None = None
) -> tuple[list[str], bool, dict]:
    """Validate report; return (gate_failure_messages, gate_ok, meta).

    Raises CheckError for any schema/selftest-contract violation.
    gate_failure_messages is non-empty only when the report is structurally
    conforming but the selftest outcome itself is a failure.
    """
    r = require_dict(report, "report")
    check_no_floats(r)
    require_exact_keys(r, TOP_KEYS, "report")

    if r["schema_version"] != "1.0.0":
        raise CheckError(f"report.schema_version: expected '1.0.0', got {r['schema_version']!r}")
    if r["report_kind"] != "verify_lower_and_quantum_selftest":
        raise CheckError(f"report.report_kind: invalid {r['report_kind']!r}")
    if r["campaign"] != matrix["campaign"]:
        raise CheckError(
            f"report.campaign: expected {matrix['campaign']!r}, got {r['campaign']!r}"
        )

    # --- verifier ---
    v = require_exact_keys(r["verifier"], ("path", "sha256", "version"), "report.verifier")
    vp = require_str(v["path"], "report.verifier.path")
    if not VERIFIER_PATH_RE.match(vp):
        raise CheckError(
            f"report.verifier.path: must name verify_lower_and_quantum.py, got {vp!r}"
        )
    vs = require_str(v["sha256"], "report.verifier.sha256")
    if not HEX64_RE.match(vs):
        raise CheckError("report.verifier.sha256: expected 64 lowercase hex chars")
    require_str(v["version"], "report.verifier.version")
    if not v["version"]:
        raise CheckError("report.verifier.version: empty")
    if verifier_path is not None:
        actual = sha256_file(verifier_path)
        if actual != vs:
            raise CheckError(
                "report.verifier.sha256 does not match the supplied verifier file"
            )
    # The path prefix is not required to be checks/ because draft paths may differ,
    # but the canonical production path is checks/verify_lower_and_quantum.py.

    # --- matrix ---
    mx = require_exact_keys(
        r["matrix"], ("matrix_id", "matrix_version", "sha256"), "report.matrix"
    )
    if mx["matrix_id"] != matrix["matrix_id"]:
        raise CheckError(f"report.matrix.matrix_id: {mx['matrix_id']!r} mismatch")
    if mx["matrix_version"] != matrix["matrix_version"]:
        raise CheckError(f"report.matrix.matrix_version: {mx['matrix_version']!r} mismatch")
    actual_matrix_hash = sha256_canonical(matrix)
    if mx["sha256"] != actual_matrix_hash:
        raise CheckError(
            "report.matrix.sha256 does not equal canonical SHA-256 of selftest_matrix.json"
        )

    # --- environment ---
    env = require_exact_keys(r["environment"], ENV_KEYS, "report.environment")
    for k in ENV_KEYS:
        s = require_str(env[k], f"report.environment.{k}")
        if not s:
            raise CheckError(f"report.environment.{k}: empty")

    # --- tolerances ---
    tv = require_exact_keys(r["tolerances"], TOLERANCE_KEYS, "report.tolerances")
    for k in TOLERANCE_KEYS:
        if tv[k] != matrix["tolerances"][k]:
            raise CheckError(
                f"report.tolerances.{k}: expected {matrix['tolerances'][k]!r}, got {tv[k]!r}"
            )

    # --- status / exit code ---
    if r["overall_status"] not in ("pass", "fail"):
        raise CheckError("report.overall_status: must be 'pass' or 'fail'")
    if not is_int(r["exit_code"]) or r["exit_code"] not in (0, 1):
        raise CheckError("report.exit_code: must be integer 0 or 1")

    # --- cases ---
    entries = expected_case_lookup(matrix)
    cases = require_list(r["cases"], "report.cases")
    if len(cases) != len(entries):
        raise CheckError(
            f"report.cases: expected {len(entries)} cases, got {len(cases)}"
        )
    computed_status: list[str] = []
    area_stats = {
        aid: {"total": 0, "passed": 0, "failed": 0} for aid in AREA_ORDER
    }
    pos_total = neg_total = pos_passed = neg_passed = 0
    for i, (entry, case) in enumerate(zip(entries, cases)):
        w = f"report.cases[{i}]"
        c = require_exact_keys(case, CASE_KEYS, w)
        cid = c["case_id"]
        if cid != entry["case_id"]:
            raise CheckError(
                f"{w}.case_id: expected {entry['case_id']!r} in canonical matrix order, got {cid!r}"
            )
        if c["area_id"] != entry["area_id"]:
            raise CheckError(f"{w}.area_id: mismatch for {cid}")
        if c["fixture_kind"] != entry["fixture_kind"]:
            raise CheckError(f"{w}.fixture_kind: mismatch for {cid}")
        if c["expected_verdict"] != entry["expected_verdict"]:
            raise CheckError(f"{w}.expected_verdict: mismatch for {cid}")
        if c["expected_primary_code"] != entry["expected_primary_code"]:
            raise CheckError(f"{w}.expected_primary_code: mismatch for {cid}")
        if c["observed_verdict"] not in ("accept", "reject"):
            raise CheckError(f"{w}.observed_verdict: invalid")
        codes = check_codes(c["observed_codes"], f"{w}.observed_codes")
        methods = require_list(c["methods"], f"{w}.methods")
        if len(methods) != len(entry["required_methods"]):
            raise CheckError(
                f"{w}.methods: expected required methods {entry['required_methods']}, got {len(methods)} entries"
            )
        for j, (m_expected, m_raw) in enumerate(zip(entry["required_methods"], methods)):
            m = require_exact_keys(m_raw, METHOD_KEYS, f"{w}.methods[{j}]")
            if m["method"] != m_expected:
                raise CheckError(
                    f"{w}.methods[{j}].method: expected {m_expected!r}, got {m['method']!r}"
                )
            if m["verdict"] not in ("accept", "reject"):
                raise CheckError(f"{w}.methods[{j}].verdict: invalid")
            check_codes(m["codes"], f"{w}.methods[{j}].codes")
        if c["status"] not in ("pass", "fail"):
            raise CheckError(f"{w}.status: invalid")
        ok = expected_case_status(entry, c)
        want_status = "pass" if ok else "fail"
        if c["status"] != want_status:
            raise CheckError(
                f"{w}.status: report says {c['status']!r} but semantic contract computes {want_status!r} for {cid}"
            )
        computed_status.append(want_status)
        st = area_stats[entry["area_id"]]
        st["total"] += 1
        if ok:
            st["passed"] += 1
        else:
            st["failed"] += 1
        if entry["fixture_kind"] == "positive":
            pos_total += 1
            pos_passed += int(ok)
        else:
            neg_total += 1
            neg_passed += int(ok)

    # --- summary ---
    sm = require_exact_keys(r["summary"], SUMMARY_KEYS, "report.summary")
    for k in SUMMARY_KEYS:
        if not is_nonneg_int(sm[k]):
            raise CheckError(f"report.summary.{k}: expected non-negative integer")
    total = len(entries)
    passed = computed_status.count("pass")
    failed = total - passed
    if sm["total"] != total:
        raise CheckError(f"report.summary.total: expected {total}, got {sm['total']}")
    if sm["passed"] != passed or sm["failed"] != failed:
        raise CheckError(
            f"report.summary: passed/failed {sm['passed']}/{sm['failed']} != computed {passed}/{failed}"
        )
    if sm["positive_total"] != pos_total or sm["positive_passed"] != pos_passed:
        raise CheckError("report.summary: positive counts mismatch")
    if sm["negative_total"] != neg_total or sm["negative_passed"] != neg_passed:
        raise CheckError("report.summary: negative counts mismatch")

    # --- areas ---
    areas = require_list(r["areas"], "report.areas")
    if len(areas) != len(AREA_ORDER):
        raise CheckError(f"report.areas: expected {len(AREA_ORDER)} areas")
    area_pass_flags: list[bool] = []
    for i, aid in enumerate(AREA_ORDER):
        a = require_exact_keys(areas[i], AREA_KEYS, f"report.areas[{i}]")
        if a["area_id"] != aid:
            raise CheckError(
                f"report.areas[{i}].area_id: expected {aid!r}, got {a['area_id']!r}"
            )
        st = area_stats[aid]
        for k in ("total", "passed", "failed"):
            if not is_nonneg_int(a[k]):
                raise CheckError(f"report.areas[{i}].{k}: expected non-negative integer")
        if a["total"] != st["total"] or a["passed"] != st["passed"] or a["failed"] != st["failed"]:
            raise CheckError(
                f"report.areas[{i}] ({aid}): counts {a['total']}/{a['passed']}/{a['failed']} != computed {st['total']}/{st['passed']}/{st['failed']}"
            )
        want = "pass" if st["failed"] == 0 else "fail"
        if a["status"] != want:
            raise CheckError(f"report.areas[{i}].status: expected {want!r}")
        area_pass_flags.append(want == "pass")
    if sm["areas_total"] != len(AREA_ORDER):
        raise CheckError("report.summary.areas_total: expected 5")
    if sm["areas_passed"] != sum(area_pass_flags):
        raise CheckError("report.summary.areas_passed: mismatch")

    # --- overall consistency ---
    all_passed = failed == 0
    expected_overall = "pass" if all_passed else "fail"
    expected_exit = 0 if all_passed else 1
    if r["overall_status"] != expected_overall:
        raise CheckError(
            f"report.overall_status: expected {expected_overall!r} from case statuses, got {r['overall_status']!r}"
        )
    if r["exit_code"] != expected_exit:
        raise CheckError(
            f"report.exit_code: expected {expected_exit} from overall status, got {r['exit_code']}"
        )

    gate_failures: list[str] = []
    if not all_passed:
        failed_ids = [
            e["case_id"]
            for e, s in zip(entries, computed_status)
            if s != "pass"
        ]
        gate_failures.append(
            f"selftest overall_status={r['overall_status']} exit_code={r['exit_code']} "
            f"failed_cases={failed_ids}"
        )
    gate_ok = bool(all_passed and r["overall_status"] == "pass" and r["exit_code"] == 0)
    meta = {
        "total": total,
        "passed": passed,
        "failed": failed,
        "overall_status": r["overall_status"],
        "exit_code": r["exit_code"],
        "verifier_sha256": vs,
        "matrix_sha256": actual_matrix_hash,
        "failed_case_ids": [
            e["case_id"] for e, s in zip(entries, computed_status) if s != "pass"
        ],
    }
    return gate_failures, gate_ok, meta


def load_json(path: Path) -> Any:
    try:
        raw = path.read_bytes()
    except OSError as exc:
        raise IOError(f"cannot read {path}: {exc}") from exc
    try:
        text = raw.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise CheckError(f"{path}: not valid UTF-8: {exc}") from exc
    try:
        return json.loads(text)
    except json.JSONDecodeError as exc:
        raise CheckError(f"{path}: invalid JSON: {exc}") from exc


# ---------------------------------------------------------------------------
# Built-in selfcheck of the checker
# ---------------------------------------------------------------------------
def build_synthetic_report(matrix: dict) -> dict:
    """A synthetic conforming *passing* report (not produced by a real verifier).

    Used only by --selfcheck to exercise this checker; the verifier hash is
    all-zero to make clear it is not a real verifier run.
    """
    entries = expected_case_lookup(matrix)
    cases = []
    area_stats = {aid: {"total": 0, "passed": 0, "failed": 0} for aid in AREA_ORDER}
    for e in entries:
        ok = True
        methods = []
        for m in e["required_methods"]:
            if e["fixture_kind"] == "positive":
                methods.append({"method": m, "verdict": "accept", "codes": []})
            else:
                methods.append(
                    {"method": m, "verdict": "reject", "codes": [e["expected_primary_code"]]}
                )
        if e["fixture_kind"] == "positive":
            observed, codes = "accept", []
        else:
            observed, codes = "reject", [e["expected_primary_code"]]
        cases.append(
            {
                "case_id": e["case_id"],
                "area_id": e["area_id"],
                "fixture_kind": e["fixture_kind"],
                "expected_verdict": e["expected_verdict"],
                "observed_verdict": observed,
                "expected_primary_code": e["expected_primary_code"],
                "observed_codes": codes,
                "status": "pass" if ok else "fail",
                "methods": methods,
            }
        )
        st = area_stats[e["area_id"]]
        st["total"] += 1
        st["passed"] += int(ok)
    areas = []
    for aid in AREA_ORDER:
        st = area_stats[aid]
        areas.append(
            {
                "area_id": aid,
                "total": st["total"],
                "passed": st["passed"],
                "failed": st["failed"],
                "status": "pass" if st["failed"] == 0 else "fail",
            }
        )
    pos_total = sum(1 for e in entries if e["fixture_kind"] == "positive")
    neg_total = len(entries) - pos_total
    report = {
        "schema_version": "1.0.0",
        "report_kind": "verify_lower_and_quantum_selftest",
        "campaign": matrix["campaign"],
        "verifier": {
            "path": "checks/verify_lower_and_quantum.py",
            "sha256": "0" * 64,
            "version": "synthetic-checker-selfcheck",
        },
        "matrix": {
            "matrix_id": matrix["matrix_id"],
            "matrix_version": matrix["matrix_version"],
            "sha256": sha256_canonical(matrix),
        },
        "environment": {
            "python_version": "synthetic",
            "clarabel_version": "synthetic",
            "cvxpy_version": "synthetic",
            "numpy_version": "synthetic",
            "scipy_version": "synthetic",
        },
        "tolerances": dict(matrix["tolerances"]),
        "overall_status": "pass",
        "exit_code": 0,
        "summary": {
            "total": len(entries),
            "passed": len(entries),
            "failed": 0,
            "positive_total": pos_total,
            "positive_passed": pos_total,
            "negative_total": neg_total,
            "negative_passed": neg_total,
            "areas_total": len(AREA_ORDER),
            "areas_passed": len(AREA_ORDER),
        },
        "areas": areas,
        "cases": cases,
    }
    return report


def finalize_report(report: dict, matrix: dict) -> dict:
    """Recompute case statuses, counts, areas, overall status from observations.

    This is applied to *observation-mutated* synthetic reports so that they
    remain internally consistent failing reports (used to test the gate path).
    """
    r = copy.deepcopy(report)
    entries = expected_case_lookup(matrix)
    area_stats = {aid: {"total": 0, "passed": 0, "failed": 0} for aid in AREA_ORDER}
    for entry, case in zip(entries, r["cases"]):
        ok = expected_case_status(entry, case)
        case["status"] = "pass" if ok else "fail"
        st = area_stats[entry["area_id"]]
        st["total"] += 1
        if ok:
            st["passed"] += 1
        else:
            st["failed"] += 1
    for area in r["areas"]:
        st = area_stats[area["area_id"]]
        area["total"] = st["total"]
        area["passed"] = st["passed"]
        area["failed"] = st["failed"]
        area["status"] = "pass" if st["failed"] == 0 else "fail"
    cases = r["cases"]
    total = len(cases)
    passed = sum(1 for c in cases if c["status"] == "pass")
    r["summary"]["total"] = total
    r["summary"]["passed"] = passed
    r["summary"]["failed"] = total - passed
    for kind, tk, pk in (
        ("positive", "positive_total", "positive_passed"),
        ("negative", "negative_total", "negative_passed"),
    ):
        tot = sum(1 for c in cases if c["fixture_kind"] == kind)
        pas = sum(1 for c in cases if c["fixture_kind"] == kind and c["status"] == "pass")
        r["summary"][tk] = tot
        r["summary"][pk] = pas
    r["summary"]["areas_total"] = len(r["areas"])
    r["summary"]["areas_passed"] = sum(1 for a in r["areas"] if a["status"] == "pass")
    all_passed = passed == total
    r["overall_status"] = "pass" if all_passed else "fail"
    r["exit_code"] = 0 if all_passed else 1
    return r


def selfcheck(matrix: dict) -> tuple[bool, list[str]]:
    errors: list[str] = []
    report = build_synthetic_report(matrix)

    def expect_valid(label: str, rep: Any) -> None:
        try:
            fails, gate_ok, _ = validate_report(rep, matrix)
        except CheckError as exc:
            errors.append(f"{label}: expected valid, got CheckError: {exc}")
            return
        if fails or not gate_ok:
            errors.append(f"{label}: expected valid passing report, gate_ok={gate_ok}, fails={fails}")

    def expect_invalid(label: str, mutate) -> None:
        rep = copy.deepcopy(report)
        mutate(rep)
        try:
            validate_report(rep, matrix)
        except CheckError:
            return
        except Exception as exc:  # noqa: BLE001
            errors.append(f"{label}: unexpected exception {type(exc).__name__}: {exc}")
            return
        errors.append(f"{label}: mutant was wrongly accepted by validator")

    # 1. valid synthetic report
    expect_valid("valid_synthetic_report", report)

    # 2. deterministic environment-insensitive comparison
    rep_env = copy.deepcopy(report)
    rep_env["environment"]["python_version"] = "other-environment"
    if canonical_bytes(strip_environment(rep_env)) != canonical_bytes(strip_environment(report)):
        errors.append("environment_ignored_in_deterministic_compare: failed")
    rep_diff = copy.deepcopy(report)
    rep_diff["cases"][0]["status"] = "fail"
    if canonical_bytes(strip_environment(rep_diff)) == canonical_bytes(strip_environment(report)):
        errors.append("deterministic_compare_detects_diff: failed")

    # 3. mutants that must be rejected as schema/contract violations
    def m_float(r):
        r["summary"]["total"] = float(r["summary"]["total"])

    def m_timestamp(r):
        r["generated_at"] = "2026-12-21T00:00:00Z"

    def m_missing_case(r):
        r["cases"].pop()

    def m_reorder(r):
        r["cases"][0], r["cases"][1] = r["cases"][1], r["cases"][0]

    def m_duplicate_id(r):
        r["cases"][1]["case_id"] = r["cases"][0]["case_id"]

    def m_positive_rejected_inconsistent(r):
        c = next(c for c in r["cases"] if c["fixture_kind"] == "positive")
        c["observed_verdict"] = "reject"
        c["observed_codes"] = [c["expected_primary_code"] or "DISC_CONFLICT"]
        for m in c["methods"]:
            m["verdict"] = "reject"
            m["codes"] = ["DISC_CONFLICT"]

    def m_negative_accepted_inconsistent(r):
        c = next(c for c in r["cases"] if c["fixture_kind"] == "negative")
        c["observed_verdict"] = "accept"
        c["observed_codes"] = []
        for m in c["methods"]:
            m["verdict"] = "accept"
            m["codes"] = []

    def m_negative_wrong_code(r):
        c = next(c for c in r["cases"] if c["fixture_kind"] == "negative" and c["methods"])
        bad = "DISC_BOGUS"
        c["observed_codes"] = [bad]
        c["methods"][0]["codes"] = [bad]

    def m_missing_method(r):
        r["cases"][0]["methods"] = []

    def m_method_verdict_disagrees(r):
        c = next(c for c in r["cases"] if c["fixture_kind"] == "positive")
        c["methods"][0]["verdict"] = "reject"
        c["methods"][0]["codes"] = ["DISC_CONFLICT"]

    def m_count_mismatch(r):
        r["summary"]["failed"] = 1

    def m_area_count_mismatch(r):
        r["areas"][0]["passed"] -= 1

    def m_overall_fail_but_exit0(r):
        r["overall_status"] = "fail"

    def m_matrix_hash(r):
        r["matrix"]["sha256"] = "f" * 64

    def m_tolerance(r):
        r["tolerances"]["npa_residual_tol"] = "0.001"

    def m_unknown_case_key(r):
        r["cases"][0]["duration_ms"] = 0

    def m_schema_version(r):
        r["schema_version"] = "2.0.0"

    def m_code_not_sorted(r):
        c = next(c for c in r["cases"] if c["fixture_kind"] == "negative" and len(c["observed_codes"]) == 1)
        # add a lexicographically smaller allowed code? use an allowed code and
        # reorder to break sorting/unique rules on a case with 2 allowed codes
        # (POVM-NEG-claimed-residual-false allows two codes).
        c2 = next(
            x for x in r["cases"] if x["case_id"] == "POVM-NEG-claimed-residual-false"
        )
        c2["observed_codes"] = ["POVM_ORTHOGONALITY_RESIDUAL_EXCEEDS_TOL", "POVM_CLAIMED_RESIDUAL_MISMATCH"]

    def m_float_nested(r):
        r["cases"][0]["methods"][0]["codes"] = [1.5]

    mutants = [
        ("float_json_number", m_float),
        ("timestamp_extra_field", m_timestamp),
        ("missing_case", m_missing_case),
        ("reordered_cases", m_reorder),
        ("duplicate_case_id", m_duplicate_id),
        ("negative_accepted_but_status_pass", m_negative_accepted_inconsistent),
        ("negative_wrong_failure_code", m_negative_wrong_code),
        ("missing_required_method", m_missing_method),
        ("method_verdict_disagrees", m_method_verdict_disagrees),
        ("summary_count_mismatch", m_count_mismatch),
        ("area_count_mismatch", m_area_count_mismatch),
        ("overall_fail_with_exit_zero", m_overall_fail_but_exit0),
        ("matrix_hash_mismatch", m_matrix_hash),
        ("tolerance_tamper", m_tolerance),
        ("unknown_case_key", m_unknown_case_key),
        ("schema_version_wrong", m_schema_version),
        ("codes_not_sorted", m_code_not_sorted),
        ("nested_float_code", m_float_nested),
    ]
    for label, fn in mutants:
        expect_invalid(label, fn)

    # The positive_rejected_inconsistent mutant keeps status=pass while the
    # observation is wrong -> wrong status must be detected.
    expect_invalid("positive_rejected_with_pass_status", m_positive_rejected_inconsistent)

    # 4. Internally consistent failing report: schema-valid, gate must fail.
    failing = copy.deepcopy(report)
    c = next(c for c in failing["cases"] if c["fixture_kind"] == "negative" and c["methods"])
    c["observed_verdict"] = "accept"
    c["observed_codes"] = []
    for m in c["methods"]:
        m["verdict"] = "accept"
        m["codes"] = []
    failing = finalize_report(failing, matrix)
    try:
        fails, gate_ok, meta = validate_report(failing, matrix)
        if gate_ok:
            errors.append("consistent_failing_report: gate_ok must be False")
        if not fails or meta["overall_status"] != "fail" or meta["exit_code"] != 1:
            errors.append("consistent_failing_report: gate failure message/meta wrong")
        if not meta["failed_case_ids"]:
            errors.append("consistent_failing_report: failed_case_ids empty")
    except CheckError as exc:
        errors.append(f"consistent_failing_report: should be structurally valid, got: {exc}")

    return (len(errors) == 0), errors


def strip_environment(report: dict) -> dict:
    r = copy.deepcopy(report)
    r.pop("environment", None)
    return r


def cmd_validate(args: argparse.Namespace) -> int:
    matrix_path = Path(args.matrix)
    try:
        matrix_raw = load_json(matrix_path)
    except CheckError as exc:
        print(f"MATRIX-INVALID {exc}", file=sys.stderr)
        return 3
    except IOError as exc:
        print(f"USAGE-ERROR {exc}", file=sys.stderr)
        return 2
    try:
        matrix = validate_matrix(matrix_raw)
    except CheckError as exc:
        print(f"MATRIX-INVALID {exc}", file=sys.stderr)
        return 3

    if args.selfcheck:
        ok, errors = selfcheck(matrix)
        if not ok:
            for e in errors:
                print(f"SELFCHECK-FAIL {e}")
            return 1
        print("SELFCHECK PASS synthetic_report_valid=1 invalid_mutants_rejected=19/19 consistent_failing_report_gated=1")
        if args.report is None:
            return 0

    if args.report is None:
        print("USAGE-ERROR report path required unless --selfcheck alone", file=sys.stderr)
        return 2
    report_path = Path(args.report)
    try:
        report_raw = load_json(report_path)
    except CheckError as exc:
        print(f"REPORT-INVALID {exc}")
        return 3
    except IOError as exc:
        print(f"USAGE-ERROR {exc}", file=sys.stderr)
        return 2
    try:
        gate_failures, gate_ok, meta = validate_report(
            report_raw,
            matrix,
            verifier_path=Path(args.verifier) if args.verifier else None,
        )
    except CheckError as exc:
        print(f"REPORT-INVALID {exc}")
        return 3

    if args.compare:
        other_path = Path(args.compare)
        try:
            other_raw = load_json(other_path)
        except CheckError as exc:
            print(f"REPORT-INVALID {exc}")
            return 3
        except IOError as exc:
            print(f"USAGE-ERROR {exc}", file=sys.stderr)
            return 2
        try:
            _, _, meta2 = validate_report(
                other_raw,
                matrix,
                verifier_path=Path(args.verifier) if args.verifier else None,
            )
        except CheckError as exc:
            print(f"REPORT-INVALID {other_path}: {exc}")
            return 3
        a = canonical_bytes(strip_environment(report_raw))
        b = canonical_bytes(strip_environment(other_raw))
        if a != b:
            print(
                f"COMPARE-DIFFER reports differ outside environment "
                f"({report_path} vs {other_path})"
            )
            return 1
        print(
            f"COMPARE-OK deterministic=yes cases={meta['total']} "
            f"matrix_sha256={meta['matrix_sha256']}"
        )
        # Determinism check does not gate on overall pass unless every report is
        # required to pass; report equality is the contract here.
        return 0

    if gate_failures:
        if args.allow_fail:
            print(
                f"REPORT-OK-WITH-FAILURES cases={meta['total']} passed={meta['passed']} "
                f"failed={meta['failed']} overall_status={meta['overall_status']} "
                f"matrix_sha256={meta['matrix_sha256']}"
            )
            return 0
        print(
            f"REPORT-GATE-FAIL passed={meta['passed']} failed={meta['failed']} "
            f"overall_status={meta['overall_status']} exit_code={meta['exit_code']} "
            f"failed_cases={','.join(meta['failed_case_ids'])}"
        )
        return 1
    print(
        f"REPORT-OK cases={meta['total']} areas=5 overall=pass exit_code=0 "
        f"verifier_sha256={meta['verifier_sha256']} matrix_sha256={meta['matrix_sha256']}"
    )
    return 0


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(
        description="Validate a verify_lower_and_quantum.py --selftest JSON report against the w13 contract."
    )
    ap.add_argument("report", nargs="?", help="selftest report JSON to validate")
    ap.add_argument(
        "--matrix",
        default=str(Path(__file__).resolve().parent / "selftest_matrix.json"),
        help="selftest matrix JSON (default: sibling selftest_matrix.json)",
    )
    ap.add_argument(
        "--verifier",
        default=None,
        help="optional path to checks/verify_lower_and_quantum.py whose raw sha256 is checked against report.verifier.sha256",
    )
    ap.add_argument(
        "--compare",
        default=None,
        metavar="OTHER.json",
        help="also validate OTHER.json and require canonical equality ignoring environment",
    )
    ap.add_argument(
        "--allow-fail",
        action="store_true",
        help="accept a conforming report whose overall_status is fail (checker exit 0)",
    )
    ap.add_argument(
        "--selfcheck",
        action="store_true",
        help="run the checker's built-in valid/mutant self-tests",
    )
    args = ap.parse_args(argv)
    if args.selfcheck and args.compare and args.report is None:
        print("USAGE-ERROR --compare requires a report path", file=sys.stderr)
        return 2
    if not args.selfcheck and args.report is None:
        ap.print_usage(sys.stderr)
        print("USAGE-ERROR provide REPORT.json or --selfcheck", file=sys.stderr)
        return 2
    return cmd_validate(args)


if __name__ == "__main__":
    raise SystemExit(main())
