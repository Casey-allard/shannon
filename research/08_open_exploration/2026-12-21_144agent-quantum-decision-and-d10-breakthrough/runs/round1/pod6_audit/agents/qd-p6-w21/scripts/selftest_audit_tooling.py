#!/usr/bin/env python3
"""Deterministic self-tests for the Pod 6 sync-audit tooling skeleton.

Runs ONLY on the synthetic fixtures inside this agent's own directory (plus,
with --include-seeds, the campaign seeds/ directory).  It never scans Pods
1-5.  No __pycache__/binaries are produced when run with the pinned
`python3 -B -W error` and PYTHONDONTWRITEBYTECODE=1.

    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error selftest_audit_tooling.py
    ... selftest_audit_tooling.py --include-seeds    # also fresh-audit seeds/ (~72 s)
"""
from __future__ import annotations

import argparse
import contextlib
import io
import json
import re
import shutil
import sys
import time
from fractions import Fraction
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

import audit_runner as ar  # noqa: E402
import discover_candidates as dc  # noqa: E402

AGENT_DIR = SCRIPT_DIR.parent
DEFAULT_CR = AGENT_DIR.parents[4]
FIXTURE_DIR = AGENT_DIR / "tests" / "fixtures" / "synthetic_pods"
SCHEMA_PATH = AGENT_DIR / "schemas" / "audit_ledger.schema.json"

HEX64 = re.compile(r"^[0-9a-f]{64}$")
TS = re.compile(r"^[0-9]{4}-[0-9]{2}-[0-9]{2}T[0-9]{2}:[0-9]{2}:[0-9]{2}Z$")

TOP_KEYS = {
    "schema", "ledger_kind", "generated_at_utc", "completed_at_utc", "tool",
    "campaign_root", "mode", "root_sync_signal", "scope", "verifier", "pod_roots",
    "summary", "candidates", "evidence_files", "verifier_runs", "scan_events",
    "anomalies", "infra_errors", "notes",
}
CAND_KEYS = {
    "path", "sha256", "size_bytes", "round", "pod", "pod_dir", "agent", "id",
    "role", "kind", "verifier_target", "claimed", "verdict", "verifier_status",
    "verified", "accepted", "failed_checks", "verified_beats_baseline", "notes",
}
CLAIMED_KEYS = {
    "M", "d", "record", "record_source", "root", "beats_certified_baseline",
    "minimal_M_to_beat_baseline", "claim_type", "claim_id", "witness_id",
    "threshold", "claimed_bound", "m", "level",
}
EVID_KEYS = {
    "path", "sha256", "size_bytes", "round", "pod", "pod_dir", "agent", "owner",
    "kind", "role", "verifier_target", "json_parse_ok", "notes",
}
SUMMARY_KEYS = {
    "total_files", "candidate_count", "evidence_count", "other_json_count",
    "candidates_by_kind", "evidence_by_kind", "pending_verification",
    "verified_survivors", "verified_ok", "accepted_certificates", "rejected",
    "not_checked", "claimed_baseline_beats", "verified_baseline_beats",
    "by_kind", "baseline_beats", "claimed_baseline_beats_list",
}
RUN_KEYS = {
    "slug", "round", "pod", "pod_dir", "scan_dir", "command", "cwd",
    "env_overrides", "exit_code", "report_path", "stderr_path", "completed_ok",
    "tool", "version", "report_ok", "summary", "discovery", "candidate_results",
    "scan_event_count", "duration_seconds", "error",
}
EVENT_KEYS = {"run_slug", "kind", "path", "ok", "failed_checks", "notes"}
PODROOT_KEYS = {
    "round", "pod", "path", "present", "candidate_count", "evidence_count",
    "other_json_count", "notes",
}
VERDICTS = {
    "pending", "not_checked", "verified", "verified_upper_exclusion",
    "verified_m11_code", "checks_passed_non_certificate",
    "checked_noncertificate", "rejected",
}
KINDS = {"discrete_z7", "continuous_torus", "npa_degree4", "povm_code",
         "lean_module", "pod5_lean_evidence"}


def is_int(x):
    return isinstance(x, int) and not isinstance(x, bool)


def validate_ledger(ledger: dict, cr: Path, *, check_files: bool = True) -> list[str]:
    """Independent structural + semantic validation of a ledger object."""
    errs: list[str] = []

    def err(msg):
        errs.append(msg)

    if not isinstance(ledger, dict):
        return ["ledger is not an object"]
    if set(ledger) != TOP_KEYS:
        err(f"top-level keys mismatch: missing={sorted(TOP_KEYS - set(ledger))} "
            f"extra={sorted(set(ledger) - TOP_KEYS)}")
    if ledger.get("schema") != dc.SCHEMA_ID:
        err("schema const mismatch")
    if ledger.get("ledger_kind") not in ("discovery", "verification"):
        err("bad ledger_kind")
    if not isinstance(ledger.get("generated_at_utc"), str) or not TS.match(ledger["generated_at_utc"]):
        err("bad generated_at_utc")
    if ledger.get("completed_at_utc") is not None and (
            not isinstance(ledger["completed_at_utc"], str) or not TS.match(ledger["completed_at_utc"])):
        err("bad completed_at_utc")
    if ledger.get("mode") not in ("live", "test"):
        err("bad mode")
    if not isinstance(ledger.get("root_sync_signal"), bool):
        err("bad root_sync_signal")
    tool = ledger.get("tool")
    if not isinstance(tool, dict) or set(tool) != {"name", "version"}:
        err("bad tool")
    v = ledger.get("verifier")
    if not isinstance(v, dict) or v.get("expected_sha256") != dc.EXPECTED_VERIFIER_SHA256 \
            or v.get("expected_version") != dc.EXPECTED_VERIFIER_VERSION:
        err("bad verifier identity block")
    scope = ledger.get("scope")
    if not isinstance(scope, dict) or set(scope) != {"rounds", "pods", "test_dir", "excluded"}:
        err("bad scope")
    for pr in ledger.get("pod_roots", []):
        if not isinstance(pr, dict) or set(pr) != PODROOT_KEYS:
            err("bad pod_roots entry keys")
            break
        if not isinstance(pr.get("present"), bool) or not is_int(pr.get("candidate_count")) \
                or pr["candidate_count"] < 0:
            err("bad pod_roots entry types")
            break

    # ---- candidates ----
    cands = ledger.get("candidates")
    if not isinstance(cands, list):
        return errs + ["candidates is not a list"]
    for i, c in enumerate(cands):
        tag = f"candidate[{i}] {c.get('path') if isinstance(c, dict) else '?'}"
        if not isinstance(c, dict):
            err(f"{tag}: not object")
            continue
        if set(c) != CAND_KEYS:
            err(f"{tag}: keys mismatch missing={sorted(CAND_KEYS - set(c))} extra={sorted(set(c) - CAND_KEYS)}")
            continue
        if c["role"] not in ("witness", "manifest") or c["kind"] not in KINDS:
            err(f"{tag}: bad role/kind")
        if c["verifier_target"] is not True:
            err(f"{tag}: verifier_target must be true")
        if c["verdict"] not in VERDICTS:
            err(f"{tag}: bad verdict {c['verdict']!r}")
        if c["verifier_status"] is not None and c["verifier_status"] not in VERDICTS:
            err(f"{tag}: bad verifier_status")
        if not isinstance(c["verified"], bool) or not isinstance(c["accepted"], bool):
            err(f"{tag}: verified/accepted not bool")
        if not isinstance(c["failed_checks"], list) or not all(isinstance(x, str) for x in c["failed_checks"]):
            err(f"{tag}: bad failed_checks")
        if c["verified"] and c["failed_checks"]:
            err(f"{tag}: verified true but failed_checks non-empty")
        if c["sha256"] is not None and not (isinstance(c["sha256"], str) and HEX64.match(c["sha256"])):
            err(f"{tag}: bad sha256 format")
        if c["kind"] not in dc.WITNESS_KINDS and c["verified_beats_baseline"] is not None:
            err(f"{tag}: non-witness verified_beats_baseline must be null")
        if c["kind"] in dc.WITNESS_KINDS and c["verified_beats_baseline"] is True and not c["verified"]:
            err(f"{tag}: verified_beats_baseline true but verified false")
        cl = c["claimed"]
        if not isinstance(cl, dict) or set(cl) != CLAIMED_KEYS:
            err(f"{tag}: claimed keys mismatch")
            continue
        if cl["M"] is not None and not (is_int(cl["M"]) and cl["M"] >= 1):
            err(f"{tag}: claimed.M bad")
        if cl["d"] is not None and not (is_int(cl["d"]) and 1 <= cl["d"] <= 16):
            err(f"{tag}: claimed.d bad")
        if cl["beats_certified_baseline"] is not None and not isinstance(cl["beats_certified_baseline"], bool):
            err(f"{tag}: claimed.beats bad")
        if cl["record"] is not None and not isinstance(cl["record"], str):
            err(f"{tag}: claimed.record must be str|null")
        if ledger["ledger_kind"] == "discovery":
            if c["verdict"] != "pending" or c["verified"] is not False or c["accepted"] is not False:
                err(f"{tag}: discovery candidate must be pending/unverified/unaccepted")
        else:
            if c["verdict"] == "pending":
                err(f"{tag}: verification ledger still has pending verdict")
        if check_files:
            p = cr / c["path"]
            if not p.is_file():
                err(f"{tag}: file does not exist")
            elif c["sha256"] is not None and dc.sha256_file(p) != c["sha256"]:
                err(f"{tag}: sha256 does not match file content")
            if c["kind"] in dc.WITNESS_KINDS and c["claimed"]["M"] is not None and c["claimed"]["d"] is not None:
                ex = dc.exact_baseline_compare(c["claimed"]["M"], c["claimed"]["d"])
                if ex["beats_certified_baseline"] != c["claimed"]["beats_certified_baseline"]:
                    err(f"{tag}: claimed baseline comparison inconsistent")

    # ---- evidence ----
    evids = ledger.get("evidence_files")
    if not isinstance(evids, list):
        return errs + ["evidence_files is not a list"]
    for i, e in enumerate(evids):
        tag = f"evidence[{i}] {e.get('path') if isinstance(e, dict) else '?'}"
        if not isinstance(e, dict):
            err(f"{tag}: not object")
            continue
        if set(e) != EVID_KEYS:
            err(f"{tag}: keys mismatch missing={sorted(EVID_KEYS - set(e))} extra={sorted(set(e) - EVID_KEYS)}")
            continue
        if e["kind"] not in dc.EVIDENCE_KINDS or e["role"] != "evidence" or e["verifier_target"] is not False:
            err(f"{tag}: bad role/kind/verifier_target")
        if e["sha256"] is not None and not (isinstance(e["sha256"], str) and HEX64.match(e["sha256"])):
            err(f"{tag}: bad sha256")
        if check_files:
            p = cr / e["path"]
            if not p.is_file():
                err(f"{tag}: file missing")
            elif e["sha256"] is not None and dc.sha256_file(p) != e["sha256"]:
                err(f"{tag}: evidence sha256 mismatch")

    # ---- runs / events ----
    for r in ledger.get("verifier_runs", []):
        if not isinstance(r, dict) or set(r) != RUN_KEYS:
            err("bad verifier_runs entry keys")
            break
    for ev in ledger.get("scan_events", []):
        if not isinstance(ev, dict) or set(ev) != EVENT_KEYS:
            err("bad scan_events entry keys")
            break
    if not all(isinstance(x, str) for x in ledger.get("anomalies", [])):
        err("anomalies not strings")
    if not all(isinstance(x, str) for x in ledger.get("infra_errors", [])):
        err("infra_errors not strings")
    if ledger.get("ledger_kind") == "discovery" and ledger.get("verifier_runs") != []:
        err("discovery ledger must have empty verifier_runs")

    # ---- summary recomputation (independent of compute_summary) ----
    s = ledger.get("summary")
    if not isinstance(s, dict) or set(s) != SUMMARY_KEYS:
        return errs + ["summary keys mismatch"]
    verified = [c for c in cands if c.get("verified") is True]
    accepted = [c for c in cands if c.get("accepted") is True]
    rejected = [c for c in cands if c.get("verdict") == "rejected"]
    not_checked = [c for c in cands if c.get("verdict") == "not_checked"]
    pending = [c for c in cands if c.get("verdict") == "pending"]
    vbeats = [c for c in cands if c.get("verified_beats_baseline") is True]
    cbeats = [c for c in cands if c["claimed"].get("beats_certified_baseline") is True]
    expected = {
        "total_files": len(cands) + len(evids),
        "candidate_count": len(cands),
        "evidence_count": len(evids),
        "pending_verification": len(pending),
        "verified_survivors": len(verified),
        "verified_ok": len(verified),
        "accepted_certificates": len(accepted),
        "rejected": len(rejected),
        "not_checked": len(not_checked),
        "claimed_baseline_beats": len(cbeats),
        "verified_baseline_beats": len(vbeats),
    }
    for key, want in expected.items():
        if s.get(key) != want:
            err(f"summary.{key}={s.get(key)!r} expected {want}")
    if set(s.get("candidates_by_kind", {})) != {c["kind"] for c in cands}:
        err("summary.candidates_by_kind key set mismatch")
    for k, n in s.get("candidates_by_kind", {}).items():
        if n != sum(1 for c in cands if c["kind"] == k):
            err(f"summary.candidates_by_kind[{k}] wrong")
    if set(s.get("evidence_by_kind", {})) != {e["kind"] for e in evids}:
        err("summary.evidence_by_kind key set mismatch")
    for k, n in s.get("evidence_by_kind", {}).items():
        if n != sum(1 for e in evids if e["kind"] == k):
            err(f"summary.evidence_by_kind[{k}] wrong")
    if [b["path"] for b in s.get("baseline_beats", [])] != [c["path"] for c in vbeats]:
        err("summary.baseline_beats paths mismatch")
    if [b["path"] for b in s.get("claimed_baseline_beats_list", [])] != [c["path"] for c in cbeats]:
        err("summary.claimed_baseline_beats_list paths mismatch")
    for kind in {c["kind"] for c in cands}:
        grp = [c for c in cands if c["kind"] == kind]
        want = {
            "candidates": len(grp),
            "verified_survivors": sum(1 for c in grp if c["verified"] is True),
            "accepted": sum(1 for c in grp if c["accepted"] is True),
            "rejected": sum(1 for c in grp if c["verdict"] == "rejected"),
            "verified_baseline_beats": sum(1 for c in grp if c["verified_beats_baseline"] is True),
        }
        if s.get("by_kind", {}).get(kind) != want:
            err(f"summary.by_kind[{kind}] mismatch: {s.get('by_kind', {}).get(kind)} != {want}")
    # claimed baseline minima: verify against TARGETS.md constants
    known_min = {7: 3904, 8: 12721, 9: 41455, 10: 135093, 11: 440246, 12: 1434689}
    for c in cands:
        cl = c["claimed"]
        if cl["d"] in known_min and cl["M"] is not None and is_int(cl["M"]):
            if cl["minimal_M_to_beat_baseline"] != known_min[cl["d"]]:
                err(f"{c['path']}: minimal_M_to_beat_baseline != TARGETS.md {known_min[cl['d']]}")
            if cl["beats_certified_baseline"] != (cl["M"] >= known_min[cl["d"]]):
                err(f"{c['path']}: claimed beats inconsistent with TARGETS.md threshold")
    return errs


def schema_shape_check() -> list[str]:
    """Sanity-check the JSON Schema file parses and declares the required fields."""
    errs = []
    try:
        schema = json.loads(SCHEMA_PATH.read_text(encoding="utf-8"))
    except Exception as exc:  # noqa: BLE001
        return [f"schema JSON does not parse: {exc}"]
    if schema.get("properties", {}).get("schema", {}).get("const") != dc.SCHEMA_ID:
        errs.append("schema const wrong")
    try:
        props = schema["$defs"]["candidate"]["required"]
        want = {"path", "sha256", "kind", "verdict", "failed_checks", "claimed", "verified", "notes"}
        if not want.issubset(set(props)):
            errs.append(f"candidate required missing: {sorted(want - set(props))}")
        cprops = schema["$defs"]["claimed"]["properties"]
        if not {"M", "record"}.issubset(set(cprops)):
            errs.append("claimed schema missing M/record")
    except Exception as exc:  # noqa: BLE001
        errs.append(f"schema defs malformed: {exc}")
    return errs


def run_all(cr: Path, *, include_seeds: bool, out_dir: Path) -> int:
    results: list[tuple[str, bool, str]] = []

    def check(name: str, cond: bool, detail: str = "") -> bool:
        results.append((name, bool(cond), detail))
        if not cond:
            print(f"FAIL {name}: {detail}")
        return bool(cond)

    # ---- unit: exact baseline comparisons / TARGETS.md thresholds ----
    targets = {7: 3904, 8: 12721, 9: 41455, 10: 135093, 11: 440246, 12: 1434689}
    ok = True
    for d, thr in targets.items():
        ex_hi = dc.exact_baseline_compare(thr, d)
        ex_lo = dc.exact_baseline_compare(thr - 1, d)
        ok = ok and ex_hi == {"beats_certified_baseline": True, "minimal_M_to_beat_baseline": thr}
        ok = ok and ex_lo == {"beats_certified_baseline": False, "minimal_M_to_beat_baseline": thr}
    check("exact_baseline_compare.TARGETS_thresholds_d7_to_d12", ok)
    ok = True
    for (M, d, beats, minimal) in [(367, 5, False, 368), (1120, 6, False, 1198),
                                    (134705, 10, False, 135093), (3904, 7, True, 3904)]:
        ex = dc.exact_baseline_compare(M, d)
        ok = ok and ex and ex["beats_certified_baseline"] == beats and ex["minimal_M_to_beat_baseline"] == minimal
    check("exact_baseline_compare.seeds_and_thresholds", bool(ok))
    check("exact_baseline_compare.invalid_inputs_none",
          dc.exact_baseline_compare(True, 7) is None and dc.exact_baseline_compare(0, 7) is None
          and dc.exact_baseline_compare(10, 17) is None and dc.exact_baseline_compare("10", 7) is None)

    # ---- unit: classifier / doc kinds / agent inference ----
    check("classify.witness", dc.classify_json_object({"kind": "discrete_z7"}) == "discrete_z7"
          and dc.classify_json_object({"kind": "continuous_torus"}) == "continuous_torus")
    check("classify.manifest", dc.classify_json_object({"manifest_kind": "npa_degree4"}) == "npa_degree4"
          and dc.classify_json_object({"manifest_kind": "povm_code"}) == "povm_code"
          and dc.classify_json_object({"manifest_kind": "lean_module"}) == "lean_module")
    check("classify.pod5_evidence",
          dc.classify_json_object({"schema": "pod5-lean-evidence/1"}) == "pod5_lean_evidence"
          and dc.classify_json_object({"modules": [], "lean": {}}) == "pod5_lean_evidence")
    check("classify.non_candidates_none",
          dc.classify_json_object({"hello": 1}) is None and dc.classify_json_object([1]) is None)
    check("doc_kind.names",
          dc.doc_kind_from_name("submission.json") == "submission"
          and dc.doc_kind_from_name("README.md") == "readme"
          and dc.doc_kind_from_name("POD_REPORT_R2.md") == "pod_report"
          and dc.doc_kind_from_name("POD_REPORT.json") == "pod_report"
          and dc.doc_kind_from_name("ROSTER.json") == "roster"
          and dc.doc_kind_from_name("ROSTER.md") == "roster"
          and dc.doc_kind_from_name("notes.json") is None)
    deep = "runs/round1/pod6_audit/agents/qd-p6-w21/tests/x/runs/round1/pod1_demo/agents/agent-a/submission.json"
    live = "runs/round1/pod1_quantum_upper/agents/qd-p1-w01/submission.json"
    check("infer_agent.last_agents_segment",
          dc.infer_agent(deep) == "agent-a" and dc.infer_agent(live) == "qd-p1-w01"
          and dc.infer_agent("runs/round1/pod1_quantum_upper/ROSTER.json") is None)

    # ---- isolation guards (must refuse live mode without root signal) ----
    refused = False
    try:
        dc.build_ledger(cr, test_dir=None, root_sync_signal=False)
    except dc.SyncSignalRequired:
        refused = True
    check("isolation.discover_refuses_live_without_signal", refused)
    buf = io.StringIO()
    with contextlib.redirect_stderr(buf):
        rc = ar.main([])
    check("isolation.runner_refuses_live_without_signal", rc == 3,
          f"runner returned {rc}, stderr={buf.getvalue()!r}")

    # ---- schema file shape ----
    shape_errs = schema_shape_check()
    check("schema_file.shape", not shape_errs, "; ".join(shape_errs))

    # ---- end-to-end on synthetic fixtures (own dir only) ----
    if not FIXTURE_DIR.is_dir():
        check("fixtures.present", False, f"missing {FIXTURE_DIR}")
    else:
        tmp = out_dir / f"_selftest_tmp_{time.time_ns()}"
        tmp.mkdir(parents=True, exist_ok=True)
        try:
            disc_ledger = dc.build_ledger(cr, test_dir=str(FIXTURE_DIR), root_sync_signal=False)
            disc_errs = validate_ledger(disc_ledger, cr, check_files=True)
            check("fixtures.discovery_ledger_valid", not disc_errs, "; ".join(disc_errs[:5]))
            check("fixtures.discovery_counts",
                  disc_ledger["summary"]["candidate_count"] == 3
                  and disc_ledger["summary"]["evidence_count"] == 9
                  and disc_ledger["summary"]["other_json_count"] == 1
                  and disc_ledger["summary"]["pending_verification"] == 3
                  and disc_ledger["summary"]["claimed_baseline_beats"] == 1
                  and disc_ledger["summary"]["verified_survivors"] == 0,
                  json.dumps(disc_ledger["summary"], sort_keys=True)[:400])
            ev_owner = {Path(e["path"]).name: e for e in disc_ledger["evidence_files"]}
            check("fixtures.agent_vs_pod_ownership",
                  all("agents/agent-a/" in p for p in
                      [c["path"] for c in disc_ledger["candidates"] if c["agent"] == "agent-a"])
                  and any(e["owner"] == "pod1" for e in disc_ledger["evidence_files"])
                  and any(e["owner"] == "pod2" for e in disc_ledger["evidence_files"])
                  and any(e["owner"] == "agent-a" for e in disc_ledger["evidence_files"]),
                  "owner inference")
            check("fixtures.evidence_kinds",
                  disc_ledger["summary"]["evidence_by_kind"] ==
                  {"pod_report": 2, "readme": 2, "roster": 3, "submission": 2},
                  str(disc_ledger["summary"]["evidence_by_kind"]))

            ledger, out_path, code = ar.run_audit(
                cr, test_dir=str(FIXTURE_DIR), root_sync_signal=False, out_dir=str(tmp))
            run_errs = validate_ledger(ledger, cr, check_files=True)
            check("fixtures.verification_ledger_valid", not run_errs, "; ".join(run_errs[:5]))
            check("fixtures.runner_exit_zero", code == 0, f"runner code {code}, infra={ledger['infra_errors']}")
            s = ledger["summary"]
            check("fixtures.verification_counts",
                  s["candidate_count"] == 3 and s["verified_survivors"] == 1
                  and s["accepted_certificates"] == 1 and s["rejected"] == 2
                  and s["not_checked"] == 0 and s["pending_verification"] == 0
                  and s["claimed_baseline_beats"] == 1 and s["verified_baseline_beats"] == 0,
                  json.dumps({k: s[k] for k in ("candidate_count", "verified_survivors",
                                                "accepted_certificates", "rejected",
                                                "claimed_baseline_beats", "verified_baseline_beats")}))
            by_name = {Path(c["path"]).name: c for c in ledger["candidates"]}
            good = by_name.get("valid_d2_M9.json", {})
            badw = by_name.get("invalid_claimed_baseline_d1_M4.json", {})
            badp = by_name.get("invalid_povm.json", {})
            check("fixtures.valid_witness_verified",
                  good.get("verdict") == "verified" and good.get("verified") is True
                  and good.get("accepted") is True and good.get("failed_checks") == []
                  and good.get("verified_beats_baseline") is False)
            check("fixtures.invalid_witness_rejected_with_checks",
                  badw.get("verdict") == "rejected" and badw.get("verified") is False
                  and "conflict_bigint_bitmask" in badw.get("failed_checks", [])
                  and "conflict_direct_cyclic" in badw.get("failed_checks", [])
                  and badw.get("claimed", {}).get("beats_certified_baseline") is True
                  and badw.get("verified_beats_baseline") is False)
            check("fixtures.invalid_povm_rejected",
                  badp.get("verdict") == "rejected" and badp.get("verified") is False
                  and any(x.startswith("schema.") for x in badp.get("failed_checks", [])))
            check("fixtures.claimed_beat_not_counted_as_verified",
                  [Path(b["path"]).name for b in s["baseline_beats"]] == []
                  and [Path(b["path"]).name for b in s["claimed_baseline_beats_list"]]
                  == ["invalid_claimed_baseline_d1_M4.json"])
            check("fixtures.discovery_verification_same_candidate_set",
                  {c["path"] for c in disc_ledger["candidates"]}
                  == {c["path"] for c in ledger["candidates"]})
            runs = ledger["verifier_runs"]
            cmd_ok = (len(runs) == 1 and runs[0]["completed_ok"] is True
                      and runs[0]["command"][1:4] == ["-B", "-W", "error"]
                      and "--scan-dir" in runs[0]["command"]
                      and "--authorize-pod-scan" in runs[0]["command"]
                      and "--rerun-lean" in runs[0]["command"]
                      and runs[0]["env_overrides"] == {"CUDA_VISIBLE_DEVICES": "",
                                                        "PYTHONDONTWRITEBYTECODE": "1"})
            check("fixtures.runner_verifier_invocation_flags", cmd_ok)
            check("fixtures.no_infra_errors_or_anomalies",
                  ledger["infra_errors"] == [] and ledger["anomalies"] == [],
                  f"infra={ledger['infra_errors']} anomalies={ledger['anomalies']}")
        finally:
            shutil.rmtree(tmp, ignore_errors=True)

    # ---- optional seeds audit ----
    if include_seeds:
        seeds = cr / "seeds"
        tmp = out_dir / f"_selftest_seeds_{time.time_ns()}"
        tmp.mkdir(parents=True, exist_ok=True)
        try:
            t0 = time.monotonic()
            ledger, _out_path, code = ar.run_audit(
                cr, test_dir=str(seeds), root_sync_signal=False, out_dir=str(tmp))
            dt = round(time.monotonic() - t0, 2)
            errs = validate_ledger(ledger, cr, check_files=True)
            check("seeds.verification_ledger_valid", not errs, "; ".join(errs[:5]))
            s = ledger["summary"]
            check("seeds.seed_witnesses_verified",
                  code == 0 and s["candidate_count"] == 2 and s["verified_survivors"] == 2
                  and s["accepted_certificates"] == 2 and s["rejected"] == 0
                  and s["claimed_baseline_beats"] == 0 and s["verified_baseline_beats"] == 0,
                  f"code={code} summary={json.dumps(s, sort_keys=True)[:300]}")
            print(f"seeds audit duration: {dt}s")
        finally:
            shutil.rmtree(tmp, ignore_errors=True)

    passed = sum(1 for _, ok_, _ in results if ok_)
    total = len(results)
    for name, ok_, detail in results:
        print(f"{'PASS' if ok_ else 'FAIL'} {name}" + (f" :: {detail}" if detail and not ok_ else ""))
    print(f"selftest: {passed}/{total} passed, {total - passed} failed")
    return 0 if passed == total else 1


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description="Deterministic self-tests for Pod 6 audit tooling.")
    ap.add_argument("--campaign-root", default=None)
    ap.add_argument("--include-seeds", action="store_true",
                    help="also fresh-audit campaign seeds/ (d10 run ~72 s)")
    ap.add_argument("--out-dir", default=None,
                    help="directory for transient self-test outputs (default <agent>/out)")
    args = ap.parse_args(argv)
    cr = Path(args.campaign_root).resolve() if args.campaign_root else DEFAULT_CR
    out_dir = Path(args.out_dir).resolve() if args.out_dir else (AGENT_DIR / "out")
    out_dir.mkdir(parents=True, exist_ok=True)
    return run_all(cr, include_seeds=args.include_seeds, out_dir=out_dir)


if __name__ == "__main__":
    raise SystemExit(main())
