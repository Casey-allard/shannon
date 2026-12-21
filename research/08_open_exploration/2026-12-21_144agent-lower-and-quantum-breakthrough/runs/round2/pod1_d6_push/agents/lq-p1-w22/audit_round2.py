#!/usr/bin/env python3
"""Round-2 (task-29) independent exact witness audit for the Pod-1 d6 push.

Agent: lq-p1-w22   Pod: pod1_d6_push   Tree: tree-cf3b9aaf4be9b9c1
Audit only -- this script never claims a record.

Verifies:
  * the starting witness runs/round2/pod1_d6_push/START_d6_M1120.json
  * every witness_*.json under runs/round2/pod1_d6_push/agents/
with the two independent exact methods imported from verify_witness.py
(M1 big-integer 7^d-bit bitmask; M2 direct cyclic Chebyshev pairwise), plus
format / d / claimed_M / distinct / in-range checks, SHA-256, exact rational
baseline threshold, witness_id uniqueness (content-consistent ids), and the
shared Pod-6 verifier result (pod6_verifier_results.json) when available.

Baseline: Theta(C7) >= 3.2588407547461085.  Exact thresholds:
d6 M >= 1198, d5 M >= 368 (also d4 113, d7 3904, d8 12721, ... by the same
exact Fraction inequality).  Any d6 1121 <= M <= 1197 is an INTERMEDIATE
record only and is explicitly NOT a certified-baseline improvement.

Maintains:
  verified_report_round2.json   latest full report
  start_verification.json       latest START witness record
  scan_history_round2.json      append-only per-scan summary

Writes only inside this directory. Reads others' witness_*.json read-only.
"""

from __future__ import annotations

import hashlib
import json
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

sys.dont_write_bytecode = True

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import verify_witness as core  # noqa: E402

CAMP = HERE.parents[4]
POD_ROOT = CAMP / "runs" / "round2" / "pod1_d6_push"
AGENTS_ROOT = POD_ROOT / "agents"
START_PATH = POD_ROOT / "START_d6_M1120.json"
START_M = 1120
START_D = 6
ROUND2_START_M = {5: 367, 6: 1120}

TARGET_MIN = {d: core.min_integer_beating_baseline(d) for d in (4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16)}

# sanity: required round-2 targets
assert TARGET_MIN[6] == 1198, TARGET_MIN[6]
assert TARGET_MIN[5] == 368, TARGET_MIN[5]


def utc_now():
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def content_digest(points):
    """Hash of the canonical sorted point set (None if points unavailable)."""
    try:
        canon = sorted(tuple(int(v) for v in p) for p in points)
    except Exception:
        return None
    blob = json.dumps(canon, separators=(",", ":")).encode("ascii")
    return hashlib.sha256(blob).hexdigest()


def verify_record(path: Path, origin: str, start_digest=None, start_sha=None, start_points_set=None):
    t0 = time.perf_counter()
    try:
        raw = path.read_bytes()
    except Exception as exc:
        return {
            "agent": "lq-p1-w22",
            "pod": "pod1_d6_push",
            "role": "independent_audit_only_no_record_claim",
            "origin": origin,
            "path": str(path),
            "relative_path": path.relative_to(CAMP).as_posix() if path.is_relative_to(CAMP) else str(path),
            "file_sha256": None,
            "sha256": None,
            "witness_id": None,
            "d": None,
            "claimed_M": None,
            "actual_M": None,
            "pass": False,
            "fail": True,
            "error": "%s: %s" % (type(exc).__name__, str(exc)),
            "format": {"ok": False, "errors": ["file read error"], "warnings": []},
            "methods": {},
            "timestamp_utc": utc_now(),
            "elapsed_s": round(time.perf_counter() - t0, 4),
        }
    digest = core.sha256_bytes(raw)
    try:
        obj = json.loads(raw.decode("utf-8"))
        rec = core.verify_discrete_witness(obj, source_path=str(path), file_sha256=digest)
    except Exception as exc:
        rec = {
            "agent": "lq-p1-w22",
            "pod": "pod1_d6_push",
            "role": "independent_audit_only_no_record_claim",
            "source_path": str(path),
            "file_sha256": digest,
            "witness_id": None,
            "d": None,
            "claimed_M": None,
            "actual_M": None,
            "pass": False,
            "fail": True,
            "parse_error": "%s: %s" % (type(exc).__name__, str(exc)),
            "format": {"ok": False, "errors": ["JSON parse error"], "warnings": []},
            "methods": {},
            "certified_baseline_improvement": False,
            "timestamp_utc": utc_now(),
            "elapsed_s": round(time.perf_counter() - t0, 4),
        }
    rec = dict(rec)
    rec["origin"] = origin
    rec["is_starting_witness"] = origin == "starting_witness"
    rec["path"] = str(path)
    rec["relative_path"] = path.relative_to(CAMP).as_posix() if path.is_relative_to(CAMP) else str(path)
    rec["sha256"] = digest
    rec["timestamp_utc"] = utc_now()
    try:
        st = path.stat()
        rec["file_size_bytes"] = int(st.st_size)
        rec["file_mtime_ns"] = int(st.st_mtime_ns)
    except OSError:
        pass

    d = rec.get("d")
    M = rec.get("actual_M")
    # round-2 specific labels
    relevant = isinstance(d, int) and d in (5, 6)
    rec["round2_relevant_d"] = relevant
    rec["round2_min_M_to_beat_certified_baseline"] = TARGET_MIN.get(d) if isinstance(d, int) else None
    raw_ineq = isinstance(d, int) and isinstance(M, int) and d in TARGET_MIN and core.baseline_inequality(M, d)
    rec["round2_exact_inequality_M_gt_baseline_pow_d"] = bool(raw_ineq)
    rec["round2_meets_certified_baseline_target"] = bool(relevant and isinstance(M, int) and raw_ineq)
    # note: core's certified_baseline_improvement already = pass and exact inequality
    rec["round2_certified_baseline_improvement"] = bool(rec.get("pass") is True and raw_ineq)

    if relevant and isinstance(M, int):
        start_m = ROUND2_START_M[d]
        rec["round2_start_M"] = start_m
        rec["round2_exceeds_start_record"] = bool(M > start_m)
        rec["round2_equals_start_record"] = bool(M == start_m)
        if rec.get("pass") is not True:
            rec["round2_class"] = "invalid"
        elif raw_ineq:
            rec["round2_class"] = "certified_baseline_improvement"
        elif M > start_m:
            rec["round2_class"] = "intermediate_new_record_only"
        elif M == start_m:
            rec["round2_class"] = "equals_starting_record"
        else:
            rec["round2_class"] = "below_start_record"
    else:
        rec["round2_start_M"] = None
        rec["round2_exceeds_start_record"] = None
        rec["round2_equals_start_record"] = None
        rec["round2_class"] = (
            "other_d_not_round2_target" if isinstance(d, int) else "unparseable_d"
        )

    # canonical content + comparison with START
    pts = None
    if "obj" in locals() and isinstance(obj, dict):
        rawpts = obj.get("points")
        if isinstance(rawpts, list) and all(isinstance(p, list) for p in rawpts):
            try:
                pts = [tuple(int(v) for v in p) for p in rawpts]
            except Exception:
                pts = None
    rec["canonical_point_set_sha256"] = content_digest(pts) if pts is not None else None
    rec["same_sha256_as_start"] = bool(start_sha is not None and digest == start_sha)
    if pts is not None and start_points_set is not None and d == START_D:
        rec["same_point_set_as_start"] = set(pts) == start_points_set
    else:
        rec["same_point_set_as_start"] = None
    # clean internal helper key
    rec.pop("_points", None)
    rec["elapsed_s"] = round(time.perf_counter() - t0, 4)
    return rec, (pts if pts is not None else None)


def load_pod6_results():
    p = HERE / "pod6_verifier_results.json"
    if not p.exists():
        return None
    try:
        return json.loads(p.read_text(encoding="utf-8"))
    except Exception as exc:
        return {"error": "%s: %s" % (type(exc).__name__, exc), "results": []}


def scan_round2(write_report=True, verbose=True):
    t_scan = utc_now()

    # ---- START witness ----
    start_raw = START_PATH.read_bytes() if START_PATH.exists() else None
    start_sha = core.sha256_bytes(start_raw) if start_raw is not None else None
    start_points_set = None
    start_digest = None
    if start_raw is not None:
        try:
            sobj = json.loads(start_raw.decode("utf-8"))
            spts = sobj.get("points")
            if isinstance(spts, list) and all(isinstance(p, list) for p in spts):
                start_points_set = set(tuple(int(v) for v in p) for p in spts)
                start_digest = content_digest(spts)
        except Exception:
            pass

    records = []
    points_by_path = {}
    if START_PATH.exists():
        srec, spts = verify_record(
            START_PATH,
            "starting_witness",
            start_digest=start_digest,
            start_sha=start_sha,
            start_points_set=start_points_set,
        )
        records.append(srec)
        points_by_path[srec["relative_path"]] = spts
    else:
        records.append(
            {
                "agent": "lq-p1-w22",
                "pod": "pod1_d6_push",
                "origin": "starting_witness",
                "is_starting_witness": True,
                "path": str(START_PATH),
                "relative_path": START_PATH.relative_to(CAMP).as_posix(),
                "pass": False,
                "fail": True,
                "error": "START witness file missing",
                "timestamp_utc": utc_now(),
            }
        )

    # ---- witness_*.json under agents/ ----
    files = []
    if AGENTS_ROOT.exists():
        files = sorted(
            (p for p in AGENTS_ROOT.rglob("witness_*.json") if p.is_file()),
            key=lambda p: p.as_posix(),
        )
    for f in files:
        rec, pts = verify_record(
            f,
            "agents_witness_scan",
            start_digest=start_digest,
            start_sha=start_sha,
            start_points_set=start_points_set,
        )
        records.append(rec)
        points_by_path[rec["relative_path"]] = pts

    # ---- witness_id uniqueness audit (content-consistent ids) ----
    id_groups = {}
    content_groups = {}
    for r in records:
        wid = r.get("witness_id")
        if isinstance(wid, str) and wid:
            id_groups.setdefault(wid, []).append(r)
        cdig = r.get("canonical_point_set_sha256")
        if cdig:
            content_groups.setdefault(cdig, []).append(r)

    id_group_summary = []
    collision_ids = []
    for wid, rs in sorted(id_groups.items()):
        shas = sorted(set(r.get("file_sha256") for r in rs))
        cdigs = sorted(set(r.get("canonical_point_set_sha256") for r in rs if r.get("canonical_point_set_sha256")))
        same_content = len(cdigs) <= 1
        id_group_summary.append(
            {
                "witness_id": wid,
                "n_files": len(rs),
                "paths": [r["relative_path"] for r in rs],
                "file_sha256s": shas,
                "same_content": bool(same_content),
                "distinct_content_digests": len(cdigs),
            }
        )
        if not same_content:
            collision_ids.append(wid)
        for r in rs:
            r["witness_id_n_files_with_this_id"] = len(rs)
            r["witness_id_unique_across_files"] = len(rs) == 1
            r["witness_id_content_consistent"] = bool(same_content)
            r["witness_id_collision_different_content"] = not same_content
            if same_content and len(rs) > 1:
                r["witness_id_status"] = "duplicate_same_content"
            elif not same_content:
                r["witness_id_status"] = "collision_different_content"
            else:
                r["witness_id_status"] = "unique"

    alias_groups = []
    for cdig, rs in content_groups.items():
        ids = sorted(set(str(r.get("witness_id")) for r in rs))
        if len(rs) > 1 and len(ids) > 1:
            alias_groups.append(
                {
                    "canonical_point_set_sha256": cdig,
                    "paths": [r["relative_path"] for r in rs],
                    "witness_ids": ids,
                }
            )
        for r in rs:
            if len(rs) > 1:
                r["duplicate_content_other_paths"] = [
                    x["relative_path"] for x in rs if x is not r
                ]

    # per-record audit status
    for r in records:
        wid_status = r.get("witness_id_status", "missing_or_invalid_witness_id")
        unique_ok = wid_status != "collision_different_content" and isinstance(r.get("witness_id"), str) and bool(r.get("witness_id"))
        r["unique_witness_id_ok"] = bool(unique_ok)
        r["independent_exact_pass"] = bool(r.get("pass") is True)
        r["audit_pass"] = bool(r.get("pass") is True and unique_ok)

    # ---- attach shared Pod-6 verifier results ----
    pod6 = load_pod6_results()
    pod6_by_rel = {}
    if isinstance(pod6, dict):
        for pr in pod6.get("results", []):
            rel = pr.get("relative_path")
            if rel:
                pod6_by_rel[rel] = pr
    for r in records:
        pr = pod6_by_rel.get(r["relative_path"])
        if pr is None:
            r["shared_pod6_verifier"] = {"status": "not_run_or_missing"}
        else:
            r["shared_pod6_verifier"] = {
                "exit_code": pr.get("exit_code"),
                "pod6_ok": pr.get("pod6_ok"),
                "accepted": pr.get("accepted"),
                "status": pr.get("status"),
                "pod6_reported_sha256": pr.get("pod6_reported_sha256"),
                "sha256_matches_audit": pr.get("sha256_matches_audit"),
                "beats_certified_baseline": pr.get("beats_certified_baseline"),
                "failed_checks": pr.get("failed_checks", []),
                "json_report_path": pr.get("json_report_path"),
                "stdout_path": pr.get("stdout_path"),
                "timestamp_utc": pr.get("timestamp_utc"),
            }

    # ---- scan history ----
    hist_path = HERE / "scan_history_round2.json"
    history = []
    if hist_path.exists():
        try:
            history = json.loads(hist_path.read_text(encoding="utf-8"))
            if not isinstance(history, list):
                history = []
        except Exception:
            history = []
    prev_files = {}
    if history:
        for ent in history[-1].get("files", []):
            prev_files[ent.get("relative_path")] = ent.get("sha256")
    current_files = {}
    for r in records:
        current_files[r["relative_path"]] = r.get("file_sha256")
    new_files = []
    changed_files = []
    for rel, sha in current_files.items():
        if rel not in prev_files:
            new_files.append({"relative_path": rel, "sha256": sha})
        elif prev_files[rel] != sha:
            changed_files.append({"relative_path": rel, "sha256": sha})
    removed_files = [rel for rel in prev_files if rel not in current_files]

    scan_index = len(history) + 1
    n_pass = sum(1 for r in records if r.get("independent_exact_pass"))
    n_fail = len(records) - n_pass
    n_audit_pass = sum(1 for r in records if r.get("audit_pass"))
    n_audit_fail = len(records) - n_audit_pass
    n_pod6_checked = sum(
        1 for r in records if r.get("shared_pod6_verifier", {}).get("status") != "not_run_or_missing"
    )
    n_pod6_accepted = sum(
        1 for r in records if r.get("shared_pod6_verifier", {}).get("accepted") is True
    )
    n_pod6_failed = n_pod6_checked - n_pod6_accepted
    summary = {
        "scan_index": scan_index,
        "scan_utc": t_scan,
        "completed_utc": utc_now(),
        "scan_root": str(AGENTS_ROOT),
        "starting_witness_sha256": start_sha,
        "n_scanned_witness_files": len(files),
        "n_total_records_including_start": len(records),
        "n_pass": n_pass,
        "n_fail": n_fail,
        "n_audit_pass": n_audit_pass,
        "n_audit_fail": n_audit_fail,
        "n_distinct_witness_ids": len(id_groups),
        "n_distinct_content_digests": len(content_groups),
        "witness_id_collisions_different_content": collision_ids,
        "n_pod6_checked": n_pod6_checked,
        "n_pod6_accepted": n_pod6_accepted,
        "n_pod6_failed": n_pod6_failed,
        "new_files_since_previous_scan": new_files,
        "changed_files_since_previous_scan": changed_files,
        "removed_files_since_previous_scan": removed_files,
        "files": [
            {
                "relative_path": r["relative_path"],
                "origin": r.get("origin"),
                "witness_id": r.get("witness_id"),
                "d": r.get("d"),
                "claimed_M": r.get("claimed_M"),
                "sha256": r.get("file_sha256"),
                "independent_pass": r.get("independent_exact_pass"),
                "audit_pass": r.get("audit_pass"),
                "round2_class": r.get("round2_class"),
                "witness_id_status": r.get("witness_id_status"),
                "pod6_accepted": r.get("shared_pod6_verifier", {}).get("accepted"),
            }
            for r in records
        ],
    }
    history.append(summary)
    if write_report:
        hist_path.write_text(json.dumps(history, indent=2) + "\n", encoding="utf-8")

    report = {
        "agent": "lq-p1-w22",
        "pod": "pod1_d6_push",
        "task": "task-29",
        "tree": "tree-cf3b9aaf4be9b9c1",
        "role": "Round-2 independent exact witness audit only -- no record claim",
        "generated_utc": t_scan,
        "completed_utc": utc_now(),
        "baseline": core.BASELINE_STR,
        "round2_targets": {
            "d6_min_M_to_beat_certified_baseline": TARGET_MIN[6],
            "d5_min_M_to_beat_certified_baseline": TARGET_MIN[5],
            "starting_d6_M": START_M,
            "rule": "INTERMEDIATE RECORD ONLY for d6 1121 <= M <= 1197; certified-baseline improvement requires d6 M >= 1198 (equivalently exact Fraction(M) > Fraction('3.2588407547461085')**6); d5 requires M >= 368.",
        },
        "scan_root": str(AGENTS_ROOT),
        "starting_witness_path": str(START_PATH),
        "starting_witness_sha256": start_sha,
        "scan_index": scan_index,
        "n_scanned_witness_files": len(files),
        "n_total_records_including_start": len(records),
        "n_pass": n_pass,
        "n_fail": n_fail,
        "n_audit_pass": n_audit_pass,
        "n_audit_fail": n_audit_fail,
        "all_independent_exact_checks_pass": bool(n_fail == 0),
        "unique_witness_ids": {
            "n_distinct_witness_ids": len(id_groups),
            "n_distinct_content_digests": len(content_groups),
            "collisions_different_content": collision_ids,
            "all_ids_content_consistent": len(collision_ids) == 0,
            "groups": id_group_summary,
            "same_content_different_ids": alias_groups,
        },
        "shared_pod6_verifier": {
            "results_file": "pod6_verifier_results.json",
            "available": pod6 is not None and not (isinstance(pod6, dict) and "error" in pod6),
            "error": pod6.get("error") if isinstance(pod6, dict) else None,
            "n_checked": n_pod6_checked,
            "n_accepted": n_pod6_accepted,
            "n_failed": n_pod6_failed,
            "verifier_sha256": pod6.get("verifier_sha256") if isinstance(pod6, dict) else None,
            "verifier_version": pod6.get("verifier_version") if isinstance(pod6, dict) else None,
            "all_ok": bool(n_pod6_checked == len(records) and n_pod6_failed == 0),
        },
        "starting_witness": records[0],
        "records": records,
        "scan_history": history,
    }
    if write_report:
        (HERE / "verified_report_round2.json").write_text(
            json.dumps(report, indent=2) + "\n", encoding="utf-8"
        )
        (HERE / "start_verification.json").write_text(
            json.dumps(records[0], indent=2) + "\n", encoding="utf-8"
        )
        print(
            "scan_index=%d scanned_witness_files=%d total_records=%d independent_pass=%d independent_fail=%d audit_pass=%d audit_fail=%d pod6_checked=%d pod6_accepted=%d pod6_failed=%d new_files=%d changed=%d"
            % (
                scan_index,
                len(files),
                len(records),
                n_pass,
                n_fail,
                n_audit_pass,
                n_audit_fail,
                n_pod6_checked,
                n_pod6_accepted,
                n_pod6_failed,
                len(new_files),
                len(changed_files),
            )
        )
        if verbose:
            for r in records:
                print(
                    "record %s | origin=%s id=%r d=%r M=%r pass=%s audit_pass=%s class=%s id_status=%s sha256=%s pod6=%s"
                    % (
                        r["relative_path"],
                        r.get("origin"),
                        r.get("witness_id"),
                        r.get("d"),
                        r.get("actual_M"),
                        r.get("pass"),
                        r.get("audit_pass"),
                        r.get("round2_class"),
                        r.get("witness_id_status"),
                        r.get("file_sha256"),
                        r.get("shared_pod6_verifier", {}).get("accepted"),
                    )
                )
        print("wrote", HERE / "verified_report_round2.json")
    return report


if __name__ == "__main__":
    scan_round2()
