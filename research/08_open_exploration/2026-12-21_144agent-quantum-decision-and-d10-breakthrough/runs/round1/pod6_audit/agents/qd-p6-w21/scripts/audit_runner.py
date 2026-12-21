#!/usr/bin/env python3
"""Pod 6 sync-audit runner: fresh pinned verification + ledger fill.

LIVE MODE (root hard-sync only)
--------------------------------
    CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
        audit_runner.py --root-sync-signal [--out-dir DIR]

Without --root-sync-signal the runner refuses to scan Pods 1-5 (exit 3).
With the signal it:
  1. checks the pinned verifier identity
     (sha256 da0a578a...2764d, version 1.1.0; refuses to trust a drift);
  2. discovers every Pod 1..5 directory under runs/round1 and runs/round2;
  3. runs checks/verify_lower_and_quantum.py FRESH as a subprocess for each
     pod root with:
         --scan-dir <pod_root> --authorize-pod-scan --rerun-lean --json-out ...
     (cwd = campaign root, CUDA_VISIBLE_DEVICES="", PYTHONDONTWRITEBYTECODE=1);
  4. parses each raw report, fills verdict/failed_checks/verified per
     candidate, keeps raw reports + stderr as evidence, and counts
     verified survivors, accepted certificates and verified baseline beats.

TEST MODE (allowed before signal; use only campaign seeds/ or own dir)
----------------------------------------------------------------------
    audit_runner.py --test-dir DIR [--out-dir DIR]

Scans only DIR with the same pinned verifier invocation (including
--authorize-pod-scan and --rerun-lean); no Pod-1..5 directory is read.

Exit codes: 0 audit completed (candidate rejections are findings, not runner
errors); 1 infrastructure/identity/mismatch error; 2 usage/IO; 3 root hard-sync
signal missing.  No timeouts or resource caps are imposed.
"""
from __future__ import annotations

import argparse
import json
import os
import re
import subprocess
import sys
import time
from pathlib import Path
from typing import Any

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

import discover_candidates as dc  # noqa: E402  (auditor-owned helper, same dir)

TOOL_NAME = "audit_runner.py"
TOOL_VERSION = "1.0.0"

CANDIDATE_RESULT_KINDS = set(dc.CANDIDATE_KINDS) | {"lean_module"}
SCAN_EVENT_KINDS = {"scan_error", "sync_gate", "io_error", "parse_error"}


def _append_note(old: Any, addition: str) -> str:
    old_s = old.strip() if isinstance(old, str) else ""
    addition = addition.strip()
    if not old_s:
        return addition
    if not addition or addition in old_s:
        return old_s
    return old_s + "; " + addition


def _normalize_result_path(raw: Any, cr: Path) -> str:
    if not isinstance(raw, str) or not raw:
        return ""
    p = Path(raw)
    if p.is_absolute():
        return dc.display_rel(cr, p)
    return p.as_posix()


def _failed_check_names(res: dict) -> list[str]:
    out = []
    for chk in res.get("checks", []):
        if isinstance(chk, dict) and not chk.get("ok"):
            name = chk.get("name")
            out.append(name if isinstance(name, str) else "<unnamed>")
    return out


def _mark_not_returned(c: dict, reason: str) -> None:
    c["verdict"] = "not_checked"
    c["verifier_status"] = None
    c["verified"] = False
    c["accepted"] = False
    c["failed_checks"] = []
    if c["kind"] in dc.WITNESS_KINDS:
        c["verified_beats_baseline"] = False
    else:
        c["verified_beats_baseline"] = None
    c["notes"] = _append_note(c.get("notes"), reason)


def _candidate_from_verifier_result(res: dict, res_path: str, target: dict,
                                    cr: Path) -> dict:
    details = res.get("details") if isinstance(res.get("details"), dict) else {}
    kind = res.get("kind") if isinstance(res.get("kind"), str) else "unknown"
    claimed = dc.blank_claimed()
    if kind in dc.WITNESS_KINDS:
        M = details.get("claimed_M")
        d = details.get("d")
        if dc.is_int(M):
            claimed["M"] = M
        if dc.is_int(d):
            claimed["d"] = d
        if claimed["M"] is not None and claimed["d"] is not None:
            claimed["root"] = dc.decimal_root(claimed["M"], claimed["d"])
            claimed["record"] = claimed["root"]
            claimed["record_source"] = "computed_from_claimed_M_and_d"
            ex = dc.exact_baseline_compare(claimed["M"], claimed["d"])
            if ex is not None:
                claimed["beats_certified_baseline"] = ex["beats_certified_baseline"]
                claimed["minimal_M_to_beat_baseline"] = ex["minimal_M_to_beat_baseline"]
    rid = res.get("id")
    if isinstance(rid, str):
        if kind in dc.WITNESS_KINDS:
            claimed["witness_id"] = rid
        else:
            claimed["claim_id"] = rid
    c = dc.new_candidate(
        path=res_path, sha256=details.get("sha256"), size_bytes=None,
        round_name=target.get("round"), pod=target.get("pod"),
        pod_dir=target.get("pod_dir"), agent=dc.infer_agent(res_path),
        kind=kind, claimed=claimed,
        notes="added from verifier result (discovery classifier did not list it)")
    return c


def _fill_candidate(c: dict, res: dict, cr: Path, infra_errors: list[str]) -> None:
    ok = bool(res.get("ok"))
    accepted = bool(res.get("accepted"))
    failed = _failed_check_names(res)
    status = res.get("status")
    if not isinstance(status, str) or not status:
        status = "verified" if ok else "rejected"
    details = res.get("details") if isinstance(res.get("details"), dict) else {}

    c["verdict"] = status
    c["verifier_status"] = status
    c["verified"] = ok
    c["accepted"] = accepted
    c["failed_checks"] = failed

    if c["kind"] in dc.WITNESS_KINDS:
        beats = None
        if c["kind"] == "discrete_z7":
            beats = details.get("beats_certified_baseline")
        elif c["kind"] == "continuous_torus":
            cert = details.get("exact_bound_certificate")
            if isinstance(cert, dict):
                beats = cert.get("beats_certified_baseline")
            if beats is None:
                beats = details.get("beats_certified_baseline")
        ex = dc.exact_baseline_compare(c["claimed"].get("M"), c["claimed"].get("d"))
        if ex is not None and isinstance(beats, bool) and ex["beats_certified_baseline"] != beats:
            infra_errors.append(
                "baseline comparison mismatch for "
                f"{c['path']}: verifier={beats} exact={ex['beats_certified_baseline']}")
        c["verified_beats_baseline"] = bool(ok and bool(beats))
    else:
        c["verified_beats_baseline"] = None

    if ok:
        note = "verifier: all checks passed"
        if accepted:
            note += " (accepted as certificate)"
        else:
            note += f" (status {status}; not an accepted certificate)"
        if failed:
            note += " (WARNING: ok=true but failed_checks non-empty)"
        if c["kind"] in dc.WITNESS_KINDS:
            note += ("; beats certified baseline" if c["verified_beats_baseline"]
                     else "; does not beat certified baseline")
    else:
        note = "verifier: rejected"
        if status not in ("rejected", ""):
            note += f" (status {status})"
        if failed:
            note += "; failed checks: " + ", ".join(failed)
    c["notes"] = _append_note(c.get("notes"), note)


def _finalize(ledger: dict, cr: Path, *, runs: list[dict], events: list[dict],
              anomalies: list[str], infra_errors: list[str]) -> None:
    other_json_count = ledger["summary"]["other_json_count"]
    evidence = ledger["evidence_files"]
    candidates = ledger["candidates"]
    ledger["ledger_kind"] = "verification"
    ledger["completed_at_utc"] = dc.utc_now()
    ledger["tool"] = {"name": TOOL_NAME, "version": TOOL_VERSION}
    ledger["verifier_runs"] = runs
    ledger["scan_events"] = events
    ledger["anomalies"] = anomalies
    ledger["infra_errors"] = infra_errors
    ledger["summary"] = dc.compute_summary(candidates, evidence, other_json_count)


def run_audit(campaign_root, *, test_dir=None, root_sync_signal: bool = False,
              out_dir=None, python: str = dc.DEFAULT_PYTHON) -> tuple[dict, Path, int]:
    cr = Path(campaign_root).resolve()
    agent_dir = SCRIPT_DIR.parent
    out_dir_path = Path(out_dir).resolve() if out_dir else (agent_dir / "out")
    out_dir_path.mkdir(parents=True, exist_ok=True)

    ledger = dc.build_ledger(cr, test_dir=test_dir,
                             root_sync_signal=bool(root_sync_signal),
                             python=python)
    anomalies: list[str] = list(ledger["anomalies"])
    infra_errors: list[str] = list(ledger["infra_errors"])
    runs: list[dict] = []
    events: list[dict] = []
    candidates_by_path = {c["path"]: c for c in ledger["candidates"]}

    identity_ok = bool(ledger["verifier"]["pinned_sha256_match"]
                       and ledger["verifier"]["version_match"])
    if not identity_ok:
        for c in ledger["candidates"]:
            _mark_not_returned(
                c, "not checked: pinned verifier identity check failed; runner refused to execute")
        infra_errors.append("runner refused to execute verification because the pinned verifier identity check failed")
        _finalize(ledger, cr, runs=runs, events=events,
                  anomalies=anomalies, infra_errors=infra_errors)
        ledger["notes"] = "Verification refused: pinned verifier identity mismatch."
        return ledger, out_dir_path, 1

    verifier_abs = cr / "checks" / "verify_lower_and_quantum.py"

    if ledger["mode"] == "live":
        targets = []
        for pr in ledger["pod_roots"]:
            if not pr.get("present"):
                continue
            pdir_rel = pr["path"]
            slug = f"{pr['round']}__{Path(pdir_rel).name}"
            targets.append({
                "slug": re.sub(r"[^A-Za-z0-9_.-]+", "_", slug),
                "round": pr["round"], "pod": pr["pod"], "pod_dir": pdir_rel,
                "scan_dir_abs": (cr / pdir_rel).resolve(),
            })
    else:
        td_rel = ledger["scope"]["test_dir"]
        td_abs = (cr / td_rel).resolve()
        targets = [{
            "slug": "test", "round": None, "pod": None, "pod_dir": td_rel,
            "scan_dir_abs": td_abs,
        }]

    for target in targets:
        slug = target["slug"]
        report_abs = out_dir_path / f"verify_{slug}.json"
        stderr_abs = out_dir_path / f"verify_{slug}.stderr.txt"
        stdout_abs = out_dir_path / f"verify_{slug}.stdout.txt"
        # Remove stale outputs first so a crashed run can never be mistaken
        # for a fresh report.
        for stale in (report_abs, stderr_abs, stdout_abs):
            if stale.exists():
                stale.unlink()
        cmd = [
            python, "-B", "-W", "error", str(verifier_abs),
            "--scan-dir", str(target["scan_dir_abs"]),
            "--authorize-pod-scan",
            "--rerun-lean",
            "--json-out", str(report_abs),
        ]
        env = os.environ.copy()
        env["CUDA_VISIBLE_DEVICES"] = ""
        env["PYTHONDONTWRITEBYTECODE"] = "1"
        t0 = time.monotonic()
        try:
            proc = subprocess.run(cmd, cwd=str(cr), env=env,
                                  capture_output=True, text=True)
            rc: int | None = proc.returncode
            stderr_text = proc.stderr or ""
            stdout_text = proc.stdout or ""
        except OSError as exc:
            rc = None
            stderr_text = f"runner could not execute verifier: {type(exc).__name__}: {exc}\n"
            stdout_text = ""
        duration = round(time.monotonic() - t0, 3)
        stderr_abs.write_text(stderr_text, encoding="utf-8")

        report = None
        report_error = None
        if report_abs.is_file():
            try:
                report = json.loads(report_abs.read_text(encoding="utf-8"))
            except Exception as exc:  # noqa: BLE001
                report_error = f"cannot parse verifier report: {type(exc).__name__}: {exc}"
        else:
            report_error = "verifier did not write --json-out report"
            if stdout_text:
                stdout_abs.write_text(stdout_text, encoding="utf-8")

        run = {
            "slug": slug,
            "round": target["round"],
            "pod": target["pod"],
            "pod_dir": target["pod_dir"],
            "scan_dir": dc.display_rel(cr, target["scan_dir_abs"]),
            "command": cmd,
            "cwd": str(cr),
            "env_overrides": {"CUDA_VISIBLE_DEVICES": "", "PYTHONDONTWRITEBYTECODE": "1"},
            "exit_code": rc,
            "report_path": dc.display_rel(cr, report_abs),
            "stderr_path": dc.display_rel(cr, stderr_abs),
            "completed_ok": False,
            "tool": None,
            "version": None,
            "report_ok": None,
            "summary": None,
            "discovery": None,
            "candidate_results": 0,
            "scan_event_count": 0,
            "duration_seconds": duration,
            "error": report_error,
        }

        if report is None:
            infra_errors.append(f"verifier run {slug} failed: {report_error} (exit_code={rc})")
            runs.append(run)
            continue

        run["tool"] = report.get("tool")
        run["version"] = report.get("version")
        run["report_ok"] = report.get("ok")
        run["summary"] = report.get("summary")
        run["discovery"] = report.get("discovery")
        tool_ok = (report.get("tool") == "verify_lower_and_quantum.py"
                   and report.get("version") == dc.EXPECTED_VERIFIER_VERSION
                   and "verify" in (report.get("mode") or []))
        if not tool_ok:
            msg = (f"verifier run {slug} report identity invalid: "
                   f"tool={report.get('tool')!r} version={report.get('version')!r} "
                   f"mode={report.get('mode')!r}")
            infra_errors.append(msg)
            run["error"] = msg
        if rc not in (0, 1):
            msg = f"verifier run {slug} exited {rc} (expected 0 all-pass or 1 some-rejected)"
            infra_errors.append(msg)
            run["error"] = msg
        disc = report.get("discovery") if isinstance(report.get("discovery"), dict) else {}
        parse_errs = disc.get("parse_errors") or []
        for pe in parse_errs:
            anomalies.append(f"verifier discovery parse_error in {slug}: {pe}")

        run_ok = tool_ok and rc in (0, 1)
        results = report.get("results")
        if not isinstance(results, list):
            results = []
            msg = f"verifier run {slug} report has no results list"
            infra_errors.append(msg)
            run["error"] = msg
            run_ok = False

        for res in results:
            if not isinstance(res, dict):
                continue
            res_path = _normalize_result_path(res.get("path"), cr)
            res_kind = res.get("kind")
            if res_kind in CANDIDATE_RESULT_KINDS:
                c = candidates_by_path.get(res_path)
                if c is None:
                    c = _candidate_from_verifier_result(res, res_path, target, cr)
                    ledger["candidates"].append(c)
                    candidates_by_path[res_path] = c
                    infra_errors.append(
                        f"verifier returned candidate not listed by discovery: {res_path} ({res_kind})")
                    c["notes"] = _append_note(c["notes"], "discovery/verifier classifier mismatch")
                elif c.get("verified") is True and c.get("verifier_status") is not None:
                    infra_errors.append(f"duplicate verifier result for candidate: {res_path}")
                    continue
                _fill_candidate(c, res, cr, infra_errors)
                run["candidate_results"] += 1
            else:
                failed = _failed_check_names(res)
                detail_parts = []
                for chk in res.get("checks", []):
                    if isinstance(chk, dict) and not chk.get("ok"):
                        detail_parts.append(f"{chk.get('name')}: {chk.get('detail')}")
                event = {
                    "run_slug": slug,
                    "kind": res_kind if isinstance(res_kind, str) else "unknown",
                    "path": res_path,
                    "ok": bool(res.get("ok")),
                    "failed_checks": failed,
                    "notes": "; ".join(detail_parts),
                }
                events.append(event)
                run["scan_event_count"] += 1
                if res_kind == "sync_gate":
                    infra_errors.append(f"sync gate triggered unexpectedly in run {slug}: {event['notes']}")
                    run_ok = False
                elif res_kind == "scan_error" and any(
                        "dir_exists" in name for name in failed):
                    infra_errors.append(f"scan dir missing in run {slug}: {event['notes']}")
                    run_ok = False
                elif res_kind not in ("scan_error",):
                    anomalies.append(f"non-candidate verifier result kind={res_kind} in run {slug}: {event['notes']}")

        run["completed_ok"] = run_ok
        runs.append(run)

    # Anything still pending had no verifier result: flag, never silently pass.
    for c in ledger["candidates"]:
        if c.get("verdict") == "pending":
            _mark_not_returned(c, "not checked: verifier returned no result for this discovered candidate")
            infra_errors.append(f"candidate not returned by verifier: {c['path']}")

    _finalize(ledger, cr, runs=runs, events=events,
              anomalies=anomalies, infra_errors=infra_errors)
    ledger["notes"] = (
        "Fresh pinned verifier runs (--scan-dir, --authorize-pod-scan, --rerun-lean); "
        "candidate rejections are audit findings, not infrastructure errors.")
    code = 0 if not infra_errors else 1
    return ledger, out_dir_path, code


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(
        description="Pod 6 audit runner: fresh pinned verifier on every candidate "
                    "in Pods 1-5 (live gated on root hard-sync signal).")
    ap.add_argument("--campaign-root", default=None,
                    help="campaign root (default: six levels above this script)")
    ap.add_argument("--root-sync-signal", action="store_true",
                    help="confirm the root announced hard sync; required for live Pod 1..5 audit")
    ap.add_argument("--test-dir", default=None,
                    help="audit only this directory (test mode; use seeds/ or own dir)")
    ap.add_argument("--out-dir", default=None,
                    help="directory for raw verifier reports and the ledger (default <agent>/out)")
    ap.add_argument("--out", default=None,
                    help="ledger output path (default <out-dir>/audit_ledger.json)")
    ap.add_argument("--python", default=dc.DEFAULT_PYTHON,
                    help="pinned Python interpreter used to run the verifier")
    args = ap.parse_args(argv)

    cr = Path(args.campaign_root).resolve() if args.campaign_root else dc.default_campaign_root()
    if args.test_dir is None and not args.root_sync_signal:
        print("error: refusing to audit Pods 1-5 before the root hard-sync signal; "
              "pass --root-sync-signal only after root announces sync, or use "
              "--test-dir on seeds/ or your own directory", file=sys.stderr)
        return 3
    try:
        ledger, out_dir, code = run_audit(
            cr, test_dir=args.test_dir,
            root_sync_signal=bool(args.root_sync_signal),
            out_dir=args.out_dir, python=args.python)
    except dc.SyncSignalRequired as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 3
    except FileNotFoundError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2

    out = Path(args.out) if args.out else out_dir / "audit_ledger.json"
    out = out.resolve() if out.is_absolute() else (Path.cwd() / out).resolve()
    dc.write_json_atomic(out, ledger)

    print(dc.summarize_stdout(ledger))
    for run in ledger["verifier_runs"]:
        print(f"verifier_run slug={run['slug']} exit_code={run['exit_code']} "
              f"completed_ok={run['completed_ok']} candidate_results={run['candidate_results']} "
              f"scan_events={run['scan_event_count']} "
              f"report_ok={run['report_ok']} duration_s={run['duration_seconds']}")
    for entry in ledger["summary"]["baseline_beats"]:
        print(f"VERIFIED_BASELINE_BEAT {entry['kind']} M={entry['M']} d={entry['d']} "
              f"root={entry['root']} path={entry['path']}")
    if ledger["infra_errors"]:
        for err in ledger["infra_errors"]:
            print(f"INFRA_ERROR: {err}", file=sys.stderr)
    print(f"ledger_written={out}")
    return code


if __name__ == "__main__":
    raise SystemExit(main())
