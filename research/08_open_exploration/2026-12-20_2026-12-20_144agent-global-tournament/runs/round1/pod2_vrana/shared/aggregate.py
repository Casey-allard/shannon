#!/usr/bin/env python3
"""Aggregate Pod 2 deliverables into POD_REPORT.json / POD_REPORT.md.

Mirrors every agent candidate into pod-root `candidates/<candidate_id>/`, reruns
the shared verifier (current gate version) for each candidate in parallel, and
records formal gate passes, gate-failing kills and gate-passing scientific kills.

Usage (from anywhere):
    CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
        runs/round1/pod2_vrana/shared/aggregate.py
"""
from __future__ import annotations

import concurrent.futures as cf
import json
import os
import shutil
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

POD = Path(__file__).resolve().parents[1]
CAMPAIGN = POD.parents[2]
VERIFY = CAMPAIGN / "checks" / "verify_candidate.py"
AGENTS = POD / "agents"
CANDIDATES = POD / "candidates"
CLASSIFICATION = POD / "shared" / "classification.json"

EXPECTED_WORKERS = [f"p2-w{i:02d}" for i in range(1, 24)]
EXPECTED_ALL = ["pod2-vrana"] + EXPECTED_WORKERS
ENV = dict(os.environ)
ENV["CUDA_VISIBLE_DEVICES"] = ""
ENV["PYTHONDONTWRITEBYTECODE"] = "1"


def read_json(path: Path):
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except Exception as exc:  # noqa: BLE001
        return {"_read_error": f"{type(exc).__name__}: {exc}"}


def run(cmd, cwd, timeout):
    t0 = time.monotonic()
    try:
        p = subprocess.run(
            cmd, cwd=str(cwd), env=ENV, capture_output=True, text=True,
            timeout=timeout, check=False,
        )
        return {
            "exit_code": p.returncode,
            "runtime_seconds": round(time.monotonic() - t0, 4),
            "stdout": p.stdout,
            "stderr": p.stderr,
            "timeout": False,
        }
    except subprocess.TimeoutExpired as exc:
        return {
            "exit_code": None,
            "runtime_seconds": round(time.monotonic() - t0, 4),
            "stdout": exc.stdout if isinstance(exc.stdout, str) else "",
            "stderr": exc.stderr if isinstance(exc.stderr, str) else "",
            "timeout": True,
        }


def find_candidate_dirs():
    found = []
    if AGENTS.is_dir():
        for agent_dir in sorted(AGENTS.iterdir()):
            cdir = agent_dir / "candidates"
            if cdir.is_dir():
                for cand in sorted(cdir.iterdir()):
                    if cand.is_dir():
                        found.append((agent_dir.name, cand))
    seen = {}
    for owner, cand in found:
        m = read_json(cand / "manifest.json") if (cand / "manifest.json").is_file() else {}
        cid = m.get("candidate_id") or cand.name
        if cid in seen:
            seen[cid]["_duplicate_sources"] = seen[cid].get("_duplicate_sources", []) + [str(cand)]
            continue
        seen[cid] = {"owner": owner, "src": cand}
    return seen


def main() -> int:
    CANDIDATES.mkdir(parents=True, exist_ok=True)
    classification = read_json(CLASSIFICATION) if CLASSIFICATION.is_file() else {}
    if not isinstance(classification, dict):
        classification = {}
    report: dict = {
        "pod": "pod2_vrana",
        "timeline": {"tree": "c5f2cc0dd3e255de", "tasks": "pod2-vrana", "shared_task": "task-2"},
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "pod_root": str(POD),
        "expected_members": 24,
        "members": [],
        "missing_or_incomplete_members": [],
        "candidates": [],
        "candidate_counts": {},
        "duplicate_audit": {},
        "kill_ledger": [],
        "gate_passing_kills": [],
        "exact_paths": {},
    }

    # ---- member directories ------------------------------------------------
    present = []
    for name in EXPECTED_ALL:
        d = AGENTS / name
        sub = d / "submission.json"
        entry = {"agent": name, "dir": str(d), "files": {}, "present": d.is_dir()}
        for fn in ("submission.json", "script.py", "output.json", "README.md"):
            f = d / fn
            entry["files"][fn] = f.is_file() and f.stat().st_size > 0
        if sub.is_file():
            s = read_json(sub)
            entry["submission"] = s
            entry["status"] = s.get("status")
            entry["claim"] = s.get("claim")
            entry["is_candidate"] = s.get("is_candidate")
            entry["gate_passed"] = s.get("gate_passed")
            entry["subteam"] = s.get("subteam")
        else:
            entry["submission"] = None
        missing = [k for k, ok in entry["files"].items() if not ok]
        entry["missing"] = missing
        entry["complete"] = bool(entry["present"] and not missing)
        if entry["complete"]:
            present.append(name)
        else:
            report["missing_or_incomplete_members"].append({"agent": name, "missing": missing})
        report["members"].append(entry)
    report["headcount"] = len(present)
    report["roster_complete"] = sorted(present) == sorted(EXPECTED_ALL)

    # ---- candidates: mirror, then central parallel verifier v_current -------
    discovered = find_candidate_dirs()
    jobs = []
    for cid, info in sorted(discovered.items()):
        src = info["src"]
        dst = CANDIDATES / cid
        dst.mkdir(parents=True, exist_ok=True)
        for f in src.iterdir():
            if f.is_file() and f.stat().st_size < 10_000_000:
                shutil.copy2(f, dst / f.name)
        jobs.append((cid, info["owner"], src, dst))

    gate_version_seen = None

    def verify_one(job):
        cid, owner, src, dst = job
        gate_path = dst / "gate_result.json"
        # Use a unique temp output path? gate writes its --json-out atomically enough.
        res = run(
            [sys.executable, "-B", "-W", "error", str(VERIFY),
             "--manifest", str(dst / "manifest.json"),
             "--json-out", str(gate_path)],
            CAMPAIGN, 100,
        )
        gate = read_json(gate_path) if gate_path.is_file() else {"passed": False, "error": res.get("stderr", "")}
        return cid, owner, src, dst, res, gate

    results = []
    with cf.ThreadPoolExecutor(max_workers=8) as ex:
        for r in ex.map(verify_one, jobs):
            results.append(r)

    pass_n = fail_n = 0
    import math as _math
    _theta = 7.0 * _math.cos(_math.pi / 7.0) / (1.0 + _math.cos(_math.pi / 7.0))
    _thetabar = 7.0 / _theta
    for cid, owner, src, dst, gate_run, gate in results:
        gate_version_seen = gate_version_seen or gate.get("gate_version")
        # Preserve the exact evaluator stdout as canonical output.json.
        try:
            out_stdout = (gate.get("run") or {}).get("stdout", "")
            if out_stdout and isinstance(json.loads(out_stdout), dict):
                (dst / "output.json").write_text(out_stdout, encoding="utf-8")
            else:
                if not (dst / "output.json").is_file() and (src / "output.json").is_file():
                    shutil.copy2(src / "output.json", dst / "output.json")
        except Exception:
            pass
        manifest = read_json(dst / "manifest.json")
        raw_gate_passed = bool(gate.get("passed") is True and gate_run["exit_code"] == 0)
        passed = raw_gate_passed
        vals = ((gate.get("raw_output") or {}).get("values")) or {}
        margins = None
        rounding_suspect = False
        rounding_reasons = []
        try:
            _C7 = float(vals.get("C7")); _Cb7 = float(vals.get("Cbar7"))
            margins = {
                "C7_below_vartheta_margin": _theta - _C7,
                "Cbar7_above_threshold_margin": _Cb7 - _thetabar,
                "duality_margin": _C7 * _Cb7 - 7.0,
            }
            # Only a raw gate PASS whose C7/Cbar7 margins are within 1e-6 is a
            # rounding-loop false positive; boundary failures are ordinary kills.
            if raw_gate_passed and not (_theta - _C7 > 1e-6):
                rounding_suspect = True
                rounding_reasons.append("C7 within 1e-6 of vartheta or above it")
            if raw_gate_passed and not (_Cb7 - _thetabar > 1e-6):
                rounding_suspect = True
                rounding_reasons.append("Cbar7 within 1e-6 of threshold or below it")
        except Exception:
            pass
        if rounding_suspect:
            passed = False
        failed_checks = []
        for chk in gate.get("checks", []):
            if not chk.get("passed", True):
                failed_checks.append({
                    "id": chk.get("id"),
                    "observed": chk.get("observed"),
                    "required": chk.get("required"),
                })
        # classification: provisional survivor / refuted / invalid / control / gate_failed
        cls = classification.get(cid) if isinstance(classification, dict) else None
        if not passed:
            category = "gate_failed"
            reason = "shared gate failed" if not rounding_suspect else "; ".join(rounding_reasons)
        elif isinstance(cls, dict) and cls.get("category"):
            category = cls["category"]  # refuted | invalid | control | provisional
            reason = cls.get("reason", "")
        else:
            category = "provisional"
            reason = "gate passed; awaiting Pod 6 definitional audit"
        entry = {
            "candidate_id": cid,
            "owner": owner,
            "source_dir": str(src),
            "canonical_dir": str(dst),
            "manifest_claim": manifest.get("claim"),
            "manifest_definitions": manifest.get("definitions"),
            "files": {
                fn: (dst / fn).is_file()
                for fn in ("manifest.json", "evaluate.py", "output.json", "gate_result.json")
            },
            "gate_version": gate.get("gate_version"),
            "gate_runtime_seconds": gate_run["runtime_seconds"],
            "gate_exit_code": gate_run["exit_code"],
            "passed": passed,
            "gate_passed_raw": bool(gate.get("passed") is True and gate_run["exit_code"] == 0),
            "margins": margins,
            "rounding_suspect": rounding_suspect,
            "rounding_reasons": rounding_reasons,
            "category": category,
            "category_reason": reason,
            "failed_checks": failed_checks,
            "n_checks": len(gate.get("checks", [])),
        }
        report["candidates"].append(entry)
        if category == "gate_failed":
            fail_n += 1
            report["kill_ledger"].append({
                "candidate_id": cid, "owner": owner, "kind": "gate_failed",
                "failed_checks": failed_checks, "margins": margins,
                "gate_result": str(dst / "gate_result.json"),
            })
        elif passed:
            pass_n += 1
            if category != "provisional":
                report["gate_passing_kills"].append({
                    "candidate_id": cid, "owner": owner, "category": category,
                    "reason": reason, "margins": margins,
                    "gate_result": str(dst / "gate_result.json"),
                })

    survivors = [c["candidate_id"] for c in report["candidates"] if c["category"] == "provisional"]
    report["candidate_counts"] = {
        "discovered": len(results),
        "formal_gate_passed": pass_n,
        "gate_failed": fail_n,
        "provisional_survivors": len(survivors),
        "survivors": survivors,
        "gate_passing_scientific_kills": len(report["gate_passing_kills"]),
        "rounding_false_positives": [c["candidate_id"] for c in report["candidates"] if c.get("rounding_suspect")],
        "gate_version": gate_version_seen,
    }

    # ---- duplicate-audit summary ------------------------------------------
    bucket_tally: dict[str, int] = {}
    status_tally: dict[str, int] = {}
    for m in report["members"]:
        s = m.get("submission")
        if not s:
            continue
        status = str(s.get("status", "unknown"))
        status_tally[status] = status_tally.get(status, 0) + 1
        cbc = s.get("closed_bucket_check") or {}
        for b in cbc.get("closest_buckets", []) or []:
            bucket_tally[str(b)] = bucket_tally.get(str(b), 0) + 1
    audit = {
        "status_tally": status_tally,
        "closest_bucket_tally": dict(sorted(bucket_tally.items(), key=lambda kv: (-kv[1], kv[0]))),
    }
    w23_out = AGENTS / "p2-w23" / "output.json"
    if w23_out.is_file():
        a = read_json(w23_out)
        if isinstance(a, dict):
            da = a.get("duplicate_audit", {})
            if isinstance(da, dict):
                audit["p2_w23_counts"] = da.get("counts")
                audit["p2_w23_assignments"] = [
                    {"worker": x.get("worker"), "subteam": x.get("subteam"), "verdict": x.get("verdict"),
                     "closest_buckets": x.get("closest_buckets")}
                    for x in da.get("assignments", [])
                ]
            audit["p2_w23_status"] = a.get("status")
            audit["p2_w23_gate_version_note"] = (a.get("deliverable_scope") or {}).get("gate_verifier", "")[:300]
    report["duplicate_audit"] = audit

    report["exact_paths"] = {
        "pod_root": str(POD),
        "roster": str(POD / "ROSTER.md"),
        "shared_graphlib": str(POD / "shared" / "graphlib.py"),
        "aggregate_script": str(POD / "shared" / "aggregate.py"),
        "classification": str(CLASSIFICATION),
        "lead_script": str(AGENTS / "pod2-vrana" / "script.py"),
        "lead_output": str(AGENTS / "pod2-vrana" / "output.json"),
        "reports": [str(POD / "POD_REPORT.json"), str(POD / "POD_REPORT.md")],
        "candidates_root": str(CANDIDATES),
        "verifier": str(VERIFY),
        "worker_dirs": {m["agent"]: m["dir"] for m in report["members"]},
    }
    (POD / "POD_REPORT.json").write_text(json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8")

    # ---- markdown ----------------------------------------------------------
    L = []
    L.append("# Pod 2 report — `pod2-vrana` (bare-axiom Vrana dual-corner search, Species 2)\n")
    L.append(f"Generated: {report['generated_at_utc']}  ")
    L.append("Timeline: tree=`c5f2cc0dd3e255de`; tasks=`pod2-vrana`; shared task=`task-2`  ")
    L.append(f"Pod root: `{POD}`  ")
    L.append(f"Shared verifier used: `{VERIFY}` (GATE_VERSION `{gate_version_seen}`)\n")
    L.append("## Headcount and roster\n")
    L.append(f"- Expected 24 members (lead + exactly 23 workers); complete member directories: **{report['headcount']}/24** (roster_complete={report['roster_complete']}).")
    if report["missing_or_incomplete_members"]:
        L.append(f"- Incomplete/missing: {report['missing_or_incomplete_members']}")
    L.append("\n| agent | subteam | status | is_candidate | gate_passed | files complete |")
    L.append("|---|---|---|---|---|---|")
    for m in report["members"]:
        s = m.get("submission") or {}
        L.append(
            f"| `{m['agent']}` | {s.get('subteam','-')} | {s.get('status','-')} | "
            f"{s.get('is_candidate','-')} | {s.get('gate_passed','-')} | {m['complete']} |"
        )
    L.append("\n## Candidate / gate counts (central v6 rerun)\n")
    cc = report["candidate_counts"]
    L.append(f"- Candidate dirs discovered (unique candidate_id): **{cc['discovered']}**.")
    L.append(f"- Formal shared-gate PASS: **{cc['formal_gate_passed']}**; gate FAIL/killed: **{cc['gate_failed']}**.")
    L.append(f"- Provisional survivors (gate PASS and not scientifically refuted/invalid/control): **{cc['provisional_survivors']}** — {cc['survivors']}.")
    L.append(f"- Gate-passing scientific kills (PASS numeric gate but refuted/invalid/finite-feasibility control): **{cc['gate_passing_scientific_kills']}**.")
    L.append(f"- Rounding-loop suspects: {cc['rounding_false_positives']}.")
    if report["gate_passing_kills"]:
        L.append("\n### Gate-passing scientific kills\n")
        L.append("| candidate_id | owner | category | reason |")
        L.append("|---|---|---|---|")
        for k in report["gate_passing_kills"]:
            reason = str(k["reason"]).replace("|", "/")[:500]
            L.append(f"| `{k['candidate_id']}` | `{k['owner']}` | {k['category']} | {reason} |")
    L.append("\n### All candidates\n")
    L.append("| candidate_id | owner | gate | category | failed checks (first few) |")
    L.append("|---|---|---|---|---|")
    for c in report["candidates"]:
        fids = ", ".join(f["id"] for f in c["failed_checks"][:4]) or "-"
        if len(c["failed_checks"]) > 4:
            fids += f" (+{len(c['failed_checks'])-4})"
        L.append(f"| `{c['candidate_id']}` | `{c['owner']}` | {c['passed']} | {c['category']} | {fids} |")
    L.append("\n## Per-mechanism summary\n")
    for m in report["members"]:
        s = m.get("submission") or {}
        claim = str(s.get("claim", "")).replace("\n", " ")
        L.append(f"- **`{m['agent']}`** ({s.get('subteam','-')}, status `{s.get('status','-')}`): {claim[:380]}")
    L.append("\n## Duplicate-audit summary (p2-w23)\n")
    L.append(f"- Status tally: `{json.dumps(audit['status_tally'], sort_keys=True)}`")
    L.append(f"- Closest-bucket tally across submissions: `{json.dumps(audit['closest_bucket_tally'], sort_keys=True)}`")
    if "p2_w23_counts" in audit:
        L.append(f"- p2-w23 counts: `{json.dumps(audit['p2_w23_counts'], sort_keys=True)}`")
    if "p2_w23_assignments" in audit:
        for x in audit["p2_w23_assignments"]:
            L.append(f"  - {x['worker']} ({x['subteam']}): **{x['verdict']}**; closest buckets {x['closest_buckets']}")
    if "p2_w23_gate_version_note" in audit:
        L.append(f"- p2-w23 verifier note: {audit['p2_w23_gate_version_note']}")
    L.append("\n## Exact paths\n")
    for k, v in report["exact_paths"].items():
        if k == "worker_dirs":
            continue
        L.append(f"- {k}: `{v}`")
    L.append("\n## Per-member directories\n")
    for m in report["members"]:
        L.append(f"- `{m['agent']}`: `{m['dir']}`")
    (POD / "POD_REPORT.md").write_text("\n".join(L) + "\n", encoding="utf-8")

    print(json.dumps({
        "headcount": report["headcount"],
        "missing_or_incomplete_members": report["missing_or_incomplete_members"],
        "candidate_counts": report["candidate_counts"],
    }, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
