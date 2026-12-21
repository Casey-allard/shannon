#!/usr/bin/env python3
"""Inventory and contract-check Round-1 pod artifacts. Read-only by default."""
from __future__ import annotations

import argparse
import json
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path

ALLOWED_STATUS = {
    "proved (Lean)",
    "proved (written proof)",
    "computer-assisted (exact arithmetic)",
    "numerical",
    "refuted",
    "conjecture",
    "killed",
}
REQUIRED_SUBMISSION = {
    "agent",
    "pod",
    "claim",
    "status",
    "is_candidate",
    "scripts",
    "outputs",
    "files",
    "falsifier",
    "closed_bucket_check",
}
EXPECTED_PODS = {
    "pod1_transplant": 24,
    "pod2_vrana": 24,
    "pod3_globald": 24,
    "pod4_witness": 24,
    "pod5_lean": 24,
    "pod6_redteam": 24,
}


def _load_json(path: Path) -> tuple[object | None, str | None]:
    try:
        return json.loads(path.read_text(encoding="utf-8")), None
    except Exception as exc:  # noqa: BLE001 - report every malformed JSON
        return None, f"{type(exc).__name__}: {exc}"


def _pod_from_path(path: Path, round_dir: Path) -> str | None:
    try:
        rel = path.relative_to(round_dir)
    except ValueError:
        return None
    return rel.parts[0] if rel.parts else None


def _subteam_from_path(path: Path, round_dir: Path) -> str | None:
    parts = path.relative_to(round_dir).parts
    if "subteams" in parts:
        idx = parts.index("subteams")
        if idx + 1 < len(parts):
            return parts[idx + 1]
    return None


def scan(round_dir: Path) -> dict:
    submissions: list[dict] = []
    issues: list[dict] = []
    pod_counts: Counter[str] = Counter()
    pod_agents: dict[str, set[str]] = defaultdict(set)
    pod1_sub_counts: Counter[str] = Counter()
    status_counts: Counter[str] = Counter()

    for spath in sorted(round_dir.rglob("submission.json")):
        pod = _pod_from_path(spath, round_dir)
        if pod not in EXPECTED_PODS:
            continue
        sub = _subteam_from_path(spath, round_dir)
        data, err = _load_json(spath)
        rec = {
            "path": str(spath.relative_to(round_dir.parents[1])),
            "pod": pod,
            "subteam": sub,
        }
        if err or not isinstance(data, dict):
            issues.append({"path": rec["path"], "issue": f"unreadable submission.json: {err}"})
            submissions.append(rec)
            pod_counts[pod] += 1
            continue
        rec["agent"] = data.get("agent")
        rec["status"] = data.get("status")
        rec["is_candidate"] = data.get("is_candidate")
        missing = sorted(REQUIRED_SUBMISSION - set(data))
        missing_files: list[str] = []
        for field in ("scripts", "outputs", "files"):
            refs = data.get(field, [])
            if not isinstance(refs, list):
                missing_files.append(f"{field}:not-a-list")
                continue
            for ref in refs:
                if not isinstance(ref, str) or not (spath.parent / ref).exists():
                    missing_files.append(f"{field}:{ref}")
        rec["missing_fields"] = missing
        rec["missing_files"] = missing_files
        if data.get("status") not in ALLOWED_STATUS:
            rec["status_issue"] = f"invalid status {data.get('status')!r}"
        if missing or missing_files or rec.get("status_issue"):
            issues.append({"path": rec["path"], "issue": "contract", "detail": rec})
        submissions.append(rec)
        pod_counts[pod] += 1
        if isinstance(data.get("agent"), str):
            pod_agents[pod].add(data["agent"])
        if sub:
            pod1_sub_counts[sub] += 1
        status_counts[str(data.get("status"))] += 1

    candidates: list[dict] = []
    candidate_ids: Counter[str] = Counter()
    for manifest_path in sorted(round_dir.rglob("manifest.json")):
        if "templates" in manifest_path.parts:
            continue
        pod = _pod_from_path(manifest_path, round_dir)
        if pod not in EXPECTED_PODS:
            continue
        manifest, err = _load_json(manifest_path)
        rec = {
            "manifest": str(manifest_path.relative_to(round_dir.parents[1])),
            "pod": pod,
        }
        if err or not isinstance(manifest, dict):
            rec["error"] = f"unreadable manifest: {err}"
            candidates.append(rec)
            continue
        cid = manifest.get("candidate_id")
        rec["candidate_id"] = cid
        rec["species"] = manifest.get("species")
        rec["script"] = manifest.get("script")
        if isinstance(cid, str):
            candidate_ids[cid] += 1
        gate_path = manifest_path.parent / "gate_result.json"
        rec["gate_result_path"] = str(gate_path.relative_to(round_dir.parents[1]))
        if not gate_path.exists():
            rec["gate"] = "missing"
            issues.append({"path": rec["manifest"], "issue": "manifest exists without gate_result.json"})
        else:
            gate, gerr = _load_json(gate_path)
            if gerr or not isinstance(gate, dict):
                rec["gate"] = f"unreadable: {gerr}"
                issues.append({"path": rec["gate_result_path"], "issue": "unreadable gate_result.json"})
            else:
                rec["gate"] = "passed" if gate.get("passed") is True else "failed"
                rec["gate_candidate_id"] = gate.get("candidate_id")
                rec["failed_checks"] = gate.get("failed_checks", [])
                if gate.get("candidate_id") != cid:
                    issues.append({"path": rec["gate_result_path"], "issue": "gate/manifest candidate_id mismatch"})
        candidates.append(rec)

    for cid, count in candidate_ids.items():
        if count > 1:
            issues.append({"issue": "duplicate candidate_id", "candidate_id": cid, "count": count})

    for pod, expected in EXPECTED_PODS.items():
        n = pod_counts.get(pod, 0)
        if n != expected:
            issues.append({"issue": "unexpected submission count", "pod": pod, "count": n, "expected": expected})

    lean_files = [str(p.relative_to(round_dir.parents[1])) for p in sorted(round_dir.rglob("*.lean"))]
    logs = [
        str(p.relative_to(round_dir.parents[1]))
        for p in sorted(round_dir.rglob("*"))
        if p.is_file() and ("compile" in p.name.lower() or "lean_log" in p.name.lower())
    ]
    gate_counts = Counter(c.get("gate", "missing") for c in candidates)
    return {
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "round_dir": str(round_dir),
        "submission_count": len(submissions),
        "submissions_by_pod": dict(sorted(pod_counts.items())),
        "unique_agents_by_pod": {k: len(v) for k, v in sorted(pod_agents.items())},
        "pod1_subteam_submissions": dict(sorted(pod1_sub_counts.items())),
        "status_counts": dict(status_counts),
        "candidate_count": len(candidates),
        "gate_counts": dict(gate_counts),
        "candidates": candidates,
        "submissions": submissions,
        "lean_file_count": len(lean_files),
        "lean_files": lean_files,
        "lean_log_count": len(logs),
        "lean_logs": logs,
        "issue_count": len(issues),
        "issues": issues,
    }


def main() -> int:
    here = Path(__file__).resolve()
    default_round = here.parents[1] / "runs" / "round1"
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--round-dir", type=Path, default=default_round)
    parser.add_argument("--json-out", type=Path)
    parser.add_argument("--md-out", type=Path)
    parser.add_argument("--strict", action="store_true", help="exit 1 if any contract issue is found")
    args = parser.parse_args()
    result = scan(args.round_dir.resolve())
    text = json.dumps(result, indent=2, sort_keys=True)
    if args.json_out:
        args.json_out.write_text(text + "\n", encoding="utf-8")
    print(text)
    if args.md_out:
        lines = [
            "# Round-1 artifact inventory",
            "",
            f"Generated: {result['generated_at_utc']}",
            "",
            f"- Submissions: {result['submission_count']}",
            f"- Candidates: {result['candidate_count']} ({result['gate_counts']})",
            f"- Lean files: {result['lean_file_count']}",
            f"- Contract issues: {result['issue_count']}",
            "",
            "## Submissions by pod",
            "",
        ]
        for pod, count in result["submissions_by_pod"].items():
            lines.append(f"- {pod}: {count} submissions, {result['unique_agents_by_pod'].get(pod, 0)} unique agent names")
        lines += ["", "## Candidate gate states", ""]
        for cand in result["candidates"]:
            lines.append(
                f"- `{cand.get('candidate_id')}` ({cand.get('pod')}): {cand.get('gate', cand.get('error'))}"
            )
        if result["issues"]:
            lines += ["", "## Contract issues", ""]
            for issue in result["issues"]:
                lines.append(f"- {json.dumps(issue, sort_keys=True)}")
        args.md_out.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return 1 if args.strict and result["issue_count"] else 0


if __name__ == "__main__":
    raise SystemExit(main())
