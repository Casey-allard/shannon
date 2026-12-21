#!/usr/bin/env python3
"""Validate Pod 6 deliverable contract: 24 member directories, evidence fields, hygiene."""
from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

POD = Path(__file__).resolve().parent
REPO = POD.parents[5]
STATUSES = {
    "proved (Lean)", "proved (written proof)", "computer-assisted (exact arithmetic)",
    "numerical", "refuted", "conjecture", "killed",
}
REQUIRED_SUBMISSION_KEYS = [
    "agent", "pod", "subteam", "claim", "status", "is_candidate", "gate_passed",
    "scripts", "outputs", "files", "falsifier", "closed_bucket_check",
]


def main() -> int:
    roster = json.loads((POD / "roster.json").read_text(encoding="utf-8"))
    members = roster["members"]
    errors: list[str] = []
    warnings: list[str] = []
    per_member: list[dict] = []
    if len(members) != 24:
        errors.append(f"roster must list 24 members, found {len(members)}")
    if roster.get("headcount") != 24 or roster.get("workers_spawned") != 23:
        errors.append("roster headcount/workers_spawned mismatch")

    for m in members:
        agent = m["agent"]
        d = POD / m["dir"]
        rec: dict = {"agent": agent, "dir": str(d.relative_to(POD)), "ok": True, "issues": []}
        if not d.is_dir():
            rec["ok"] = False
            rec["issues"].append("directory missing")
            errors.append(f"{agent}: directory missing")
            per_member.append(rec)
            continue

        sub_path = d / "submission.json"
        checklist = ["submission.json", "README.md"]
        sub = None
        if not sub_path.is_file():
            rec["ok"] = False
            rec["issues"].append("submission.json missing")
            errors.append(f"{agent}: submission.json missing")
        else:
            try:
                sub = json.loads(sub_path.read_text(encoding="utf-8"))
            except Exception as exc:  # noqa: BLE001
                rec["ok"] = False
                rec["issues"].append(f"submission.json invalid: {exc}")
                errors.append(f"{agent}: submission.json invalid: {exc}")
        if isinstance(sub, dict):
            for k in REQUIRED_SUBMISSION_KEYS:
                if k not in sub:
                    rec["ok"] = False
                    rec["issues"].append(f"submission missing key {k}")
                    errors.append(f"{agent}: submission missing key {k}")
            if sub.get("agent") != agent:
                rec["ok"] = False
                rec["issues"].append(f"submission agent {sub.get('agent')!r} != {agent!r}")
                errors.append(f"{agent}: submission agent mismatch")
            if sub.get("pod") != "pod6_redteam":
                rec["ok"] = False
                rec["issues"].append(f"submission pod {sub.get('pod')!r} != pod6_redteam")
                errors.append(f"{agent}: submission pod mismatch")
            if sub.get("status") not in STATUSES:
                rec["ok"] = False
                rec["issues"].append(f"status not in vocabulary: {sub.get('status')!r}")
                errors.append(f"{agent}: invalid status")
            if sub.get("is_candidate") is not False:
                rec["ok"] = False
                rec["issues"].append("worker submission must have is_candidate=false")
                errors.append(f"{agent}: is_candidate should be false")
            if not isinstance(sub.get("closed_bucket_check"), dict) or "closest_buckets" not in sub.get("closed_bucket_check", {}):
                rec["ok"] = False
                rec["issues"].append("closed_bucket_check missing closest_buckets")
                errors.append(f"{agent}: closed_bucket_check missing")
            scripts = sub.get("scripts") or []
            outputs = sub.get("outputs") or []
            files = sub.get("files") or []
            if not scripts:
                rec["ok"] = False
                rec["issues"].append("no scripts listed")
                errors.append(f"{agent}: no scripts listed")
            for rel in list(scripts) + list(outputs) + list(files):
                p = d / rel
                if not p.exists():
                    rec["ok"] = False
                    rec["issues"].append(f"listed file missing: {rel}")
                    errors.append(f"{agent}: listed file missing: {rel}")
            if not outputs:
                rec["ok"] = False
                rec["issues"].append("no outputs listed")
                errors.append(f"{agent}: no outputs listed")
            if not any(str(s).endswith(".py") for s in scripts):
                warnings.append(f"{agent}: no .py listed in scripts")
            if not any(str(o).endswith((".json", ".txt")) for o in outputs):
                warnings.append(f"{agent}: no .json/.txt listed in outputs")
        if not (d / "README.md").is_file() or (d / "README.md").stat().st_size < 50:
            rec["ok"] = False
            rec["issues"].append("README.md missing or too short")
            errors.append(f"{agent}: README missing/short")
        # hygiene: no __pycache__, no .pyc, no ELF binaries, no symlinks escaping the pod
        for p in d.rglob("*"):
            if p.name == "__pycache__" or p.suffix == ".pyc":
                rec["ok"] = False
                rec["issues"].append(f"bytecode artifact: {p.relative_to(POD)}")
                errors.append(f"{agent}: bytecode artifact {p.name}")
            if p.is_symlink():
                warnings.append(f"{agent}: symlink present {p.relative_to(POD)}")
            elif p.is_file():
                try:
                    with p.open("rb") as fh:
                        if fh.read(4) == b"\x7fELF":
                            rec["ok"] = False
                            rec["issues"].append(f"ELF binary: {p.relative_to(POD)}")
                            errors.append(f"{agent}: ELF binary {p.name}")
                except OSError:
                    pass
        rec["file_count"] = sum(1 for p in d.rglob("*") if p.is_file())
        per_member.append(rec)

    # pod-level required files
    pod_level = ["POD_CONTRACT.md", "roster.json", "ASSIGNMENTS.md",
                 "DUPLICATE_AUDIT_CHECKLIST.md", "validate_pod.py"]
    for f in pod_level:
        if not (POD / f).is_file():
            errors.append(f"pod-level file missing: {f}")

    scratch = REPO / "scratch"
    scratch_entries = sorted(p.name for p in scratch.iterdir()) if scratch.is_dir() else ["<missing>"]
    if scratch_entries not in ([], [".gitkeep"]):
        warnings.append(f"repo scratch/ is not empty: {scratch_entries}")

    ok = not errors
    result = {
        "pod": "pod6_redteam",
        "headcount": len(members),
        "worker_dirs": sum(1 for m in members if m["dir"].startswith("p6-w")),
        "members_ok": sum(1 for r in per_member if r["ok"]),
        "ok": ok,
        "errors": errors,
        "warnings": warnings,
        "scratch_entries": scratch_entries,
        "members": per_member,
    }
    out_path = POD / "pod_validation.json"
    out_path.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({k: result[k] for k in ("headcount", "worker_dirs", "members_ok", "ok", "errors", "warnings")}, indent=2))
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
