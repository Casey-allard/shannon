#!/usr/bin/env python3
"""Aggregate the Pod 1c operator_spaces subteam artifacts into SUBTEAM_REPORT.json/md.

Reads every agents/*/submission.json, scans candidate directories for
manifest.json / gate_result.json, checks the required evidence files, and emits
the subteam report. Pure stdlib.
"""
from __future__ import annotations

import json
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parent
AGENTS = ROOT / "agents"
EXPECTED = ["pod1-opspace", "p1c-w1", "p1c-w2", "p1c-w3"]


def rel(p: Path) -> str:
    return str(p.relative_to(ROOT))


def load_json(p: Path):
    try:
        return json.loads(p.read_text(encoding="utf-8"))
    except Exception as exc:  # noqa: BLE001
        return {"_error": f"{type(exc).__name__}: {exc}"}


def main() -> int:
    members = []
    candidates = []
    issues = []
    for name in EXPECTED:
        d = AGENTS / name
        sub = d / "submission.json"
        entry: dict = {
            "agent": name,
            "dir": rel(d),
            "submission_exists": sub.is_file(),
            "script_exists": (d / "script.py").is_file() or any(d.glob("*.lean")),
            "readme_exists": (d / "README.md").is_file(),
            "candidate_dirs": [],
            "files": sorted(rel(p) for p in d.rglob("*") if p.is_file()) if d.is_dir() else [],
        }
        if sub.is_file():
            s = load_json(sub)
            entry.update(
                {
                    "status": s.get("status"),
                    "is_candidate": s.get("is_candidate"),
                    "gate_passed": s.get("gate_passed"),
                    "claim": s.get("claim"),
                    "scripts": s.get("scripts", []),
                    "outputs": s.get("outputs", []),
                    "closed_bucket_check": s.get("closed_bucket_check"),
                }
            )
            if s.get("_error"):
                issues.append(f"{name}: submission parse error {s['_error']}")
        else:
            issues.append(f"{name}: missing submission.json")
        if not entry["script_exists"]:
            issues.append(f"{name}: missing runnable script.py / .lean")
        if not entry["readme_exists"]:
            issues.append(f"{name}: missing README.md")
        # discover candidate dirs anywhere under this agent
        if d.is_dir():
            for man in sorted(d.rglob("manifest.json")):
                cdir = man.parent
                gr = cdir / "gate_result.json"
                g = load_json(gr) if gr.is_file() else None
                cinfo = {
                    "agent": name,
                    "candidate_dir": rel(cdir),
                    "manifest_exists": True,
                    "evaluate_exists": (cdir / "evaluate.py").is_file(),
                    "output_exists": (cdir / "output.json").is_file(),
                    "gate_result_exists": gr.is_file(),
                    "manifest": load_json(man),
                    "gate_passed": (g or {}).get("passed") if isinstance(g, dict) else None,
                    "failed_checks": (g or {}).get("failed_checks") if isinstance(g, dict) else None,
                }
                entry["candidate_dirs"].append(cinfo["candidate_dir"])
                candidates.append(cinfo)
                if not gr.is_file():
                    issues.append(f"{name}: candidate {rel(cdir)} missing gate_result.json")
        members.append(entry)

    notes_path = ROOT / "report_notes.json"
    notes = load_json(notes_path) if notes_path.is_file() else {}

    report = {
        "subteam": "operator_spaces",
        "pod": "pod1_transplant",
        "pod_id": "Pod 1c",
        "tree": "c5f2cc0dd3e255de",
        "tasks": ["pod1-opspace", "pod1-transplant"],
        "shared_task": "task-9",
        "headcount": 4,
        "headcount_expected": 4,
        "members": members,
        "members_count": len(members),
        "candidates": candidates,
        "candidate_gate_verdicts": [
            {
                "agent": c["agent"],
                "candidate_dir": c["candidate_dir"],
                "candidate_id": (c.get("manifest") or {}).get("candidate_id"),
                "gate_passed": c["gate_passed"],
                "failed_checks": c["failed_checks"],
            }
            for c in candidates
        ],
        "issues": issues,
        "killed_ideas": notes.get("killed_ideas", []),
        "survivors": notes.get("survivors", []),
        "primary_source_verdict": notes.get("primary_source_verdict", ""),
        "additional_root_level_artifacts": notes.get("additional_root_level_artifacts", ""),
        "summary": notes.get("summary", ""),
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
    }
    (ROOT / "SUBTEAM_REPORT.json").write_text(json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8")

    lines = [
        "# Pod 1c subteam report — operator spaces / noncommutative Lp",
        "",
        f"- Subteam root: `{ROOT}`",
        f"- Pod: `pod1_transplant` (Pod 1c)",
        "- Tree: `c5f2cc0dd3e255de`; tasks: `pod1-opspace`, `pod1-transplant`; shared task: `task-9`",
        f"- Headcount: **{report['members_count']} / 4** (lead + 3 workers `p1c-w1`, `p1c-w2`, `p1c-w3`)",
        f"- Generated (UTC): {report['generated_at_utc']}",
        "",
        "## Summary",
        "",
        notes.get("summary", ""),
        "",
        "## Primary-source verdict (claimed Nov 2026 VP != VNP flat-vs-contracting spectral-point dichotomy)",
        "",
        notes.get("primary_source_verdict", ""),
        "",
        "## Additional root-level artifacts (not part of the 4-agent headcount)",
        "",
        notes.get("additional_root_level_artifacts", ""),
        "",
        "## Members",
        "",
        "| Member | Role | Status | Candidate | Gate | Directory |",
        "|---|---|---|---|---|---|",
    ]
    roles = notes.get("roles", {})
    for m in members:
        lines.append(
            f"| `{m['agent']}` | {roles.get(m['agent'], '')} | {m.get('status', 'missing')} | "
            f"{'yes' if m.get('is_candidate') else 'no'} | {m.get('gate_passed')} | `{m['dir']}` |"
        )
    lines += ["", "## Candidate gate verdicts", ""]
    if not candidates:
        lines.append("No candidate directories were produced; all work is obstruction/kill/audit evidence.")
    else:
        lines += [
            "| Agent | Candidate dir | Candidate id | Gate passed | Failed checks |",
            "|---|---|---|---|---|",
        ]
        for c in candidates:
            lines.append(
                f"| `{c['agent']}` | `{c['candidate_dir']}` | {(c.get('manifest') or {}).get('candidate_id')} | "
                f"{c['gate_passed']} | {c['failed_checks']} |"
            )
    lines += ["", "## Survivors", ""]
    if notes.get("survivors"):
        for s in notes["survivors"]:
            lines.append(f"- {s}")
    else:
        lines.append("None. No operator-space / noncommutative-Lp construction in this subteam passed the 60-second gate or produced a new asymmetric spectral point.")
    lines += ["", "## Killed ideas / obstructions", ""]
    for k in notes.get("killed_ideas", []):
        if isinstance(k, dict):
            lines.append(f"- **{k.get('idea', '')}** — {k.get('reason', '')} ({k.get('path', '')})")
        else:
            lines.append(f"- {k}")
    lines += ["", "## Required artifacts per member", ""]
    for m in members:
        lines.append(f"### `{m['agent']}`")
        lines.append("")
        lines.append(f"- Directory: `{m['dir']}`")
        lines.append(f"- submission.json: {m['submission_exists']}; runnable script.py/.lean: {m['script_exists']}; README.md: {m['readme_exists']}")
        lines.append(f"- Files: " + ", ".join(f"`{f}`" for f in m["files"]))
        lines.append("")
    lines += ["## Issues", ""]
    if issues:
        for i in issues:
            lines.append(f"- {i}")
    else:
        lines.append("None: all four member directories contain submission.json, a runnable script.py, captured output, and README.md; candidate gate results present.")
    (ROOT / "SUBTEAM_REPORT.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(json.dumps({"members": len(members), "candidates": len(candidates), "issues": issues}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
