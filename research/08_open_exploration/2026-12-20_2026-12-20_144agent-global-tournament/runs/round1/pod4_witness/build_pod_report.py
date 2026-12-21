#!/usr/bin/env python3
"""Pod 4 aggregate report builder: validate all 24 member dirs and emit POD_REPORT.json/md."""
from __future__ import annotations
import json, hashlib, sys
from datetime import datetime, timezone
from pathlib import Path

POD = Path(__file__).resolve().parent
ROSTER = json.loads((POD / "ROSTER.json").read_text())
MEMBERS = [("pod4-witness", "p4-lead", "lead")] + [(w["name"], w["dir"], "worker") for w in ROSTER["workers"]]
REQUIRED = ["submission.json", "script.py", "README.md"]


def load(p):
    try:
        return json.loads(p.read_text(encoding="utf-8"))
    except Exception:
        return None


def main():
    rows, missing, bad = [], [], []
    for name, d, role in MEMBERS:
        D = POD / d
        present = {f: (D / f).is_file() for f in REQUIRED}
        outs = sorted(x.name for x in D.glob("*.json")) if D.is_dir() else []
        sub = load(D / "submission.json") if present["submission.json"] else None
        has_output = any((D / f).is_file() for f in ("output.json", "output.txt", "captured_output.txt", "structural_probe_stdout.txt"))
        if not all(present.values()):
            missing.append({"member": name, "dir": d, "present": present})
        if sub is not None:
            for k in ("agent", "pod", "claim", "status", "scripts", "outputs", "files", "falsifier", "closed_bucket_check"):
                if k not in sub:
                    bad.append({"member": name, "missing_key": k})
            if sub.get("is_candidate") not in (False, None) and sub.get("is_candidate") is not False:
                bad.append({"member": name, "unexpected_is_candidate": sub.get("is_candidate")})
        rows.append({
            "name": name, "dir": d, "role": role,
            "submission_present": bool(sub is not None),
            "required_files": present,
            "has_captured_output": has_output,
            "status": sub.get("status") if sub else None,
            "claim": sub.get("claim") if sub else None,
            "subteam": sub.get("subteam") if sub else None,
            "scripts": sub.get("scripts") if sub else None,
            "outputs": sub.get("outputs") if sub else None,
            "files": sub.get("files") if sub else None,
            "n_files_in_dir": len(list(D.iterdir())) if D.is_dir() else 0,
            "dir_sha256_listing": hashlib.sha256("\n".join(sorted(x.name for x in D.iterdir())).encode()).hexdigest()[:16] if D.is_dir() else None,
        })
    status_counts = {}
    for r in rows:
        s = r["status"] or "MISSING"
        status_counts[s] = status_counts.get(s, 0) + 1
    summary = {
        "pod": "pod4_witness", "tree": "c5f2cc0dd3e255de", "task": "task-4",
        "lead": "pod4-witness",
        "headcount_planned": 24, "headcount_with_submission_and_artifacts": sum(1 for r in rows if r["submission_present"] and all(r["required_files"].values()) and r["has_captured_output"]),
        "roster": rows, "missing_artifacts": missing, "schema_issues": bad,
        "status_counts": status_counts,
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
    }
    (POD / "POD_REPORT.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"headcount": len(rows), "complete": summary["headcount_with_submission_and_artifacts"],
                      "missing": missing, "schema_issues": bad, "status_counts": status_counts}, indent=2))
    return 0 if not missing and not bad else 1


if __name__ == "__main__":
    raise SystemExit(main())
