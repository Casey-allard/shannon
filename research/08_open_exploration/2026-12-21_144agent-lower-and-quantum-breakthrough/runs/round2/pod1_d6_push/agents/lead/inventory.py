#!/usr/bin/env python3
"""Inventory Pod 1 agent directories against the campaign evidence contract."""
import json
from pathlib import Path

POD = Path(__file__).resolve().parents[2]
AGENTS = POD / "agents"
REQ_SUB = ["agent", "pod", "claim", "status", "scripts", "outputs", "files", "falsifier", "closed_bucket_check"]
VALID_STATUS = {"proved (Lean)", "proved (written proof)", "computer-assisted (exact arithmetic)",
                "numerical", "refuted", "conjecture", "killed"}

def inventory():
    rows = []
    dirs = sorted(p for p in AGENTS.iterdir() if p.is_dir())
    for d in dirs:
        name = d.name
        files = sorted(str(p.relative_to(d)) for p in d.rglob("*") if p.is_file()
                       and "__pycache__" not in p.parts)
        sub = None
        sub_err = None
        subp = d / "submission.json"
        if subp.exists():
            try:
                sub = json.loads(subp.read_text())
                missing = [k for k in REQ_SUB if k not in sub]
                if missing:
                    sub_err = "missing fields: " + ",".join(missing)
                elif sub.get("status") not in VALID_STATUS:
                    sub_err = "nonstandard status: " + str(sub.get("status"))
                if sub.get("agent") != name and not (name == "lead" and sub.get("agent") == "lq-pod1"):
                    sub_err = (sub_err or "") + f" agent field mismatch: {sub.get('agent')}"
            except Exception as e:
                sub_err = f"unreadable: {e}"
        else:
            sub_err = "missing submission.json"
        scripts = [f for f in files if f.endswith(".py") or f.endswith(".sh")]
        outputs = [f for f in files if any(f.endswith(x) for x in (".json", ".txt", ".log", ".md"))]
        witnesses = [f for f in files if Path(f).name.startswith("witness_") and f.endswith(".json")]
        has_readme = (d / "README.md").exists()
        rows.append({
            "agent": name, "files": len(files), "scripts": scripts,
            "outputs": outputs[:40], "witnesses": witnesses,
            "has_readme": has_readme, "has_submission": sub is not None,
            "submission_error": sub_err,
            "status": sub.get("status") if sub else None,
            "claim": sub.get("claim") if sub else None,
        })
    return rows

if __name__ == "__main__":
    rows = inventory()
    out = POD / "agents" / "lead" / "inventory.json"
    out.write_text(json.dumps({"n_dirs": len(rows), "rows": rows}, indent=2) + "\n")
    for r in rows:
        flag = "OK" if (r["has_readme"] and r["has_submission"] and not r["submission_error"] and r["scripts"]) else "INCOMPLETE"
        print(f"{r['agent']:12s} {flag:10s} files={r['files']:3d} witnesses={len(r['witnesses'])} "
              f"readme={r['has_readme']} sub={r['has_submission']} err={r['submission_error']}")
    print("total dirs:", len(rows))
