#!/usr/bin/env python3
"""Read-only audit of the campaign seeds/ directory with the pinned verifier.

Runs:
  * checks/verify_lower_and_quantum.py --scan-dir seeds   (JSON seeds only)
  * materialize_seed_txt.py on the plain-text d5/d8 seeds (writes only under
    this worker's evidence/ directory), then the verifier on that directory.

No file under seeds/ or checks/ is written.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path


def find_campaign_root(start: Path) -> Path:
    for cand in (start, *start.parents):
        if (cand / "checks" / "verify_lower_and_quantum.py").is_file() and (cand / "COMMON_BRIEF.md").is_file():
            return cand
    raise SystemExit(f"cannot locate campaign root from {start}")


def main(argv=None) -> int:
    here = Path(__file__).resolve().parent
    agent_dir = here.parent
    root = find_campaign_root(here)
    ev = agent_dir / "evidence"
    ev.mkdir(parents=True, exist_ok=True)
    verifier = root / "checks" / "verify_lower_and_quantum.py"
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = "1"

    summary = {"tool": "run_seed_audit.py", "invocations": []}

    def run(tag, args):
        cmd = [sys.executable, "-B", "-W", "error", str(verifier), *args]
        proc = subprocess.run(cmd, cwd=str(root), env=env, capture_output=True, text=True, timeout=1800)
        out_path = ev / f"{tag}.json"
        err_path = ev / f"{tag}.stderr.txt"
        out_path.write_text(proc.stdout, encoding="utf-8")
        err_path.write_text(proc.stderr, encoding="utf-8")
        report = None
        try:
            report = json.loads(proc.stdout)
        except Exception:
            pass
        rec = {"tag": tag, "args": args, "exit_code": proc.returncode,
               "stdout": out_path.name, "stderr": err_path.name,
               "stderr_bytes": len(proc.stderr.encode("utf-8")), "report_ok": None}
        if isinstance(report, dict):
            rec["report_ok"] = report.get("ok")
            rec["summary"] = report.get("summary")
            rec["discovery"] = {k: v for k, v in report.get("discovery", {}).items()
                                if k != "parse_errors"}
            rec["discovery_parse_errors"] = len(report.get("discovery", {}).get("parse_errors", []))
            rec["results"] = []
            for r in report.get("results", []):
                d = r.get("details", {})
                bc = d.get("bound_certificate") or d.get("exact_bound_certificate") or {}
                rec["results"].append({
                    "path": r.get("path"), "kind": r.get("kind"), "id": r.get("id"),
                    "ok": r.get("ok"), "accepted": r.get("accepted"), "status": r.get("status"),
                    "failed_checks": [c["name"] for c in r.get("checks", []) if not c.get("ok")],
                    "d": d.get("d"), "claimed_M": d.get("claimed_M"),
                    "beats_certified_baseline": d.get("beats_certified_baseline",
                                                     bc.get("beats_certified_baseline")),
                    "minimal_integer_M_to_beat_baseline": bc.get("minimal_integer_M_to_beat_baseline"),
                })
        summary["invocations"].append(rec)
        print(f"[{tag}] exit={proc.returncode} report_ok={rec['report_ok']} summary={rec.get('summary')}")
        return rec

    # 1. Original seeds directory: only the two .json witnesses are discovered.
    run("seeds_scan", ["--scan-dir", "seeds"])

    # 2. Materialize the two plain-text seeds under our own evidence directory.
    mat = subprocess.run([sys.executable, "-B", "-W", "error", str(here / "materialize_seed_txt.py")],
                         cwd=str(root), env=env, capture_output=True, text=True, timeout=300)
    summary["materialize_exit"] = mat.returncode
    summary["materialize_stdout"] = mat.stdout
    summary["materialize_stderr"] = mat.stderr
    if mat.returncode != 0:
        print(mat.stderr, file=sys.stderr)
        return 1

    # 3. Verify the materialized JSON directory.
    rec = run("seeds_materialized_scan", ["--scan-dir", str(ev / "materialized_seeds")])
    (ev / "seeds_audit_summary.json").write_text(
        json.dumps(summary, sort_keys=True, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    return 0 if rec["exit_code"] == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
