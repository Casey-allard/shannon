#!/usr/bin/env python3
"""Run the pinned shared verifier on each manifest under outputs/manifests.

Saves per-manifest JSON report + stderr + exit code and a summary JSON.
Each manifest is verified in its own subprocess so exit codes and unique ids
are per-object. Environment is CPU-only, pinned Python, -B -W error.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
AGENT_DIR = HERE.parent
CAMPAIGN = AGENT_DIR.parents[4]
VERIFIER = CAMPAIGN / "checks" / "verify_lower_and_quantum.py"
OUT = AGENT_DIR / "outputs"
LOGS = OUT / "logs"
MANIFESTS = OUT / "manifests"


def main() -> int:
    LOGS.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    summary_rows = []
    for man_path in sorted(MANIFESTS.glob("*.manifest.json")):
        stem = man_path.name.replace(".manifest.json", "")
        report_path = LOGS / f"verifier_{stem}.json"
        stderr_path = LOGS / f"verifier_{stem}.stderr.txt"
        cmd = [sys.executable, "-B", "-W", "error", str(VERIFIER),
               "--manifest", str(man_path), "--json-out", str(report_path)]
        proc = subprocess.run(cmd, capture_output=True, text=True, env=env,
                              cwd=str(CAMPAIGN))
        stderr_path.write_text(proc.stderr, encoding="utf-8")
        with open(report_path, encoding="utf-8") as fh:
            rep = json.load(fh)
        res = rep["results"][0]
        failed = [c["name"] for c in res.get("checks", []) if not c.get("ok")]
        failed_details = {c["name"]: c.get("detail") for c in res.get("checks", [])
                          if not c.get("ok")}
        row = {
            "manifest_rel": str(man_path.relative_to(AGENT_DIR)),
            "report_rel": str(report_path.relative_to(AGENT_DIR)),
            "stderr_rel": str(stderr_path.relative_to(AGENT_DIR)),
            "exit_code": proc.returncode,
            "ok": res.get("ok"),
            "accepted": res.get("accepted"),
            "status": res.get("status"),
            "kind": res.get("kind"),
            "claim_id": res.get("id"),
            "n_checks": len(res.get("checks", [])),
            "failed_checks": failed,
            "failed_details": failed_details,
            "summary": rep.get("summary"),
            "details": {
                k: res.get("details", {}).get(k)
                for k in ("claim_type", "m", "rank", "local_dimension",
                          "rho_min_eigenvalue", "rho_numeric_rank",
                          "effects_min_eigenvalue",
                          "completeness_residual_frobenius_max",
                          "orthogonality_residual_frobenius_max",
                          "orthogonality_residual_max_abs",
                          "orthogonality_worst_pair", "gram_residual_max_abs")
                if k in res.get("details", {})
            },
        }
        summary_rows.append(row)
        print(f"{stem}: exit={proc.returncode} ok={row['ok']} accepted={row['accepted']} "
              f"status={row['status']} failed={failed}")

    summary = {
        "verifier_sha256": "da0a578ab9c4e7b9eba15d3b1648eb1ca47b11d320d665013e7b367023a2764d",
        "results": summary_rows,
        "counts": {
            "checked": len(summary_rows),
            "exit_zero": sum(1 for r in summary_rows if r["exit_code"] == 0),
            "ok_true": sum(1 for r in summary_rows if r["ok"] is True),
            "accepted_true": sum(1 for r in summary_rows if r["accepted"] is True),
            "status_checked_noncertificate": sum(
                1 for r in summary_rows if r["status"] == "checked_noncertificate"),
            "status_rejected": sum(
                1 for r in summary_rows if r["status"] == "rejected"),
            "status_verified_m11_code": sum(
                1 for r in summary_rows if r["status"] == "verified_m11_code"),
        },
    }
    with open(OUT / "verifier_results_summary.json", "w", encoding="utf-8") as fh:
        json.dump(summary, fh, indent=2)
        fh.write("\n")
    print(json.dumps(summary["counts"], indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
