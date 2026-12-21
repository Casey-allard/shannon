#!/usr/bin/env python3
"""Pod-3 helper: capture evaluator output and run the frozen 60 s gate.

Usage:
  python3 -B lib/gate_harness.py <candidate_dir>

Assumes <candidate_dir>/manifest.json points at "evaluate.py" in the same
directory.  Writes <candidate_dir>/output.json (exact captured evaluator
stdout) and <candidate_dir>/gate_result.json (frozen verifier output).
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
CAMPAIGN = HERE.parents[3]
VERIFY = CAMPAIGN / "checks" / "verify_candidate.py"
ENV = dict(os.environ)
ENV["CUDA_VISIBLE_DEVICES"] = ""
ENV["PYTHONDONTWRITEBYTECODE"] = "1"


def run(candidate_dir: str | Path) -> dict:
    cdir = Path(candidate_dir).resolve()
    manifest_path = cdir / "manifest.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    script = (cdir / manifest["script"]).resolve()
    t0 = time.monotonic()
    proc = subprocess.run([sys.executable, "-B", "-W", "error", str(script)],
                          cwd=str(cdir), env=ENV, capture_output=True, text=True,
                          timeout=60, check=False)
    out_path = cdir / "output.json"
    out_path.write_text(proc.stdout, encoding="utf-8")
    ev_meta = {"exit_code": proc.returncode, "seconds": round(time.monotonic() - t0, 4),
               "stderr": proc.stderr[-4000:]}
    if proc.returncode != 0:
        return {"evaluator": ev_meta, "gate": None,
                "note": "evaluator failed; gate not run"}
    gate_path = cdir / "gate_result.json"
    gp = subprocess.run([sys.executable, "-B", "-W", "error", str(VERIFY),
                         "--manifest", str(manifest_path), "--json-out", str(gate_path)],
                        cwd=str(CAMPAIGN), env=ENV, capture_output=True, text=True,
                        timeout=120, check=False)
    try:
        gate = json.loads(gate_path.read_text(encoding="utf-8"))
    except Exception as exc:  # noqa: BLE001
        gate = {"passed": False, "error": f"{type(exc).__name__}: {exc}",
                "verifier_stderr": gp.stderr[-4000:]}
    return {"evaluator": ev_meta, "gate_exit_code": gp.returncode,
            "gate_passed": bool(gate.get("passed")),
            "failed_checks": gate.get("failed_checks", [])}


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("usage: gate_harness.py <candidate_dir>")
    print(json.dumps(run(sys.argv[1]), indent=2))
