#!/usr/bin/env python3
"""Audit all round-2 d=5 discrete_z7 witness JSONs for WITNESS_FORMAT compliance
and exact zero-conflict verification (own two independent checkers + shared verifier).

Scans runs/round2/pod2_d5_push/agents/* (same pod, read-only) and any other
round2 candidates with kind=discrete_z7, d=5.  Writes audit_round2_d5.json.
"""
from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import checkers as C

CAMPAIGN = C.CAMPAIGN
R2 = CAMPAIGN / "runs" / "round2"
VERIFIER = CAMPAIGN / "checks" / "verify_lower_and_quantum.py"


def is_d5_candidate(obj):
    if not isinstance(obj, dict):
        return False
    if obj.get("kind") == "discrete_z7" and obj.get("d") == 5:
        return True
    # also catch near-miss tagged otherwise but clearly d5 point list
    if obj.get("d") == 5 and "points" in obj and isinstance(obj.get("points"), list):
        return True
    return False


def main():
    files = sorted(R2.rglob("*.json"))
    rows = []
    candidates = []
    for f in files:
        try:
            obj = json.loads(f.read_text())
        except Exception as e:  # noqa: BLE001
            continue
        if not is_d5_candidate(obj):
            continue
        r = C.verify_file(f)
        rows.append(r)
        if r.get("ok") and r.get("meets_threshold"):
            candidates.append(r)
        print(f"{str(f.relative_to(CAMPAIGN))[:110]:110s} ok={r.get('ok')} "
              f"M={r.get('claimed_M')} fmt={r['format']['ok']} sha={r['sha256'][:12]}", flush=True)
    out = {
        "n_scanned_json": len(files),
        "n_d5_candidate_json": len(rows),
        "n_valid": sum(1 for r in rows if r.get("ok")),
        "n_valid_M_ge_368": len(candidates),
        "rows": rows,
        "valid_M_ge_368": candidates,
    }
    (HERE / "audit_round2_d5.json").write_text(json.dumps(out, indent=1))
    print("SUMMARY:", {k: out[k] for k in ("n_scanned_json", "n_d5_candidate_json",
                                           "n_valid", "n_valid_M_ge_368")})
    # run shared verifier on all valid d5 candidates (if any)
    if candidates:
        paths = [r["file"] for r in candidates]
        cmd = [sys.executable, "-B", "-W", "error", str(VERIFIER)]
        for p in paths:
            cmd += ["--witness", p]
        cmd += ["--json-out", str(HERE / "shared_verifier_ge368.json")]
        env = {"CUDA_VISIBLE_DEVICES": "", "PYTHONDONTWRITEBYTECODE": "1",
               "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1", "MKL_NUM_THREADS": "1"}
        pr = subprocess.run(cmd, capture_output=True, text=True, env=env, cwd=str(CAMPAIGN))
        (HERE / "shared_verifier_ge368_stdout.txt").write_text(pr.stdout + pr.stderr)
        print("shared verifier rc:", pr.returncode)
    return out


if __name__ == "__main__":
    main()
