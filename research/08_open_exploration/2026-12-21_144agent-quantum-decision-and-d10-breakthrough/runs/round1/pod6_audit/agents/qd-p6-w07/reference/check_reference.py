#!/usr/bin/env python3
"""Check the qd-p6-w07 reference fixtures against checks/verify_rational_farkas.py.

Steps (all deterministic):
  1. load every reference/adversarial manifest;
  2. if its `system` is inline, write it to reference/systems/<claim_id>.json;
  3. run `verify_rational_farkas.py --hash-system` on each system file and compare
     the printed canonical hashes with the manifest's `reconstruction` fields;
  4. run `verify_rational_farkas.py --manifest` on every fixture (one invocation);
  5. print a JSON summary; exit 0 iff every expected verdict matches.

Run:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error reference/check_reference.py
"""
from __future__ import annotations

import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[5]
VERIFIER = ROOT / "checks" / "verify_rational_farkas.py"
PY = "/opt/homebrew/opt/python@3.15/bin/python3"

EXPECT = {
    "exclusion_reference.json": (True, True),
    "feasibility_primal_reference.json": (True, True),
    "feasibility_primal_zero_map_edge.json": (True, True),
    "objective_gap_reference.json": (True, True),
    "adversarial/psd_oracle_bug_bogus_exclusion.json": (False, False),
    "adversarial/nonpsd_2x2_rejected.json": (False, False),
    "adversarial/metadata_float_accepted_by_v1_0_0.json": (True, True),  # documented gap
    "adversarial/zero_objective_rejected.json": (False, False),
}


def main():
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    files = sorted(EXPECT)
    paths = [HERE / rel for rel in files]
    verifier_sha = hashlib.sha256(VERIFIER.read_bytes()).hexdigest()
    systems_dir = HERE / "systems"
    systems_dir.mkdir(exist_ok=True)

    hash_checks = []
    for rel, path in zip(files, paths):
        m = json.loads(path.read_text(encoding="utf-8"))
        sys_obj = m["system"]
        claim_id = m["claim_id"]
        sp = systems_dir / (claim_id + ".system.json")
        sp.write_text(json.dumps(sys_obj, sort_keys=True, indent=1) + "\n",
                      encoding="utf-8")
        proc = subprocess.run([PY, "-B", "-W", "error", str(VERIFIER),
                               "--hash-system", str(sp)],
                              capture_output=True, text=True, env=env)
        rep = json.loads(proc.stdout)
        rec = m["reconstruction"]
        ok = (proc.returncode == 0 and rep.get("ok") and
              rep["hashes"]["system_sha256"] == rec["system_sha256"] and
              rep["hashes"]["blocks_sha256"] == rec["blocks_sha256"] and
              rep["hashes"]["equations_sha256"] == rec["equations_sha256"])
        hash_checks.append({"fixture": rel, "hash_system_ok": ok,
                            "system_sha256": rep.get("hashes", {}).get("system_sha256")})

    cmd = [PY, "-B", "-W", "error", str(VERIFIER)]
    for p in paths:
        cmd += ["--manifest", str(p)]
    proc = subprocess.run(cmd, capture_output=True, text=True, env=env)
    report = json.loads(proc.stdout)
    results = report["results"]
    fixture_checks = []
    for rel, res in zip(files, results):
        exp_ok, exp_acc = EXPECT[rel]
        fixture_checks.append({
            "fixture": rel,
            "claim_id": res.get("claim_id"),
            "ok": res.get("ok"),
            "accepted": res.get("accepted"),
            "expected_ok": exp_ok,
            "expected_accepted": exp_acc,
            "matches_expected": (res.get("ok") == exp_ok and
                                 res.get("accepted") == exp_acc),
            "failed_checks": res.get("failed_checks", []),
            "summary": res.get("summary", {}),
        })
    out = {
        "tool": "check_reference.py",
        "verifier_sha256": verifier_sha,
        "verifier_version": report.get("version"),
        "hash_checks": hash_checks,
        "fixture_checks": fixture_checks,
        "verifier_exit_code": proc.returncode,
        "all_expected_verdicts_match": all(c["matches_expected"] for c in fixture_checks),
        "all_hashes_match": all(c["hash_system_ok"] for c in hash_checks),
    }
    out["ok"] = out["all_expected_verdicts_match"] and out["all_hashes_match"]
    print(json.dumps(out, indent=1, sort_keys=True))
    return 0 if out["ok"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
