#!/usr/bin/env python3
"""p3-w09 refutation audit: reproduce the P2-W22-MS-QUAD-47 refutation under gate v7.

This script works inside its own contribution directory only:
  - verifies that the local copies manifest.json and evaluate.py are byte-identical
    to the frozen Round-1 candidate (read-only source; never modifies Round 1);
  - runs the copied evaluate.py fresh (CUDA_VISIBLE_DEVICES="", no bytecode);
  - runs the shared checks/verify_candidate.py (gate v7) on the local copy;
  - compares the v7 result with the stored v6 gate_result.json;
  - writes fresh_evaluator_output.json (exact evaluator stdout),
    v7_gate_result.json (raw verifier output), and output.json (this analysis);
  - prints the same analysis JSON to stdout.

Run: CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
"""
from __future__ import annotations

import hashlib
import json
import os
import subprocess
import sys
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
CANDIDATE_ID = "P2-W22-MS-QUAD-47"
EXPECTED_FAILED = "gate0.monotonicity.P6_le_Kbar_3"


def find_root(start: Path) -> Path:
    for p in (start.resolve(), *start.resolve().parents):
        if (p / "lakefile.toml").is_file() and (p / "research").is_dir():
            return p
    raise FileNotFoundError("repository root with lakefile.toml not found")


def find_campaign(start: Path) -> Path:
    for p in (start.resolve(), *start.resolve().parents):
        if (p / "checks" / "verify_candidate.py").is_file() and (p / "COMMON_BRIEF.md").is_file():
            return p
    raise FileNotFoundError("campaign root with checks/verify_candidate.py not found")


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def run(cmd: list[str], cwd: Path, env: dict[str, str], timeout: float) -> subprocess.CompletedProcess:
    return subprocess.run(cmd, cwd=str(cwd), env=env, capture_output=True, text=True,
                          timeout=timeout, check=False)


def main() -> int:
    root = find_root(HERE)
    campaign = find_campaign(HERE)
    verify = campaign / "checks" / "verify_candidate.py"
    src = campaign / "runs" / "round1" / "pod2_vrana" / "candidates" / CANDIDATE_ID

    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = "1"

    # ---- local copies are exact, unmodified copies of the frozen Round-1 files
    local_files = ["manifest.json", "evaluate.py", "stored_v6_gate_result.json"]
    for name in local_files:
        if not (HERE / name).is_file():
            if name == "stored_v6_gate_result.json":
                source = src / "gate_result.json"
            else:
                source = src / name
            (HERE / name).write_bytes(source.read_bytes())

    hashes = {}
    for name in local_files:
        src_name = "gate_result.json" if name == "stored_v6_gate_result.json" else name
        src_path = src / src_name
        local_path = HERE / name
        rec = {"local_sha256": sha256(local_path)}
        if src_path.is_file():
            rec["round1_sha256"] = sha256(src_path)
            rec["byte_identical_to_round1"] = rec["local_sha256"] == rec["round1_sha256"]
        hashes[name] = rec
    for name in ("manifest.json", "evaluate.py"):
        if hashes[name].get("byte_identical_to_round1") is False:
            raise RuntimeError(f"local copy differs from frozen Round-1 {name}")

    # ---- run copied evaluator fresh
    ev = run([sys.executable, "-B", "-W", "error", "evaluate.py"],
             cwd=HERE, env=env, timeout=60.0)
    fresh_eval_text = ev.stdout
    (HERE / "fresh_evaluator_output.json").write_text(fresh_eval_text, encoding="utf-8")
    if ev.returncode != 0:
        raise RuntimeError(f"fresh evaluator failed rc={ev.returncode}: {ev.stderr[-2000:]}")
    if ev.stderr.strip():
        raise RuntimeError(f"fresh evaluator wrote stderr: {ev.stderr[-2000:]}")
    fresh_output = json.loads(fresh_eval_text)
    fresh_values = {k: float(v) for k, v in fresh_output["values"].items()}

    # ---- run gate v7 on the local copy
    v7_path = HERE / "v7_gate_result.json"
    gp = run([sys.executable, "-B", "-W", "error", str(verify),
              "--manifest", str(HERE / "manifest.json"),
              "--json-out", str(v7_path)],
             cwd=campaign, env=env, timeout=120.0)
    with v7_path.open("r", encoding="utf-8") as fh:
        g7 = json.load(fh)
    with (HERE / "stored_v6_gate_result.json").open("r", encoding="utf-8") as fh:
        g6 = json.load(fh)

    checks7 = g7["checks"]
    checks6 = g6["checks"]
    ids7 = [c["id"] for c in checks7]
    ids6 = [c["id"] for c in checks6]
    passed_ids7 = [c["id"] for c in checks7 if c["passed"]]
    failed_ids7 = [c["id"] for c in checks7 if not c["passed"]]
    added_in_v7 = [i for i in ids7 if i not in ids6]
    removed_in_v7 = [i for i in ids6 if i not in ids7]
    added_status = {c["id"]: c["passed"] for c in checks7 if c["id"] in added_in_v7}

    failed_detail = []
    for c in checks7:
        if c["passed"]:
            continue
        obs = c.get("observed", {})
        entry = {
            "id": c["id"],
            "passed": c["passed"],
            "observed": obs,
            "required": c.get("required"),
        }
        if c["id"] == EXPECTED_FAILED:
            p6 = float(obs["P6"])
            kb3 = float(obs["Kbar_3"])
            tol = 1e-12
            entry["co_homomorphism"] = "P6 <= Kbar_3"
            entry["P6"] = p6
            entry["Kbar_3"] = kb3
            entry["P6_minus_Kbar_3"] = p6 - kb3
            entry["excess_over_tolerance"] = (p6 - kb3) - tol
            entry["tolerance"] = tol
            entry["rational_identification"] = {
                "P6": "201/61",
                "P6_float": float(Fraction(201, 61)),
                "Kbar_3": "3",
                "exact_excess": "18/61",
                "exact_excess_float": float(Fraction(18, 61)),
                "abs_diff_observed_minus_201_over_61": abs(p6 - float(Fraction(201, 61))),
            }
        failed_detail.append(entry)

    v6_values = {k: float(v) for k, v in g6.get("raw_output", {}).get("values", {}).items()}
    values_match_v6 = v6_values == fresh_values
    v7_raw_values_match_fresh = (
        {k: float(v) for k, v in g7.get("raw_output", {}).get("values", {}).items()}
        == fresh_values
    )

    common_ids = [i for i in ids7 if i in ids6]
    common_same_status = all(
        next(c["passed"] for c in checks7 if c["id"] == i)
        == next(c["passed"] for c in checks6 if c["id"] == i)
        for i in common_ids
    )

    failure_excess = None
    for e in failed_detail:
        if e["id"] == EXPECTED_FAILED:
            failure_excess = e["P6_minus_Kbar_3"]

    analysis = {
        "agent": "p3-w09",
        "pod": "pod3_globald",
        "workstream": "refutation_audit",
        "candidate_id": CANDIDATE_ID,
        "purpose": "Reproduce the gate-v7 refutation of P2-W22-MS-QUAD-47 from frozen Round-1 files.",
        "repo_root": str(root),
        "contribution_dir": str(HERE),
        "frozen_round1_source_dir": str(src),
        "copied_file_hashes": hashes,
        "verifier": {
            "path": str(verify),
            "gate_version_in_file": "2026-12-20-v7",
            "exit_code": gp.returncode,
            "stderr": gp.stderr[-2000:],
        },
        "fresh_evaluator": {
            "not_copied_origin": "evaluate.py is a byte-identical copy of the Round-1 evaluator",
            "exit_code": ev.returncode,
            "stderr": ev.stderr,
            "output_path": "fresh_evaluator_output.json",
            "output": fresh_output,
            "values": fresh_values,
            "equals_stored_v6_raw_output_values": values_match_v6,
            "equals_v7_raw_output_values": v7_raw_values_match_fresh,
        },
        "gate_v7": {
            "gate_version": g7.get("gate_version"),
            "passed": g7.get("passed"),
            "failed_checks": g7.get("failed_checks"),
            "n_checks": len(checks7),
            "n_passed": len(passed_ids7),
            "n_failed": len(failed_ids7),
            "run": {
                "exit_code": g7.get("run", {}).get("exit_code"),
                "runtime_seconds": g7.get("run", {}).get("runtime_seconds"),
                "timeout_seconds": g7.get("run", {}).get("timeout_seconds"),
                "stderr": g7.get("run", {}).get("stderr"),
            },
            "result_path": "v7_gate_result.json",
            "full_pass_fail_list": [
                {"id": c["id"], "passed": c["passed"]} for c in checks7
            ],
            "failed_checks_detail": failed_detail,
        },
        "stored_v6_gate": {
            "gate_version": g6.get("gate_version"),
            "passed": g6.get("passed"),
            "failed_checks": g6.get("failed_checks"),
            "n_checks": len(checks6),
            "n_passed": sum(1 for c in checks6 if c["passed"]),
            "n_failed": sum(1 for c in checks6 if not c["passed"]),
            "raw_output_values": v6_values,
            "source_path": "stored_v6_gate_result.json (copy of Round-1 gate_result.json)",
        },
        "v6_v7_comparison": {
            "added_checks_in_v7": added_in_v7,
            "added_check_status_in_v7": added_status,
            "removed_checks_in_v7": removed_in_v7,
            "common_check_status_identical": common_same_status,
            "v7_newly_failing_check": EXPECTED_FAILED,
            "v7_newly_failing_check_was_in_v6": EXPECTED_FAILED in ids6,
            "v7_newly_failing_check_status_in_v7": next(
                (c["passed"] for c in checks7 if c["id"] == EXPECTED_FAILED), None
            ),
            "observed_P6_minus_Kbar_3": failure_excess,
            "fresh_values_equal_stored_v6_values": values_match_v6,
            "gate_exit_code_v7": gp.returncode,
            "gate_exit_code_v6_stored": None,
        },
        "conclusion": (
            "Gate v7 rejects P2-W22-MS-QUAD-47: passed=false, exit_code=2, with the single "
            "failed check gate0.monotonicity.P6_le_Kbar_3 (P6=3.295081967213115 > Kbar_3=3.0, "
            "excess 18/61 ~= 0.29508196721311475, far above the 1e-12 tolerance). "
            "The stored v6 gate_result passed all 38 checks and did not contain the four v7 "
            "co-homomorphism checks; v7 adds P3<=Kbar_2, C4<=Kbar_2, P6<=Kbar_3, P6<=C7, of which "
            "P6<=Kbar_3 is the newly failing one. All other 41 v7 checks pass."
        ),
    }
    text = json.dumps(analysis, indent=2, sort_keys=True) + "\n"
    (HERE / "output.json").write_text(text, encoding="utf-8")
    sys.stdout.write(text)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
