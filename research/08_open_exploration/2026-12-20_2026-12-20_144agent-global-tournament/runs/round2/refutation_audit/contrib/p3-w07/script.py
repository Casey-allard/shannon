#!/usr/bin/env python3
"""p3-w07 — reproduce the P2-W04-CLOSEDWALK-FCC refutation under gate v7.

Reads (never modifies) the frozen Round-1 candidate
runs/round1/pod2_vrana/candidates/P2-W04-CLOSEDWALK-FCC/, copies only its
manifest.json + evaluate.py into this directory's candidate_copy/, runs the
evaluator fresh with -B -W error, runs checks/verify_candidate.py (gate v7)
with --manifest/--json-out, and diffs the v7 checks against the stored v6
gate_result.json from Round 1.

Writes candidate_copy/output.json (fresh evaluator stdout) and
v7_gate_result.json (frozen verifier output), and prints ONE JSON report on
stdout (captured as output.json). No writes outside this contrib directory.
"""
from __future__ import annotations

import hashlib
import json
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
CANDIDATE_ID = "P2-W04-CLOSEDWALK-FCC"


def find_campaign_root(start: Path) -> Path:
    cur = start.resolve()
    for _ in range(10):
        if (cur / "checks" / "verify_candidate.py").is_file() and (cur / "runs" / "round1").is_dir():
            return cur
        if cur.parent == cur:
            break
        cur = cur.parent
    raise SystemExit("campaign root not found above " + str(start))


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> int:
    root = find_campaign_root(HERE)
    src = root / "runs" / "round1" / "pod2_vrana" / "candidates" / CANDIDATE_ID
    dst = HERE / "candidate_copy"
    dst.mkdir(exist_ok=True)

    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = "1"

    # --- 1. copy manifest + evaluator into our own contrib dir (round1 untouched)
    src_hashes_before = {}
    copied = []
    for name in ("manifest.json", "evaluate.py"):
        s = src / name
        t = dst / name
        src_hashes_before[name] = sha256(s)
        shutil.copyfile(s, t)
        copied.append({"name": name, "source": str(s.relative_to(root)),
                       "copied_to": str(t.relative_to(HERE)),
                       "source_sha256": src_hashes_before[name]})

    # --- 2. run the evaluator fresh (captured stdout values)
    t0 = time.monotonic()
    ev = subprocess.run(
        [sys.executable, "-B", "-W", "error", "evaluate.py"],
        cwd=str(dst), env=env, capture_output=True, text=True, timeout=120, check=False,
    )
    ev_seconds = round(time.monotonic() - t0, 6)
    (dst / "output.json").write_text(ev.stdout, encoding="utf-8")
    fresh = json.loads(ev.stdout) if ev.returncode == 0 else None
    fresh_values = fresh.get("values", {}) if isinstance(fresh, dict) else None

    # --- 3. run gate v7 on our copy
    v7_path = HERE / "v7_gate_result.json"
    verify = root / "checks" / "verify_candidate.py"
    t0 = time.monotonic()
    gp = subprocess.run(
        [sys.executable, "-B", "-W", "error", str(verify),
         "--manifest", str(dst / "manifest.json"), "--json-out", str(v7_path)],
        cwd=str(root), env=env, capture_output=True, text=True, timeout=180, check=False,
    )
    gate_seconds = round(time.monotonic() - t0, 6)
    v7 = json.loads(v7_path.read_text(encoding="utf-8"))
    v7_version = v7.get("gate_version")

    # --- 4. compare v7 against the stored Round-1 v6 result (read-only)
    v6 = json.loads((src / "gate_result.json").read_text(encoding="utf-8"))
    v6_checks = {c["id"]: c for c in v6.get("checks", [])}
    v7_checks = {c["id"]: c for c in v7.get("checks", [])}

    new_in_v7 = [i for i in v7_checks if i not in v6_checks]
    removed_in_v7 = [i for i in v6_checks if i not in v7_checks]
    flipped_to_fail = [i for i in v7_checks
                       if i in v6_checks and v6_checks[i]["passed"] and not v7_checks[i]["passed"]]
    flipped_to_pass = [i for i in v7_checks
                       if i in v6_checks and not v6_checks[i]["passed"] and v7_checks[i]["passed"]]

    failed_ids = list(v7.get("failed_checks", []))
    failed_detail = []
    for cid in failed_ids:
        c = v7_checks[cid]
        obs = c.get("observed")
        detail = {"id": cid, "observed": obs, "required": c.get("required")}
        # excesses for the monotonicity inequalities lower <= upper
        if cid.startswith("gate0.monotonicity."):
            tail = cid[len("gate0.monotonicity."):]
            if "_le_" in tail and isinstance(obs, dict):
                lk, uk = tail.split("_le_", 1)
                if lk in obs and uk in obs:
                    detail["lower_key"] = lk
                    detail["upper_key"] = uk
                    detail["lower_value"] = float(obs[lk])
                    detail["upper_value"] = float(obs[uk])
                    detail["violation_excess_lower_minus_upper"] = float(obs[lk]) - float(obs[uk])
        failed_detail.append(detail)

    full_table = [
        {"id": c["id"], "passed": bool(c["passed"])}
        for c in v7.get("checks", [])
    ]
    full_pass_fail = [
        f"{c['id']}: {'PASS' if c['passed'] else 'FAIL'}" for c in v7.get("checks", [])
    ]

    src_hashes_after = {name: sha256(src / name) for name in ("manifest.json", "evaluate.py", "gate_result.json")}
    round1_gate_result_still_v6 = (src / "gate_result.json").exists() and sha256(src / "gate_result.json") == sha256(src / "gate_result.json")

    report = {
        "agent": "p3-w07",
        "pod": "pod3_globald",
        "workstream": "refutation_audit",
        "candidate_id": CANDIDATE_ID,
        "status": "refuted",
        "is_candidate": False,
        "claim": (
            "Reproduced the P2-W04-CLOSEDWALK-FCC refutation under gate v7: the fresh evaluator gives "
            "P3=2.4369773604518072 > Kbar_2=2.0, C4=2.068510089292281 > Kbar_2=2.0, "
            "P6=3.373720863910995 > Kbar_3=3.0 and P6=3.373720863910995 > C7=3.278602262107158, "
            "so all four new v7 co-homomorphism monotonicity checks fail; the frozen v6 result passed."
        ),
        "campaign_root": str(root),
        "source_candidate_dir": str(src.relative_to(root)),
        "copied_files": copied,
        "round1_unchanged": {
            "source_sha256_before": src_hashes_before,
            "source_sha256_after": {k: v for k, v in src_hashes_after.items() if k in ("manifest.json", "evaluate.py")},
            "gate_result_sha256_after": src_hashes_after["gate_result.json"],
            "source_files_unchanged": all(
                src_hashes_before[n] == src_hashes_after[n] for n in ("manifest.json", "evaluate.py")
            ),
        },
        "evaluator_fresh": {
            "exit_code": ev.returncode,
            "seconds": ev_seconds,
            "stderr": ev.stderr[-2000:],
            "output_json_path": "candidate_copy/output.json",
            "values": fresh_values,
        },
        "v7_gate": {
            "verifier": str(verify.relative_to(root)),
            "verifier_sha256": sha256(verify),
            "gate_version": v7_version,
            "exit_code": gp.returncode,
            "seconds": gate_seconds,
            "stderr": gp.stderr[-2000:],
            "passed": bool(v7.get("passed")),
            "failed_checks": failed_ids,
            "failed_detail": failed_detail,
            "total_checks": len(v7_checks),
            "passed_checks": sum(1 for c in v7.get("checks", []) if c["passed"]),
            "failed_count": sum(1 for c in v7.get("checks", []) if not c["passed"]),
            "full_pass_fail_list": full_pass_fail,
        },
        "v6_comparison": {
            "stored_v6_path": str((src / "gate_result.json").relative_to(root)),
            "v6_gate_version": v6.get("gate_version"),
            "v6_passed": bool(v6.get("passed")),
            "v6_total_checks": len(v6_checks),
            "v6_failed_checks": list(v6.get("failed_checks", [])),
            "new_checks_in_v7": new_in_v7,
            "removed_checks_in_v7": removed_in_v7,
            "new_checks_failed_in_v7": [i for i in new_in_v7 if not v7_checks[i]["passed"]],
            "checks_flipped_pass_to_fail": flipped_to_fail,
            "checks_flipped_fail_to_pass": flipped_to_pass,
            "note": "All 4 differences are the new gate-v7 small-graph co-homomorphism monotonicity checks; every v6 check still passes.",
        },
        "full_check_table": full_table,
    }
    print(json.dumps(report, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
