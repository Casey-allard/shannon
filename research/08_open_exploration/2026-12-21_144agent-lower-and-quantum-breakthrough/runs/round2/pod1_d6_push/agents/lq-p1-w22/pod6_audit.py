#!/usr/bin/env python3
"""Invoke the shared Pod-6 verifier on START + every Round-2 Pod-1 witness.

Runs, for each file:
  checks/verify_lower_and_quantum.py --witness PATH --json-out <this dir>/pod6_verifier/<slug>.json
captures stdout in pod6_stdout/<slug>.txt, and writes pod6_verifier_results.json
which audit_round2.py embeds into verified_report_round2.json.

Audit only. Writes only inside this directory. Reads witness files read-only.
"""

from __future__ import annotations

import hashlib
import json
import os
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

sys.dont_write_bytecode = True

HERE = Path(__file__).resolve().parent
CAMP = HERE.parents[4]
POD_ROOT = CAMP / "runs" / "round2" / "pod1_d6_push"
AGENTS_ROOT = POD_ROOT / "agents"
START_PATH = POD_ROOT / "START_d6_M1120.json"
VERIFIER = CAMP / "checks" / "verify_lower_and_quantum.py"
PY = Path(sys.executable)
PREFIX = "runs/round2/pod1_d6_push/"


def utc_now():
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def sha256_file(p: Path):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def slug_for(rel_to_camp: str):
    s = rel_to_camp
    if s.startswith(PREFIX):
        s = s[len(PREFIX):]
    return s.replace("/", "__")


def main():
    t0 = time.perf_counter()
    pod6_dir = HERE / "pod6_verifier"
    out_dir = HERE / "pod6_stdout"
    pod6_dir.mkdir(exist_ok=True)
    out_dir.mkdir(exist_ok=True)

    files = []
    if START_PATH.exists():
        files.append(START_PATH)
    if AGENTS_ROOT.exists():
        files.extend(
            sorted(
                (p for p in AGENTS_ROOT.rglob("witness_*.json") if p.is_file()),
                key=lambda p: p.as_posix(),
            )
        )

    verifier_sha = sha256_file(VERIFIER) if VERIFIER.exists() else None
    env = os.environ.copy()
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["OMP_NUM_THREADS"] = "1"
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["MKL_NUM_THREADS"] = "1"
    env["PYTHONDONTWRITEBYTECODE"] = "1"

    results = []
    seen_slugs = set()
    for f in files:
        rel = f.relative_to(CAMP).as_posix()
        sha = sha256_file(f)
        slug = slug_for(rel)
        if slug in seen_slugs:
            slug = slug + "__" + sha[:8]
        seen_slugs.add(slug)
        out_json = pod6_dir / (slug + ".json")
        out_txt = out_dir / (slug + ".txt")
        rec = {
            "relative_path": rel,
            "path": str(f),
            "sha256": sha,
            "json_report_path": str(out_json.relative_to(HERE)),
            "stdout_path": str(out_txt.relative_to(HERE)),
            "timestamp_utc": utc_now(),
        }
        if not VERIFIER.exists():
            rec.update({"exit_code": None, "pod6_ok": False, "accepted": False, "status": "verifier_missing", "error": "shared verifier not found"})
            results.append(rec)
            print("pod6 %s | VERIFIER MISSING" % rel)
            continue
        cmd = [
            str(PY),
            "-B",
            "-W",
            "error",
            str(VERIFIER),
            "--witness",
            str(f),
            "--json-out",
            str(out_json),
        ]
        try:
            proc = subprocess.run(
                cmd,
                cwd=str(CAMP),
                env=env,
                capture_output=True,
                text=True,
                timeout=900,
            )
            out_txt.write_text(
                "CMD: " + " ".join(cmd) + "\nEXIT_CODE: " + str(proc.returncode) + "\n===== STDOUT =====\n" + proc.stdout + "\n===== STDERR =====\n" + proc.stderr,
                encoding="utf-8",
            )
            rec["exit_code"] = int(proc.returncode)
            rec["stderr_tail"] = proc.stderr[-500:] if proc.stderr else ""
        except Exception as exc:
            rec.update({"exit_code": None, "pod6_ok": False, "accepted": False, "status": "invocation_error", "error": "%s: %s" % (type(exc).__name__, exc)})
            results.append(rec)
            print("pod6 %s | INVOCATION ERROR %s" % (rel, exc))
            continue

        if not out_json.exists():
            rec.update({"pod6_ok": False, "accepted": False, "status": "no_json_report", "error": "verifier produced no --json-out file"})
            results.append(rec)
            print("pod6 %s | NO JSON REPORT exit=%s" % (rel, rec["exit_code"]))
            continue
        try:
            data = json.loads(out_json.read_text(encoding="utf-8"))
        except Exception as exc:
            rec.update({"pod6_ok": False, "accepted": False, "status": "bad_json_report", "error": "%s: %s" % (type(exc).__name__, exc)})
            results.append(rec)
            print("pod6 %s | BAD JSON REPORT %s" % (rel, exc))
            continue

        res0 = (data.get("results") or [{}])[0] if isinstance(data.get("results"), list) else {}
        det = res0.get("details", {}) if isinstance(res0, dict) else {}
        reported_sha = det.get("sha256")
        failed_checks = []
        for c in res0.get("checks", []) if isinstance(res0, dict) else []:
            if isinstance(c, dict) and c.get("ok") is not True:
                failed_checks.append(c.get("name"))
        accepted = bool(res0.get("accepted") is True and data.get("ok") is True and rec["exit_code"] == 0)
        rec.update(
            {
                "pod6_ok": accepted,
                "accepted": res0.get("accepted"),
                "status": res0.get("status"),
                "pod6_reported_sha256": reported_sha,
                "sha256_matches_audit": bool(reported_sha == sha),
                "beats_certified_baseline": det.get("beats_certified_baseline"),
                "witness_id_from_pod6": res0.get("id"),
                "kind": res0.get("kind"),
                "methods": det.get("methods"),
                "bound_certificate": det.get("bound_certificate"),
                "summary": data.get("summary"),
                "tool": data.get("tool"),
                "version": data.get("version"),
                "failed_checks": failed_checks,
            }
        )
        results.append(rec)
        print(
            "pod6 %s | exit=%s ok=%s accepted=%s status=%s sha_match=%s beats_baseline=%s failed_checks=%s"
            % (
                rel,
                rec["exit_code"],
                accepted,
                rec.get("accepted"),
                rec.get("status"),
                rec.get("sha256_matches_audit"),
                rec.get("beats_certified_baseline"),
                failed_checks,
            )
        )

    out = {
        "agent": "lq-p1-w22",
        "pod": "pod1_d6_push",
        "role": "shared Pod-6 verifier invocation record (audit only)",
        "generated_utc": utc_now(),
        "verifier_path": str(VERIFIER),
        "verifier_sha256": verifier_sha,
        "verifier_version": results[0].get("version") if results else None,
        "python": str(PY),
        "n_files": len(files),
        "n_ok": sum(1 for r in results if r.get("pod6_ok") is True),
        "n_failed": sum(1 for r in results if r.get("pod6_ok") is not True),
        "results": results,
        "elapsed_s": round(time.perf_counter() - t0, 3),
    }
    (HERE / "pod6_verifier_results.json").write_text(
        json.dumps(out, indent=2) + "\n", encoding="utf-8"
    )
    print(
        "POD6 AUDIT: n_files=%d n_ok=%d n_failed=%d elapsed=%.3fs"
        % (out["n_files"], out["n_ok"], out["n_failed"], out["elapsed_s"])
    )


if __name__ == "__main__":
    main()
