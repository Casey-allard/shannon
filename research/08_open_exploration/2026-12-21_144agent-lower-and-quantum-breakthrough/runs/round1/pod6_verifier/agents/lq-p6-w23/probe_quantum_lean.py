#!/usr/bin/env python3
"""Run the adversarial NPA/POVM/Lean manifests against the shared verifier."""
from __future__ import annotations

import hashlib
import json
import os
import re
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
CAMPAIGN = HERE.parents[4]
VERIFIER = Path(os.environ.get("LQ_VERIFIER_PATH", str(CAMPAIGN / "checks" / "verify_lower_and_quantum.py")))
PY = "/opt/homebrew/opt/python@3.15/bin/python3"
ENV = dict(os.environ, CUDA_VISIBLE_DEVICES="", PYTHONDONTWRITEBYTECODE="1")
TRACEBACK_RE = re.compile(r"Traceback \(most recent call last\)")


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def run(cmd, timeout=120):
    t0 = time.monotonic()
    try:
        cp = subprocess.run(cmd, cwd=str(HERE), env=ENV, capture_output=True, text=True,
                            errors="replace", timeout=timeout)
        return {"returncode": cp.returncode, "stdout": cp.stdout, "stderr": cp.stderr,
                "timeout": False, "elapsed_s": round(time.monotonic() - t0, 3)}
    except subprocess.TimeoutExpired as e:
        out = e.stdout if isinstance(e.stdout, str) else (e.stdout or b"").decode("utf-8", "replace")
        err = e.stderr if isinstance(e.stderr, str) else (e.stderr or b"").decode("utf-8", "replace")
        return {"returncode": None, "stdout": out, "stderr": err, "timeout": True,
                "elapsed_s": round(time.monotonic() - t0, 3)}


def classify(res):
    if res["timeout"]:
        return "timeout", None
    report = None
    text = (res["stdout"] or "").strip()
    if text:
        try:
            report = json.loads(text)
        except Exception:
            report = None
    if report is not None and isinstance(report, dict) and "results" in report:
        oks = [bool(r.get("ok")) for r in report["results"]]
        all_ok = bool(report.get("ok")) and all(oks)
        if res["returncode"] == 0 and all_ok:
            return "accept", report
        if TRACEBACK_RE.search(res["stderr"] or ""):
            return "crash_traceback", report
        return "reject", report
    if res["returncode"] == 0:
        return "accept_nonjson", report
    if TRACEBACK_RE.search(res["stderr"] or ""):
        return "crash_traceback", report
    return "reject", report


def norm(res):
    def n(s):
        s = s.replace(str(HERE), "<AGENT>").replace(str(CAMPAIGN), "<CAMP>")
        return s
    return res["returncode"], res["timeout"], n(res["stdout"]), n(res["stderr"])


def main():
    qm = json.loads((HERE / "qmanifest.json").read_text())
    cases = qm["cases"]
    vsha = sha(VERIFIER)
    checks_before = sha(CAMPAIGN / "checks" / "verify_lower_and_quantum.py")
    out = {"verifier_sha256": vsha, "cases": [], "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S%z")}
    for c in cases:
        path = c["file"]
        r1 = run([PY, "-B", "-W", "error", str(VERIFIER), "--manifest", path])
        r2 = run([PY, "-B", "-W", "error", str(VERIFIER), "--manifest", path])
        verdict, report = classify(r1)
        accepted = None
        if report is not None and report.get("results"):
            accepted = bool(report["results"][0].get("accepted"))
        flags = []
        exp_ok = c["expected_ok"]
        if verdict == "timeout":
            flags.append("TIMEOUT")
        elif verdict == "crash_traceback":
            flags.append("CRASH_ON_INPUT")
        elif exp_ok and verdict not in ("accept", "accept_nonjson"):
            flags.append("FALSE_REJECT")
        elif (not exp_ok) and verdict in ("accept", "accept_nonjson"):
            flags.append("FALSE_ACCEPT")
        if exp_ok and c["expected_accepted"] is not None and accepted is not None and accepted != c["expected_accepted"]:
            flags.append("ACCEPTED_BIT_MISMATCH")
        if norm(r1) != norm(r2):
            flags.append("NONDETERMINISTIC")
        entry = {
            "name": c["name"], "category": c["category"], "file": path,
            "expected_ok": exp_ok, "expected_accepted": c["expected_accepted"],
            "verdict": verdict, "ok_bit": (None if not report or not report.get("results")
                                           else bool(report["results"][0].get("ok"))),
            "accepted_bit": accepted, "returncode": r1["returncode"], "timeout": r1["timeout"],
            "elapsed_s": r1["elapsed_s"], "flags": flags, "why": c["why"],
            "stdout_tail": r1["stdout"][-800:], "stderr_tail": r1["stderr"][-1200:],
            "failed_checks": (None if not report or not report.get("results")
                              else [ck["name"] for ck in report["results"][0].get("checks", []) if not ck.get("ok")]),
        }
        out["cases"].append(entry)
    out["verifier_sha256_unchanged"] = sha(VERIFIER) == vsha
    checks_after = sha(CAMPAIGN / "checks" / "verify_lower_and_quantum.py")
    out["checks_sha_unchanged"] = checks_before == checks_after
    (HERE / "qprobe_results.json").write_text(json.dumps(out, indent=1) + "\n", encoding="utf-8")

    flagged = [c for c in out["cases"] if c["flags"]]
    lines = ["# Adversarial quantum/Lean probe report — lq-p6-w23", "",
             f"- verifier sha256: `{vsha}`",
             f"- cases: {len(out['cases'])}; flagged: {len(flagged)}", "",
             "## Flagged", ""]
    for c in flagged:
        lines.append(f"### {c['name']} — {', '.join(c['flags'])}")
        lines.append(f"- category: {c['category']}; file: `{c['file']}`")
        lines.append(f"- expected ok={c['expected_ok']} accepted={c['expected_accepted']}; "
                     f"got verdict={c['verdict']} ok={c['ok_bit']} accepted={c['accepted_bit']} rc={c['returncode']}")
        lines.append(f"- why: {c['why']}")
        if c["failed_checks"]:
            lines.append(f"- failed checks: {c['failed_checks']}")
        if c["stderr_tail"].strip():
            lines.append("- stderr tail: `" + c["stderr_tail"].strip().replace("`", "'")[-700:] + "`")
        lines.append("")
    lines.append("## Full matrix")
    lines.append("")
    lines.append("| case | category | expected | verdict | ok | accepted | rc | flags |")
    lines.append("|---|---|---|---|---|---|---:|---|")
    for c in out["cases"]:
        lines.append(f"| {c['name']} | {c['category']} | {'ok' if c['expected_ok'] else 'reject'} | "
                     f"{c['verdict']} | {c['ok_bit']} | {c['accepted_bit']} | {c['returncode']} | {','.join(c['flags'])} |")
    (HERE / "qprobe_summary.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(json.dumps({"verifier_sha256": vsha, "total": len(out["cases"]), "flagged": [
        (c["name"], c["flags"]) for c in flagged]}, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
