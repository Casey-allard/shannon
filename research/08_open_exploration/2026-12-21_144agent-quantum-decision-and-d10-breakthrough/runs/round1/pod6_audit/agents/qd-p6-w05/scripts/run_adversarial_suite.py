#!/usr/bin/env python3
"""Run the pinned verifier on every POVM adversarial fixture and assert outcomes.

Agent: qd-p6-w05 (Pod 6 independent adversarial auditor), campaign 2026-12-21.

Default mode runs the 57 required fixtures AND the 5 contract-gap probes.
Exit code is 0 only when:
  * the pinned verifier sha256 matches the recorded pinned hash;
  * every fixture manifest/array hash matches fixtures/spec.json;
  * every case matches its intended contract expectation.
Because the pinned verifier currently accepts `povm_m11_code` manifests whose
`data` field is absent or not an object, the default full run intentionally
exits 1 and reports those cases under `defects`.  Use --only-required to run
only the 57 contract-conforming fixtures (exit 0).

Writes only under outputs/ (raw verifier stdout/stderr, results JSON, SUMMARY.md).
No timestamps; deterministic JSON (sort_keys=True).
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.metadata
import json
import os
import subprocess
import sys
from collections import OrderedDict
from pathlib import Path

AGENT_DIR = Path(__file__).resolve().parent.parent
CAMPAIGN_ROOT = AGENT_DIR.parents[4]
VERIFIER = CAMPAIGN_ROOT / "checks" / "verify_lower_and_quantum.py"
SPEC_PATH = AGENT_DIR / "fixtures" / "spec.json"


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path) -> str:
    return sha256_bytes(path.read_bytes())


def json_write(path: Path, obj) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(obj, indent=2, sort_keys=True, ensure_ascii=False) + "\n",
                    encoding="utf-8")


def actual_matches(actual, expected) -> bool:
    """Compare verifier outcome with an expected contract entry."""
    if actual["returncode"] != expected["returncode"]:
        return False
    if actual["ok"] != expected["ok"]:
        return False
    if actual["accepted"] != expected["accepted"]:
        return False
    if actual["status"] != expected["status"]:
        return False
    if expected["failed_checks"] is None:
        # Contract gap probe: only require that some check failed.
        return len(actual["failed_checks"]) > 0
    return actual["failed_checks"] == expected["failed_checks"]


def matches_prediction(actual, predicted) -> bool:
    if predicted is None:
        return None
    for key in ("returncode", "ok", "accepted", "status", "failed_checks"):
        if actual[key] != predicted[key]:
            return False
    return True


def run_one(entry, raw_dir: Path):
    case_id = entry["case_id"]
    manifest_rel = entry["manifest"]
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    cmd = [sys.executable, "-B", "-W", "error", str(VERIFIER), "--manifest", manifest_rel]
    proc = subprocess.run(cmd, cwd=str(AGENT_DIR), env=env, capture_output=True, text=True)

    raw_dir.mkdir(parents=True, exist_ok=True)
    out_path = raw_dir / f"{case_id}.json"
    err_path = raw_dir / f"{case_id}.stderr.txt"
    out_path.write_text(proc.stdout, encoding="utf-8")
    err_path.write_text(proc.stderr, encoding="utf-8")

    report = None
    parse_error = None
    try:
        report = json.loads(proc.stdout)
    except Exception as exc:  # pragma: no cover - verifier output is expected valid JSON
        parse_error = f"{type(exc).__name__}: {exc}"

    res = None
    if isinstance(report, dict) and isinstance(report.get("results"), list) and len(report["results"]) == 1:
        res = report["results"][0]
    checks = res.get("checks", []) if isinstance(res, dict) else []
    failed = [c["name"] for c in checks if not c.get("ok")]
    passed = sum(1 for c in checks if c.get("ok"))
    actual = {
        "returncode": proc.returncode,
        "ok": res.get("ok") if isinstance(res, dict) else None,
        "accepted": res.get("accepted") if isinstance(res, dict) else None,
        "status": res.get("status") if isinstance(res, dict) else None,
        "kind": res.get("kind") if isinstance(res, dict) else None,
        "id": res.get("id") if isinstance(res, dict) else None,
        "failed_checks": failed,
        "failed_checks_unique": sorted(set(failed)),
        "check_count": len(checks),
        "checks_passed": passed,
        "details": res.get("details", {}) if isinstance(res, dict) else {},
        "stderr_bytes": len(proc.stderr.encode("utf-8")),
        "stderr_sha256": sha256_bytes(proc.stderr.encode("utf-8")),
        "stdout_sha256": sha256_bytes(proc.stdout.encode("utf-8")),
        "raw_stdout": str(out_path.relative_to(AGENT_DIR)),
        "raw_stderr": str(err_path.relative_to(AGENT_DIR)),
    }
    if parse_error is not None:
        actual["driver_parse_error"] = parse_error
    return actual


def build_summary_md(results_doc) -> str:
    lines = []
    lines.append("# POVM `povm_code` adversarial fixture suite - captured results")
    lines.append("")
    lines.append("Agent: `qd-p6-w05` (Pod 6 independent adversarial auditor). "
                 "Generated by `scripts/run_adversarial_suite.py`.")
    lines.append("")
    lines.append(f"- Mode: `{results_doc['mode']}`")
    lines.append(f"- Verifier: `{results_doc['verifier']['path']}`")
    lines.append(f"- Verifier sha256: `{results_doc['verifier']['sha256']}` "
                 f"(pinned match: {results_doc['verifier']['pinned_match']})")
    lines.append(f"- Fixture integrity ok: {results_doc['fixtures_integrity']['ok']} "
                 f"(manifests={results_doc['fixtures_integrity']['checked_manifests']}, "
                 f"arrays={results_doc['fixtures_integrity']['checked_arrays']})")
    lines.append(f"- Interpreter: `{results_doc['environment']['python_executable']}` "
                 f"(Python {results_doc['environment']['python_version']}, numpy {results_doc['environment']['numpy_version']})")
    lines.append("")
    s = results_doc["summary"]
    lines.append("## Summary")
    lines.append("")
    lines.append(f"- total cases: {s['total']}")
    lines.append(f"- conforming to contract expectation: {s['conforming']}")
    lines.append(f"- nonconforming: {s['nonconforming']}")
    lines.append(f"- required fixtures: {s['required_total']} "
                 f"(conforming {s['required_conforming']}, nonconforming {s['required_nonconforming']})")
    lines.append(f"- contract-gap probes: {s['holes_total']} "
                 f"(nonconforming as required contract rejects: {s['holes_nonconforming']})")
    lines.append(f"- overall contract_ok: {results_doc['contract_ok']}")
    lines.append("")
    lines.append("## Cases")
    lines.append("")
    lines.append("| case_id | category | expected | rc | ok | accepted | status | failed_checks | conforms |")
    lines.append("|---|---|---|---|---|---|---|---|---|")
    for c in results_doc["cases"]:
        exp = c["expected"]
        act = c["actual"]
        if exp["failed_checks"] is None:
            exp_s = f"{exp['verdict']} (non-empty failures)"
        else:
            exp_s = f"{exp['verdict']} [{', '.join(exp['failed_checks'])}]"
        fail_s = ", ".join(act["failed_checks"]) if act["failed_checks"] else "-"
        lines.append(f"| `{c['case_id']}` | {c['category']} | {exp_s} | {act['returncode']} | "
                     f"{act['ok']} | {act['accepted']} | {act['status']} | {fail_s} | {c['conforms']} |")
    lines.append("")
    lines.append("## Defects / contract nonconformance")
    lines.append("")
    if not results_doc["defects"]:
        lines.append("None: every selected case matched its contract expectation.")
    else:
        for d in results_doc["defects"]:
            lines.append(f"### `{d['case_id']}` ({d['category']})")
            lines.append("")
            lines.append(d["description"])
            lines.append("")
            lines.append(f"- contract expected: `{json.dumps(d['expected'], sort_keys=True)}`")
            lines.append(f"- pinned verifier actual: `{json.dumps(d['actual'], sort_keys=True)}`")
            if d.get("pinned_verifier_predicted_actual") is not None:
                lines.append(f"- predicted pinned behavior reproduced: {d['defect_reproduced']}")
            lines.append(f"- raw verifier output: `{d['raw_stdout']}`")
            lines.append("")
    lines.append("")
    return "\n".join(lines)


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--spec", default=str(SPEC_PATH))
    parser.add_argument("--only-required", action="store_true",
                        help="skip contract-gap hole probes (category verifier_hole)")
    parser.add_argument("--json-out", default=None)
    parser.add_argument("--summary-md", default=None)
    parser.add_argument("--raw-dir", default=None)
    args = parser.parse_args(argv)

    spec_path = Path(args.spec)
    spec = json.loads(spec_path.read_text(encoding="utf-8"))
    mode = "required_only" if args.only_required else "full"
    json_out = Path(args.json_out) if args.json_out else \
        AGENT_DIR / "outputs" / ("results_required_only.json" if args.only_required else "results.json")
    summary_md = Path(args.summary_md) if args.summary_md else \
        AGENT_DIR / "outputs" / ("SUMMARY_required_only.md" if args.only_required else "SUMMARY.md")
    raw_dir = Path(args.raw_dir) if args.raw_dir else AGENT_DIR / "outputs" / "raw"

    verifier_sha = sha256_file(VERIFIER)
    pinned_sha = spec["verifier"]["pinned_sha256"]
    pinned_match = verifier_sha == pinned_sha

    # ---- fixture integrity ------------------------------------------------
    mismatches = []
    checked_manifests = 0
    checked_arrays = 0
    selected = []
    for entry in spec["cases"]:
        if args.only_required and entry["category"] == "verifier_hole":
            continue
        selected.append(entry)
        mp = AGENT_DIR / entry["manifest"]
        if not mp.is_file():
            mismatches.append({"path": entry["manifest"], "error": "missing manifest"})
        else:
            checked_manifests += 1
            got = sha256_file(mp)
            if got != entry["manifest_sha256"]:
                mismatches.append({"path": entry["manifest"], "expected": entry["manifest_sha256"], "actual": got})
        for ref in entry["arrays"]:
            ap = AGENT_DIR / ref["path"]
            if not ap.is_file():
                mismatches.append({"path": ref["path"], "error": "missing array file"})
            else:
                checked_arrays += 1
                got = sha256_file(ap)
                if got != ref["sha256"]:
                    mismatches.append({"path": ref["path"], "expected": ref["sha256"], "actual": got})
    integrity_ok = not mismatches

    # ---- run cases --------------------------------------------------------
    case_records = []
    for entry in selected:
        actual = run_one(entry, raw_dir)
        exp = entry["expected"]
        conforms = actual_matches(actual, exp)
        rec = OrderedDict()
        rec["case_id"] = entry["case_id"]
        rec["category"] = entry["category"]
        rec["description"] = entry["description"]
        rec["requirement"] = entry.get("requirement", "")
        rec["manifest"] = entry["manifest"]
        rec["manifest_sha256"] = entry["manifest_sha256"]
        rec["expected"] = exp
        rec["actual"] = actual
        rec["conforms"] = bool(conforms)
        if "pinned_verifier_predicted_actual" in entry:
            rec["pinned_verifier_predicted_actual"] = entry["pinned_verifier_predicted_actual"]
            rec["defect_reproduced"] = bool(matches_prediction(actual, entry["pinned_verifier_predicted_actual"]))
        case_records.append(rec)

    # ---- summaries --------------------------------------------------------
    by_category = OrderedDict()
    for rec in case_records:
        cat = rec["category"]
        b = by_category.setdefault(cat, {"total": 0, "conforming": 0, "nonconforming": 0})
        b["total"] += 1
        b["conforming" if rec["conforms"] else "nonconforming"] += 1

    def count_cat(recs, hole_flag):
        chosen = [r for r in recs if (r["category"] == "verifier_hole") == hole_flag]
        conf = sum(1 for r in chosen if r["conforms"])
        return len(chosen), conf, len(chosen) - conf

    required_total, required_conf, required_non = count_cat(case_records, False)
    holes_total, holes_conf, holes_non = count_cat(case_records, True)
    conforming = sum(1 for r in case_records if r["conforms"])
    nonconforming = len(case_records) - conforming
    defects = []
    for rec in case_records:
        if rec["conforms"]:
            continue
        d = OrderedDict()
        d["case_id"] = rec["case_id"]
        d["category"] = rec["category"]
        d["description"] = rec["description"]
        d["expected"] = rec["expected"]
        d["actual"] = {
            "returncode": rec["actual"]["returncode"],
            "ok": rec["actual"]["ok"],
            "accepted": rec["actual"]["accepted"],
            "status": rec["actual"]["status"],
            "failed_checks": rec["actual"]["failed_checks"],
        }
        d["raw_stdout"] = rec["actual"]["raw_stdout"]
        if "pinned_verifier_predicted_actual" in rec:
            d["pinned_verifier_predicted_actual"] = rec["pinned_verifier_predicted_actual"]
            d["defect_reproduced"] = rec["defect_reproduced"]
        d["description"] = rec["description"]
        defects.append(d)

    contract_ok = integrity_ok and pinned_match and (nonconforming == 0)
    results_doc = OrderedDict([
        ("suite", spec["suite"]),
        ("version", spec["version"]),
        ("agent", spec["agent"]),
        ("mode", mode),
        ("verifier", {
            "path": spec["verifier"]["path"],
            "sha256": verifier_sha,
            "pinned_sha256": pinned_sha,
            "pinned_match": pinned_match,
        }),
        ("fixtures_integrity", {
            "ok": integrity_ok,
            "checked_manifests": checked_manifests,
            "checked_arrays": checked_arrays,
            "mismatches": mismatches,
        }),
        ("environment", {
            "python_executable": sys.executable,
            "python_version": ".".join(str(x) for x in sys.version_info[:3]),
            "numpy_version": importlib.metadata.version("numpy"),
            "cuda_visible_devices": "",
            "python_flags": ["-B", "-W", "error"],
            "PYTHONDONTWRITEBYTECODE": "1",
            "cwd": "agent directory (qd-p6-w05); manifest paths are relative to it",
        }),
        ("contract_ok", bool(contract_ok)),
        ("summary", {
            "total": len(case_records),
            "conforming": conforming,
            "nonconforming": nonconforming,
            "required_total": required_total,
            "required_conforming": required_conf,
            "required_nonconforming": required_non,
            "holes_total": holes_total,
            "holes_conforming": holes_conf,
            "holes_nonconforming": holes_non,
            "by_category": by_category,
        }),
        ("defects", defects),
        ("cases", case_records),
    ])
    json_write(json_out, results_doc)
    summary_md.parent.mkdir(parents=True, exist_ok=True)
    summary_md.write_text(build_summary_md(results_doc), encoding="utf-8")

    # ---- console report ---------------------------------------------------
    for rec in case_records:
        a = rec["actual"]
        exp = rec["expected"]
        tag = "PASS" if rec["conforms"] else "FAIL"
        print(f"{tag} {rec['case_id']}: rc={a['returncode']} ok={a['ok']} accepted={a['accepted']} "
              f"status={a['status']} failed={a['failed_checks']} "
              f"expected={exp['verdict']} expected_failed={exp['failed_checks']}")
    print("")
    print(f"verifier_sha256={verifier_sha} pinned_match={pinned_match}")
    print(f"fixtures_integrity_ok={integrity_ok} manifests={checked_manifests} arrays={checked_arrays}")
    print(f"mode={mode} total={len(case_records)} conforming={conforming} nonconforming={nonconforming}")
    print(f"required_total={required_total} required_conforming={required_conf} required_nonconforming={required_non}")
    print(f"holes_total={holes_total} holes_conforming={holes_conf} holes_nonconforming={holes_non}")
    if defects:
        print("DEFECTS (contract nonconformance):")
        for d in defects:
            print(f"  - {d['case_id']} [{d['category']}]: expected {d['expected']['verdict']} "
                  f"got rc={d['actual']['returncode']} ok={d['actual']['ok']} "
                  f"accepted={d['actual']['accepted']} status={d['actual']['status']} "
                  f"failed={d['actual']['failed_checks']}")
    print(f"contract_ok={contract_ok}")
    print(f"results_json={json_out}")
    print(f"summary_md={summary_md}")
    return 0 if contract_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
