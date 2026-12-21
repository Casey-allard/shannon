#!/usr/bin/env python3
"""audit_support.py -- Round-2 Pod-3 audit-support inventory.

Lightweight, exact-arithmetic-free inventory (does not accept witnesses by
itself; acceptance lives in ROUND2_verification_ledger.json produced by
round2_ledger.py).  For every round-2 agent dir qd-p3-w01..w22 + qd-pod3:
  * file count, presence of submission.json / README.md
  * submission status and claimed best values (recursively scanned for numeric
    M / claimed_M fields)
  * any files under paths containing INVALID / rejected / retract / quarantine
  * witness files (kind discrete_z7) and how they map to the verification
    ledger (valid / invalid / pinned status)
  * flags claimed M > 134753 or M >= 135093 in submissions/README text
Also embeds the coset-claim verification verdict.
"""
from __future__ import annotations

import json
import re
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
MY = HERE.parent
R2_AGENTS = MY.parent
CR = MY.parents[4]
ROUND1_BEST_D10 = 134753
TARGET = 135093
BAD_KEYWORDS = ("INVALID", "invalid", "rejected", "REJECTED", "retract", "RETRACT",
                "quarantine", "QUARANTINE")


def walk_numeric(obj, path=""):
    """Yield (path, key, value) for numeric M-like fields."""
    out = []
    if isinstance(obj, dict):
        for k, v in obj.items():
            if k in ("M", "claimed_M", "M_claimed", "best_M", "size") and isinstance(v, int) and not isinstance(v, bool):
                out.append((path + "/" + k, k, v))
            out.extend(walk_numeric(v, path + "/" + str(k)))
    elif isinstance(obj, list):
        for i, v in enumerate(obj[:200]):
            out.extend(walk_numeric(v, path + f"[{i}]"))
    return out


def main():
    ledger_path = MY / "ROUND2_verification_ledger.json"
    ledger = json.loads(ledger_path.read_text()) if ledger_path.exists() else {}
    uniq = ledger.get("unique_point_sets", {})
    report = {"generated_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
              "scope": "round2 pod3 agents qd-p3-w01..w22 + qd-pod3 (w23 own dir excluded)",
              "ledger_present": ledger_path.exists(),
              "agents": {}, "flags": {}}
    missing_sub, missing_readme = [], []
    claimed_big = []
    invalid_paths = []
    witness_files = []
    targets = sorted(R2_AGENTS.glob("qd-p3-w*")) + sorted(R2_AGENTS.glob("qd-pod3"))
    for ag in targets:
        if ag.name == "qd-p3-w23":
            continue
        info = {"n_files": 0, "has_submission": (ag / "submission.json").exists(),
                "has_readme": (ag / "README.md").exists(),
                "n_witness_json_files": 0, "invalid_or_retracted_paths": []}
        if not info["has_submission"]:
            missing_sub.append(ag.name)
        if not info["has_readme"]:
            missing_readme.append(ag.name)
        if info["has_submission"]:
            try:
                sub = json.loads((ag / "submission.json").read_text())
                info["submission_status"] = sub.get("status")
                info["submission_best_keys"] = list(sub.get("best", {}).keys()) if isinstance(sub.get("best"), dict) else None
                nums = [(p, v) for p, k, v in walk_numeric(sub) if v >= ROUND1_BEST_D10]
                info["submission_M_values_ge_134753"] = [{"path": p, "value": v} for p, v in nums]
                for p, v in nums:
                    if v > ROUND1_BEST_D10:
                        claimed_big.append({"agent": ag.name, "where": "submission.json" + p, "value": v})
            except Exception as exc:  # noqa: BLE001
                info["submission_parse_error"] = str(exc)
        for p in sorted(ag.rglob("*")):
            if p.is_file():
                info["n_files"] += 1
                rel = str(p.relative_to(ag))
                if any(kw in rel for kw in BAD_KEYWORDS):
                    info["invalid_or_retracted_paths"].append(rel)
                    invalid_paths.append({"agent": ag.name, "path": rel})
                if p.suffix.lower() == ".json":
                    try:
                        o = json.loads(p.read_text())
                    except Exception:
                        continue
                    if isinstance(o, dict) and o.get("kind") == "discrete_z7":
                        info["n_witness_json_files"] += 1
                        pts = o.get("points", [])
                        if isinstance(pts, list) and len(pts) > ROUND1_BEST_D10:
                            witness_files.append({"agent": ag.name, "path": rel, "d": o.get("d"),
                                                   "M": len(pts), "exceeds_134753": True})
        report["agents"][ag.name] = info
    # README text claims > 134753
    readme_claims = []
    for ag in targets:
        if ag.name == "qd-p3-w23":
            continue
        rd = ag / "README.md"
        if rd.exists():
            try:
                txt = rd.read_text(errors="ignore")
            except Exception:
                continue
            for m in re.finditer(r"(?:M\s*=\s*|M=)(\d{5,7})", txt):
                v = int(m.group(1))
                if v > ROUND1_BEST_D10:
                    readme_claims.append({"agent": ag.name, "value": v})
    report["flags"] = {
        "agents_missing_submission": missing_sub,
        "agents_missing_readme": missing_readme,
        "invalid_or_retracted_paths": invalid_paths,
        "claimed_M_gt_134753_in_submissions": claimed_big,
        "M_gt_134753_mentions_in_READMEs": readme_claims,
        "witness_files_exceeding_134753": witness_files,
        "ledger_scan": ledger.get("scan"),
        "ledger_candidates_exceeding_134753": ledger.get("candidates_exceeding_134753", []),
        "ledger_baseline_beating": ledger.get("n_baseline_beating"),
        "ledger_invalid_or_retracted": ledger.get("invalid_or_retracted", []),
        "ledger_best_valid_by_d_round2": {k: {"M": v["M"], "pinned": v["pinned_status"]}
                                           for k, v in ledger.get("best_valid_by_d_round2_candidates", {}).items()},
    }
    # embedded coset-claim summary
    cs = MY / "outputs" / "coset_claim_summary.json"
    if cs.exists():
        report["coset_claim_verification"] = json.loads(cs.read_text())
    out = MY / "ROUND2_audit_support.json"
    out.write_text(json.dumps(report, indent=1))
    print(f"audit support written: {out}")
    print("agents:", len(report["agents"]), "missing_sub:", missing_sub, "missing_readme:", missing_readme)
    print("invalid paths:", len(invalid_paths), "claimed M>134753 in submissions:", claimed_big)
    print("witness files >134753:", witness_files)
    return 0


if __name__ == "__main__":
    sys.exit(main())
