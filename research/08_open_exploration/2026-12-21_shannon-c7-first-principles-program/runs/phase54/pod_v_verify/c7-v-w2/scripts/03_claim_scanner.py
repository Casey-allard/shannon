#!/usr/bin/env python3
"""Triage scanner for Pod S files: extracts claim-like lines and flags possible
finite-level-as-Theta overclaims. Human adjudication still required.

Usage: python3 -B 03_claim_scanner.py <pod_s_dir> <out.json>
"""
from __future__ import annotations

import hashlib
import json
import os
import re
import sys

TEXT_EXT = {".md", ".txt", ".json", ".py", ".tex", ".csv", ".out", ".log", ".lean"}

THETA = 3.3176672073940954
THETA_SUB = r"(?:θ|Theta|vartheta|vartheta\(|Θ|\\vartheta|\\Theta|\\theta)"
CLAIM_PAT = re.compile(
    r"(Theta|Θ|θ|vartheta|capacity|upper bound|bound|Theorem|theorem|Claim|claim|"
    r"PROVED|Proved|proved|REFUTED|refuted|CONDITIONAL|conditional|VERDICT|verdict|"
    r"VAL|valid|strict|gap|inequality|ineq|≤|<=|<)", re.I)

# numeric < theta patterns: 3.0-3.31...
NUM_BELOW = re.compile(r"\b(3\.[01]\d*|3\.2\d*|3\.30\d*|3\.31\d*)\b")

# phrases that make a sub-theta number NOT a Theta claim (conditional / negation / finite)
QUALIFIERS = re.compile(
    r"\b(if|would|conditional|assuming|assume|conjecture|iff|implies|implies that|"
    r"would give|would prove|would imply|candidate|proposed|to be proved|goal|target|"
    r"not a|not the|no |false|refut|fail|finite|level|n=|d=|at level|only|unless|"
    r"expect|hope|strategy|plan|route|missing|open|unknown|need|needs|requires|"
    r"test|calibrat|reference|known|corridor|lower|record|vs|versus|compare|"
    r"alpha|α|α\(|alpha_w|Λ|lambda|λ|chi|χ|H_f|Haemers|theta_w|θ_w|ϑ_w)\b", re.I)

THETA_CLAIM_PAT = re.compile(
    r"(Theta|Θ|θ)\s*\(\s*C\s*_?\s*7\s*\)\s*(?:≤|<=|<|≤_?)?\s*([0-9]+\.[0-9]+|[0-9]+/[0-9]+)", re.I)
CAP_CLAIM_PAT = re.compile(
    r"(capacity|Shannon capacity)[^.\n]{0,40}(≤|<=|<|at most|below)\s*([0-9]+\.[0-9]+)", re.I)


def main():
    pod = sys.argv[1]
    outpath = sys.argv[2] if len(sys.argv) > 2 else "/dev/stdout"
    report = {"pod_dir": pod, "scanned_at_files": [], "flag_theorem_lines": [],
              "theta_claim_matches": [], "suspicious": []}
    if not os.path.isdir(pod):
        report["note"] = "pod dir does not exist"
        json.dump(report, open(outpath, "w"), indent=2)
        return
    for dirpath, _dirs, files in os.walk(pod):
        for fn in sorted(files):
            p = os.path.join(dirpath, fn)
            ext = os.path.splitext(fn)[1].lower()
            if ext not in TEXT_EXT:
                continue
            try:
                raw = open(p, "rb").read()
                text = raw.decode("utf-8", "replace")
            except Exception as e:  # noqa: BLE001
                continue
            rel = os.path.relpath(p, pod)
            report["scanned_at_files"].append({
                "path": rel, "size": len(raw),
                "sha256": hashlib.sha256(raw).hexdigest()[:16],
                "mtime": os.path.getmtime(p)})
            for i, line in enumerate(text.splitlines(), 1):
                s = line.strip()
                if not s:
                    continue
                # strong patterns: a theta claim with explicit numeric
                for m in THETA_CLAIM_PAT.finditer(s):
                    report["theta_claim_matches"].append(
                        {"file": rel, "line": i, "text": s[:300], "match": m.group(0)})
                for m in CAP_CLAIM_PAT.finditer(s):
                    report["theta_claim_matches"].append(
                        {"file": rel, "line": i, "text": s[:300], "match": m.group(0)})
                # suspicious: sub-theta number on a claim-like line without qualifier
                if CLAIM_PAT.search(s) and NUM_BELOW.search(s) and not QUALIFIERS.search(s):
                    report["suspicious"].append({"file": rel, "line": i, "text": s[:300]})
                # headline theorem/verdict lines for manual reading
                if re.search(r"(Theorem|THEOREM|Claim|CLAIM|Verdict|VERDICT|"
                             r"REFUTED|CONDITIONAL|PROVED FRAGMENT|OVERCLAIM)", s):
                    report["flag_theorem_lines"].append(
                        {"file": rel, "line": i, "text": s[:300]})
    with open(outpath, "w") as fh:
        json.dump(report, fh, indent=2)
    print(f"scanned {len(report['scanned_at_files'])} files in {pod}")
    print(f"theta-claim matches: {len(report['theta_claim_matches'])}; "
          f"suspicious: {len(report['suspicious'])}; theorem lines: {len(report['flag_theorem_lines'])}")
    for x in report["theta_claim_matches"][:40]:
        print(f"  [THETA?] {x['file']}:{x['line']}: {x['text']}")
    for x in report["suspicious"][:40]:
        print(f"  [SUSP?] {x['file']}:{x['line']}: {x['text']}")


if __name__ == "__main__":
    main()
