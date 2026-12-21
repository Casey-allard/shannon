#!/usr/bin/env python3
"""Reproduce the v1.0.0 PSD-oracle soundness bug without the old file.

The v1.0.0 body of ``symmetric_psd_evidence`` is reproduced verbatim from the
audit observation (it set ``row_i[r] = 0`` inside the trailing-row loop).  We
then monkeypatch the *current* verifier module (v1.0.1) with that function and
run the bogus manifest
``reference/adversarial/psd_oracle_bug_bogus_exclusion.json`` end-to-end, next
to the unpatched v1.0.1 run.  This demonstrates that the only defect needed to
turn the rejected manifest into an accepted one was the PSD oracle bug.

Run: CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
       /opt/homebrew/opt/python@3.15/bin/python3 -B -W error prototype/psd_oracle_v1_0_0_repro.py
"""
from __future__ import annotations

import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[5]
sys.path.insert(0, str(ROOT / "checks"))
import verify_rational_farkas as ver  # noqa: E402


def symmetric_psd_evidence_v1_0_0(matrix):
    """Verbatim v1.0.0 analytic PSD routine (bug: row_i[r] zeroed in loop)."""
    n = len(matrix)
    A = [row[:] for row in matrix]
    pivots = []
    zero_pivots = []
    for i in range(n):
        diag = A[i][i]
        if diag < 0:
            return False, {"failure": "negative_diagonal", "index": i,
                           "value": str(diag), "pivots": pivots}
        if diag == 0:
            for j in range(i + 1, n):
                if A[i][j] != 0:
                    return False, {"failure": "zero_diagonal_nonzero_offdiag",
                                   "index": i, "other_index": j,
                                   "value": str(A[i][j]), "pivots": pivots}
            zero_pivots.append(i)
            continue
        pivots.append({"index": i, "pivot": str(diag)})
        inv = Fraction(1, 1) / diag
        row_i = A[i]
        for r in range(i + 1, n):
            a = A[r][i]
            if a == 0:
                continue
            factor = a * inv
            row_r = A[r]
            for c in range(i + 1, n):
                v = row_i[c]
                if v != 0:
                    row_r[c] -= factor * v
            row_r[i] = Fraction(0)
            row_i[r] = Fraction(0)          # <-- v1.0.0 bug
    return True, {"failure": None, "pivots": pivots,
                  "zero_pivots": zero_pivots, "size": n}


def main():
    A = [[Fraction(2), Fraction(1), Fraction(2)],
         [Fraction(1), Fraction(2), Fraction(0)],
         [Fraction(2), Fraction(0), Fraction(2)]]
    old_ok, old_ev = symmetric_psd_evidence_v1_0_0(A)
    cur_ok, cur_ev = ver.symmetric_psd_evidence(A)
    manifest_path = (HERE.parent / "reference" / "adversarial" /
                     "psd_oracle_bug_bogus_exclusion.json")
    obj = ver.loads_strict(manifest_path.read_bytes())
    base = manifest_path.parent

    # current v1.0.1 verdict
    cur_res = ver.verify_manifest_obj(json.loads(json.dumps(obj)), str(manifest_path), base=base)
    # monkeypatched v1.0.0-oracle verdict
    saved = ver.symmetric_psd_evidence
    ver.symmetric_psd_evidence = symmetric_psd_evidence_v1_0_0
    try:
        old_res = ver.verify_manifest_obj(json.loads(json.dumps(obj)), str(manifest_path), base=base)
    finally:
        ver.symmetric_psd_evidence = saved

    out = {
        "verifier_version": ver.VERSION,
        "verifier_sha256": hashlib.sha256((ROOT / "checks" / "verify_rational_farkas.py").read_bytes()).hexdigest(),
        "counterexample_matrix": [[str(x) for x in row] for row in A],
        "v1_0_0_oracle_psd_verdict": old_ok,
        "v1_0_0_oracle_evidence": old_ev,
        "v1_0_1_oracle_psd_verdict": cur_ok,
        "v1_0_1_oracle_evidence": cur_ev,
        "manifest": str(manifest_path.relative_to(HERE.parent)),
        "v1_0_1_verdict": {"ok": cur_res["ok"], "accepted": cur_res["accepted"],
                           "failed_checks": cur_res.get("failed_checks")},
        "v1_0_0_oracle_monkeypatched_verdict": {
            "ok": old_res["ok"], "accepted": old_res["accepted"],
            "failed_checks": old_res.get("failed_checks"),
            "dual_objective": old_res.get("summary", {}).get("dual_objective"),
        },
    }
    print(json.dumps(out, indent=1, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
