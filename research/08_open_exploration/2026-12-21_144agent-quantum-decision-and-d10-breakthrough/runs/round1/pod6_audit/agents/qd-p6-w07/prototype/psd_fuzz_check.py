#!/usr/bin/env python3
"""Deterministic cross-check of the exact PSD oracle used by the rational Farkas
verifier against (a) all-principal-minors ground truth on small matrices and
(b) an independent corrected elimination (`prototype/exact_psd_reference.py`).

Run with the pinned interpreter and -B (no __pycache__):
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error prototype/psd_fuzz_check.py
Outputs one deterministic JSON document on stdout.
"""
from __future__ import annotations

import json
import random
import sys
from fractions import Fraction
from itertools import product
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import exact_psd_reference as ref  # noqa: E402

ROOT = HERE.parents[5]  # .../2026-12-21_144agent-quantum-decision-and-d10-breakthrough
VERIFIER_DIR = ROOT / "checks"
sys.path.insert(0, str(VERIFIER_DIR))
try:
    import verify_rational_farkas as ver  # noqa: E402
except Exception as exc:  # pragma: no cover
    print(json.dumps({"import_error": f"{type(exc).__name__}: {exc}"}))
    raise SystemExit(1)


def to_fraction(M):
    return [[Fraction(x) for x in row] for row in M]


def check_matrix(M):
    F = to_fraction(M)
    truth, _ = ref.psd_by_all_principal_minors(F)
    ref_ok, ref_ev = ref.exact_psd(F)
    ref_ldl_ok, ref_ldl_ev = ref.exact_psd_with_factor(F)
    ver_ok, ver_ev = ver.symmetric_psd_evidence(F)
    return {
        "truth": truth,
        "reference_corrected": ref_ok,
        "reference_ldl": ref_ldl_ok,
        "verifier_v1_0_0": ver_ok,
        "verifier_false_positive": bool(ver_ok and not truth),
        "verifier_false_negative": bool((not ver_ok) and truth),
        "reference_matches_truth": ref_ok == truth,
        "ldl_matches_truth": ref_ldl_ok == truth,
        "verifier_evidence": ver_ev,
        "reference_evidence": ref_ev,
    }


def main():
    out = {"tool": "psd_fuzz_check.py", "verifier_version": ver.VERSION,
           "verifier_sha_source": str(VERIFIER_DIR / "verify_rational_farkas.py")}
    counterexample = [[2, 1, 2], [1, 2, 0], [2, 0, 2]]
    out["counterexample"] = {
        "matrix": counterexample,
        "result": check_matrix(counterexample),
        "determinant": str(ref._det(to_fraction(counterexample))),
    }
    # exhaustive 3x3 symmetric integer matrices with entries in {-1,0,1}
    fp = []
    total = 0
    for vals in product((-1, 0, 1), repeat=6):
        M = [[vals[0], vals[1], vals[2]],
             [vals[1], vals[3], vals[4]],
             [vals[2], vals[4], vals[5]]]
        r = check_matrix(M)
        total += 1
        if r["verifier_false_positive"] or r["verifier_false_negative"]:
            fp.append({"matrix": M, "truth": r["truth"],
                       "verifier_v1_0_0": r["verifier_v1_0_0"],
                       "verifier_evidence": r["verifier_evidence"]})
    out["exhaustive_3x3_entries_-1_0_1"] = {
        "total": total, "verifier_mismatches": len(fp),
        "examples": fp[:5],
    }
    # deterministic random 4x4 symmetric integer matrices in {-2..2}
    rng = random.Random(20261221)
    fp4 = []
    ref_bad = 0
    total4 = 0
    for _ in range(600):
        vals = [rng.randint(-2, 2) for _ in range(10)]
        M = [[vals[0], vals[1], vals[2], vals[3]],
             [vals[1], vals[4], vals[5], vals[6]],
             [vals[2], vals[5], vals[7], vals[8]],
             [vals[3], vals[6], vals[8], vals[9]]]
        r = check_matrix(M)
        total4 += 1
        if not r["reference_matches_truth"] or not r["ldl_matches_truth"]:
            ref_bad += 1
        if r["verifier_false_positive"] or r["verifier_false_negative"]:
            fp4.append({"matrix": M, "truth": r["truth"],
                        "verifier_v1_0_0": r["verifier_v1_0_0"]})
    out["random_4x4_entries_-2_2"] = {
        "total": total4, "verifier_mismatches": len(fp4),
        "reference_mismatches": ref_bad, "examples": fp4[:5],
    }
    out["ok"] = (len(fp) == 0 and len(fp4) == 0 and ref_bad == 0)
    print(json.dumps(out, indent=1, sort_keys=True))
    return 0 if out["ok"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
