#!/usr/bin/env python3
"""Read-only probe comparing checks/verify_rational_farkas.py PSD logic.

This script NEVER writes to checks/.  It imports the shared verifier by path
and compares its exact PSD decision against the independent exact congruence /
principal-minor implementation in rational_farkas_proto.py on:
  * three minimal regression matrices for the v1.0.0 in-place Schur bug, and
  * an exhaustive family of 3x3 symmetric integer matrices over {0,1,2}.

Run:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error probe_shared_verifier.py
"""

from __future__ import annotations

from fractions import Fraction
import importlib.util
import itertools
import json
import os
import random
import sys


def load_module(name: str, path: str):
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"cannot load module from {path}")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def main() -> int:
    here = os.path.dirname(os.path.abspath(__file__))
    sys.path.insert(0, here)
    import rational_farkas_proto as proto

    default_checks = os.path.normpath(
        os.path.join(here, "..", "..", "..", "..", "..", "checks",
                     "verify_rational_farkas.py")
    )
    checks_path = sys.argv[1] if len(sys.argv) > 1 else default_checks
    vrf = load_module("shared_verify_rational_farkas", checks_path)

    def shared_psd(A):
        matrix = [[Fraction(x) for x in row] for row in A]
        ok, evidence = vrf.symmetric_psd_evidence(matrix)
        return bool(ok), evidence

    known = {
        "false_positive_indefinite": [[1, 1, 1], [1, 2, 0], [1, 0, 1]],
        "false_negative_psd_a": [[1, 1, 1], [1, 2, 2], [1, 2, 2]],
        "false_negative_psd_b": [[2, 1, 1], [1, 1, 1], [1, 1, 1]],
    }
    report = {
        "shared_verifier_path": checks_path,
        "shared_version": getattr(vrf, "VERSION", "unknown"),
        "known_regressions": {},
        "exhaustive_3x3_values_012": {},
    }
    known_disagreements = 0
    for name, A in known.items():
        truth = proto.psd_decide(A).is_psd
        truth_minors = proto.psd_via_principal_minors(A)
        shared, evidence = shared_psd(A)
        agrees = shared == truth == truth_minors
        if not agrees:
            known_disagreements += 1
        report["known_regressions"][name] = {
            "matrix": A,
            "true_psd_by_congruence": truth,
            "true_psd_by_principal_minors": truth_minors,
            "shared_verifier_psd": shared,
            "agrees": agrees,
            "shared_evidence": evidence,
        }

    pairs = [(i, j) for i in range(3) for j in range(i, 3)]
    total = 0
    mismatches = []
    for tup in itertools.product([0, 1, 2], repeat=len(pairs)):
        A = [[0] * 3 for _ in range(3)]
        for (i, j), v in zip(pairs, tup):
            A[i][j] = v
            A[j][i] = v
        total += 1
        truth = proto.psd_decide(A).is_psd
        shared, evidence = shared_psd(A)
        if shared != truth:
            mismatches.append({
                "matrix": A,
                "true_psd_by_congruence": truth,
                "shared_verifier_psd": shared,
                "shared_evidence": evidence,
            })
    report["exhaustive_3x3_values_012"] = {
        "total_matrices": total,
        "mismatch_count": len(mismatches),
        "first_mismatches": mismatches[:5],
    }

    def exhaustive_family(n, values):
        pairs_n = [(i, j) for i in range(n) for j in range(i, n)]
        total_n = 0
        mismatch_n = []
        for tup in itertools.product(values, repeat=len(pairs_n)):
            A = [[0] * n for _ in range(n)]
            for (i, j), v in zip(pairs_n, tup):
                A[i][j] = v
                A[j][i] = v
            total_n += 1
            truth = proto.psd_decide(A).is_psd
            shared, evidence = shared_psd(A)
            if shared != truth:
                mismatch_n.append({
                    "matrix": A,
                    "true_psd_by_congruence": truth,
                    "true_psd_by_shared": shared,
                    "shared_evidence": evidence,
                })
        return {
            "total_matrices": total_n,
            "mismatch_count": len(mismatch_n),
            "first_mismatches": mismatch_n[:5],
        }

    report["exhaustive_2x2_values_m3_to_3"] = exhaustive_family(2, [-3, -2, -1, 0, 1, 2, 3])
    report["exhaustive_3x3_values_m2_to_2"] = exhaustive_family(3, [-2, -1, 0, 1, 2])

    rng = random.Random(0x5151C0DE)
    rational_total = 0
    rational_mismatches = []
    for n in range(1, 7):
        for trial in range(60):
            A = [[Fraction(0)] * n for _ in range(n)]
            for i in range(n):
                for j in range(i, n):
                    num = rng.randint(-5, 5)
                    den = rng.randint(1, 7)
                    v = Fraction(num, den)
                    A[i][j] = v
                    A[j][i] = v
            rational_total += 1
            truth = proto.psd_decide(A).is_psd
            shared, evidence = shared_psd(A)
            if shared != truth:
                rational_mismatches.append({
                    "matrix": [[str(x) for x in row] for row in A],
                    "true_psd_by_congruence": truth,
                    "true_psd_by_shared": shared,
                    "shared_evidence": evidence,
                })
    report["random_rational_symmetric_n1_to_6"] = {
        "total_matrices": rational_total,
        "mismatch_count": len(rational_mismatches),
        "first_mismatches": rational_mismatches[:5],
    }

    # Random PSD matrices with zero directions (zero pivots) + valid L diag(D) L^T
    # factor checks in the shared verifier's exact factor format.
    psd_total = 0
    psd_failures = []
    factor_failures = []
    for n in range(1, 7):
        for trial in range(25):
            L = [[Fraction(0)] * n for _ in range(n)]
            for i in range(n):
                L[i][i] = Fraction(1)
                for j in range(i):
                    L[i][j] = Fraction(rng.randint(-2, 2), rng.randint(1, 3))
            D = [Fraction(rng.choice([0, 0, 1, 2, 3]), rng.choice([1, 1, 1, 2, 3]))
                 for _ in range(n)]
            # A = L diag(D) L^T
            A = [[Fraction(0)] * n for _ in range(n)]
            for a in range(n):
                for b in range(a, n):
                    s = Fraction(0)
                    for k in range(n):
                        s += L[a][k] * D[k] * L[b][k]
                    A[a][b] = s
                    A[b][a] = s
            psd_total += 1
            res = proto.psd_decide(A)
            shared, evidence = shared_psd(A)
            if not (res.is_psd and shared):
                psd_failures.append({
                    "case": [n, trial],
                    "true_psd": res.is_psd,
                    "shared": shared,
                    "shared_evidence": evidence,
                })
            if len(evidence.get("zero_pivots", [])) != res.zero:
                psd_failures.append({
                    "case": [n, trial],
                    "reason": "zero_pivots count mismatch",
                    "expected_zero": res.zero,
                    "shared_evidence": evidence,
                })
            ok_factor, detail = vrf.check_psd_factor(
                A, {"L": [[str(x) for x in row] for row in L],
                    "D": [str(x) for x in D]}, "probe"
            )
            if not ok_factor:
                factor_failures.append({"case": [n, trial], "detail": detail})
    report["random_psd_zero_pivot_and_factor_checks"] = {
        "total_matrices": psd_total,
        "psd_or_zero_pivot_failures": len(psd_failures),
        "first_failures": psd_failures[:5],
        "factor_check_failures": len(factor_failures),
        "first_factor_failures": factor_failures[:5],
    }

    report["known_regression_disagreement_count"] = known_disagreements
    print(json.dumps(report, sort_keys=True, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
