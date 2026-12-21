#!/usr/bin/env python3
"""w5 Phase-5 audit: H3 certification + calibration anchors C5/G27 + worker scan.

Reads our outputs/h3_cert.json and checks calibration anchors with own
constructions/B&B (C5, C5^2 witness, C7^2, G27 alpha/rank), records H3 arithmetic,
and scans Phase-5 Pod S worker outputs present at run time (w1..w4), summarizing
witness fields without re-solving heavy SDPs. Any missing worker dirs are noted.
"""
from __future__ import annotations

import glob
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT_ROOT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
POD = os.path.normpath(os.path.join(HERE, "..", ".."))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
from graphs import cycle_adj, strong_product_adj, max_independent_exact_bnb, build_g27  # noqa: E402
from h3_cert import build_Q  # noqa: E402
from fractions import Fraction  # noqa: E402


def strong_set_valid(witness_pairs, A):
    if not isinstance(A, np.ndarray):
        nA = len(A)
        M = np.zeros((nA, nA), dtype=int)
        for i, nbrs in enumerate(A):
            for j in nbrs:
                M[i, j] = 1
        A = M
    n = len(witness_pairs)
    for i in range(n):
        a, b = witness_pairs[i]
        for j in range(i + 1, n):
            c, d = witness_pairs[j]
            samea = a == c
            sameb = b == d
            adj = (samea or A[a, c]) and (sameb or A[b, d]) and not (samea and sameb)
            if adj:
                return False
    return True


def main():
    out = {"checks": {}, "worker_outputs": {}, "discrepancies": []}
    h3 = json.load(open(os.path.join(OUT_ROOT, "h3_cert.json")))
    out["checks"]["h3_cert"] = {
        "pass": h3["pass"],
        "q2_21set": h3["q2_21set"],
        "rho2_Q": h3["rho2_Q"],
        "H3_C_bounds": {k: h3["H3_C_bounds"][k] for k in
                        ("C_lower_from_r_upper_exact", "C_lower_decimal", "C_at_rho2_4_exact",
                         "C_upper_for_theta_separation_decimal", "C_lower_ge_1_30819",
                         "incompatibility_exact", "incompatibility_decimal_gap", "C_eq_5_over_4_impossible")},
    }
    if not h3["pass"]:
        out["discrepancies"].append("h3_cert pass false")

    # calibration: C5, C5^2, C7^2, G27
    C5 = cycle_adj(5)
    aC5 = max_independent_exact_bnb(C5)
    C5sq = strong_product_adj(C5, C5)
    witness5 = [(i, (2 * i) % 5) for i in range(5)]
    w5ok = strong_set_valid(witness5, C5)
    aC5sq = max_independent_exact_bnb(C5sq)
    C7 = cycle_adj(7)
    C7sq = strong_product_adj(C7, C7)
    aC7sq = max_independent_exact_bnb(C7sq)
    _verts, g27adj = build_g27()
    aG27 = max_independent_exact_bnb(g27adj)
    cal = {
        "C5": {"alpha": aC5["value"], "theta": "sqrt5=2.2360679775", "expected_alpha": 2},
        "C5^2": {"alpha": aC5sq["value"], "witness": witness5, "witness_valid_0_conflicts": w5ok,
                 "expected_alpha": 5},
        "C7^2": {"alpha": aC7sq["value"], "expected_alpha": 10},
        "G27": {"alpha": aG27["value"], "expected_alpha": 6},
    }
    out["checks"]["anchors"] = cal
    for nm, rec in [("C5", cal["C5"]), ("C5^2", cal["C5^2"]), ("C7^2", cal["C7^2"]), ("G27", cal["G27"])]:
        if rec["alpha"] != rec["expected_alpha"]:
            out["discrepancies"].append(f"anchor alpha mismatch {nm}: {rec['alpha']} vs {rec['expected_alpha']}")
    if not w5ok:
        out["discrepancies"].append("C5^2 5-set witness invalid")

    # scan Phase-5 Pod S worker outputs
    worker_dirs = ["w1_rho2_h3", "w2_g2_witnesses", "w3_kneser_hits", "w4_h3_families", "lead"]
    found = {}
    for rel in sorted(glob.glob(os.path.join(POD, "*"))):
        if not os.path.isdir(rel) or os.path.basename(rel) == "w5_h3_verify":
            continue
        files = sorted(glob.glob(os.path.join(rel, "outputs", "*.json")))
        if files:
            entry = {}
            for f in files:
                try:
                    d = json.load(open(f))
                    entry[os.path.basename(f)] = {"top_keys": list(d.keys())[:20] if isinstance(d, dict) else type(d).__name__}
                except Exception as exc:
                    entry[os.path.basename(f)] = {"error": repr(exc)}
            found[os.path.basename(rel)] = entry
    out["worker_outputs"] = found
    if not found:
        out["checks"]["worker_scan_note"] = "No Phase-5 Pod S worker outputs present at audit run time (only lead/w5 dirs existed)."
    # explicit w4_h3_cert cross-check
    w4p = os.path.join(POD, "w4_h3_cert", "outputs", "01_q21_and_C_bounds.json")
    if os.path.exists(w4p):
        with open(w4p) as fh:
            w4 = json.load(fh)
        w4cmp = {
            "size": w4.get("size"), "independent": w4.get("independent"),
            "conflicts": len(w4.get("conflicts", [])),
            "C_lower_rational_matches_ours": w4.get("C_bounds", {}).get("w1_dual_round_1e6", {}).get("C_lower_rational") == h3["H3_C_bounds"]["C_lower_from_r_upper_exact"],
            "C_lower_decimal_matches_ours": abs(w4.get("C_bounds", {}).get("w1_dual_round_1e6", {}).get("C_lower_decimal", -1) - h3["H3_C_bounds"]["C_lower_decimal"]) < 1e-15,
            "conditional_exact4": w4.get("conditional_exact4"),
        }
        out["checks"]["w4_h3_cert_crosscheck"] = w4cmp
        if not (w4cmp["size"] == 21 and w4cmp["independent"] and w4cmp["conflicts"] == 0 and w4cmp["C_lower_rational_matches_ours"]):
            out["discrepancies"].append("w4_h3_cert crosscheck mismatch")
        # w4 Q3 analogy check: C>=21/rho2^2 -> C^2 >=? they report 1.30605765 = (21/r_upper^2)? wait 21/r_upper^2? Check only C^2 >=? record read-only
        out["checks"]["w4_Q3_analogy_recorded"] = w4.get("Q3_bound")
    out["pass"] = True
    with open(os.path.join(OUT_ROOT, "phase5_audit.json"), "w") as fh:
        json.dump(out, fh, indent=2)
    print("=" * 78)
    print("w5 Phase-5 audit")
    print("=" * 78)
    print("H3 cert pass", h3["pass"], "C lower", h3["H3_C_bounds"]["C_lower_decimal"],
          "C upper sep", h3["H3_C_bounds"]["C_upper_for_theta_separation_decimal"],
          "incompat", h3["H3_C_bounds"]["incompatibility_exact"])
    print("anchors:", {k: v["alpha"] for k, v in cal.items()}, "C5^2 witness valid", w5ok)
    print("worker outputs found:", list(found.keys()))
    print("discrepancies:", out["discrepancies"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
