#!/usr/bin/env python3
"""Phase-3 Q_H exact selftest: alpha, omega, independent-set counts, spectrum,
exact theta(Q_H)=theta^3/7 certificates for all eight quotients.

Run pinned:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/selftest_phase3.py \
      --json-out outputs/selftest_phase3.json
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from shannon_calib.exact_search import max_clique
from shannon_calib.fields import QSeven
from shannon_calib.lawcheck import audit_claim
from shannon_calib.quotient import QH_calibration, build_QH, qh_lines

F = Fraction


def independent_set_counts(G, max_size=5):
    """Exact counts c_k of independent k-sets, k=0..max_size (recursive bitsets)."""
    counts = [0] * (max_size + 1)

    def rec(allowed, size):
        counts[size] += 1
        if size == max_size:
            return
        cand = allowed
        while cand:
            b = cand & -cand
            cand ^= b
            v = b.bit_length() - 1
            rec(cand & ~G.adj[v], size + 1)

    rec((1 << G.n) - 1, 0)
    return counts


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--json-out", default=None)
    args = ap.parse_args()
    report = {"harness": "shannon_calib-phase3", "version": "3.0",
              "selftest_script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
    y = QSeven(0, 1, 0)
    theta = QSeven(7) * y / (QSeven(2) + y)
    assert theta ** 3 / QSeven(7) == QSeven(-35, 98, -42)

    cal = QH_calibration(verify_theta=True)
    assert cal["n_lines"] == 8 and cal["all_S_size_26"] and cal["all_degree_26"]
    assert cal["all_alpha_4"] and cal["all_theta_certified"]
    rows = []
    for r in cal["lines"]:
        G = build_QH(tuple(r["H_generator"]))
        om = max_clique(G)
        counts = independent_set_counts(G, max_size=5)
        assert counts[:5] == [1, 49, 539, 1372, 735], (r["H_generator"], counts)
        assert counts[5] == 0
        assert om["omega"] == 8
        c = r["theta_certificate"]
        assert c["certified"] and c["primal_dual_equal"] and c["equals_theta_cubed_over_7"]
        assert c["theta_triple"] == ["-35", "98", "-42"]
        assert r["spectrum"]["lambda_min_triple"] == ["-1", "-3", "0"]
        assert r["spectrum"]["lambda_min_multiplicity"] == 6
        assert r["spectrum"]["exact_trace_zero"] and r["spectrum"]["lambda_min_equals_minus_1_minus_3y"]
        rows.append({
            "H_generator": r["H_generator"], "S_size": r["S_size"], "degree": r["degree"],
            "alpha": r["alpha"], "alpha_witness": r["alpha_witness"],
            "omega": om["omega"], "omega_witness": om["witness"],
            "independent_set_counts_k0_to_k5": counts,
            "lambda_min_triple": r["spectrum"]["lambda_min_triple"],
            "lambda_min_approx": r["spectrum"]["lambda_min_approx"],
            "lambda_min_multiplicity": r["spectrum"]["lambda_min_multiplicity"],
            "theta_triple": c["theta_triple"], "theta_approx": c["theta_approx"],
            "primal_dual_equal": c["primal_dual_equal"],
            "equals_theta_cubed_over_7": c["equals_theta_cubed_over_7"],
        })
    report["Q_H"] = {
        "n": 49, "edges": 637, "degree": 26, "n_lines": 8,
        "alpha_exact": 4, "omega_exact": 8,
        "independent_set_counts_k0_to_k5": [1, 49, 539, 1372, 735, 0],
        "theta_exact": "-35 + 98y - 42y^2 in Q(y) = theta(C7)^3 / 7 = 5.216754752740542...",
        "lambda_min_exact": "-1 - 3y (multiplicity 6) = -6.405813207414515...",
        "weighted_theta_49_cosets_weight7": "7*theta(Q_H)=theta(C7)^3 exactly",
        "lines": rows,
        "capacity_status": "OPEN: Theta(Q_H)=theta(Q_H) unproved/unrefuted; conditional implications only",
    }
    c1 = audit_claim({"claim_id": "QH_theta_value_is_upper_only", "kind": "upper",
                      "level": "finite", "n": 1, "graph": "Q_H", "value": "5.216754752740542"})
    c2 = audit_claim({"claim_id": "QH_theta_tightness_unproved", "kind": "equality",
                      "level": "all_n", "finite_data_only": True})
    assert c1["overclaim"] and c2["overclaim"]
    report["overclaim_phase3_cases"] = {
        "theta_value_not_capacity_proof": c1["verdict"],
        "theta_tightness_needs_all_n": c2["verdict"],
    }
    report["honesty_notes"] = [
        "theta(Q_H)=theta(C7)^3/7 exact in Q(y) for all eight lines via exact circulant primal/dual LP certificates (all 49 Fourier eigenvalues nonnegative exactly; primal=dual).",
        "alpha=4 and omega=8 exact by exhaustive branch-and-bound with witnesses all eight; independent-set counts k=0..5 verified exactly [1,49,539,1372,735,0].",
        "Theta(Q_H) remains open; theta(Q_H) is only an upper bound on capacity. Finite power lower witnesses never promoted to equality.",
    ]
    report["status"] = "ALL_PHASE3_SELFTESTS_PASSED"
    blob = json.dumps(report, indent=2, sort_keys=True) + "\n"
    if args.json_out:
        out = Path(args.json_out)
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text(blob, encoding="utf-8")
    print(blob, end="")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
