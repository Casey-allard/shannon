#!/usr/bin/env python3
"""Phase-2 self-test: exact Q_H quotient calibration, theta certificates, overclaim.

Run pinned:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/selftest_phase2.py \
      --json-out outputs/selftest_phase2.json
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
from shannon_calib.graphs import library
from shannon_calib.lawcheck import audit_claim
from shannon_calib.quotient import (QH_calibration, build_QH, cayley_eigenvalues,
                                    qh_lines, quotient_S, theta_QH_certificate)

F = Fraction


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--json-out", default=None)
    args = ap.parse_args()
    report = {"harness": "shannon_calib-phase2", "version": "2.0",
              "selftest_script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}

    y = QSeven(0, 1, 0)
    theta = QSeven(7) * y / (QSeven(2) + y)
    theta3over7 = theta ** 3 / QSeven(7)
    assert theta3over7 == QSeven(-35, 98, -42)
    assert abs(theta3over7.approx() - 5.216754752740542) < 1e-11

    # ---- exact Q_H calibration over all 8 lines
    cal = QH_calibration(verify_theta=True)
    assert cal["n_lines"] == 8
    assert cal["all_S_size_26"] and cal["all_degree_26"] and cal["all_alpha_4"]
    assert cal["all_theta_certified"]
    rows = []
    for r in cal["lines"]:
        assert r["n"] == 49 and r["m"] == 637 and r["degree"] == 26
        assert r["alpha"] == 4
        w = r["alpha_witness"]
        G = build_QH(tuple(r["H_generator"]))
        assert G.verify_independent(w)["ok"]
        om = max_clique(G)
        assert om["omega"] == 8
        assert G.verify_independent([])["ok"]
        r["omega"] = 8
        r["omega_witness"] = om["witness"]
        spec = r["spectrum"]
        assert spec["lambda_min_triple"] == ["-1", "-3", "0"]
        assert spec["lambda_min_multiplicity"] == 6 and spec["lambda_max_approx"] == 26.0
        assert spec["exact_trace_zero"] and spec["lambda_min_equals_minus_1_minus_3y"]
        c = r["theta_certificate"]
        assert c["certified"] and c["primal_dual_equal"] and c["equals_theta_cubed_over_7"]
        assert c["primal"]["all_49_fourier_eigenvalues_nonnegative"]
        assert c["dual"]["all_49_fourier_eigenvalues_nonnegative"]
        assert c["theta_triple"] == ["-35", "98", "-42"]
        rows.append({
            "H_generator": r["H_generator"], "S_size": r["S_size"], "degree": r["degree"],
            "alpha": r["alpha"], "alpha_witness": r["alpha_witness"],
            "omega": 8, "omega_witness": om["witness"],
            "lambda_min_triple": spec["lambda_min_triple"],
            "lambda_min_approx": spec["lambda_min_approx"],
            "lambda_min_multiplicity": spec["lambda_min_multiplicity"],
            "theta_triple": c["theta_triple"], "theta_approx": c["theta_approx"],
            "primal_dual_equal": c["primal_dual_equal"],
            "equals_theta_cubed_over_7": c["equals_theta_cubed_over_7"],
            "weighted_theta_7x": c["theta_approx"] * 7.0,
        })
    report["Q_H"] = {
        "lines": rows,
        "n_lines": 8, "n": 49, "degree": 26, "edges": 637,
        "alpha_exact": 4, "omega_exact": 8,
        "theta_exact": "-35 + 98y - 42y^2 in Q(y) = theta(C7)^3 / 7 = 5.216754752740542...",
        "lambda_min_exact": "-1 - 3y (multiplicity 6) = -6.405813207414515...",
        "weighted_theta_49_cosets_weight7": "7*theta(Q_H) = theta(C7)^3 exactly (saturates universal ceiling)",
        "capacity_status": "Theta(Q_H) open; theta-tightness would imply Theta(C7)=theta(C7); no proof/refutation yet",
    }

    # ---- Q_H^2 sanity via independent numerical LP not run here; check alpha lower witness from phase1 if desired
    # ---- overclaim detector for capacity claims
    c1 = audit_claim({"claim_id": "QH_theta_as_capacity", "kind": "upper", "level": "finite",
                      "n": 1, "graph": "Q_H", "value": "5.21675475274"})
    assert c1["overclaim"] is True
    c2 = audit_claim({"claim_id": "QH_equality_from_theta_only", "kind": "equality",
                      "level": "all_n", "finite_data_only": True})
    assert c2["overclaim"] is True
    c3 = audit_claim({"claim_id": "QH_finite_independent_lower", "kind": "lower", "level": "finite",
                      "n": 2, "graph": library()["C7"],
                      "witness": {"verified": True, "size": 1}})
    # (Only a schema/plumbing check; not claiming alpha(Q_H^2).)
    report["overclaim_phase2_cases"] = {
        "Q_H_theta_value_is_not_capacity_proof": c1["verdict"],
        "Q_H_theta_tightness_not_implied_by_theta": c2["verdict"],
    }

    report["status"] = "ALL_PHASE2_SELFTESTS_PASSED"
    report["honesty_notes"] = [
        "theta(Q_H)=theta(C7)^3/7 is exact in Q(y): primal/dual 49-character Fourier-LP certificates verified exactly (all Fourier eigenvalues nonnegative; objectives equal theta^3/7).",
        "alpha(Q_H)=4 exact via exact branch-and-bound with witness; lambda_min=-1-3y exact via cyclotomic Fourier eigenvalues in Q(y).",
        "This does NOT prove Theta(Q_H)=theta(Q_H): Theta(Q_H) remains open; theta value is only an upper bound on capacity.",
        "All equality-target/capacity statements are conditional; finite-level values are never promoted.",
        "Q_H^2 theta multiplicativity theta(Q_H^2)=theta(Q_H)^2 is the standard Lovasz theta multiplicativity theorem; the 2401-vertex LP value 27.21453015 from Pod L is numerical corroboration, not used as an exact proof.",
    ]
    blob = json.dumps(report, indent=2, sort_keys=True) + "\n"
    if args.json_out:
        out = Path(args.json_out)
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text(blob, encoding="utf-8")
    print(blob, end="")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
