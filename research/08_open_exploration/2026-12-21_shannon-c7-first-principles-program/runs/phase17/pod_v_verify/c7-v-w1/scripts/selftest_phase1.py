#!/usr/bin/env python3
"""Phase-1 extension self-test: G_p, PSD sign-rank, entropy, rates, MS-QUAD, overclaim.

Run pinned:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/selftest_phase1.py \
      --json-out outputs/selftest_phase1.json
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import sys
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from shannon_calib.entropy import (adjacency_count, entropy_interval, eval_m_n,
                                    kkt_audit, ln_interval, trmi_eoh_margins)
from shannon_calib.graphs import cycle, library
from shannon_calib.interval import Interval
from shannon_calib.lawcheck import audit_claim
from shannon_calib.psdsignrank import (box_secant_calibration,
                                       box_secant_polygon_facts,
                                       verify_signrank_integer_factor)
from shannon_calib.rates import (cubic_conjugate_facts, rate_interval,
                                 required_rows, row_budget_ceiling,
                                 theta_power_floors)
from shannon_calib.schatten import (certify_schatten_p_upper,
                                    clique_block_representation,
                                    verify_block_representation,
                                    verify_clique_block_bound)
from shannon_calib.simplex import min_quadratic_simplex_q, phi_t_matrix
from shannon_calib.polynomial import theta_c7_bracket

F = Fraction


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--json-out", default=None)
    args = ap.parse_args()
    report = {"harness": "shannon_calib-phase1", "version": "1.1",
              "selftest_script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}

    # ---------------- rates / floors / conjugates ----------------
    fl = theta_power_floors(dmax=20, bits=320)
    assert fl["all_floors_certified"] and fl["matches_lead_phase0_first10"]
    conj = cubic_conjugate_facts(220)
    assert conj["theta_not_perron"] and conj["theta_d_irrational_for_all_d"]
    r10 = rate_interval(10, 2)
    assert r10.hi < theta_c7_bracket(200)[0]
    rb = row_budget_ceiling(F(7, 2), 22001, 700, 60)
    assert 3.3 < float(rb.midpoint) < 3.6
    req = required_rows(Interval(*theta_c7_bracket(120)[:2]), F(16, 5), 5, 80)
    report["rates"] = {
        "theta_floors_d1_20": [fl["floors"][str(d)]["floor"] for d in range(1, 21)],
        "floor_checks_certified": fl["all_floors_certified"],
        "matches_lead_first10": fl["matches_lead_phase0_first10"],
        "cubic_conjugates": conj["roots"],
        "theta_not_perron": conj["theta_not_perron"],
        "theta_d_irrational_all_d": conj["theta_d_irrational_for_all_d"],
        "rate_sqrt10": {"lo": str(r10.lo), "hi": str(r10.hi), "approx": float(r10.midpoint)},
        "row_budget_example_rho7/2_N22001_L700": {"approx": float(rb.midpoint),
                                                   "lo": str(rb.lo), "hi": str(rb.hi)},
        "required_rows_toy_rho16/5_L5": {k: req[k] for k in
                                         ("approx", "ceil_lo", "ceil_hi", "required_rows_certified", "unique")},
    }

    # ---------------- simplex exact minimizers ----------------
    lib = library()
    r_m1 = min_quadratic_simplex_q(phi_t_matrix(lib["C7"], F(3, 5)))
    assert r_m1["value"] == F(31, 101) and r_m1["counts"]["singular"] == 0
    r_c5 = min_quadratic_simplex_q(phi_t_matrix(lib["C5"], F(4, 7)))
    assert 1 / r_c5["value"] == F(7, 3)
    report["simplex_exact"] = {
        "m1_C7_s3over5": {"value": str(r_m1["value"]), "support": r_m1["witness"]["support"],
                          "counts": r_m1["counts"]},
        "phi_4over7_C5": str(1 / r_c5["value"]),
        "note": "exact support-KKT enumeration; all 127 supports nonsingular, so global optimum certified.",
    }

    # ---------------- entropy / Pod E exact point ----------------
    ln2 = ln_interval(F(2), 50)
    assert abs(float(ln2.midpoint) - math.log(2)) < 1e-15 and ln2.lo < F(6931471805599453094, 10 ** 19) < ln2.hi
    Hhalf = entropy_interval([F(1, 2), F(1, 2)], 50)
    assert Hhalf.lo < ln2.hi and Hhalf.hi > ln2.lo
    with open(ROOT / "data" / "n3_pstar_exact_phase0.json", encoding="utf-8") as fh:
        d3 = json.load(fh)
    def dec(i):
        return (i // 49, (i // 7) % 7, i % 7)
    p = dict(zip([dec(i) for i in d3["support"]], [F(v) for v in d3["weights"]]))
    kkt = kkt_audit(p, 3, F(3, 5))
    assert kkt["m"] == "2218112/77998197"
    assert kkt["min_off_support_slack"] == "1833619/1949954925"
    assert kkt["stationarity_and_feasibility_ok"] and kkt["all_on_support_equal_m"]
    marg = trmi_eoh_margins(p, 3, F(3, 5), bits=40)
    assert marg["TRMI_margin"]["certified_positive"] and marg["EOH_margin"]["certified_positive"]
    assert abs(marg["Delta"]["approx"] - d3["Delta"]) < 1e-11
    assert abs(marg["I_q"]["approx"] - d3["I"]) < 1e-11
    report["entropy"] = {
        "ln2_bracket_width_float": float(ln2.width),
        "n1_C7_m1_s3over5": str(r_m1["value"]),
        "n3_pstar_kkt": kkt,
        "n3_pstar_margins": {
            "H_p_approx": marg["H_p"]["approx"], "H_q_approx": marg["H_q"]["approx"],
            "Delta_approx": marg["Delta"]["approx"], "Lambda_float": marg["Lambda_float"],
            "I_q_approx": marg["I_q"]["approx"],
            "TRMI_margin_approx": marg["TRMI_margin"]["approx"],
            "TRMI_certified_positive": marg["TRMI_margin"]["certified_positive"],
            "EOH_margin_approx": marg["EOH_margin"]["approx"],
            "EOH_certified_positive": marg["EOH_margin"]["certified_positive"],
            "m": marg["m"],
        },
        "caveat": "p* is an exact KKT point; global optimality over the simplex is NOT certified here. Positivity of margins is at this rational point only.",
    }

    # ---------------- Schatten-p block functional ----------------
    gp = verify_clique_block_bound(7, [F(1, 50), F(1, 20), F(1, 10), F(1, 2)])
    assert gp["representation_valid"] and gp["N_squared_eq_2N"] and gp["rank_N"] == 7
    for row in gp["p_rows"].values():
        assert row["beats_theta"] is False
    gp5 = verify_clique_block_bound(5, [F(1, 50)])
    assert gp5["representation_valid"]
    N7 = clique_block_representation(7)
    gen = certify_schatten_p_upper(N7, 2, F(1, 50), bits=50)
    assert F(gen["G_p_upper_bracket_lo"]) <= F(gp["p_rows"]["1/50"]["G_p_upper_lo"])
    assert F(gp["p_rows"]["1/50"]["G_p_upper_hi"]) <= F(gen["G_p_upper_bracket_hi"])
    assert gen["G_p_upper_approx"] > 3.5
    report["schatten"] = {
        "clique_block_C7": {**{k: gp[k] for k in ("representation_valid", "N_squared_eq_2N",
                                                   "rank_N", "singular_values", "analytic_bound",
                                                   "infimum_as_p_to_0", "beats_vartheta_C7_for_any_tested_p")},
                             "trace_N": str(gp["trace_N"])},
        "C7_p_rows": {k: {"approx": v["G_p_upper_approx"], "below_vartheta": v["below_vartheta"]}
                      for k, v in gp["p_rows"].items()},
        "C5_p1over50_approx": gp5["p_rows"]["1/50"]["G_p_upper_approx"],
        "general_charpoly_certificate_p1over50": {
            "G_p_upper_lo": gen["G_p_upper_bracket_lo"], "G_p_upper_hi": gen["G_p_upper_bracket_hi"],
            "approx": gen["G_p_upper_approx"],
            "eigenvalue_groups": [(g["multiplicity"], round(g["eigenvalue_approx"], 6))
                                  for g in gen["distinct_eigenvalue_groups"]],
        },
        "conclusion": "Explicit d=2 clique representation gives G_p(C7) <= 3.5*2^p > 3.5 > theta for all p>0; no strict upper bound from this witness. General charpoly+Sturm certifier reproduces the same certified interval.",
    }

    # ---------------- PSD sign-rank / box secant ----------------
    poly = box_secant_polygon_facts()
    assert poly["C5"]["witness_psd_rank"] == 2 and poly["C7"]["witness_psd_rank"] == 2
    with open(ROOT / "data" / "signrank_r10_integer_certificate_phase0.json", encoding="utf-8") as fh:
        w4 = json.load(fh)
    C7 = lib["C7"]
    C7sq = C7.strong_product(C7)
    vres = verify_signrank_integer_factor(w4["Vint"], C7sq)
    assert vres["ok"] and vres["rank_Gram_over_Q"] == 10
    box = box_secant_calibration(w4["Vint"])
    assert box["submultiplicativity_violation"] and box["C7sq_integer_factor_certificate"]["finite_rate_below_vartheta"]
    report["box_secant"] = {
        "polygon_r_plus": {"C5": 2, "C7": 2},
        "lemma_alpha_le_1_plus_rplus": box["lemma_alpha_le_1_plus_rplus"],
        "C7sq_integer_factor": {k: box["C7sq_integer_factor_certificate"][k] for k in
                                ("ok", "r_upper", "rank_V", "max_nonedge_integer",
                                 "min_diagonal_integer", "signrank_bracket", "Phi_box_bracket",
                                 "finite_rate_upper_approx", "finite_rate_below_vartheta",
                                 "finite_level_only")},
        "submultiplicativity_violation": box["submultiplicativity_violation"],
        "note": "r_+(C7^2) in [9,10] exact; Phi_box^{1/2} <= sqrt(11)=3.31662479 < theta at n=2 only; Phi_box is NOT submultiplicative.",
    }

    # ---------------- phase1 overclaim cases ----------------
    c1 = audit_claim({"claim_id": "G_p_clique_finite_as_theta_bound", "kind": "upper",
                      "level": "finite", "n": 1, "graph": "C7",
                      "value": "3.54885817927"})
    assert c1["overclaim"] is True
    c2 = audit_claim({"claim_id": "box_secant_n2_as_all_n", "kind": "upper", "level": "all_n",
                      "finite_data_only": True,
                      "argument": "Phi_box(C7^2)^{1/2} <= sqrt(11) < theta"})
    assert c2["overclaim"] is True
    c3 = audit_claim({"claim_id": "theta_upper_all_n_with_laws", "kind": "upper", "level": "all_n",
                      "functional": {"name": "theta", "laws": {"domain": "PASS",
                                                               "normalization": "PASS",
                                                               "submultiplicativity": "PASS"}}})
    assert c3["valid_as_stated"] is True and c3["overclaim"] is False
    c4 = audit_claim({"claim_id": "finite_C7sq_lower", "kind": "lower", "level": "finite", "n": 2,
                      "graph": "C7",
                      "witness": {"vertices": [2, 11, 15, 20, 24, 28, 33, 37, 46, 48]}})
    assert c4["verdict"] == "VALID_FINITE_LOWER_BOUND"
    report["overclaim_phase1_cases"] = {
        "G_p_finite_witness_as_theta_bound": {"verdict": c1["verdict"], "overclaim": c1["overclaim"]},
        "box_secant_n2_finite_data_as_all_n": {"verdict": c2["verdict"], "overclaim": c2["overclaim"]},
        "theta_all_n_with_laws": {"verdict": c3["verdict"], "valid": c3["valid_as_stated"]},
        "finite_C7sq_alpha10_lower": {"verdict": c4["verdict"], "valid": c4["valid_as_stated"],
                                       "rate_approx": c4["certified_lower_bound_on_Theta"]["approx"]},
    }

    report["status"] = "ALL_PHASE1_SELFTESTS_PASSED"
    report["honesty_notes"] = [
        "All exact checks use integer/Fraction arithmetic or exact fields Q(sqrt5), Q(2cos(pi/7)); numerical logarithms/sqrt are certified by rational interval enclosures.",
        "p* at n=3 is verified as an exact KKT point (m=2218112/77998197, residual 0, positive off-support slack); its global optimality is not proved here.",
        "G_p explicit clique block witness is a valid upper bound 3.5*2^p > theta for every p>0; no strict sub-theta G_p value is certified.",
        "Box-secant n=2 beat sqrt(11)<theta is finite-level only; Phi_box is not submultiplicative (C7^2 >=10 > 9).",
        "Finite-level values are never promoted to all-n Theta bounds; overclaim detector flags such use.",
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
