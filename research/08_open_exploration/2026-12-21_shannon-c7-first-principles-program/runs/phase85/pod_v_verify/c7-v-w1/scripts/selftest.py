#!/usr/bin/env python3
"""Pod V calibration harness self-test (exact arithmetic, deterministic).

Reproducible invocation (pinned interpreter):
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/selftest.py \
    --json-out outputs/selftest.json
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import platform
import sys
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from shannon_calib.certificates import (build_all_certificates,
                                        verify_all_certificates,
                                        verify_tensor_product_theta_certificate)
from shannon_calib.constants import (THETA_C7_LOWER_IMPORTED, core_graph_facts,
                                     g27_spectrum_facts, product_facts,
                                     schlafli_facts, sqrt5_fact,
                                     theta_c7_facts)
from shannon_calib.exact_search import max_clique, max_independent_set
from shannon_calib.fields import QRoot5, QSeven
from shannon_calib.graphs import (Graph, build_g27, complete, cycle,
                                  homomorphism_examples, library)
from shannon_calib.interval import Interval, num_le, num_lt, num_mul
from shannon_calib.lawcheck import (KnownTheta, LawChecker, audit_claim,
                                    describe_value)
from shannon_calib.polynomial import (poly_high, poly_eval, root_count, sturm_sequence)

F = Fraction


def approx_eq(a, b, tol=1e-12):
    return abs(float(a) - float(b)) <= tol


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--json-out", default=None)
    args = ap.parse_args()

    report = {
        "harness": "shannon_calib",
        "version": "1.0",
        "python": sys.version.split()[0],
        "executable": sys.executable,
        "platform": platform.platform(),
        "selftest_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
    }

    # =====================================================================
    # 1. EXACT ALGEBRAIC CONSTANTS
    # =====================================================================
    s5 = sqrt5_fact(256)
    assert s5["root_count_in_(2,3)"] == 1
    assert s5["width_le_2^-bits"]
    assert s5["lo_decimal_outward"].startswith("2.2360679774997896964")
    assert s5["hi_decimal_outward"].startswith("2.2360679774997896964")
    # Sturm chain has a genuine sign change certificate
    p5 = poly_high([1, 0, -5])
    assert poly_eval(p5, F(2)) < 0 < poly_eval(p5, F(3))

    th = theta_c7_facts(256)
    der = th["derivation"]
    assert der["factorization_P7_plus_2"]["remainder_zero"]
    assert der["y_cubic_irreducible_over_Q"]
    assert der["t_cubic_irreducible_over_Q"]
    assert der["substitution_check_exact"]
    assert der["y_root_count_in_(1,2)"] == 1
    assert der["t_root_count_in_(3,4)"] == 1
    assert th["theta_C7"]["brackets_overlap"]
    assert th["theta_C7"]["width_le_2^-bits"]
    assert th["theta_C7"]["lo_decimal_outward"].startswith("3.31766720739409539")
    assert th["theta_C7"]["hi_decimal_outward"].startswith("3.31766720739409539")
    assert th["W32_3_window"]["strict_order_certified"]
    assert th["corridor"]["strict_gap"]
    assert approx_eq(th["theta_C7"]["float_formula"], 3.3176672073940954, 1e-14)
    # exact field identity: t = -1 + 6y - 2y^2 satisfies the minimal polynomial
    y = QSeven(0, 1, 0)
    t = QSeven(7) * y / (QSeven(2) + y)
    assert t == QSeven(-1, 6, -2)
    assert t**3 + 7 * t**2 - 49 * t + 49 == QSeven(0)
    assert sqrt5_fact_equiv(QRoot5(0, 1) * QRoot5(0, 1), F(5))
    report["exact_constants"] = {
        "sqrt5": s5,
        "theta_C7": {
            "derivation": der,
            "y_bracket": th["y"],
            "theta_bracket": th["theta_C7"],
            "theta_C7bar": th["theta_C7bar"],
            "W32_3_window": th["W32_3_window"],
            "corridor": th["corridor"],
        },
    }

    # =====================================================================
    # 2. EXACT GRAPH FACTS
    # =====================================================================
    core = core_graph_facts()
    expected_alpha = {"K1": 1, "K2": 1, "K3": 1, "K4": 1, "C4": 2, "C5": 2,
                      "C6": 3, "C7": 3, "C7bar": 2, "G27": 6, "Schlafli": 3}
    for name, a in expected_alpha.items():
        assert core[name]["alpha"] == a, (name, core[name])
    assert core["G27"]["omega"] == 3 and core["Schlafli"]["omega"] == 6

    g27 = g27_spectrum_facts()
    assert g27["identity_(A-10I)(A-I)(A+5I)=0"]
    assert g27["rank_Q(I-A)"] == 7
    assert g27["alpha"] == 6 and g27["omega"] == 3
    assert g27["eigenvalue_multiplicities"] == {"10": 1, "1": 20, "-5": 6}
    sch = schlafli_facts()
    assert sch["identity_(A-16I)(A-4I)(A+2I)=0"]
    assert sch["alpha"] == 3 and sch["omega"] == 6
    assert sch["eigenvalue_multiplicities"] == {"16": 1, "4": 6, "-2": 20}

    prod = product_facts()
    assert prod["C5^2"]["alpha"] == 5
    assert prod["C5^2"]["linear_code_zero_conflict"]
    assert not prod["C5^2"]["diagonal_code_zero_conflict"]
    assert prod["C5^4_keyed_flat"]["zero_conflict"] and prod["C5^4_keyed_flat"]["size"] == 25
    assert prod["C7^2"]["alpha"] == 10
    report["graph_facts"] = {
        "core": core,
        "G27_spectrum": g27,
        "Schlafli_spectrum": sch,
        "products": prod,
        "calibration_reading": {
            "G27_repo_convention": "G27 = 27-line intersection graph = SRG(27,10,1,5): alpha=6, omega=3, theta=9, minrank(I-A)=7, so 6<=Theta(G27)<=7<9=theta(G27).",
            "Schlafli_complement": "Schlafli = complement of G27 = SRG(27,16,10,8): alpha=3=theta=3 => Theta=3.",
            "brief_disambiguation": "The brief's 'G27 theta=9/alpha=6' is correct in the calibration_suite convention: theta=9, alpha=6.  There is no alpha=3 on G27; alpha=3 is on its complement (Schlafli).  A rational theorem gives theta=9 (not 6); the Haemers/minrank bound gives Theta<=7.",
        },
        "C5_Shannon_chain": {
            "alpha(C5)": 2,
            "alpha(C5^2)": 5,
            "lower_rate_from_C5^2": "5^(1/2) = sqrt(5)",
            "upper_rate_theta_C5": "sqrt(5)",
            "conclusion": "Theta(C5) = sqrt(5) exactly (alpha(C5^2)>=5 gives >=sqrt5; theta(C5)=sqrt5 gives <=sqrt5).",
        },
    }

    # =====================================================================
    # 3. EXACT LOVASZ-THETA CERTIFICATES (loaded from disk + rebuilt)
    # =====================================================================
    cert_path = ROOT / "certificates" / "theta_certificates.json"
    certs = json.loads(cert_path.read_text(encoding="utf-8"))
    rebuilt = build_all_certificates()
    assert json.dumps(rebuilt, sort_keys=True) == json.dumps(certs, sort_keys=True)
    ver = verify_all_certificates(certs)
    assert set(ver) == {"C5", "C7", "G27", "Schlafli"}
    for k, v in ver.items():
        assert v["ok"], (k, v["checks"])
    assert ver["C5"]["value"] == ["0", "1"]
    assert ver["C7"]["value"] == ["-1", "6", "-2"]
    assert ver["G27"]["value"] == "9"
    assert ver["Schlafli"]["value"] == "3"
    # tensor-product corollaries: theta(C5^2)=5, theta(C7^2)=theta(C7)^2
    ten5 = verify_tensor_product_theta_certificate(certs["C5"], F(5))
    ten7 = verify_tensor_product_theta_certificate(certs["C7"], t * t)
    assert ten5["ok"] and ten7["ok"], (ten5, ten7)
    assert ten5["gram_kron_psd"] and ten7["gram_kron_psd"]
    report["theta_certificates"] = {
        "source_file": "certificates/theta_certificates.json",
        "certificates_sha256": hashlib.sha256(cert_path.read_bytes()).hexdigest(),
        "rebuilt_equals_on_disk": True,
        "verification": {k: {
            "ok": v["ok"], "value": v["value"], "value_approx": v["value_approx"],
            "field": v["field"], "checks": v["checks"],
            "psd_primal": v["psd_primal"], "psd_dual": v["psd_dual"],
            "psd_gram": v["psd_gram"], "verdict": v["verdict"],
        } for k, v in ver.items()},
        "tensor_products": {"C5^2": ten5, "C7^2": ten7},
        "C5_squared_theta_exact": "5 = sqrt(5)^2 (tensor orthonormal upper bound 5; alpha(C5^2)=5 gives lower bound 5)",
        "C7_squared_theta_exact": "theta(C7)^2 = (-1+6y-2y^2)^2, y=2cos(pi/7)",
    }

    # =====================================================================
    # 4. LAWCHECK TESTS
    # =====================================================================
    lib = library()
    T = KnownTheta()
    ck = LawChecker(T, name="theta")
    dom = ck.check_domain()
    assert dom["status"] == "PASS" and dom["all_values_exact"]
    norm = ck.check_normalization()
    assert norm["status"] == "PASS"
    prod_law = ck.check_product_law()
    assert prod_law["status"] == "PASS"
    edge = ck.check_edge_monotonicity()
    assert edge["status"] == "PASS"
    hom_inc = ck.check_homomorphism_monotonicity(direction="increasing")
    assert hom_inc["status"] == "FAIL"
    inc_fail = [c["pair"] for c in hom_inc["checks"] if c["status"] == "FAIL"]
    assert "C7 -> C5" in inc_fail
    hom_dec = ck.check_homomorphism_monotonicity(direction="decreasing")
    assert hom_dec["status"] == "FAIL"
    dec_fail = [c["pair"] for c in hom_dec["checks"] if c["status"] == "FAIL"]
    assert "K2 -> C5" in dec_fail
    screen = ck.screen_upper_candidate()
    assert screen["status"] == "SCREEN_PASS_NO_VIOLATION_FOUND"
    assert screen["beats_vartheta_C7"] is False

    # omega: homomorphism-increasing, strong-product multiplicative
    omega = lambda G: max_clique(G)["omega"]
    ckw = LawChecker(omega, name="omega", normalization="below_alpha",
                     monotonicity="increasing", product="multiplicative")
    w_dom = ckw.check_domain(relabel_trials=1)
    assert w_dom["status"] == "PASS" and w_dom["all_values_exact"]
    w_hom = ckw.check_homomorphism_monotonicity()
    assert w_hom["status"] == "PASS"
    w_prod = ckw.check_product_law([(lib["C5"], lib["C5"]), (lib["C7"], lib["C7"])])
    assert w_prod["status"] == "PASS", w_prod

    # alpha: passes normalization, but FAILS submultiplicativity (supermultiplicative instead)
    alpha_fun = lambda G: max_independent_set(G)["alpha"]
    cka = LawChecker(alpha_fun, name="alpha", normalization="above_alpha",
                     monotonicity="increasing", product="submultiplicative")
    a_norm = cka.check_normalization()
    assert a_norm["status"] == "PASS"
    a_prod = cka.check_product_law([(lib["C5"], lib["C5"]), (lib["C7"], lib["C7"])])
    assert a_prod["status"] == "FAIL"
    assert all(c["status"] == "FAIL" for c in a_prod["checks"])

    # synthetic candidate violating the W32.3 complement-sacrifice window
    vals_bad = {lib["C5"].adj: QRoot5(0, 1), lib["C7"].adj: F(33, 10),
                lib["C7bar"].adj: F(23, 10), lib["G27"].adj: F(7)}
    bad = LawChecker(lambda G: vals_bad[G.adj], name="bad_window")
    bad_screen = bad.screen_upper_candidate()
    assert bad_screen["status"] == "SCREEN_VIOLATIONS_FOUND"
    assert bad_screen["W32_3_window_flag"] == "VIOLATION"
    assert any(v["law"] == "W32.3_window" for v in bad_screen["violations"])

    # candidate below the imported C7 lower corridor
    vals_low = {lib["C5"].adj: QRoot5(0, 1), lib["C7"].adj: F(31, 10),
                lib["C7bar"].adj: F(23, 10), lib["G27"].adj: F(7)}
    low = LawChecker(lambda G: vals_low[G.adj], name="too_low")
    low_screen = low.screen_upper_candidate()
    assert low_screen["status"] == "SCREEN_VIOLATIONS_FOUND"
    assert any(v["law"] == "C7_certified_lower_corridor" for v in low_screen["violations"])

    # domain check must catch a non-relabel-invariant candidate
    noninv = LawChecker(lambda G: G.adj[0], name="noninvariant", normalization="above_alpha")
    ni_dom = noninv.check_domain(graphs=[lib["K2"], lib["C5"], lib["C7"]], relabel_trials=2)
    assert ni_dom["status"] == "FAIL"

    # float-only candidate: marked approximate / inconclusive on relabelling
    approx_fun = LawChecker(lambda G: float(T(G)), name="theta_float")
    ap_dom = approx_fun.check_domain(relabel_trials=1, graphs=[lib["C5"], lib["C7"]])
    assert ap_dom["all_values_exact"] is False
    assert ap_dom["status"] == "INCONCLUSIVE"

    report["lawcheck_tests"] = {
        "theta_domain": {"status": dom["status"], "all_values_exact": dom["all_values_exact"],
                         "checks": len(dom["checks"])},
        "theta_normalization": norm["status"],
        "theta_product_law": prod_law["status"],
        "theta_edge_monotonicity": edge["status"],
        "theta_homomorphism_increasing": {
            "status": hom_inc["status"], "failing_pairs": inc_fail,
            "note": "theta(C7)=3.3177 > 2.2361=theta(C5) but C7 -> C5; theta is NOT homomorphism-increasing.",
        },
        "theta_homomorphism_decreasing": {
            "status": hom_dec["status"], "failing_pairs": dec_fail,
            "note": "theta(K2)=1 < 2.2361=theta(C5) but K2 -> C5; theta is NOT homomorphism-decreasing either.",
        },
        "theta_screen": {"status": screen["status"], "beats_vartheta": screen["beats_vartheta_C7"],
                         "W32_3_flag": screen["W32_3_window_flag"]},
        "omega_homomorphism_increasing": w_hom["status"],
        "omega_product_multiplicative": w_prod["status"],
        "alpha_normalization_above": a_norm["status"],
        "alpha_submultiplicative": {
            "status": a_prod["status"],
            "pairs": [{"pair": c["pair"], "relation": c["relation"], "status": c["status"]}
                      for c in a_prod["checks"]],
            "note": "alpha(C5^2)=5 > 4=alpha(C5)^2: alpha is supermultiplicative, NOT a valid upper-bound functional.",
        },
        "bad_W32_window_candidate": {
            "status": bad_screen["status"], "W32_3_flag": bad_screen["W32_3_window_flag"],
            "violations": [v["law"] for v in bad_screen["violations"]],
        },
        "too_low_candidate": {"status": low_screen["status"],
                              "violations": [v["law"] for v in low_screen["violations"]]},
        "non_relabel_invariant_detected": ni_dom["status"],
        "float_only_candidate": {"domain_status": ap_dom["status"],
                                 "all_values_exact": ap_dom["all_values_exact"]},
    }

    # =====================================================================
    # 5. FINITE-LEVEL vs ALL-n OVERCLAIM DETECTOR TESTS
    # =====================================================================
    c7_sq_witness = prod["C7^2"]["alpha_witness"]
    claims = [
        ("finite_upper_overclaim",
         {"claim_id": "finite_upper_overclaim", "kind": "upper", "level": "finite",
          "n": 2, "graph": "C7", "value": "4"},
         "OVERCLAIM_FINITE_LEVEL_USED_AS_ALL_N_BOUND", True, False),
        ("finite_lower_valid",
         {"claim_id": "finite_lower_valid", "kind": "lower", "level": "finite",
          "n": 2, "graph": "C7", "witness": {"vertices": c7_sq_witness}},
         "VALID_FINITE_LOWER_BOUND", False, True),
        ("finite_lower_claimed_as_limit",
         {"claim_id": "finite_lower_claimed_as_limit", "kind": "lower", "level": "finite",
          "n": 2, "graph": "C7", "witness": {"vertices": c7_sq_witness},
          "claims_limit": True},
         "OVERCLAIM_FINITE_LEVEL_USED_AS_ALL_N_BOUND", True, False),
        ("all_n_upper_certified_laws",
         {"claim_id": "all_n_upper_certified_laws", "kind": "upper", "level": "all_n",
          "functional": {"name": "theta", "value": "3.3176672073940954",
                         "laws": {"domain": "PASS", "normalization": "PASS",
                                  "submultiplicativity": "PASS"}}},
         "VALID_ALL_N_UPPER_BOUND_IF_FUNCTIONAL_CERTIFIED", False, True),
        ("all_n_upper_failed_law",
         {"claim_id": "all_n_upper_failed_law", "kind": "upper", "level": "all_n",
          "functional": {"name": "alpha", "laws": {"domain": "PASS", "normalization": "PASS",
                                                   "submultiplicativity": "FAIL"}}},
         "LAW_FAILURE", False, False),
        ("all_n_upper_finite_data_only",
         {"claim_id": "all_n_upper_finite_data_only", "kind": "upper", "level": "all_n",
          "finite_data_only": True},
         "OVERCLAIM_FINITE_DATA_CLAIMED_AS_ALL_N", True, False),
        ("finite_equality_overclaim",
         {"claim_id": "finite_equality_overclaim", "kind": "equality", "level": "finite",
          "n": 2, "graph": "C7"},
         "OVERCLAIM_FINITE_LEVEL_USED_AS_ALL_N_BOUND", True, False),
        ("all_n_lower_finite_data_only",
         {"claim_id": "all_n_lower_finite_data_only", "kind": "lower", "level": "all_n",
          "finite_data_only": True},
         "OVERCLAIM_FINITE_DATA_CLAIMED_AS_ALL_N", True, False),
        ("all_n_lower_unproved",
         {"claim_id": "all_n_lower_unproved", "kind": "lower", "level": "all_n",
          "finite_data_only": False, "argument": "asymptotic construction claimed without proof"},
         "UNPROVED_ALL_N_CLAIM", False, False),
    ]
    claim_results = {}
    for key, claim, exp_verdict, exp_over, exp_valid in claims:
        res = audit_claim(claim)
        assert res["verdict"] == exp_verdict, (key, res)
        assert res["overclaim"] == exp_over, (key, res)
        assert res["valid_as_stated"] == exp_valid, (key, res)
        claim_results[key] = res
    rate = claim_results["finite_lower_valid"]["certified_lower_bound_on_Theta"]
    assert approx_eq(rate["approx"], math.sqrt(10.0), 1e-15)
    report["overclaim_detector_tests"] = {
        "cases": claim_results,
        "finite_lower_valid_rate_approx": rate["approx"],
        "finite_lower_valid_rate_formula": rate["formula"],
        "all_pass_expected_verdicts": True,
    }

    # =====================================================================
    # 6. FINAL STATUS
    # =====================================================================
    report["status"] = "ALL_EXACT_SELFTESTS_PASSED"
    report["honesty_notes"] = [
        "All theta certificates, alpha searches, algebraic brackets and law verdicts use exact integer/Fraction or exact number-field arithmetic.",
        "The Theta(C7) lower corridor 3.2588407547461085 is IMPORTED from prior audits (C23 d=700) and not re-derived here; the upper value is certified here.",
        "G27: theta=9 (exact rational SDP), alpha=6, omega=3, minrank_Q(I-A)=7 -> 6<=Theta(G27)<=7<9.  Alpha=3 holds on the complement (Schlafli), not on G27.",
        "theta(C7^2)=theta(C7)^2 is certified by the exact Kronecker Gram orthonormal representation; theta(C5^2)=5 follows likewise, with alpha(C5^2)=5 giving the matching lower bound.",
        "Homomorphism monotonicity is NOT a law of theta (explicit counterexamples C7->C5 and K2->C5); lawcheck offers it as a configurable optional law and documents this.",
        "The calibration screen and overclaim detector audit stated claims/evidence; a SCREEN_PASS is not a proof that a candidate functional satisfies its laws on all graphs.",
        "KnownTheta is a calibration-grade functional for the registered graph family; the four core theta values are independently certified in certificates/theta_certificates.json.",
    ]

    blob = json.dumps(report, indent=2, sort_keys=True) + "\n"
    if args.json_out:
        out = Path(args.json_out)
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text(blob, encoding="utf-8")
    print(blob, end="")
    return 0


def sqrt5_fact_equiv(x, r):
    return x == r


if __name__ == "__main__":
    raise SystemExit(main())
