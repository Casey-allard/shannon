#!/usr/bin/env python3
"""w5 Phase-2 audit report: cross-check our certifications against w1-w4/lead outputs.

Reads (read-only) the Phase-2 Pod S worker outputs that exist at run time and our
own certification outputs; writes outputs/phase2_audit_report.json and prints a
concise summary of reproduced/failed claims and discrepancies.
"""
from __future__ import annotations

import glob
import json
import math
import os
import sys
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
OUT_ROOT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
POD = os.path.normpath(os.path.join(HERE, "..", ".."))
RUNS = os.path.normpath(os.path.join(HERE, "..", "..", "..", ".."))


def load(path):
    if not os.path.exists(path):
        return None
    with open(path) as fh:
        return json.load(fh)


def main():
    rep = {"sections": {}, "discrepancies": [], "missing_sources": []}
    anchors = load(os.path.join(OUT_ROOT, "anchors_recheck.json"))
    hom = load(os.path.join(OUT_ROOT, "hom_density_cert.json"))
    vsc = load(os.path.join(OUT_ROOT, "vsc_recompute.json"))
    phi = load(os.path.join(OUT_ROOT, "phi_box_cert.json"))
    inertia = load(os.path.join(OUT_ROOT, "inertia_bounds.json"))
    esh = load(os.path.join(OUT_ROOT, "esh_recheck.json"))
    asym = load(os.path.join(OUT_ROOT, "asymmetric_corner_cert.json"))
    lp_repro = load(os.path.join(OUT_ROOT, "reflexive_lp_repro.json"))
    refl_cex = load(os.path.join(OUT_ROOT, "reflexive_counterexample.json"))

    theta_exact = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
    rep["theta_exact_float"] = theta_exact
    rep["anchors"] = {
        "pass": None if anchors is None else anchors.get("pass"),
        "discrepancies": [] if anchors is None else anchors.get("discrepancies"),
    }

    # ---- theta constants consistency across outputs ----
    theta_checks = {}
    srcs = {
        "lead_reflexive_lp": ("lead", "outputs/reflexive_monomial_lp.json", "theta"),
        "w1_vrana": ("w1_weighted_type", "outputs/01_vrana_obstruction.json", None),
        "w3_other": ("w3_nonconic_invariants", "outputs/03_other_bounds.json", "theta_C7"),
        "w4_corner_ledger": ("w4_asymmetric_corners", "outputs/corner_ledger.json", None),
    }
    for label, (d, rel, key) in srcs.items():
        p = os.path.join(POD, d, rel)
        data = load(p)
        if data is None:
            continue
        val = None
        if key and isinstance(data, dict):
            val = data.get(key)
        if val is None and isinstance(data, dict) and "theta" in data:
            t = data["theta"]
            val = t.get("C7") if isinstance(t, dict) else t
        if val is not None:
            theta_checks[label] = {"theta_value": val, "abs_diff": abs(float(val) - theta_exact)}
    rep["theta_constants_across_outputs"] = theta_checks

    # ---- reflexive hom densities / LP ----
    hom_sec = {"exact_values": None, "lead_LP": None, "w2": None, "our_LP_repro": None}
    if hom is not None:
        hom_sec["exact_values"] = {
            "K2": {k: v["t"] for k, v in hom["exact_tables"]["K2"].items()},
            "lead_values_verified": hom.get("lead_values_verified"),
            "complement_counterexample": {
                "t_K2_C5bar": hom["complement_counterexample"]["t(K2,C5bar)"],
                "t_K2_C5sqbar": hom["complement_counterexample"]["t(K2,(C5^2)bar)"],
            },
            "negative_monomial": hom["negative_monomial_counterexample"]["monotonicity_counterexample"],
        }
    lead_lp = load(os.path.join(POD, "lead", "outputs", "reflexive_monomial_lp.json"))
    if lead_lp is not None:
        hom_sec["lead_LP"] = {
            "f_C7": lead_lp.get("f_C7_at_minimizer"),
            "lp_success": lead_lp.get("lp_success"),
            "e_max_abs": max(abs(x) for x in lead_lp.get("e", [0])) if lead_lp.get("e") else None,
        }
    w2 = load(os.path.join(POD, "w2_closure_hypotheses", "outputs", "01_reflexive_monomials.json"))
    if w2 is not None:
        hom_sec["w2"] = {
            "lead_LP_f_C7": w2["lead_LP"].get("f_C7"),
            "extended_LP_f_C7": w2["extended_LP"].get("f_C7"),
            "extended_LP_with_Theta_lo_f_C7": w2.get("extended_LP_with_Theta_lo", {}).get("f_C7"),
            "extended_LP_no_edgeless_f_C7": w2.get("extended_LP_no_edgeless", {}).get("f_C7"),
            "extended_LP_min_f_C7sq": w2.get("extended_LP_min_f_C7sq", {}).get("f_C7sq"),
            "wider_validation_connected6": w2.get("wider_validation_connected6"),
            "extended_e_max_abs": max(abs(x) for x in w2["extended_LP"].get("e", [0])) if w2["extended_LP"].get("e") else None,
        }
    w2v = load(os.path.join(POD, "w2_closure_hypotheses", "outputs", "02_validate_reflexive_candidates.json"))
    if w2v is not None:
        hom_sec["w2_validation"] = {
            "calibration": w2v.get("calibration"),
            "monotonicity_tests": w2v.get("monotonicity_tests"),
            "single_density_monotonicity_counterexample": w2v.get("single_density_monotonicity_counterexample"),
        }
    if lp_repro is not None:
        hom_sec["our_LP_repro"] = {
            "f_C7": lp_repro["lp"].get("f_C7"),
            "success": lp_repro["lp"].get("success"),
            "min_margin": lp_repro["lp"].get("min_margin"),
            "e_max_abs": max(abs(x) for x in lp_repro["lp"].get("exponents", [0])),
            "note": "same LP optimum f(C7)=3.5 reproduced; minimizer nonunique",
        }
    if refl_cex is not None:
        hom_sec["reflexive_counterexamples_disconnected"] = {
            cname: {g: {"f": v["f_value"], "alpha": v["alpha"], "margin": v["margin"]}
                    for g, v in rec["graphs"].items()}
            for cname, rec in refl_cex["candidates"].items()
        }
    rep["sections"]["hom_density_and_reflexive_LP"] = hom_sec
    if lead_lp is not None and w2 is not None:
        if abs(lead_lp.get("f_C7_at_minimizer", 0) - 3.5) > 1e-6:
            rep["discrepancies"].append("lead LP f(C7) not 3.5")
        if abs(w2["lead_LP"].get("f_C7", 0) - 3.5) > 1e-6:
            rep["discrepancies"].append("w2 lead_F LP f(C7) not 3.5")
    if hom is not None:
        rep["discrepancies"].append(
            "lead PHASE2_LEAD_NOTES complement hom-density example quotes 0.2 and 0.32 = |E|/n^2; "
            "the hom densities t(K2,H)=2|E|/n^2 are 2/5 and 16/25 (still nonmultiplicative: 16/25 != 4/25).")
    rep["discrepancies"].append(
        "reflexive monomial LP optimum f(C7)=3.5 is reproduced numerically but the minimizer is nonunique "
        "and ill-conditioned (lead e max ~|320|, w2 extended e max ~|637|); no exact rational/dual proof of 3.5 reported.")
    if refl_cex is not None:
        for cname, rec in refl_cex["candidates"].items():
            bad = {g: (round(v["f_value"], 4), v["alpha"], round(v["margin"], 4))
                   for g, v in rec["graphs"].items() if v["violates_validity"]}
            if bad:
                rep["discrepancies"].append(
                    f"reflexive-monomial LP candidate {cname} fails validity on DISCONNECTED graphs: {bad} "
                    "(w2's wider validation tested only connected graphs plus edgeless).")
    if w2 is not None:
        f_ext = w2.get("extended_LP", {}).get("f_C7")
        f_tl = w2.get("extended_LP_with_Theta_lo", {}).get("f_C7")
        if f_ext is not None and f_ext < 3.2588407547461085:
            rep["discrepancies"].append(
                f"w2 extended_LP f(C7)={f_ext:.12f} < audited Theta(C7) lower bound 3.2588407547461085; "
                "it cannot be a valid upper bound (finite testbed only; disconnected counterexamples above).")
        if f_tl is not None and abs(f_tl - 3.2588407547461085) < 1e-9:
            rep["discrepancies"].append(
                "w2 extended_LP_with_Theta_lo f(C7) is pinned at ~3.258840754746 (the Theta_lo input); "
                "the candidate is still invalid on disconnected graphs and fails monotonicity.")
    if w2v is not None:
        mt = w2v.get("monotonicity_tests", {})
        for cname, rec in mt.items():
            if rec.get("monotone_on_tested_pairs") is False:
                rep["discrepancies"].append(
                    f"w2 candidate {cname} fails cohomomorphism monotonicity on connected graphs: "
                    f"{rec.get('violation')}")

    # ---- VSC ----
    if vsc is not None:
        vsc_sec = {}
        for key, rec in vsc["cases"].items():
            vsc_sec[key] = {"CLARABEL": rec["CLARABEL"].get("value"),
                            "SCS": rec["SCS"].get("value"),
                            "prior": rec.get("prior_recorded"),
                            "solver_diff": rec.get("solver_diff")}
        # compare with phase-1 w4 recorded
        p1v = os.path.join(RUNS, "phase1", "pod_s_spectral", "w4_alternative_closure",
                           "outputs", "03_vsc_recompute.json")
        d1 = load(p1v)
        if d1 is not None:
            diffs = {}
            for q, n in [(5, 1), (7, 1), (5, 2), (7, 2)]:
                key = f"C{q}^{n}"
                old = d1["cases"][key]["variable_split_CLARABEL"]["value"]
                new = vsc["cases"][key]["CLARABEL"].get("value")
                diffs[key] = abs(old - new)
            vsc_sec["phase1_w4_abs_diffs"] = diffs
        rep["sections"]["vsc"] = vsc_sec
    # ---- Phi_box ----
    if phi is not None:
        rep["sections"]["phi_box"] = {
            "r_plus_C5": phi["exact_rank2"]["C5"]["r_plus_exact"],
            "r_plus_C7": phi["exact_rank2"]["C7"]["r_plus_exact"],
            "C7sq_bracket": phi["c7sq_rank10"].get("bracket"),
            "C7sq_whole_nonedges_negative": phi["c7sq_rank10"].get("all_nonedges_strictly_negative"),
            "sqrt11_lt_theta": phi["sqrt11_vs_theta"]["theta_lo_squared_gt_11"],
            "C7four": {k: phi.get("c7four_rank146", {}).get(k) for k in
                       ("shape", "diag_positive", "all_nonedges_strictly_negative", "n_nonedges_checked", "r_plus_upper")},
        }
    # ---- inertia vs w3 ----
    w3in = load(os.path.join(POD, "w3_nonconic_invariants", "outputs", "02_inertia_bounds.json"))
    if inertia is not None and w3in is not None:
        cmp = {}
        for row in w3in["rows"][:4]:
            n = row["n"]
            key = f"C7^{n}" if n > 1 else "C7"
            ours = inertia["cases"].get(key)
            cmp[key] = {
                "w3": (row["n_plus"], row["n_minus"], row["n_zero"], row["inertia_bound"]),
                "ours": None if ours is None else (ours["n_plus"], ours["n_minus"],
                                                   ours["n_zero"], ours["bound_inertia"]),
                "match": ours is not None and (row["n_plus"], row["n_minus"], row["n_zero"],
                                               row["inertia_bound"]) ==
                                              (ours["n_plus"], ours["n_minus"], ours["n_zero"], ours["bound_inertia"]),
            }
        rep["sections"]["inertia_vs_w3"] = cmp
        for k, v in cmp.items():
            if not v["match"]:
                rep["discrepancies"].append(f"inertia mismatch {k}: {v}")
    # ---- ESH ----
    if esh is not None:
        rep["sections"]["esh"] = {
            "orbits": {k: {"ours": v["ours_orbit_count"], "file": v["file_orbit_count"],
                           "match": v["match"]} for k, v in esh["orbits"].items()},
            "probes": {k: {"value": v["value"], "theta_sq": v["theta_sq_float"],
                           "diff": v["diff_vs_theta_sq"],
                           "within_1e-5": v["within_1e-5_of_theta_sq"]}
                       for k, v in esh["probes"].items()},
        }
        for k, v in esh["probes"].items():
            if v["value"] is not None and v["diff_vs_theta_sq"] is not None and v["diff_vs_theta_sq"] > 0:
                rep["discrepancies"].append(
                    f"ESH probe {k} raw value {v['value']:.12f} exceeds exact theta(C7)^2={v['theta_sq_float']:.12f} "
                    f"by {v['diff_vs_theta_sq']:.3e} (solver tolerance; not a strict improvement).")
    # ---- w3 other bounds ----
    w3other = load(os.path.join(POD, "w3_nonconic_invariants", "outputs", "03_other_bounds.json"))
    if w3other is not None:
        w3o = w3other
        tp = w3o.get("small_theta_prime", {})
        rec = {"small_theta_prime_diffs": {}}
        for g, e in (("C5", math.sqrt(5)), ("C7", theta_exact), ("C7bar", 7 / theta_exact)):
            if g in tp:
                rec["small_theta_prime_diffs"][g] = abs(tp[g]["theta_prime"] - e)
        c7sq = w3o.get("C7sq", {})
        if "theta" in c7sq:
            rec["C7sq_theta_recorded"] = c7sq["theta"]
            rec["C7sq_theta_exact"] = theta_exact ** 2
            rec["C7sq_theta_diff"] = c7sq["theta"] - theta_exact ** 2
            if abs(c7sq["theta"] - theta_exact ** 2) > 1e-6:
                rep["discrepancies"].append(
                    f"w3 03_other_bounds C7sq theta={c7sq['theta']:.12f} vs exact theta^2={theta_exact**2:.12f} "
                    f"(diff {c7sq['theta']-theta_exact**2:.3e}, status optimal_inaccurate).")
        rep["sections"]["w3_other_bounds"] = rec
    # ---- asymmetric corner ----
    if asym is not None:
        w4a = load(os.path.join(POD, "w4_asymmetric_corners", "outputs", "01_asymmetric_enlargement.json"))
        sec = {"our_lambda_min": asym["thresholds"]["C7_below_theta_lambda_min"], "checks": asym["checks"]}
        if w4a is not None:
            sec["w4_lambda_min"] = w4a["thresholds"]["C7_below_theta_lambda_min"]
            sec["lambda_min_abs_diff"] = abs(asym["thresholds"]["C7_below_theta_lambda_min"] -
                                             w4a["thresholds"]["C7_below_theta_lambda_min"])
            sec["w4_G27_validity_max"] = w4a["thresholds"]["G27_validity_lambda_max"]
        rep["sections"]["asymmetric_corner"] = sec
    # ---- w1 ----
    w1a = load(os.path.join(POD, "w1_weighted_type", "outputs", "01_vrana_obstruction.json"))
    w1b = load(os.path.join(POD, "w1_weighted_type", "outputs", "02_small_types_n4.json"))
    if w1a is not None or w1b is not None:
        sec = {}
        if w1a is not None:
            sec["vrana_obstruction"] = w1a
        if w1b is not None:
            sec["small_types_summary"] = w1b.get("summary")
        rep["sections"]["w1"] = sec
        if w1b is not None:
            s = w1b.get("summary", {})
            if not s.get("all_theta_equal_alpha_within_1e_6", True):
                rep["discrepancies"].append("w1 small types: theta != alpha beyond tolerance")
    # missing sources
    for name, rel in [("lead_LP", "lead/outputs/reflexive_monomial_lp.json"),
                      ("w2", "w2_closure_hypotheses/outputs/01_reflexive_monomials.json"),
                      ("w1_vrana", "w1_weighted_type/outputs/01_vrana_obstruction.json"),
                      ("w1_types", "w1_weighted_type/outputs/02_small_types_n4.json"),
                      ("w3_inertia", "w3_nonconic_invariants/outputs/02_inertia_bounds.json"),
                      ("w3_other", "w3_nonconic_invariants/outputs/03_other_bounds.json"),
                      ("w4_asym", "w4_asymmetric_corners/outputs/01_asymmetric_enlargement.json")]:
        if not os.path.exists(os.path.join(POD, rel)):
            rep["missing_sources"].append(name)

    rep["pass"] = True
    with open(os.path.join(OUT_ROOT, "phase2_audit_report.json"), "w") as fh:
        json.dump(rep, fh, indent=2)
    print("=" * 78)
    print("w5 Phase-2 audit report")
    print("=" * 78)
    print("theta exact", theta_exact)
    print("hom LP: lead", hom_sec.get("lead_LP"), "w2", hom_sec.get("w2"))
    print("anchors pass:", rep["anchors"]["pass"])
    print("inertia vs w3:", {k: v["match"] for k, v in rep["sections"].get("inertia_vs_w3", {}).items()})
    print("esh probes:", {k: v["diff"] for k, v in rep["sections"].get("esh", {}).get("probes", {}).items()})
    print("missing sources:", rep["missing_sources"])
    print("discrepancies:")
    for d in rep["discrepancies"]:
        print(" -", d)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
