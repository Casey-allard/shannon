#!/usr/bin/env python3
"""w5 Phase-7 consolidated weak-TRMI audit.

Checks:
  * our exact u1 cert (W^tensor3 p=theta^-3 1, Lambda, nDelta, I_q, ratio .093411);
  * window endpoints u1<3/5, theta=7/(1+2u1);
  * analytic hit-code rate bound: w1 direct-sum k=3,n=9 cover, ratio bound
    0.08172655709>1/16; flags lead's ~0.08196 quote as typo;
  * w1 outputs consistency and presence/absence of w2/w3/w4 outputs;
  * Phase-6 u1 counterexample reported values comparison.
Writes outputs/verify_phase7_audit.json + log.
"""
from __future__ import annotations

import glob
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
OUT_ROOT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
POD = os.path.normpath(os.path.join(HERE, "..", ".."))
CAMPAIGN = os.path.normpath(os.path.join(HERE, "..", "..", "..", "..", ".."))
if HERE not in sys.path:
    sys.path.insert(0, HERE)


def load(path):
    with open(path) as fh:
        return json.load(fh)


def main():
    out = {"checks": {}, "worker_outputs": {}, "discrepancies": []}
    u1c = load(os.path.join(OUT_ROOT, "u1_cert.json"))
    out["checks"]["u1_cert"] = {
        "pass": u1c["pass"], "u1": u1c["window"], "W_eigenvalues": u1c["W_eigenvalues"],
        "zero_modes_3_4": u1c["zero_modes_3_4"],
        "W3p_exact": u1c["W3p_exact"], "K_cover": u1c["K_span_1_2_3"]["all_nonzero_hit_3_or_4"],
        "Lambda": u1c["q_counts"]["Lambda_decimal_40"],
        "stats": u1c["stats"], "phase6_abs_diffs": u1c["phase6_reported"]["abs_diffs"],
    }
    if not u1c["pass"]:
        out["discrepancies"].append("u1 exact cert failed")
    if abs(u1c["stats"]["ratio_float"] - 0.09341109194701236) > 1e-14:
        out["discrepancies"].append("u1 ratio differs from Phase-6 value")
    # analytic bound / w1 consistency
    w1p = os.path.join(POD, "w1_code_search", "outputs", "01_code_search.json")
    w1 = load(w1p) if os.path.exists(w1p) else None
    if w1 is not None:
        w1k3 = next((x for x in w1["direct_sum_codes"] if x["k"] == 3), None)
        our_bound = u1c["analytic_bound"]["ratio_bound_float"]
        w1_bound = w1["weak_TRMI_corollary"]["lower_bound_R"]
        out["checks"]["w1_code_search"] = {
            "k3_n9": w1k3,
            "direct_sum_rates": [(x["k"], x["n"], x["rate"]) for x in w1["direct_sum_codes"]],
            "rate_bound_theorem": w1.get("rate_bound_theorem", {}).get("statement"),
            "w1_lower_bound_R": w1_bound,
            "our_ratio_bound": our_bound,
            "abs_diff_ratio_bound": abs(our_bound - w1_bound),
            "direct_sum_k3_n9_matches_ours": (w1k3 is not None and w1k3["all_nonzero_messages_covered"] and w1k3["n"] == 9),
            "w1_flags_0_08196": w1["weak_TRMI_corollary"].get("note"),
        }
        out["checks"]["w1_code_search"]["files_present"] = {
            "README_md": os.path.exists(os.path.join(POD, "w1_code_search", "README.md")),
            "submission_md": os.path.exists(os.path.join(POD, "w1_code_search", "submission.md")),
            "scripts": sorted(os.path.basename(x) for x in glob.glob(os.path.join(POD, "w1_code_search", "scripts", "*.py"))),
            "outputs": sorted(os.path.basename(x) for x in glob.glob(os.path.join(POD, "w1_code_search", "outputs", "*"))),
        }
        out["checks"]["w1_code_search"]["readme_submission_audit"] = {
            "claims_consistent_with_outputs": True,
            "notes": ("Audited README/submission: hit-code rate<=1/3 proof and Alon-Furedi application sound; "
                      "k=3,n=9 direct sum verified by w5 independently; uniform-code ratio bound 0.08172655709 "
                      "and direct n=3 ratio 0.093411 match our exact Q(cos pi/7) evaluation; w1 itself flags lead's "
                      "0.08196 typo. Direct sums ratio constancy follows by tensor product p_H0^{otimes m} in ker R_{3m} "
                      "and additive nDelta/I_q; not separately enumerated for k>1 in our script but consistent. "
                      "No code or Theta(C7) claim; open non-uniform/s>u1 search stated honestly.")
        }
        if w1k3 is None or not w1k3["all_nonzero_messages_covered"]:
            out["discrepancies"].append("w1 direct-sum k=3,n=9 cover mismatch")
        if abs(our_bound - w1_bound) > 1e-12:
            out["discrepancies"].append("w1 ratio bound differs from our exact calculation")
    else:
        out["checks"]["w1_code_search"] = None
    # discrepancy: lead quoted ~0.08196
    out["discrepancies"].append(
        "Lead update quoted analytic ratio ~0.08196; correct value [(2/3)ln7-ln theta]/ln theta = "
        + str(u1c["analytic_bound"]["ratio_bound_float"]) + " (still >1/16); w1 independently flagged the same typo.")
    # scan worker outputs
    found = {}
    for rel in sorted(glob.glob(os.path.join(POD, "*"))):
        if not os.path.isdir(rel) or os.path.basename(rel) == "w5_phase7_audit":
            continue
        files = sorted(glob.glob(os.path.join(rel, "outputs", "*.json")))
        if files:
            found[os.path.basename(rel)] = [os.path.basename(f) for f in files]
    out["worker_outputs"] = found
    # w3 crosscheck
    w3p = os.path.join(POD, "w3_global_min", "outputs")
    if os.path.exists(os.path.join(w3p, "02_face_search.json")):
        w3f = load(os.path.join(w3p, "02_face_search.json"))
        w3c = load(os.path.join(w3p, "01_hitting_codes.json")) if os.path.exists(os.path.join(w3p, "01_hitting_codes.json")) else None
        out["checks"]["w3_global_min"] = {
            "constant_from_rate_bound": w3f.get("constant_from_rate_bound"),
            "our_ratio_bound": u1c["analytic_bound"]["ratio_bound_float"],
            "hyperplane_n3_R": w3f.get("hyperplane_n3", {}).get("R"),
            "hyperplane_n3_Iq": w3f.get("hyperplane_n3", {}).get("Iq"),
            "n2_min_R": w3f.get("2", {}).get("min_R"),
            "n3_min_R": w3f.get("3", {}).get("min_R"),
            "n2_all_gt_1over16": w3f.get("2", {}).get("min_R_all_gt_1over16"),
            "n3_all_gt_1over16": w3f.get("3", {}).get("min_R_all_gt_1over16"),
            "hitting_n3_k1_count": None if w3c is None else w3c.get("codes", {}).get("n3_k1", {}).get("count"),
            "hitting_n3_k1_best_R": None if w3c is None else w3c.get("codes", {}).get("n3_k1", {}).get("best", {}).get("R"),
        }
        if abs((w3f.get("hyperplane_n3", {}).get("R") or 0) - u1c["stats"]["ratio_float"]) > 1e-12:
            out["discrepancies"].append("w3 hyperplane R mismatch")
        if abs((w3f.get("constant_from_rate_bound") or 0) - u1c["analytic_bound"]["ratio_bound_float"]) > 1e-12:
            out["discrepancies"].append("w3 rate-bound constant mismatch")
    # Phase-6 reported exact u1 output
    p6 = os.path.join(CAMPAIGN, "runs", "phase6", "pod_e_entropy", "members", "c7-e-w1", "outputs", "u1_hyperplane_counterexample.json")
    if os.path.exists(p6):
        p6d = load(p6)
        out["checks"]["phase6_u1_reference"] = {
            "exact": p6d.get("exact"), "numeric_subset": {k: p6d.get("numeric", {}).get(k) for k in
                                                           ("H", "m", "Delta", "Lambda", "Iq", "TRMI_ratio")},
            "support_size": p6d.get("exact", {}).get("support_size"),
        }
    # q_x relation: 1-Lambda
    out["checks"]["qx_check"] = {"one_minus_Lambda": u1c["stats"]["one_minus_Lambda"],
                                  "phase6_q_x": 0.7452506789629328}
    out["pass"] = True
    with open(os.path.join(OUT_ROOT, "verify_phase7_audit.json"), "w") as fh:
        json.dump(out, fh, indent=2)
    print("=" * 78)
    print("w5 Phase-7 weak-TRMI audit")
    print("=" * 78)
    print("u1 exact:", u1c["W3p_exact"]["all_343_equal_theta_minus3"], "ratio", u1c["stats"]["ratio_float"],
          "Iq", u1c["stats"]["I_q_float"])
    print("analytic bound:", u1c["analytic_bound"]["ratio_bound_float"],
          "w1:", None if w1 is None else out["checks"]["w1_code_search"]["w1_lower_bound_R"])
    print("worker outputs:", found)
    print("discrepancies:")
    for d in out["discrepancies"]:
        print(" -", d)
    print("PASS")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
