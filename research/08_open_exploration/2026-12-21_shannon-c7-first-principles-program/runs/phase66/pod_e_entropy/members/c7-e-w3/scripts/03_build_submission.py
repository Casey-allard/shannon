#!/usr/bin/env python3
"""Build submission.json from outputs/02_summary.json (exact recorded numbers)."""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
with open(os.path.join(ROOT, "outputs", "02_summary.json")) as fh:
    s = json.load(fh)
with open(os.path.join(ROOT, "outputs", "01_phase66_verification.json")) as fh:
    full = json.load(fh)

submission = {
    "member": "c7-e-w3",
    "phase": 66,
    "pod": "pod_e_entropy",
    "timeline_tree": s["timeline"],
    "task": None,
    "task_note": "No shared team task id for Phase 66 (board full; parent confirmed proceed only under timeline solve-phase66 / tree-6be26c8968d658d3).",
    "status": "verified_constructions_additive_combo_audit_no_new_n21_n24",
    "role": "Verify n15new baseline; prove/verify tensor-product additivity; construct and verify n18new = n15new (+) line; compute exact additive n21/n24 combos and record comparisons/obstructions; no overclaim.",
    "candidate_name": "n15new .7019461729036831534 (D539,rank5,piv[0,1,2,4,5]); n18new .8544368358573334774 (D1617,rank6,piv[0,1,2,4,5,15], new additive n18 below .8559356846309742); no n21/n24 record improvement; n18new^2 is length-36 not n24.",
    "n15new_K": s["factors"]["n15new"].get("K"),
    "verified_n15new": {
        **s["factors"]["n15new"],
        "D_methods": ["MITM 7+8", "syndrome DP (weighted histogram)", "full 3^15 = 14348907 scan"],
        "D_full_equals_mitm_set": s["factors"]["n15new"].get("D_full_equals_mitm_set"),
        "D_full_3pow15": s["factors"]["n15new"].get("D_full_3pow15"),
    },
    "factors_verified": s["factors"],
    "tensor_theory": {
        "rank_sum": "rank(K_m (+) K_n)=rank(K_m)+rank(K_n); disjoint-support block rows are independent.",
        "D_product": "(K_m (+) K_n)^perp=K_m^perp x K_n^perp, so D=D_m x D_n and |D|=|D_m||D_n|; p=p_m tensor p_n.",
        "hitting_additive": "Product is hitting iff both factors are hitting: nonzero (x,y) has a coordinate in {3,4} iff x or y does. With b(K)=#words incl 0 avoiding {3,4}, b(product)=b_m b_n, nonzero bad=b_m b_n-1.",
        "metric_additivity": "For contiguous block order, Z=Z_m Z_n, Ea=Ea_m+Ea_n, target additive, C_full=C_full,m C_full,n; sequential trie levels in block 1 equal K_m levels and block 2 equal K_n levels, so Rphi,R2,RJ,Rfull,H-L add exactly.",
        "ordering_caveat": "Proved/verified for contiguous block concatenation identity order; arbitrary interleavings/permutations are outside this verification.",
        "verification": "24/24 assertions pass; direct double vs additive <=2.46e-13 over all 8 explicit-D products, direct Decimal vs additive <=8.6e-66 (70-digit); D histograms equal convolutions; n15new D=539 by three methods; n18new D=1617 MITM=DP=cartesian-set; rank sum and D product checked for all 9 products.",
    },
    "n18new": s["n18new"],
    "products": s["products"],
    "record_comparisons": {
        "n15new": s["comparisons"]["n15new"],
        "n18new": s["comparisons"]["n18new"],
        "n21": s["comparisons"]["n21"],
        "n24": s["comparisons"]["n24"],
        "per_coordinate_Rphi": s["comparisons"]["per_coordinate_Rphi"],
    },
    "correction_length": s["correction"],
    "n36_n18new_sq": {
        "n": 36,
        "rank": 12,
        "D": 2614689,
        "Rphi": s["comparisons"]["n24"]["n36_n18new_sq_Rphi"],
        "R2": s["comparisons"]["n24"]["n36_n18new_sq_R2"],
        "RJ": s["comparisons"]["n24"]["n36_n18new_sq_RJ"],
        "Rfull": s["comparisons"]["n24"]["n36_n18new_sq_Rfull"],
        "HminusL": s["comparisons"]["n24"]["n36_n18new_sq_HminusL"],
        "note": "n18new (+) n18new has length 18+18=36, not 24; computed by exact additivity theorem, not listed as an n24 candidate.",
    },
    "obstructions": s["obstructions"],
    "assertions": {
        "total": s["assertion_count"],
        "passed": s["assertion_count"] - len(s["failed_assertions"]),
        "failed": s["failed_assertions"],
        "all_pass": s["all_assertions_pass"],
    },
    "record_status": {
        "n15new": "verified; matches Phase65 record within double noise; exact Decimal value is 0.7019461729036831534; still positive above n9C1",
        "n18new": "new additive n18 construction verified below previous n18 .8559356846309742 by .00149884877363975; additive propagation only, not global n18 optimum/search",
        "n21": "neither new n21 combo beats existing n21 old D153(+)C1 .9887710714387481 recorded (exact .9887710714387452451); old remains lowest; new combos above (worse)",
        "n24": "existing D153^2 1.1181765605792304113 remains lowest; n15new+C1 and n18new+K6min both higher",
        "n18new_sq": "length 36, not n24",
    },
    "no_overclaim": "Finite exact verification only. No Rphi<=0, no new n21/n24 best, no global n15/n18/n21/n24/n36 optimum, no all-n positivity proof, no Theta(C7) or corridor change. R2 positivity already refuted elsewhere by finite n12 codes; these positive-R2 constructions are not a counterexample and do not address that. Rfull may be negative without violating anything; Rphi remains positive in all tested objects.",
    "artifacts": {
        "scripts": ["scripts/w3_phase66_lib.py", "scripts/01_verify_phase66.py", "scripts/02_summarize.py", "scripts/03_build_submission.py"],
        "outputs": ["outputs/01_phase66_verification.json", "outputs/02_summary.json", "outputs/01_run.log"],
        "readme": "README.md",
    },
}
# Attach K matrices for all factor records from the full verification JSON.
for fname, frec in full["factors"].items():
    submission["factors_verified"][fname]["K"] = frec["K"]
submission["factors_verified"]["n15new"]["K"] = submission["n15new_K"]
with open(os.path.join(ROOT, "submission.json"), "w") as fh:
    json.dump(submission, fh, indent=2)
print("wrote submission.json")
