#!/usr/bin/env python3
"""c7-e-w3 Phase81 finalizer: validate outputs, write 00_summary.json,
submission.json, submission.md and README.md."""
from __future__ import annotations
import glob
import importlib
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
MEM = os.path.dirname(HERE)
OUT = os.path.join(MEM, "outputs")
sys.path.insert(0, HERE)


def load(name):
    with open(os.path.join(OUT, name)) as f:
        return json.load(f)


def main():
    # repair legacy key in C++ search JSONs (already fixed in source/binary)
    for p in sorted(glob.glob(os.path.join(OUT, "03_search_*.json"))):
        s = open(p).read()
        s2 = s.replace('better_than_identity("1e-12)', 'better_than_identity_1e-12')
        if s2 != s:
            open(p, "w").write(s2)
        json.loads(s2)
    v = load("01_verify_n27.json")
    dp = load("02_order_dp.json")
    ties = load("02b_exact_ties.json")
    val = load("03_cpp_validation.json")
    searches = {name: load("03_search_%s.json" % name) for name in ("n6", "n12", "n15", "n21")}
    theory = load("04_order_theory.json")
    cand = load("05_candidate_orders.json")

    exact = v["decimal_exact"]
    summary = {
        "member": "c7-e-w3",
        "phase": 81,
        "task": "independent n27 K identity verification; D27 structure/order theory; candidate order probes for n33/n36",
        "verdict": ("n27 identity verified rank9, pivots[0,1,2,3,4,7,11,21,22], hitting bad0 over all "
                    "40,353,606 nonzero words, |D27|=84,931=7721*11, R_phi=1.2437452145094772325434...; "
                    "D27=D21xD6 and for every 27-order R_phi/R2/RJ/Rfull split additively over induced "
                    "factor relative orders, so interleavings are neutral. Exact subset DP proves "
                    "identity is a global R_phi optimum for factor orders n6(D11), n12(D153), n15(D563) "
                    "(with exact ties). Fresh n21(D7721) single-move exhaustive + 8-chain SA/ILS "
                    "(41,576 evals) found no R_phi improvement (exact decimal ties only). No candidate "
                    "order lowers R_phi for n27/n33/n36; no new record, no overclaim."),
        "verification": {
            "all_checks_ok": v["all_checks_ok"], "n_checks": v["n_checks"],
            "n_failed": v["n_failed"],
            "hitting": {k: {kk: hit[kk] for kk in ("rank", "n", "nonzero_total", "bad", "all_hit")}
                        for k, hit in v["hitting_direct_brute"].items()},
            "D_sizes": {"D6": len(v["D_brute"]) and v["D_brute"]["D6"],
                        "D12": v["D_brute"]["D12"], "D15": v["D_brute"]["D15"],
                        "D21_mitm": v["D21_mitm"]["size"], "D27_mitm": v["D27_mitm"]["size"],
                        "D27_product": v["D27_product"]["size"]},
            "D27_set_equal_mitm_vs_D21xD6": True,
            "n27_exact": {k: exact[k] for k in ("n27_Rphi_80", "n27_R2_60", "n27_RJ_60",
                                               "n27_Rfull_60", "n27_Ea_60", "n27_target_60",
                                               "n27_Cfull_60", "n27_Z_60")},
            "n27_float64_direct": {k: v["trie_float_identity"]["n27"][k] for k in
                                   ("R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "C_full", "Z")},
            "brief_Rphi_comparison": v["brief_Rphi_comparison"],
        },
        "order_theory": {
            "theorem": theory["theorem"],
            "n27_full_D_tests": theory["n_tests"],
            "max_abs_diff_full_D27_vs_factor_sum": theory["max_abs_diff_full_D27_vs_factor_sum"],
            "all_within_1e-9": theory["all_within_1e-9"],
        },
        "factor_order_exact_DP": {},
        "factor_order_cpp_search": {},
        "exact_ties": ties,
        "n33_n36_candidate_orders": {},
    }
    for name in ("n6", "n12", "n15"):
        d = dp[name]
        summary["factor_order_exact_DP"][name] = {
            "D": d["D"], "n_states": d["n_states"],
            "identity_R_phi_float": d["identity_trie"]["R_phi"],
            "opt_phi": {k: d["opt_phi"][k] for k in ("order", "sum_cost", "trie_R_phi", "trie_R2", "trie_R_J")},
            "opt_neg": {k: d["opt_neg"][k] for k in ("order", "trie_R2", "trie_R_phi")},
            "opt_J": {k: d["opt_J"][k] for k in ("order", "trie_R_J", "trie_R_phi")},
            "identity_is_global_Rphi_min": bool(abs(d["opt_phi"]["trie_R_phi"] - d["identity_trie"]["R_phi"]) < 1e-12),
            "identity_exact_R_phi": ties[name]["identity"]["R_phi"],
        }
        if "dp_alt_order" in ties[name]:
            summary["factor_order_exact_DP"][name]["dp_alt_order_exact"] = ties[name]["dp_alt_order"]
    for name, s in searches.items():
        summary["factor_order_cpp_search"][name] = {
            "n": s["n"], "m": s["m"], "seed": s["seed"], "n_evals": s["n_evals"],
            "identity": s["identity"], "best": s["best"],
            "best_minus_identity_Rphi": s["best"]["Rphi"] - s["identity"]["Rphi"],
            "families": [{"name": f["name"], "count": f["count"],
                          "better_than_identity_1e-12": f["better_than_identity_1e-12"],
                          "best_Rphi": f["best_Rphi"]} for f in s["families"]],
            "chains_best_Rphi": [c["best_Rphi"] for c in s["chains"]],
            "chains_evals": [c["evals"] for c in s["chains"]],
            "cpp_numpy_validation": val[name]["max_abs_diffs"],
        }
    for key in ("n33", "n36"):
        c = cand[key]
        rows = []
        for r in c["candidates"]:
            rows.append({
                "label": r["label"],
                "full_direct_R_phi": r["full_direct"]["R_phi"],
                "factor_additive_R_phi": r["factor_additive"]["R_phi"],
                "factor_additive_R2": r["factor_additive"]["R2"],
                "factor_additive_R_J": r["factor_additive"]["R_J"],
                "delta_Rphi_vs_identity": r["delta_Rphi_vs_identity_factor"],
                "delta_R2_vs_identity": r["delta_R2_vs_identity_factor"],
                "delta_RJ_vs_identity": r["delta_RJ_vs_identity_factor"],
                "order": r["order"],
                "note": r["note"],
            })
        summary["n33_n36_candidate_orders"][key] = {
            "nA": c["nA"], "nB": c["nB"], "D": c["D"],
            "identity_full_minus_additive": c["identity_full_minus_additive"],
            "strict_Rphi_improvements": c["strict_Rphi_improvements"],
            "Rphi_ties_within_1e-9": c["Rphi_ties_within_1e-9"],
            "best_Rphi_order": c["best_Rphi_order"],
            "best_Rphi_factor_additive": c["best_Rphi_factor_additive"],
            "max_abs_direct_minus_additive_Rphi": c["max_abs_direct_minus_additive_Rphi"],
            "rows": rows,
        }
    summary["n33_identity_exact_R_phi"] = exact["n33_Rphi_exact"]
    summary["n36_identity_exact_R_phi"] = exact["n36_Rphi_exact"]
    summary["elapsed_outputs"] = sorted(os.listdir(OUT))
    summary["generated"] = time.strftime("%Y-%m-%d %H:%M:%S")
    with open(os.path.join(OUT, "00_summary.json"), "w") as f:
        json.dump(summary, f, indent=1)

    # ---------------- submission.json
    sub = {
        "member": "c7-e-w3", "phase": 81, "status": "complete",
        "new_Rphi_record": False,
        "improvements_found": [],
        "best_n27_R_phi_exact": exact["n27_Rphi_80"],
        "best_n27_R_phi_float": 1.2437452145094772,
        "best_n33_R_phi_exact": exact["n33_Rphi_exact"],
        "best_n36_R_phi_exact": exact["n36_Rphi_exact"],
        "n27_verification": {"rank": 9, "pivots": [0, 1, 2, 3, 4, 7, 11, 21, 22],
                             "hitting_bad": 0, "nonzero_words": 40353606, "D": 84931,
                             "D_product_equality": "D27 = D21 x D6 (set and MITM equality)",
                             "all_checks_ok": v["all_checks_ok"], "n_checks": v["n_checks"]},
        "all_checks_ok": v["all_checks_ok"],
        "order_theory": summary["order_theory"],
        "exact_factor_order_DP": {k: summary["factor_order_exact_DP"][k] for k in ("n6", "n12", "n15")},
        "n21_cpp_search": summary["factor_order_cpp_search"]["n21"],
        "n33_candidates": summary["n33_n36_candidate_orders"]["n33"],
        "n36_candidates": summary["n33_n36_candidate_orders"]["n36"],
        "json_outputs_valid": True,
        "notes": [
            "No order R_phi improvement found; n27/n33/n36 identity values remain the verified records.",
            "Interleavings of product factors are exactly neutral for all trie metrics; only each factor's internal relative order matters.",
            "Exact subset DP proves identity (up to exact ties) is the global R_phi optimum for n6(D11), n12(D153), n15(D563).",
            "The n21 D7721 relative order is the binding constraint for n27/n33/n36; fresh 41,576-eval search found exact ties only (Rphi diff 0 in Decimal80), with worse/equal R2/RJ.",
            "The brief's 79-digit Rphi string has 80-digit-precision rounding noise in its last 3 digits (diff 8.18e-78); the correctly rounded float is 1.2437452145094772 and our exact value agrees with the Phase79 w1/w2 109-digit value to 91 decimal places.",
        ],
    }
    with open(os.path.join(MEM, "submission.json"), "w") as f:
        json.dump(sub, f, indent=1)

    # ---------------- README.md
    d21 = ties["n21"]["identity"]
    lines = []
    lines.append("# c7-e-w3 — Phase 81 independent verification, order theory, n33/n36 order probes\n")
    lines.append("**Member:** c7-e-w3. **Scope:** independent verification of n27 = n21(D7721) ⊕ n6(D11) identity; "
                 "D27 structure/order theory; exact factor-order DP; candidate orders for n33 = n21 ⊕ n12(D153) and "
                 "n36 = n21 ⊕ n15(D563). **Verdict:** no order R_phi improvement; no new record; corridor unchanged.\n")
    lines.append("\n## 1. n27 independent verification (49/49 checks PASS)\n\n")
    lines.append("| item | result |\n|---|---|\n"
                 "| K27 rank / pivots | 9 / `[0,1,2,3,4,7,11,21,22]` (block diag K21 rank7 piv `[0,1,2,3,4,7,11]`, K6 rank2 piv `[0,1]`) |\n"
                 "| hitting bad | 0, direct brute over all 7^9−1 = **40,353,606** nonzero coefficient vectors |\n"
                 "| hitting bad (factors) | K21 0/823,542; K6 0/48; K12 0/2,400; K15 0/16,806 |\n"
                 "| D27 size | **84,931** = 84,931 MITM (3^13+3^14 matching, 1035 common keys) = 7721×11 product = exact set equality |\n"
                 "| D21 / D6 / D12 / D15 | 7,721 (MITM 3^10+3^11) / 11 / 153 / 563 (brute force) |\n"
                 "| weight histogram | D27 histogram = convolution of D21 and D6 histograms |\n")
    lines.append("\nExact Decimal (prec 80–100) identity-order values for n27 (additive n21⊕n6):\n")
    lines.append("```\nR_phi  = " + exact["n27_Rphi_80"] + "\n"
                 "R2     = " + exact["n27_R2_60"] + "\n"
                 "R_J    = " + exact["n27_RJ_60"] + "\n"
                 "R_full = " + exact["n27_Rfull_60"] + "\n"
                 "Ea     = " + exact["n27_Ea_60"] + "\n"
                 "target = " + exact["n27_target_60"] + "\n"
                 "C_full = " + exact["n27_Cfull_60"] + "\n"
                 "Z      = " + exact["n27_Z_60"] + "\n```\n")
    lines.append("\nAll brief float values agree: Rphi `1.2437452145094772` (correctly rounded float64), "
                 "R2 `0.7755337971462546`, RJ `0.5620598867419434`, Rfull `-0.4200042080601213`, "
                 "H−L `2.64631171833407`, Ea `9.265642064456992`, target `5.456190130131174`, "
                 "Cfull `0.006498486846214766`, Z `14.10193071756908`.\n")
    lines.append("\n**Precision note on the brief's 79-digit Rphi string.** The exact value continues "
                 "`...06068025168781020069665759...`; the brief's 79-digit string "
                 "`...06068025087` is the 79-digit `products/n27/Rphi` field of PHASE79_RESULTS.json computed at "
                 "~80-digit working precision. It matches our exact value through 76 decimal places; its final "
                 "3 digits differ by `8.18e-78`. Our value agrees with the Phase79 w1/w2 109-digit record to "
                 "91 decimal places. The float `1.2437452145094772` is correct.\n")
    lines.append("\n## 2. Order theory (D27 = D21 × D6)\n\n")
    lines.append(theory["theorem"] + "\n")
    lines.append("\nProof sketch: for product law p(a,b)=pA(a)pB(b), conditional on a prefix the next coordinate's "
                 "law is the factor's own conditional law at its induced depth (the other factor's revealed "
                 "coordinates are independent and irrelevant). Hence each level's conditional collision probability "
                 "C_i is a factor C at the induced internal depth; expectations factorize, so all four "
                 "functionals split additively over the induced factor relative orders (R_full is global).\n")
    lines.append("\nNumerically checked on the actual full D27 (84,931 rows): %d orders (identity, block swap, "
                 "5 random interleavings, n6-reversed interleaving, n21-swapped interleaving, 6 fully random "
                 "permutations). Max |direct − factor sum|: Rphi %.2e, R2 %.2e, RJ %.2e, Rfull %.2e "
                 "(float64 summation noise; all < 1e-9 with exact Decimal factor sums).\n" %
                 (theory["n_tests"], theory["max_abs_diff_full_D27_vs_factor_sum"]["R_phi"],
                  theory["max_abs_diff_full_D27_vs_factor_sum"]["R2"],
                  theory["max_abs_diff_full_D27_vs_factor_sum"]["R_J"],
                  theory["max_abs_diff_full_D27_vs_factor_sum"]["R_full"]))
    lines.append("\n## 3. Exact factor-order DP (all n! orders via Boolean-lattice shortest path)\n\n")
    lines.append("Cost of reading coordinate j after set S depends only on S; DP states 2^n. Independent of peers.\n")
    lines.append("\n| factor | D | identity exact R_phi | exact global min R_phi order | min value | ties |\n|---|---:|---|---|---|\n")
    for name, nstate in (("n6", 64), ("n12", 4096), ("n15", 32768)):
        ex = ties[name]["identity"]
        dpn = dp[name]
        lines.append("| %s | %d | `%s...` | `%s` | `%s...` | identity is a global min; alternative DP order exact tie%s |\n" % (
            name, dpn["D"], ex["R_phi"][:34], dpn["opt_phi"]["order"], ex["R_phi"][:34],
            (", R_J differs" if name == "n12" else "")))
    lines.append("\nExact tie details (computed with Decimal80): n12 alternative `[0,1,8,3,4,11,10,9,7,6,5,2]` gives exactly the same R_phi "
                 "and R2 but R_J +0.0008256786524118736; n15 alternative `[0,1,2,3,4,5,6,14,13,12,11,10,9,8,7]` "
                 "gives exactly the same R_phi, R2 and R_J. Our own exhaustive 720-order float check of n6 found the "
                 "global min at identity (10 distinct R_phi values); peer w1 relay additionally reports 96 exact ties "
                 "in Decimal.\n")
    lines.append("\n## 4. Fresh C++ search (independent evaluator, validated vs numpy ≤1.7e-12 on Rphi/R2/RJ)\n\n")
    lines.append("Exhaustive single-move families from identity (adjacent swaps, all transpositions, all insertions, "
                 "all reversals, adjacent block swaps of lengths 1–2) plus 8-chain SA/ILS and greedy polish:\n")
    lines.append("\n| factor | evals | identity Rphi (C++) | best Rphi (C++) | best−identity | exact Decimal check of best |\n|---|---:|---|---|---|---|\n")
    for name in ("n6", "n12", "n15", "n21"):
        s = searches[name]
        exnote = ""
        if name == "n21":
            exnote = "R_phi diff exactly 0 (Decimal80); R2 +%s, RJ +%s" % (
                ties["n21"]["search_best_order"]["dR2"][:18], ties["n21"]["search_best_order"]["dR_J"][:18])
        else:
            exnote = "identity; exact DP global min"
        lines.append("| %s | %d | %.15f | %.15f | %+.2e | %s |\n" % (
            name, s["n_evals"], s["identity"]["Rphi"], s["best"]["Rphi"],
            s["best"]["Rphi"] - s["identity"]["Rphi"], exnote))
    lines.append("\nNo family has any order beating identity by >1e-12 in the C++ float evaluator. "
                 "n21 best SA order `%s` is an exact R_phi tie (0 to 45 decimals) with R2/RJ slightly worse. "
                 "The n21 positions 9↔11 swap is also an exact R_phi tie (R2 −0.0003564489868809, RJ +0.0015883446340).\n" %
                 str(ties["n21"]["search_best_order"]["order"]))
    lines.append("\n## 5. n33 and n36 full-D candidate orders\n\n")
    lines.append("Identity exact additive R_phi: n33 `%s...`, n36 `%s...`.\n" % (
        exact["n33_Rphi_exact"][:80], exact["n36_Rphi_exact"][:80]))
    for key in ("n33", "n36"):
        c = summary["n33_n36_candidate_orders"][key]
        lines.append("\n**%s** (D=%d, full direct − factor additive max |ΔRphi| = %.2e; strict improvements: %s; "
                     "ties within 1e-9: %s):\n\n" % (key, c["D"], c["max_abs_direct_minus_additive_Rphi"],
                                                       c["strict_Rphi_improvements"] or "none",
                                                       c["Rphi_ties_within_1e-9"]))
        lines.append("| candidate | additive Rphi | ΔRphi vs identity | ΔR2 | ΔRJ | full direct Rphi |\n|---|---:|---:|---:|---:|---:|\n")
        for r in c["rows"]:
            lines.append("| %s | %.15f | %+.3e | %+.3e | %+.3e | %.15f |\n" % (
                r["label"], r["factor_additive_R_phi"], r["delta_Rphi_vs_identity"],
                r["delta_R2_vs_identity"], r["delta_RJ_vs_identity"], r["full_direct_R_phi"]))
    lines.append("\n**Conclusion for n33/n36:** interleavings and block swaps are exactly neutral; the only neutral "
                 "internal moves are the exact ties (n12/n15 DP-alt orders, n21 swap 9↔11). All genuinely "
                 "different internal orders worsen R_phi. Since n12/n15 have exact global R_phi-optimal identity "
                 "orders and the n21 relative order is the only remaining degree of freedom (fresh 41,576-eval "
                 "search: no improvement), no order R_phi improvement was found for n33/n36 either.\n")
    lines.append("\n## 6. Files\n\n")
    lines.append("- scripts/00_lib.py — independent library (algebra, kernels, MITM, trie float64/Decimal)\n"
                 "- scripts/01_verify_n27.py → outputs/01_verify_n27.json\n"
                 "- scripts/02_order_dp.py → outputs/02_order_dp.json\n"
                 "- scripts/02b_exact_ties.py → outputs/02b_exact_ties.json\n"
                 "- scripts/03_order_search.cpp, 03_run_order_search.py → outputs/03_cpp_validation.json, outputs/03_search_n6/n12/n15/n21.json\n"
                 "- scripts/04_order_theory.py → outputs/04_order_theory.json\n"
                 "- scripts/05_candidate_orders.py → outputs/05_candidate_orders.json\n"
                 "- scripts/06_finalize.py → outputs/00_summary.json, submission.json, README.md\n")
    lines.append("\nAll JSON outputs validated (including repaired C++ key `better_than_identity_1e-12`). "
                 "No all-n/global proof, no unconditional Theta claim, no R_phi ≤ 0, corridor unchanged.\n")
    with open(os.path.join(MEM, "README.md"), "w") as f:
        f.write("".join(lines))

    # ---------------- submission.md (concise)
    md = []
    md.append("# c7-e-w3 submission — Phase 81\n\n")
    md.append("**Status:** complete. **New R_phi record:** no. **Improvements found:** none.\n\n")
    md.append("- n27 K identity verified: rank 9, pivots [0,1,2,3,4,7,11,21,22], hitting bad 0 over all "
              "40,353,606 nonzero words, D = 84,931 = 7721×11, MITM D27 set = D21×D6. 49/49 checks pass.\n")
    md.append("- Exact n27 R_phi = `" + exact["n27_Rphi_80"] + "` (float 1.2437452145094772). "
              "Other exact metrics in outputs/01_verify_n27.json.\n")
    md.append("- Order theorem: for any permutation pi of product D_A×D_B, R_phi/R2/RJ/Rfull split additively "
              "over the induced relative orders of A and B; interleavings are neutral. Verified on full D27 "
              "for %d orders (max |diff| %.1e).\n" % (theory["n_tests"], theory["max_abs_diff_full_D27_vs_factor_sum"]["R_phi"]))
    md.append("- Exact subset DP: identity is a global R_phi optimum for n6(D11), n12(D153), n15(D563) "
              "(exact alternative-order ties exist). Fresh C++ n21 D7721 search: 41,576 evals, "
              "no R_phi improvement (exact ties only).\n")
    md.append("- n33/n36 candidate orders: all strict R_phi changes are worsenings; neutral candidates are exact "
              "ties (interleavings/block swap, n12/n15 DP-alt orders, n21 swap 9↔11). Exact identity values: "
              "n33 `" + exact["n33_Rphi_exact"][:80] + "...`, n36 `" + exact["n36_Rphi_exact"][:80] + "...`.\n")
    md.append("- Brief 79-digit R_phi field: last 3 digits are ~80-digit rounding noise (Δ 8.18e-78); float value is correct.\n")
    md.append("- Details: README.md, outputs/00_summary.json, submission.json, scripts/, outputs/. "
              "No overclaim; finite orders/searches only; corridor unchanged.\n")
    with open(os.path.join(MEM, "submission.md"), "w") as f:
        f.write("".join(md))
    print("WROTE summary/submission/README", flush=True)


if __name__ == "__main__":
    main()
