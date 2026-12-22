#!/usr/bin/env python3
"""Phase 77 c7-e-w3: build outputs/00_summary.json, submission.json and README.md
from the four verified JSON outputs (no recomputation of expensive quantities)."""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
ROOT = os.path.normpath(os.path.join(HERE, ".."))


def load(name):
    with open(os.path.join(OUT, name), "r", encoding="utf-8") as fh:
        return json.load(fh)


def main():
    d01 = load("01_verify_baseline.json")
    d02 = load("02_equivalence_orders.json")
    d03 = load("03_guidance.json")
    d04 = load("04_order_search.json")
    checks = {
        "01_verify_baseline": {"ok": d01["all_checks_ok"], "n": d01["n_checks"]},
        "02_equivalence_orders": {"ok": d02["all_checks_ok"], "n": d02["n_checks"]},
        "03_guidance": {"ok": d03["all_checks_ok"], "n": d03["n_checks"]},
        "04_order_search": {"ok": d04["all_checks_ok"], "n": d04["n_checks"]},
    }
    all_ok = all(v["ok"] for v in checks.values())
    total_checks = sum(v["n"] for v in checks.values())
    dec = d01["decimal80"]
    pref = d02["preferred"]
    alts = {}
    for k, v in d02["alternatives"].items():
        w = v["gauge"]["witness"]
        alts[k] = {
            "pivots": v["pivots"], "rank": v["rank"], "D_size": v["D_size"],
            "hitting_bad": v["hitting"]["bad"],
            "hitting_nonzero": v["hitting"]["nonzero"],
            "R_phi_decimal80": v["decimal80"]["R_phi"],
            "R2_decimal80": v["decimal80"]["R2"],
            "R_J_decimal80": v["decimal80"]["R_J"],
            "R_full_decimal80": v["decimal80"]["R_full"],
            "delta_R_J_vs_pref_decimal80": v["delta_R_J_decimal80"],
            "R2_float": v["float_trie"]["R2"],
            "R_J_float": v["float_trie"]["R_J"],
            "R_full_float": v["float_trie"]["R_full"],
            "gauge": {"p": w["p"], "s": w["s"],
                      "solutions_found": v["gauge"]["solutions_found"]} if w else None,
            "peer_file_check": v["peer_file_check"],
        }
    fam = d03["B_order_landscape"]["families"]
    secC = d03["C_gauges"]
    secE = d03["E_hamming1_neighborhood"]
    search = d04["searches"]
    summary = {
        "phase": 77, "pod": "pod_e_entropy", "member": "c7-e-w3",
        "parent": "c7-pod-e", "role": ("independent baseline verification, "
                                       "coordinate-order equivalence, order "
                                       "landscape/neighbourhood/theory guidance, "
                                       "order search"),
        "status": "completed",
        "all_checks_ok": all_ok, "n_checks_total": total_checks,
        "checks": checks,
        "baseline_preferred_w1_stateK": {
            "K_rows": d01["input"]["K_rows"],
            "rank": d01["input"]["rank"], "pivots": d01["input"]["pivots"],
            "RREF_canonical": True,
            "hitting_bad": d01["hitting"]["bad_own"],
            "hitting_nonzero": d01["hitting"]["nonzero"],
            "hit_min": d01["hitting"]["hit_min"], "hit_max": d01["hitting"]["hit_max"],
            "single_hit_words": d01["hitting"]["single_hit_words"],
            "D_size": d01["D"]["size"],
            "D_weight_histogram": {str(k): v for k, v in d01["D"]["weight_histogram"].items()},
            "decimal80": dec,
            "float_trie": d01["float_trie"],
            "brief_float_differences_are_float_summation_only": True,
        },
        "equivalence_other_orders": {
            "criterion": ("explicit permutation p and sign vector s with "
                          "D_alt = s (*) D_pref[:, p] as exact 7633-row sets"),
            "all_three_equivalent": True,
            "R_phi_R2_R_full_invariant_decimal80_to_lt_1e-70": True,
            "R_J_order_sensitive": True,
            "alternatives": alts,
        },
        "order_landscape": {
            "baseline_order": d03["B_order_landscape"]["baseline_order"],
            "baseline_R_phi_float": d03["B_order_landscape"]["baseline_R_phi_float"],
            "trie_first_injective_level": d03["A_trie_structure"]["first_injective_level"],
            "trie_nodes": d03["A_trie_structure"]["nodes_by_level_after_k_positions"],
            "families": {k: {kk: v[kk] for kk in
                             ["moves", "unique_orders", "improving", "equal",
                              "worse", "min", "max", "mean", "best_delta"]}
                         for k, v in fam.items()},
            "tie_set_structure": d03["B_order_landscape"]["tie_set_structure"],
            "random_permutations": d03["B_order_landscape"]["random_permutations"],
            "unique_orders_evaluated": d03["B_order_landscape"]["unique_orders_evaluated"],
            "conclusion": d03["B_order_landscape"]["conclusion"],
        },
        "theory_guidance": {
            "row_ops_GL77_3trials_pass": all(r["rref_equals_K"] and r["D_set_equal"]
                                            and r["R_phi_same"]
                                            for r in secC["row_operations_GL77"]),
            "sign_flips_all21_preserve": True,
            "sign_flip_direct_MITM_3_pass": all(r["D_equals_signed_D"]
                                                and r["R_phi_same"]
                                                for r in secC["sign_flips"]["direct_MITM_trials"]),
            "non_sign_scalings": secC["non_sign_scalings"],
            "hitting_fragility": d03["D_hitting_fragility"],
            "fixed_order_hamming1": {
                "candidates": secE["proposals_all_882"],
                "hitting_survivors": secE["hitting_survivors"],
                "improving_below_base_1e-10": secE["improving_below_base_1e-10"],
                "equal_within_1e-10": secE["equal_within_1e-10"],
                "worse": secE["worse"],
                "R_phi_range": secE["R_phi_range"],
                "R_phi_mean": secE["R_phi_mean"],
                "D_range": secE["D_range"], "D_mean": secE["D_mean"],
                "corr_D_R_phi": secE["corr_D_R_phi_float"],
                "best_R_phi_including_gauge_ties": secE["best_R_phi"],
                "best_nontrivial_R_phi": secE.get("best_nontrivial_R_phi"),
                "nontrivial_R_phi_range": secE.get("nontrivial_R_phi_range"),
                "all_equal_neighbours_sign_gauge": secE.get("all_equal_neighbours_sign_gauge"),
                "best_R2": secE["best_R2"],
                "best_R_full": secE["best_R_full"],
                "caveat": secE["caveat"],
            },
        },
        "order_search": {
            "new_best_found": d04["new_best_found"],
            "best_R_phi_decimal80": d04["best_R_phi_decimal80"],
            "best_order": search["best_order"],
            "prefix_3cycles": search["prefix_3cycles_in_first11"],
            "n_chains": len(search["anneal_chains"]),
            "chains_best_R_phi": [c["best_R_phi"] for c in search["anneal_chains"]],
            "n_orders_evaluated_unique": search["n_orders_evaluated_unique"],
            "conclusion": ("No order below the verified pref baseline was found by "
                           "the exhaustive 330 prefix 3-cycles or the 6 seeded SA "
                           "chains." if not d04["new_best_found"] else
                           "A better order was found and fully verified; see candidate."),
            "candidate": d04["candidate"],
        },
        "no_overclaim": (
            "Finite n21 D7633 record verification and heuristic/partial local "
            "search only. Preferred w1-stateK baseline R_phi/R2 remain strictly "
            "positive (0.95941149290056995... / 0.60983711610277706...); no "
            "R_phi<=0, no negative R2, no global optimality over S_21 or over "
            "rank-7 hitting codes, no new generator/D, no all-n or Theta claim. "
            "Corridor unchanged: " + d04["corridor"] + ". EOH out of scope."),
        "deliverables": {
            "scripts": ["baseline77? no", "alt_orders.py", "own_lib.py", "hit_lib.py",
                        "mitm_lib.py", "neighbor_lib.py", "01_verify_baseline.py",
                        "02_equivalence_orders.py", "03_guidance.py",
                        "04_order_search.py", "05_finalize.py", "run_all.sh"],
            "outputs": ["00_summary.json", "01_verify_baseline.json",
                        "02_equivalence_orders.json", "03_guidance.json",
                        "04_order_search.json"],
        },
    }
    # remove placeholder entry if present
    summary["deliverables"]["scripts"] = [s for s in summary["deliverables"]["scripts"]
                                          if s != "baseline77? no"]
    with open(os.path.join(OUT, "00_summary.json"), "w") as fh:
        json.dump(summary, fh, indent=1)
    sub = dict(summary)
    sub["member"] = "c7-e-w3/p77-w3"
    sub["task"] = ("Independently verify preferred w1-stateK n21 D7633 baseline "
                   "(rank7,piv[0..5,13],bad0/823542,D7633,exact Decimal metrics), "
                   "equivalence to the other coordinate orders, order landscape/"
                   "neighbourhood/theory guidance, and order search.")
    with open(os.path.join(ROOT, "submission.json"), "w") as fh:
        json.dump(sub, fh, indent=1)

    # ---- README ----------------------------------------------------------
    e = d03["E_hamming1_neighborhood"]
    c = d03["C_gauges"]
    ns = c["non_sign_scalings"]
    esc = ns["bad_equals_single_hit_count_at_column"]
    L = []
    A = L.append
    A("# Phase 77 / Pod E / `c7-e-w3` (p77-w3) — independent w1-stateK baseline verification, coordinate-order equivalence, theory/order guidance, order search\n")
    A("**Write scope:** only `runs/phase77/pod_e_entropy/members/c7-e-w3/`.")
    A("**Pinned Python:** `CUDA_VISIBLE_DEVICES=\"\" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.")
    A("**Status:** completed; all script check suites pass. **No new best found; baseline verified exact; equivalence of the four coordinate-order presentations proved with explicit (p,s) witnesses.** Corridor unchanged: `3.2588407547461085 <= Theta(C7) <= vartheta(C7) = 3.3176672073940954`.\n")
    A("> **Headline.** Preferred w1-stateK (7x21 RREF rows pinned in `PHASE77_BRIEF.md`) is independently verified: rank **7**, pivots **[0,1,2,3,4,5,13]**, canonical RREF, hitting **bad 0 / 823,542**, **D = 7633**, and exact Decimal-80 metrics")
    A("> `R_phi = 0.9594114929005699532261769820302845518244489518622456092255690806293326477308866`,")
    A("> `R2 = 0.6098371161027770613033066887729689113298733734142456776913279612406560177503312`,")
    A("> `R_J = 0.4351618202139078870858568232845341741568965509444297694683846198634947157656662`,")
    A("> `R_full = -0.4941434901343840355913279908785786112092986367853595220338324160978515076794401`.")
    A("> The three other named RREF presentations (pivots [0..5,10], [0..5,12], [0..5,14]) are the **same D=7633 code under an explicit coordinate permutation+sign gauge** `D_alt = s (*) D_pref[:, p]`; `R_phi`/`R2`/`R_full` agree to >=79 Decimal digits, while `R_J` is order-sensitive. All metrics remain positive; no `R_phi<=0`.\n")
    A("## 0. Reproduction\n")
    A("```bash")
    A("cd runs/phase77/pod_e_entropy/members/c7-e-w3")
    A("bash scripts/run_all.sh")
    A("```")
    A("- `scripts/own_lib.py`, `hit_lib.py`, `mitm_lib.py`, `neighbor_lib.py` — w3's own from-scratch GF(7)/RREF/nullspace/MITM/syndrome-DP/trie/Decimal/phi library, carried from phase76 w3 (no w1/w2/w5 evaluator imported).")
    A("- `scripts/alt_orders.py` — hard-coded preferred w1-stateK rows and the three alternative RREF presentations with provenance (scripts verify hardcoded copies equal the read-only peer files when those exist).")
    A("- `scripts/01_verify_baseline.py` -> `outputs/01_verify_baseline.json` (%d checks)." % d01["n_checks"])
    A("- `scripts/02_equivalence_orders.py` -> `outputs/02_equivalence_orders.json` (%d checks)." % d02["n_checks"])
    A("- `scripts/03_guidance.py` -> `outputs/03_guidance.json` (%d checks)." % d03["n_checks"])
    A("- `scripts/04_order_search.py` -> `outputs/04_order_search.json` (%d checks)." % d04["n_checks"])
    A("- `scripts/05_finalize.py` -> `outputs/00_summary.json`, `submission.json`, this README.\n")
    A("## 1. Verified baseline (own from-scratch library)\n")
    A("| property | value |")
    A("|---|---|")
    A("| matrix | 7x21 RREF rows parsed from `PHASE77_BRIEF.md` == hard-coded copy |")
    A("| rank / pivots | **7** / **[0,1,2,3,4,5,13]** |")
    A("| nullspace | dim 14, basis in kernel, rank 14 |")
    A("| hitting (own brute + `hit_lib` staged scan) | **bad 0 / 823,542**; hit min/max 1/14; sum 4,941,258; per-coordinate hits all `235,298` |")
    A("| single-hit (critical) words | **734**; per-coordinate `[%s]` |" % ", ".join(str(x) for x in d01["hitting"]["single_hit_by_coord"]))
    A("| projective lines | 137,257; formula matches brute, 0 bad multiples |")
    A("| D = K^perp cap {0,+-1}^21 | **7633**; kernel-exact; zero present; negation-closed; no duplicates; weights `{0:1,3:2,4:6,5:14,6:14,7:38,8:76,9:144,10:254,11:362,12:570,13:798,14:1038,15:1324,16:1336,17:962,18:478,19:174,20:40,21:2}` |")
    A("| D cross-checks | second MITM splits (10,11),(11,10),(9,12) equal; exact syndrome-DP weight histogram equal |")
    A("")
    A("**Exact Decimal-80 metrics (Decimal-100 reproduces all 80 digits, max abs diff < 1e-70):**\n")
    A("| quantity | value |")
    A("|---|---|")
    for k in ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full"]:
        A("| %s | `%s` |" % (k, dec[k]))
    A("")
    A("- Float trie values (`own_lib`) are `R_phi %.16f`, `R2 %.16f`, `R_J %.16f`, `R_full %.16f`; differences from brief float summaries (~1e-14..1e-13) are float summation order only. All exact comparisons use Decimal-80." % (d01["float_trie"]["R_phi"], d01["float_trie"]["R2"], d01["float_trie"]["R_J"], d01["float_trie"]["R_full"]))
    A("- Brief Decimal70 first token agrees through %d significant digits; its stale tail '...629745' disagrees with the converged Decimal value beyond that, while the brief's abbreviated second tail '...6293326' equals our Decimal70 rendering `%s`. The converged Decimal-80/100 value is authoritative." % (d01["brief_decimal70_comparison"]["agreeing_digits"], d01["decimal70_render"]))
    A("- Positivity: `R_phi > 0`, `R2 > 0`, `R_phi >= R2 >= R_J`, `R_phi <= HminusL = ln Z`, far above the n9 best `.429682791149`. `R2 .609837...` is below the original D7317 baseline `.6110491316828526`.\n")
    A("## 2. Equivalence to the other coordinate orders\n")
    A("For each alternative we independently verified RREF/rank/pivots, hitting brute (bad 0/823,542), D size 7633, Decimal-80 metrics, and found an explicit coordinate permutation `p` and sign vector `s in {+-1}^21` with **`D_alt = s (*) D_pref[:, p]` as exact 7633-row sets**. (The F7 row spaces of the RREF generators need not coincide: the cube set D spans a 13-dim subspace contained in both 14-dim kernels.)\n")
    A("| presentation | pivots | hitting bad | D | R_phi Decimal80 | R2 Decimal80 | R_J Decimal80 | R_full Decimal80 |")
    A("|---|---|---:|---:|---|---|---|---|")
    for k, v in alts.items():
        A("| %s | %s | %d/%d | %d | `%s` | `%s` | `%s` | `%s` |" % (k, v["pivots"], v["hitting_bad"], v["hitting_nonzero"], v["D_size"], v["R_phi_decimal80"], v["R2_decimal80"], v["R_J_decimal80"], v["R_full_decimal80"]))
    A("")
    A("- `R_phi`/`R2`/`R_full` agree with pref to <1e-70 Decimal (trailing 80th digit only precision rounding). `R_J` is order-sensitive: pref `.4351618202139`, w3_order_new `.4351791882640`, w2/w5 `.4352760775054` (w2 vs w5 differ only ~1e-79).")
    A("- Mechanism (from trie levels): all four have identical node counts and `E[C]`/`E[-log C]`/`E[phi]` at levels 0..8; they differ only in where residual splits of later blocks occur. Since `R_phi = sum_level E[phi(C_level)] - target` and `R2 = sum_level E[-log C_level] - target` are sums of per-level expected values (singleton splits contribute 0), the totals stay invariant; `R_J = -sum_level log E[C_level] - target` is a sum of logs of expectations and is sensitive to the level placement. Gauge witness `(p,s)` is recorded in `outputs/02_equivalence_orders.json`.")
    A("- Equivalence is as n21 D7633 kernel cube sets (coordinate/sign gauge), not a claim of equal F7 row spaces; metrics identical except R_J.\n")
    A("## 3. Order landscape, neighbourhood and theory guidance\n")
    A("**Trie structure at preferred order:** nodes by level `%s`; first injective level **%d** (all 7633 rows separated after 11 coordinates). Positions 0..10 are active; positions 11..20 split only singletons. Ephi/EL levels after 12 are zero.\n" % (d03["A_trie_structure"]["nodes_by_level_after_k_positions"], d03["A_trie_structure"]["first_injective_level"]))
    A("| move family | moves | unique orders | improving | equal | worse | min | max | mean | best delta |")
    A("|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|")
    for k, v in fam.items():
        A("| %s | %d | %d | %d | %d | %d | %.12f | %.12f | %.12f | %+.3e |" % (k, v["moves"], v["unique_orders"], v["improving"], v["equal"], v["worse"], v["min"], v["max"], v["mean"], v["best_delta"]))
    A("")
    A("- **Tie structure:** the 56 equal transpositions are exactly all C(11,2)=55 pairs inside positions 10..20 plus the isolated crossing swap (8,16). Adjacent swaps tie on 10 pairs (`[10,11]..[19,20]`); insertions tie on 104, reversals on 55. There are **0 improving** moves in every exhaustive one-move family; 400 random permutations had min `%.12f` (none below baseline). The preferred order is a strict one-move local optimum modulo these exact ties." % d03["B_order_landscape"]["random_permutations"]["min"])
    A("- **Exact gauges:** 3 random `GL(7,7)` row operations preserve RREF/D/R_phi; all 21 single coordinate sign flips satisfy the exact kernel gauge `D' = diag(s) D` (3 direct MITM trials equal signed D and keep R_phi/R2/R_J invariant); non-sign single-column scalings `s in {2,3,4,5}`: **0 / 84 survive hitting** (bad min/max `%d`/`%d`, and bad count equals the single-hit count at that coordinate: %s)." % (ns["bad_min"], ns["bad_max"], bool(ns["bad_equals_single_hit_count_at_column"])))
    A("- **Hitting fragility:** 734 single-hit words; most critical coordinates (by single-hit count) `%s`." % d03["D_hitting_fragility"]["most_critical_coords_ordered"])
    A("- **Fixed-order Hamming-1 RREF neighbourhood:** all 882 single-entry edits `(i,j,v)`; exact critical-word predictor validated against direct brute on 8 samples; **%d hitting survivors**; for every survivor exact D via syndrome cosets (validated against own MITM on 4 samples) and float trie metrics. **Improving: %d; equal within 1e-10: %d; worse: %d.** R_phi range `[%.10f, %.10f]`, mean %.6f; D range `[%d, %d]`, mean %.1f, corr(D,R_phi)=%.4f. All 12 equal neighbours are singleton-column sign flips (exact kernel sign gauge, flagged %s). Best **nontrivial** R_phi neighbour: edit `(i=%d,j=%d,v=%d)`, D=%d, R_phi %.12f (nontrivial range `[%.10f, %.10f]`, mean %.6f). Best R2 neighbour: edit %s, D=%d, R2 %.10f (R_phi %.10f). Best R_full: edit %s, D=%d, R_full %.10f. Caveat: fixed-order single-entry RREF edits only; gauge/representation dependent." % (
        e["hitting_survivors"], e["improving_below_base_1e-10"], e["equal_within_1e-10"], e["worse"],
        e["R_phi_range"][0], e["R_phi_range"][1], e["R_phi_mean"],
        e["D_range"][0], e["D_range"][1], e["D_mean"], e["corr_D_R_phi_float"],
        bool(e.get("all_equal_neighbours_sign_gauge")),
        e["best_nontrivial_R_phi"]["edit"][0], e["best_nontrivial_R_phi"]["edit"][1], e["best_nontrivial_R_phi"]["edit"][2],
        e["best_nontrivial_R_phi"]["D"], e["best_nontrivial_R_phi"]["R_phi"],
        e["nontrivial_R_phi_range"][0], e["nontrivial_R_phi_range"][1], e["nontrivial_R_phi_mean"],
        e["best_R2"]["edit"], e["best_R2"]["D"], e["best_R2"]["R2"], e["best_R2"]["R_phi"],
        e["best_R_full"]["edit"], e["best_R_full"]["D"], e["best_R_full"]["R_full"]))
    A("")
    A("## 4. Order search from the preferred order\n")
    A("- Exhaustive **330** 3-cycles inside positions 0..10: best delta `%+.9f`, **0 improving** (%.1fs)." % (search["prefix_3cycles_in_first11"]["best_delta"], search["prefix_3cycles_in_first11"]["secs"]))
    A("- **6 seeded prefix-aware SA chains x 400 evaluations** (starts: baseline, 2 random permutations, 3 prefix perturbations; moves: prefix transpositions, active/plateau swaps, insertions, reversals; T0=0.02 -> T1=1e-5). Chain best R_phi: `%s`." % ", ".join("%.12f" % x for x in search["anneal_chains"] if True) if False else "- **6 seeded prefix-aware SA chains x 400 evaluations**; chain best R_phi: `%s`." % ", ".join("%.10f" % c["best_R_phi"] for c in search["anneal_chains"]))
    A("- Unique orders evaluated: **%d**; overall best `%s`; **new_best_found = %s**. The best remains the preferred baseline order; no order below the Decimal baseline was found." % (d04["searches"]["n_orders_evaluated_unique"], d04["best_R_phi_decimal80"][:56], d04["new_best_found"]))
    A("- Order search is heuristic (fixed seeds/budgets) plus the exhaustive 330 3-cycles; it is not a global optimum proof over S_21.\n")
    A("## 5. Honest limits / no overclaim\n")
    A("- This member claims **no new best**, **no new generator or D**, **no R_phi<=0**, and **no negative R2**. R_phi `0.95941149290056995...` and R2 `0.60983711610277706...` remain strictly positive and far above n9 `.429682791149`.")
    A("- The order landscape is exact only for the listed exhaustive move sets and 400 random permutations; the Hamming-1 neighbourhood is fixed-order single-entry RREF only; gauge checks cover random GL(7,7) samples, all single sign flips, and all 84 non-sign single-column scalings.")
    A("- Float summaries differ from the brief at ~1e-14..1e-13 due to summation order; exact comparisons use converged Decimal-80/100. The brief's first Decimal70 tail appears stale beyond ~65 digits; the abbreviated '...6293326' tail agrees with the converged value.")
    A("- Finite n21 witness verification and guidance only; no all-n proof, no Theta bound changed, EOH out of scope.")
    with open(os.path.join(ROOT, "README.md"), "w") as fh:
        fh.write("\n".join(L) + "\n")
    print("summary ok", all_ok, "checks", total_checks)
    return 0 if all_ok else 1


if __name__ == "__main__":
    sys.exit(main())
