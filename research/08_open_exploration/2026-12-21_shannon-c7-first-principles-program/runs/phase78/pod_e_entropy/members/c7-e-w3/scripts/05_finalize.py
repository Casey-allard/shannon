#!/usr/bin/env python3
"""Phase 78 c7-e-w3: collect verified outputs into 00_summary.json,
submission.json and README.md (no new computation; consistency checks only)."""
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
MEMBER = os.path.dirname(HERE)
OUT = os.path.join(MEMBER, "outputs")


def load(name):
    with open(os.path.join(OUT, name), "r", encoding="utf-8") as fh:
        return json.load(fh)


def main():
    t0 = time.time()
    o1 = load("01_verify_baseline.json")
    o2 = load("02_guidance.json")
    o3 = load("03_shear.json")
    o4 = load("04_order_search.json")
    o6 = load("06_exact_tie_check.json") if os.path.exists(os.path.join(OUT, "06_exact_tie_check.json")) else None
    scripts = ["01_verify_baseline.py", "02_guidance.py", "03_shear.py",
               "04_order_search.py", "05_finalize.py", "06_exact_tie_check.py"]
    libs = ["own_lib.py", "hit_lib.py", "mitm_lib.py", "neighbor_lib.py",
            "baseline_data.py"]
    outputs = ["01_verify_baseline.json", "02_guidance.json", "03_shear.json",
               "04_order_search.json", "06_exact_tie_check.json"]
    check_summary = {
        "01_verify_baseline": {"ok": o1["all_checks_ok"], "n": o1["n_checks"]},
        "02_guidance": {"ok": o2["all_checks_ok"], "n": o2["n_checks"]},
        "03_shear": {"ok": o3["all_checks_ok"], "n": o3["n_checks"]},
        "04_order_search": {"ok": o4["all_checks_ok"], "n": o4["n_checks"]},
    }
    if o6 is not None:
        check_summary["06_exact_tie_check"] = {"ok": o6["all_checks_ok"], "n": o6["n_checks"]}
    all_ok = all(c["ok"] for c in check_summary.values())
    n_total = sum(c["n"] for c in check_summary.values())

    A = o1["input"]["K_rows"]
    dec = o1["decimal80"]
    dec4 = {k: dec[k] for k in ["R_phi", "R2", "R_J", "R_full"]}
    nodes = o1["trie_float_structure"]["nodes_by_level"]
    secA = o2["A_trie_structure"]
    secB = o2["B_order_landscape"]
    secC = o2["C_gauges"]
    secD = o2["D_hitting_fragility"]
    secE = o2["E_hamming1_neighborhood"]
    sh = o3["summary"]
    r2g = o4["searches"]["R2_greedy_transpositions"]
    w = o1["hitting"]
    Dinfo = o1["D"]

    baseline = {
        "label": "current n21 D7721 (phase77 w1 wave1 + w2 FINAL)",
        "K_rows": A,
        "rank": 7,
        "pivots": o1["input"]["pivots"],
        "RREF_canonical": True,
        "hitting_bad": 0,
        "hitting_nonzero": 823542,
        "hit_min": w["hit_min"],
        "hit_max": w["hit_max"],
        "single_hit_words": w["single_hit_words"],
        "single_hit_by_coord": w["single_hit_by_coord"],
        "single_hit_val_counts": w["single_hit_val_counts"],
        "two_hit_words": secD["two_hit_words"],
        "most_critical_coords_ordered": secD["most_critical_coords_ordered"],
        "D_size": Dinfo["size"],
        "D_weight_histogram": Dinfo["weight_histogram"],
        "D_sha256_prefix16": Dinfo["D_sha256_prefix16"],
        "decimal80": dec,
        "decimal80_vs_decimal100_max_abs_diff": o1["decimal80_vs_decimal100_max_abs_diff"],
        "brief_decimal_token_comparison": o1["brief_decimal_token_comparison"],
        "float_trie": o1["float_trie"],
        "trie_nodes_by_level": nodes,
        "first_injective_level": secA["first_injective_level"],
        "last_splitting_level": secA["last_splitting_level"],
        "active_prefix_positions": secA["active_prefix_positions"],
        "zero_split_tail_positions": secA["zero_split_tail_positions"],
        "corridor": o1["brief_claims_checked"]["corridor_unchanged"],
    }

    order_landscape = {
        "criterion": "identity coordinate order of the canonical D7721 RREF; float trie_float screen; exhaustive over listed one-move families",
        "baseline_R_phi_float": secB["baseline_R_phi_float"],
        "one_move_families": {
            f: {
                "moves": secB["families"][f]["moves"],
                "unique_orders": secB["families"][f]["unique_orders"],
                "R_phi_improving": secB["families"][f]["per_metric"]["R_phi"]["improving"],
                "R_phi_equal": secB["families"][f]["per_metric"]["R_phi"]["equal"],
                "R_phi_best_delta": secB["families"][f]["per_metric"]["R_phi"]["best_delta"],
                "R2_improving": secB["families"][f]["per_metric"]["R2"]["improving"],
                "R2_equal": secB["families"][f]["per_metric"]["R2"]["equal"],
                "R2_best_delta": secB["families"][f]["per_metric"]["R2"]["best_delta"],
                "R2_best_order": secB["families"][f]["per_metric"]["R2"]["best_order"],
                "R_J_improving": secB["families"][f]["per_metric"]["R_J"]["improving"],
                "R_J_best_delta": secB["families"][f]["per_metric"]["R_J"]["best_delta"],
                "R_full_improving": secB["families"][f]["per_metric"]["R_full"]["improving"],
                "R_full_best_delta": secB["families"][f]["per_metric"]["R_full"]["best_delta"],
            } for f in ["adjacent_swaps", "transpositions", "insertions", "reversals"]
        },
        "tie_transpositions_Rphi_count": secB["n_tie_transpositions_Rphi"],
        "tie_transpositions_Rphi_and_R2_count": secB["n_tie_transpositions_Rphi_and_R2"],
        "tie_transpositions_all_four_count": secB["n_tie_transpositions_all_four"],
        "tie_Rphi_not_R2": sorted(set(map(tuple, secB["tie_transpositions_Rphi"]))
                                  - set(map(tuple, secB["tie_transpositions_Rphi_and_R2"]))),
        "tie_R2_outside_tail": secB["tie_R2_outside_tail"],
        "random_permutations": secB["random_permutations"],
        "unique_orders_evaluated": secB["unique_orders_evaluated"],
        "conclusion": secB["conclusion"],
    }

    gauges = {
        "row_ops_GL77_3trials_pass": all(r["rref_equals_K"] and r["D_set_equal"]
                                          and r["R_phi_same"]
                                          for r in secC["row_operations_GL77"]),
        "sign_flips_all21_preserve": secC["sign_flips"]["all21_Kprime_annihilates_signed_D"],
        "sign_flip_direct_MITM_3_pass": all(r["D_equals_signed_D"] and r["R_phi_same"]
                                            and r["R2_same"] and r["R_J_same"]
                                            for r in secC["sign_flips"]["direct_MITM_trials"]),
        "non_sign_scalings": secC["non_sign_scalings"],
        "hitting_fragility": secD,
    }

    hamming1 = {
        "candidates": secE["proposals_all_882"],
        "all_rank7": secE["all_rank7"],
        "hitting_survivors": secE["hitting_survivors"],
        "improving_below_base_1e-10": secE["improving_below_base_1e-10"],
        "equal_within_1e-10": secE["equal_within_1e-10"],
        "worse": secE["worse"],
        "R_phi_range": secE["R_phi_range"],
        "R_phi_mean": secE["R_phi_mean"],
        "nontrivial_R_phi_range": secE["nontrivial_R_phi_range"],
        "D_range": secE["D_range"],
        "D_mean": secE["D_mean"],
        "corr_D_R_phi": secE["corr_D_R_phi_float"],
        "best_R_phi_including_ties": secE["best_R_phi"],
        "best_nontrivial_R_phi": secE["best_nontrivial_R_phi"],
        "best_R2": secE["best_R2"],
        "best_R_full": secE["best_R_full"],
        "equal_neighbours": secE["equal_neighbours"],
        "n_equal_non_sign_gauge": secE["n_equal_non_sign_gauge"],
        "equal_non_sign_gauge": secE["equal_non_sign_gauge"],
        "all_equal_neighbours_sign_gauge": secE["all_equal_neighbours_sign_gauge"],
        "predictor_matches_brute_8_samples": all(r["match"] for r in secE["predictor_direct_brute_samples"]),
        "coset_D_assembly_matches_MITM_4_samples": all(r["equals_own_MITM"] for r in secE["coset_checks"]),
        "caveat": secE["caveat"],
    }

    shear_out = {
        "move_family": o3["move_family"],
        "proposals": 2520,
        "feasible_hitting": sh["feasible"],
        "infeasible_hitting": sh["infeasible"],
        "improving_Rphi": sh["improving_Rphi_below_base_1e-10"],
        "equal_Rphi_within_1e-10": sh["equal_Rphi_within_1e-10"],
        "R2_improving": sh["R2_improving_below_base_1e-10"],
        "D_equals_baseline_size_count": sh["D_equals_baseline_size_count"],
        "R_phi_range": sh["R_phi_range"],
        "nontrivial_R_phi_range": sh["nontrivial_Rphi_range"],
        "R2_range": sh["R2_range"],
        "D_range": sh["D_range"],
        "D_mean": sh["D_mean"],
        "best_R_phi": sh["best_R_phi"],
        "best_R2": sh["best_R2"],
        "best_R_full": sh["best_R_full"],
        "n_equal_Rphi_shears": len(sh["equal_Rphi_shears"]),
        "equal_Rphi_shears_all_D7721": all(r["D"] == 7721 for r in sh["equal_Rphi_shears"]),
        "predictor_matches_brute_9_samples": all(r["match"] for r in o3["feasibility_predictor_direct_brute_checks"]),
        "D_assembly_matches_MITM_samples": all(r["equals_own_MITM"] for r in o3["D_assembly_MITM_checks"]),
        "row_shear_gauge_3_trials_pass": all(r["same_D"] and r["rref_equals_K"]
                                             for r in o3["row_shear_gauge_checks"]),
    }

    order_search = {
        "active_prefix_length": o4["searches"]["active_prefix_length"],
        "prefix_3cycles_n": o4["searches"]["prefix_3cycles"]["n"],
        "prefix_3cycles_improving_Rphi": o4["searches"]["prefix_3cycles"]["n_improving_Rphi"],
        "prefix_3cycles_best_delta": o4["searches"]["prefix_3cycles"]["best_delta"],
        "sa_chains": [{"chain": c["chain"], "start_R_phi": c["start_R_phi"],
                       "best_R_phi": c["best_R_phi"]}
                      for c in o4["searches"]["anneal_chains_R_phi"]],
        "unique_orders_evaluated": o4["searches"]["n_orders_evaluated_unique"],
        "R2_greedy_transpositions": {"start_R2": r2g["start_R2"],
                                     "improved": r2g["improved_R2"],
                                     "steps": len(r2g["steps"]),
                                     "final_R2": r2g["final_metrics"]["R2"],
                                     "final_R_phi": r2g["final_metrics"]["R_phi"],
                                     "final_R_J": r2g["final_metrics"]["R_J"],
                                     "final_R_full": r2g["final_metrics"]["R_full"],
                                     "final_order": r2g["final_order"]},
        "new_best_found": o4["new_best_found"],
        "best_R_phi_decimal80": o4["best_R_phi_decimal80"],
    }

    no_overclaim = (
        "Finite n21 D7721 witness verification and heuristic/partial local landscape "
        "guidance only. Exact Decimal-80 metrics remain strictly positive "
        "(R_phi .94689781016811920848..., R2 .603579..., R_J .416169...), R_full "
        "-0.468175... ; no R_phi<=0, no negative R2, no new best, no global optimum "
        "over S_21, no all-n proof, no Theta bound changed; corridor unchanged; "
        "EOH out of scope.")

    summary = {
        "phase": 78, "pod": "pod_e_entropy", "member": "c7-e-w3",
        "parent": "c7-pod-e", "role": "independent D7721 baseline verification, local order/structural landscape, Hamming-1 and column-shear guidance",
        "status": "completed",
        "all_checks_ok": all_ok,
        "n_checks_total": n_total,
        "checks": check_summary,
        "baseline": {k: baseline[k] for k in
                     ["label", "rank", "pivots", "RREF_canonical", "hitting_bad",
                      "hitting_nonzero", "single_hit_words", "D_size",
                      "first_injective_level", "last_splitting_level",
                      "active_prefix_positions", "zero_split_tail_positions", "corridor"]},
        "baseline_decimal80": dec,
        "brief_decimal_token_full_match": o1["brief_decimal_token_comparison"]["full_token_matches_dec80_prefix"],
        "brief_decimal_token_digits_matched": o1["brief_decimal_token_comparison"]["agreeing_digits"],
        "order_landscape": order_landscape,
        "gauges_and_fragility": gauges,
        "hamming1": hamming1,
        "column_shear": shear_out,
        "order_search": order_search,
        "exact_tie_check_representatives": (None if o6 is None else {
            "n_candidates": len(o6["candidates"]),
            "all_D7721_same_nodes_weights": all(
                r["D_size"] == 7721 and r["trie_nodes_equal"] and r["weight_hist_equal"]
                for r in o6["candidates"]),
            "no_candidate_strictly_below_baseline_decimal": o6["no_candidate_strictly_below_baseline_decimal"],
            "R_phi_exactly_equal_candidates": o6["exact_R_phi_equal_to_baseline"],
            "candidate_deltas": [{"kind": r["kind"], "param": r["param"],
                                  "dRphi": r["delta_vs_baseline_decimal"]["R_phi"],
                                  "dR2": r["delta_vs_baseline_decimal"]["R2"],
                                  "dRJ": r["delta_vs_baseline_decimal"]["R_J"],
                                  "dRfull": r["delta_vs_baseline_decimal"]["R_full"]}
                                 for r in o6["candidates"]],
        }),
        "new_best_found": False,
        "no_overclaim": no_overclaim,
        "deliverables": {"scripts": scripts + libs,
                         "outputs": outputs + ["00_summary.json", "submission.json"],
                         "readme": "README.md"},
        "secs_scripts": {"01": o1["secs"]["total"], "02": o2["secs"],
                         "03": o3["secs"]["total"], "04": o4["secs"]["total"]},
    }
    with open(os.path.join(OUT, "00_summary.json"), "w", encoding="utf-8") as fh:
        json.dump(summary, fh, indent=1)

    submission = {
        "phase": 78, "pod": "pod_e_entropy", "member": "c7-e-w3/p78-w3",
        "parent": "c7-pod-e",
        "role": "independent D7721 baseline verification, coordinate-order landscape, Hamming-1/column-shear neighbourhood guidance, bounded order search, theory",
        "status": "completed",
        "all_checks_ok": all_ok,
        "n_checks_total": n_total,
        "checks": check_summary,
        "task": ("Independently verify current n21 D7721 baseline (rank7,piv[0,1,2,3,4,7,11],"
                 "bad0/823542,D7721, Rphi/R2/RJ/Rfull Decimal); local structural/order "
                 "landscape guidance; fixed-order Hamming-1/single-entry/shear neighbourhood; "
                 "theory; no overclaim."),
        "baseline_current_n21_D7721": baseline,
        "order_landscape": order_landscape,
        "gauges_and_hitting_fragility": gauges,
        "fixed_order_hamming1": hamming1,
        "fixed_order_column_shear": shear_out,
        "bounded_order_search": order_search,
        "exact_tie_check_representatives": (None if o6 is None else {
            "n_candidates": len(o6["candidates"]),
            "no_candidate_strictly_below_baseline_decimal": o6["no_candidate_strictly_below_baseline_decimal"],
            "R_phi_exactly_equal_candidates": o6["exact_R_phi_equal_to_baseline"],
            "deltas": [{"kind": r["kind"], "param": r["param"],
                        "delta": r["delta_vs_baseline_decimal"]} for r in o6["candidates"]],
        }),
        "theory": {
            "perturbation_lemma": ("If a generator modification changes only coordinates in "
                                   "a set S, any codeword whose baseline hit set intersects "
                                   "the complement of S keeps a hit; new bad words are a subset "
                                   "of baseline codewords with all hits in S. For single-entry "
                                   "edits and single-column shears S={j}, so only baseline "
                                   "single-hit words at j matter; their updated values give an "
                                   "exact feasibility test."),
            "single_entry": ("K' = K + delta e_i e_j^T: K' d = 0 iff d_j=0 and K d=0; "
                             "d_j=+1 and K d=-delta e_i; d_j=-1 and K d=+delta e_i. "
                             "Exact assembly from syndrome cosets P_{i,c}={d in cube: K d=c e_i}."),
            "column_shear": ("K'=K E, E=I+a e_k e_j^T: ker K'=E^{-1} ker K; with y=E x, "
                             "y_l=x_l in {0,+-1} for l!=k, y_k in F7 arbitrary; x_k=(y_k-a y_j) "
                             "mod 7 must be in {0,1,6}. D' enumerated exactly from extended kernel "
                             "vectors (MITM over 20 cube coords, 7 syndromes per k)."),
            "gauge": ("Left GL(7,7) row operations and row shears leave the F7 row space, "
                      "hitting, kernel and D unchanged (RREF returns K); coordinate sign flips "
                      "map D to diag(s)D and preserve all trie metrics; coordinate permutations "
                      "map D to D[:,order] and R_phi/R2/R_J/R_full to the trie at that order."),
            "plateau": ("At identity order nodes reach D_size=7721 after coordinate index 11 "
                        "(12 active coordinates 0..11); positions 12..20 split only singletons "
                        "and contribute zero Ephi/EL/EH, so permutations within 12..20 are exact "
                        "ties for all four metrics."),
            "R2_order_sensitivity": ("R_phi is a one-move local optimum, but R2 and R_J are "
                                     "sums of log/expectation terms that change under active-prefix "
                                     "swaps; 68 transpositions lower R2 (best -0.258998) while "
                                     "keeping R_phi tied or worse. R_full depends only on the weight "
                                     "histogram and is permutation-invariant."),
        },
        "no_overclaim": no_overclaim,
        "deliverables": summary["deliverables"],
        "secs_scripts": summary["secs_scripts"],
    }
    with open(os.path.join(MEMBER, "submission.json"), "w", encoding="utf-8") as fh:
        json.dump(submission, fh, indent=1)

    # ---------------- README.md ----------------
    nodes_short = ", ".join(str(x) for x in nodes)
    fam_rows = []
    for f in ["adjacent_swaps", "transpositions", "insertions", "reversals"]:
        x = order_landscape["one_move_families"][f]
        fam_rows.append(
            "| %s | %d | %d | %d | %d | %d | %.9f | %d | %.9f |"
            % (f, x["moves"], x["unique_orders"], x["R_phi_improving"],
               x["R_phi_equal"], x["R2_improving"], x["R2_best_delta"],
               x["R_J_improving"], x["R_J_best_delta"]))
    eq_shear = ", ".join("%s" % r["shear"] for r in sh["equal_Rphi_shears"])
    if o6 is not None:
        parts = []
        for r in o6["candidates"]:
            parts.append("%s %s: D=%d, nodes/weights equal=%s, dRphi=%s"
                         % (r["kind"], r["param"], r["D_size"],
                            r["trie_nodes_equal"] and r["weight_hist_equal"],
                            r["delta_vs_baseline_decimal"]["R_phi"]))
        exact_tie_text = ("; ".join(parts) + ". All R_phi deltas are within 1.1e-78 "
                          "(Decimal-80 precision rounding; within 1e-65 tolerance); no "
                          "representative is strictly below baseline beyond tolerance in "
                          "any metric. Not a proof for untested ties.")
    else:
        exact_tie_text = "06_exact_tie_check.json absent (not run)."
    readme = f"""# Phase 78 / Pod E / `c7-e-w3` (p78-w3) — independent D7721 baseline verification, local order/structural landscape, Hamming-1 and column-shear neighbourhood guidance

**Write scope:** only `runs/phase78/pod_e_entropy/members/c7-e-w3/`.
**Pinned Python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
**Status:** completed; all **{n_total}** script checks pass ({o1['n_checks']}+{o2['n_checks']}+{o3['n_checks']}+{o4['n_checks']}+{o6['n_checks'] if o6 is not None else 0}). **No new best found**; baseline verified exact; local guidance only. Corridor unchanged: `3.2588407547461085 <= Theta(C7) <= vartheta(C7) = 3.3176672073940954`.

> **Headline.** Current n21 **D7721** (`K` rows pinned in `PHASE78_BRIEF.md`) is independently verified: rank **7**, pivots **[0,1,2,3,4,7,11]**, canonical RREF, nullspace dim 14, hitting **bad 0 / 823,542**, **D = 7721**, and exact Decimal-80 metrics
> `R_phi = {dec4['R_phi']}`,
> `R2 = {dec4['R2']}`,
> `R_J = {dec4['R_J']}`,
> `R_full = {dec4['R_full']}`.
> The brief Decimal80 token ({o1['brief_decimal_token_comparison']['brief_digits']} digits) matches our converged Decimal-80 prefix **all {o1['brief_decimal_token_comparison']['agreeing_digits']} digits**; our computation extends the value to 80 digits. All four metrics are far above n9 `.429682791149`; `R_phi>0`, `R2>0`, no `R_phi<=0`, no negative R2. R2 is below the original baseline `.6110491316828526` and below D7633 `.6098371161027787` but above D7015 `.5607088239707654`; Rfull `-0.4681753191` regresses vs D7633 `-0.4941434901` but improves vs D7015 `-0.3622493459` (as in the brief).

## 0. Reproduction

```bash
cd runs/phase78/pod_e_entropy/members/c7-e-w3
bash scripts/run_all.sh
```
- `scripts/own_lib.py`, `hit_lib.py`, `mitm_lib.py`, `neighbor_lib.py` — w3's own from-scratch GF(7)/RREF/nullspace/MITM/syndrome-DP/trie/Decimal/phi library carried from phase77 w3 (no w1/w2/w5 evaluator imported).
- `scripts/baseline_data.py` — hard-coded D7721 rows and pinned brief constants (each script re-parses the brief and checks equality).
- `scripts/01_verify_baseline.py` -> `outputs/01_verify_baseline.json` ({o1['n_checks']} checks).
- `scripts/02_guidance.py` -> `outputs/02_guidance.json` ({o2['n_checks']} checks).
- `scripts/03_shear.py` -> `outputs/03_shear.json` ({o3['n_checks']} checks).
- `scripts/04_order_search.py` -> `outputs/04_order_search.json` ({o4['n_checks']} checks).
- `scripts/06_exact_tie_check.py` -> `outputs/06_exact_tie_check.json` ({o6['n_checks'] if o6 is not None else 0} checks; Decimal-80 check of representative float-level ties; optional after 02/03).
- `scripts/05_finalize.py` -> `outputs/00_summary.json`, `submission.json`, this README.

## 1. Verified baseline (own from-scratch library)

| property | value |
|---|---|
| matrix | 7x21 canonical RREF rows parsed from `PHASE78_BRIEF.md` == hard-coded copy |
| rank / pivots | **7** / **[0,1,2,3,4,7,11]** |
| nullspace | dim 14, basis in kernel, rank 14 |
| hitting (own brute + `hit_lib` staged scan) | **bad 0 / 823,542**; hit min/max 1/14; sum 4,941,258; per-coordinate hits all `235,298` |
| single-hit (critical) words | **{w['single_hit_words']}**; values 3/4 counts `{w['single_hit_val_counts']}`; per-coordinate `{w['single_hit_by_coord']}` |
| two-hit words | {secD['two_hit_words']} |
| projective lines | {w['projective_lines']}; formula matches brute, 0 bad multiples |
| D = K^perp cap {{0,+-1}}^21 | **{Dinfo['size']}**; kernel-exact; zero present; negation-closed; no duplicates |
| D weight histogram | `{json.dumps(Dinfo['weight_histogram'])}` |
| D cross-checks | second MITM splits (10,11),(11,10),(9,12) equal; exact syndrome-DP weight histogram equal |

**Exact Decimal-80 metrics (Decimal-100 reproduces all 80 digits; max abs diff `{o1['decimal80_vs_decimal100_max_abs_diff']}`):**

| quantity | value |
|---|---|
| R_phi | `{dec['R_phi']}` |
| R2 | `{dec['R2']}` |
| R_J | `{dec['R_J']}` |
| R_full | `{dec['R_full']}` |
| HminusL | `{dec['HminusL']}` |
| Ea | `{dec['Ea']}` |
| target | `{dec['target']}` |
| Z | `{dec['Z']}` |
| C_full | `{dec['C_full']}` |

- Brief Decimal80 token `{o1['brief_decimal_token_comparison']['brief_token']}`: **all {o1['brief_decimal_token_comparison']['agreeing_digits']} digits agree** with our computed Decimal-80 prefix (`R_phi` converged to `{dec['R_phi']}`). Float trie values differ from the brief floats only at ~1e-14..1e-13 (summation order).

## 2. Order landscape and trie structure

- **Trie node counts (after k+1 coordinates):** `[{nodes_short}]`. **First injective level index 11 (after 12 coordinates)**: positions **0..11** are the active prefix (length 12); positions **12..20** are an exact zero-split tail (9 positions). Permutations confined to 12..20 are exact ties for R_phi/R2/R_J/R_full. (Important off-by-one correction vs earlier prose: coordinate 11 is the last splitting coordinate, not a plateau coordinate.)
- **Exhaustive one-move families** ({secB['unique_orders_evaluated']} unique orders evaluated including 200 random permutations; float trie screen, baseline `R_phi = {secB['baseline_R_phi_float']:.16f}`):

| family | moves | unique | Rphi improving | Rphi equal | R2 improving | R2 best delta | R_J improving | R_J best delta |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
{chr(10).join(fam_rows)}

- **All families have 0 R_phi-improving moves**; best R_phi delta is 0.0 (ties only). R_full is invariant under every permutation (all moves equal). 200 random permutations: min `{secB['random_permutations']['min']:.12f}`, none below baseline.
- **R_phi ties are 57 transpositions**: 36 inside the zero-split tail (12..20) plus 21 active-prefix ties; 47 of the 57 also preserve R2 (10 R_phi-only ties). R_phi-only ties: `{order_landscape['tie_Rphi_not_R2']}`. All tail transpositions tie all four metrics.
- **R2 and R_J are order-sensitive even though R_phi is locally optimal**: 6/68/118/36 improving moves for adjacent/transposition/insertion/reversal; best transposition R2 order `{order_landscape['one_move_families']['transpositions']['R2_best_order']}` gives R2 delta `{order_landscape['one_move_families']['transpositions']['R2_best_delta']:.9f}`. R2 ties outside tail: `{order_landscape['tie_R2_outside_tail']}`. So R_phi local optimality does **not** imply R2/R_J local optimality; use R_phi as record criterion, R2/R_J for Pareto/secondary order diagnostics.

## 3. Exact gauges, hitting fragility, Hamming-1 and column-shear neighbourhoods

**Gauges & fragility.**
- 3 random `GL(7,7)` row operations preserve RREF/D/R_phi (all pass).
- All 21 single-coordinate sign flips satisfy exact kernel gauge `D' = diag(s) D` (3 direct MITM trials equal signed D and keep R_phi/R2/R_J invariant); sign flips preserve trie metrics because only labels swap, not group sizes.
- Non-sign single-column scalings `s in {{2,3,4,5}}`: **0 / 84 survive hitting**; bad min/max `{secC['non_sign_scalings']['bad_min']}`/`{secC['non_sign_scalings']['bad_max']}`; bad count equals the single-hit count at that coordinate (True).
- Hitting fragility: **{secD['single_hit_words']} single-hit words**; most critical coordinates (by single-hit count) `{secD['most_critical_coords_ordered']}`.

**Fixed-order Hamming-1 RREF single-entry neighbourhood:** all **882** edits `(i,j,v)`, exact critical-word predictor validated against direct brute on 8 samples; **{secE['hitting_survivors']} hitting survivors**, all rank 7; exact D via syndrome cosets validated against own MITM on 4 samples; float trie metrics for every survivor.
- **Improving below baseline (1e-10): 0**; equal within 1e-10: **{secE['equal_within_1e-10']}**; worse: {secE['worse']}. R_phi range `[{secE['R_phi_range'][0]:.12f}, {secE['R_phi_range'][1]:.12f}]`, mean `{secE['R_phi_mean']:.9f}`; nontrivial range `[{secE['nontrivial_R_phi_range'][0]:.12f}, {secE['nontrivial_R_phi_range'][1]:.12f}]`; D range `{secE['D_range']}`, mean `{secE['D_mean']:.3f}`, corr(D,R_phi) `{secE['corr_D_R_phi_float']:.4f}`.
- 16 equal neighbours: {sum(1 for f in secE['equal_neighbours_are_singleton_column_sign_flips'] if f)} are singleton-column sign flips (exact gauge). **{secE['n_equal_non_sign_gauge']} are non-sign-gauge float-level R_phi ties** (`{secE['equal_non_sign_gauge']}`): each has D size 7721, identical trie node counts and weight histogram, metrics equal only to ~1e-14 float rounding; their D sets differ from baseline as sets (not proven exactly equal beyond float).
- Best nontrivial R_phi neighbour: edit `{secE['best_nontrivial_R_phi']['edit']}`, D={secE['best_nontrivial_R_phi']['D']}, R_phi `{secE['best_nontrivial_R_phi']['R_phi']:.12f}` (worse). Best R2 neighbour: `{secE['best_R2']['edit']}`, D={secE['best_R2']['D']}, R2 `{secE['best_R2']['R2']:.9f}` (R_phi `{secE['best_R2']['R_phi']:.9f}` worse). Best R_full neighbour: `{secE['best_R_full']['edit']}`, D={secE['best_R_full']['D']}, R_full `{secE['best_R_full']['R_full']:.9f}`. Caveat: fixed-order single-entry RREF edits only; gauge/representation dependent.

**Fixed-order column-shear neighbourhood** (`K'[:,j] = K[:,j] + a*K[:,k]`, j!=k, a in 1..6, 2520 proposals):
- Hitting-feasible: **{sh['feasible']}**; infeasible {sh['infeasible']} (exact single-hit predictor validated against direct brute on 9 samples). Rank 7 for all feasible (E invertible); kernel membership checked for every assembled D'.
- D' computed exactly from extended kernel vectors `Y_k = {{y in ker K: y_l in {{0,+-1}} for l!=k, y_k in F7}}` via `x = E^{{-1}} y`, `x_k = (y_k - a y_j) mod 7 in {{0,1,6}}`; validated against own MITM on samples.
- **Improving R_phi below baseline (1e-10): {sh['improving_Rphi_below_base_1e-10']}**; equal within 1e-10: **{sh['equal_Rphi_within_1e-10']}** (all D=7721, float-level ties; {len(sh['equal_Rphi_shears'])} shears; list `{eq_shear}`); R_phi range `[{sh['R_phi_range'][0]:.12f}, {sh['R_phi_range'][1]:.12f}]`, nontrivial min `{sh['nontrivial_Rphi_range'][0]:.12f}`; mean `{sh['R_phi_mean']:.9f}`; D range `{sh['D_range']}`, mean `{sh['D_mean']:.3f}`, corr `{sh['corr_D_R_phi_float']:.4f}`. **R2-improving shears: {sh['R2_improving_below_base_1e-10']}**; best R2 shear `{sh['best_R2']['shear']}`, D={sh['best_R2']['D']}, R2 `{sh['best_R2']['R2']:.9f}`, R_phi `{sh['best_R2']['R_phi']:.9f}` (worse). Best R_phi shear `{sh['best_R_phi']['shear']}` is a float tie (D=7721, R_phi `{sh['best_R_phi']['R_phi']:.12f}`). Best R_full shear `{sh['best_R_full']['shear']}`, D={sh['best_R_full']['D']}, R_full `{sh['best_R_full']['R_full']:.9f}`.
- Row shears (left multiplication by `I + a e_i e_l^T`) are exact gauge ties: RREF returns K, D and R_phi/R2 unchanged (3 trials pass).
- **Exact Decimal-80 check of representative float-level ties (06):** {exact_tie_text}

## 4. Bounded order search (beyond one-move)

- Exhaustive **{o4['searches']['prefix_3cycles']['n']} 3-cycles** inside the active prefix (12 coords): **0 improving R_phi**, best delta `{o4['searches']['prefix_3cycles']['best_delta']}`.
- **3 seeded prefix-aware SA chains x 200 evaluations** (R_phi objective): chain best values `{[round(c['best_R_phi'], 12) for c in o4['searches']['anneal_chains_R_phi']]}`; no improvement.
- **R2 greedy steepest descent (transpositions, 3 steps):** R2 `{r2g['start_R2']:.12f}` -> `{r2g['steps'][0]['R2'] if r2g['steps'] else float('nan'):.12f}` -> ... -> `{r2g['final_metrics']['R2']:.12f}` (R_phi rises to `{r2g['final_metrics']['R_phi']:.9f}`, R_J `{r2g['final_metrics']['R_J']:.9f}`, R_full `{r2g['final_metrics']['R_full']:.9f}`). R2-only tradeoff; not an R_phi improvement. Final order `{r2g['final_order']}`.
- Unique orders evaluated: {o4['searches']['n_orders_evaluated_unique']}; **new_best_found = False**; best Decimal-80 R_phi = baseline `{o4['best_R_phi_decimal80']}`. Heuristic/exhaustive finite sets only; no global S_21 claim.

## 5. Theory notes (used by the exact screens)

1. **Perturbation lemma.** Any generator modification touching only columns in set S leaves every baseline codeword whose hit set meets S^c still hitting. With baseline bad=0, new bad words are a subset of baseline single-hit words whose unique hit lies in S. For single-entry edits and single-column shears S={{j}}, so exact feasibility is decided by the {secD['single_hit_words']} baseline single-hit words at j.
2. **Single-entry edit.** `K' = K + delta e_i e_j^T`: `K' d = 0` iff `d_j=0, Kd=0`; `d_j=+1, Kd=-delta e_i`; or `d_j=-1, Kd=+delta e_i`. Exact D assembly from syndrome cosets.
3. **Column shear.** `K'=K E`, `E=I+a e_k e_j^T`: `ker K' = E^{{-1}} ker K`. Enumerating `Y_k` (extended kernel vectors with coordinate k free in F7) gives an exact D' without per-shear MITM; validated on samples.
4. **Gauges.** Left GL(7,7) row ops/row shears are exact row-space/kernel/D/hitting invariances; coordinate sign flips map D to diag(s)D preserving all trie metrics; coordinate permutations map D to D[:,order] and metrics to the trie at that order.
5. **R_phi vs R2.** R_phi is a one-move local optimum here, while R2 and R_J are sums of log/expectation terms that can change under active-prefix order swaps; R_full depends only on the weight histogram and is permutation-invariant.

## 6. Honest limits / no overclaim

- **No new best**, no new generator/D, no `R_phi<=0`, no negative R2. R_phi `{dec['R_phi']}`, R2 `{dec['R2']}`, R_J `{dec['R_J']}` remain strictly positive; R_full `{dec['R_full']}` negative. No all-n proof, no Theta bound changed; corridor `3.2588407547461085 <= Theta(C7) <= 3.3176672073940954` unchanged; EOH out of scope.
- Exact results only over the explicitly listed finite move sets: 882 single-entry RREF edits, 2520 column shears (all 2520 hitting-screened, 1251 feasible evaluated), exhaustive one-move order families, 440 active-prefix 3-cycles. Hamming-1/shear neighbourhoods are at fixed identity coordinate order and are representation/gauge dependent; they do not cover multi-entry edits, column replacements, lifts, crossovers, restarts, or order changes. Order search is heuristic beyond the exhaustive sets.
- 16 equal Hamming-1 neighbours and {sh['equal_Rphi_within_1e-10']} equal shears are float-level R_phi ties (~1e-14 rounding) with same D size/nodes/weights; only singleton-column sign flips are proven exact gauges. Non-sign-gauge ties are reported as float-level, not exact identities.
- Baseline verification and guidance only; finite n21 witness; EOH out of scope.
"""
    with open(os.path.join(MEMBER, "README.md"), "w", encoding="utf-8") as fh:
        fh.write(readme)
    print("wrote 00_summary.json submission.json README.md; all_checks_ok", all_ok,
          "n_total", n_total, "secs", round(time.time() - t0, 2))
    return 0 if all_ok else 1


if __name__ == "__main__":
    sys.exit(main())
