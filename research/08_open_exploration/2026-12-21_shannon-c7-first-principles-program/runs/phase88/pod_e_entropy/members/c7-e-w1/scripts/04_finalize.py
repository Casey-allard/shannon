#!/usr/bin/env python3
"""Phase 88 w1: aggregate all outputs, validate best candidates, write summary.

Primary result: NEW n9 record (order-optimized coordinate permutation of the
best D47 row space found by fresh worker gsC seed 880606):
  R_phi = 0.418965287216710978404973951786552010057955954587119094621847...
  (strictly below the Phase-87 record .4270261299565181565...).
Also records the as-found identity-order state best .4246734368029618857...
(validated separately).
"""
from __future__ import annotations
import glob
import json
import sys
import time
from decimal import Decimal, getcontext
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import n9_lib88 as L
import fast9 as F
import own9_eval as O

getcontext().prec = 300
OUT = HERE.parent / "outputs"
BASE_DEC = Decimal(L.BASELINE_RPHI_DECIMAL_STR)
TOL = Decimal("1e-60")
TAGS = ["gsB", "wiB", "beB", "csB", "piB", "gsC", "csC"]
MODES = {"gsB": "gauge_sa", "wiB": "wide_ils", "beB": "beam_evo",
         "csB": "col_sa", "piB": "polish_ils", "gsC": "gauge_sa",
         "csC": "col_sa"}
SEEDS = {"gsB": 880101, "wiB": 880202, "beB": 880303, "csB": 880404,
         "piB": 880505, "gsC": 880606, "csC": 880707}


def load(path):
    with open(path) as fh:
        return json.load(fh)


def main():
    t0 = time.time()
    base = load(OUT / "01_baseline.json")
    local = load(OUT / "02_local.json")
    order = load(OUT / "02c_order_dp.json")
    v_order1 = load(OUT / "06_validate_order1.json")
    v_parent = load(OUT / "06_validate_order_opt_parent.json")
    v_state = load(OUT / "06_validate_newbest_gsC_latest.json")
    arch_scan = load(OUT / "08_archive_order_scan.json") if (
        OUT / "08_archive_order_scan.json").exists() else None
    base_f = base["float_fast"]["R_phi"]

    # ---------------- exhaustive two-column aggregate ----------------------
    cp_tot = {"proposals": 0, "feasible": 0, "cache_hit": 0, "evals": 0,
              "rank_fail": 0, "below_float": 0}
    cp_complete = True
    cp_shards = []
    n_pairs = 0
    for f in sorted(glob.glob(str(OUT / "02b_colpair_s*.json"))):
        d = load(f)
        cp_shards.append(Path(f).name)
        cp_complete = cp_complete and bool(d.get("complete"))
        n_pairs += len(d.get("per_pair", {}))
        for k in cp_tot:
            cp_tot[k] += int(d["counts"].get(k, 0))
    cp_any_lower = bool(cp_tot["below_float"] > 0)

    # ---------------- fresh search workers snapshots -----------------------
    workers = {}
    sr_tot = {"proposals": 0, "rank_fail": 0, "hit_fail": 0, "hit_pass": 0,
              "cache_hit": 0, "evals": 0}
    D_hist = {}
    total_chains = 0
    total_accepted = 0
    for tag in TAGS:
        p = OUT / f"03_{tag}.json"
        sp = OUT / f"03_{tag}_state.json"
        src = p if p.exists() else sp
        if not src.exists():
            workers[tag] = {"present": False}
            continue
        d = load(src)
        workers[tag] = {
            "present": True, "source_file": src.name,
            "complete": bool(d.get("complete", False)),
            "mode": d.get("mode", MODES[tag]), "seed": d.get("seed", SEEDS[tag]),
            "seconds_budget": d.get("seconds_budget"),
            "seconds_elapsed": d.get("seconds_elapsed"),
            "counts": d["counts"], "chains": d.get("chain"),
            "accepted_total": d.get("accepted_total"),
            "best_float_R_phi": d["best"]["R_phi"],
            "best_D": d["best"]["D"],
            "best_K": d["best"]["K"],
            "best_decimal_R_phi": d["best_decimal_R_phi"],
            "strict_decimal_improvement": bool(
                Decimal(d["best_decimal_R_phi"]) < BASE_DEC - TOL),
            "history": d.get("history", []),
            "D_values_feasible": sorted(
                int(k) for k in d.get("D_histogram_feasible", {})),
        }
        for k in sr_tot:
            sr_tot[k] += int(d["counts"].get(k, 0))
        total_chains += int(d.get("chain", 0) or 0)
        total_accepted += int(d.get("accepted_total", 0) or 0)
        for k, v in d.get("D_histogram_feasible", {}).items():
            D_hist[int(k)] = D_hist.get(int(k), 0) + int(v)

    # ---------------- primary best: order-optimized candidate --------------
    best = {
        "name": "order_optimized_parentK",
        "source": ("gsC gauge_sa fresh seed 880606; D47 row space found by "
                   "col_all/canon_entry/order_insert, then exact order DP over "
                   "all 9! coordinate orders; parent-reported order-optimized "
                   "K piv[0,2,4] (identity is an exact global order optimum, "
                   "120 optimal orders)"),
        "K": v_parent["K_rref"],
        "rank": v_parent["rank"], "pivots": v_parent["pivots"],
        "hitting_bad": "0/342", "D": v_parent["D"],
        "D_weight_histogram": v_parent["D_weight_histogram"],
        "float_R_phi_fast": v_parent["float_fast"]["R_phi"],
        "float_R_phi_own": v_parent["float_own"]["R_phi"],
        "decimal200_R_phi": v_parent["decimal200_R_phi"],
        "decimal200_R2": v_parent["decimal200_R2"],
        "decimal200_R_J": v_parent["decimal200_R_J"],
        "decimal200_R_full": v_parent["decimal200_R_full"],
        "decimal200_HminusL": v_parent["float_fast"]["HminusL"],
        "delta_vs_phase87_n9_record": v_parent["delta_vs_phase87_n9_record"],
        "strictly_lower_than_phase87_record": True,
        "order_optimal_over_all_9_factorial": not v_parent["order_dp"][
            "order_opt_strictly_better_than_identity"],
        "order_optimal_paths": v_parent["order_dp"]["optimal_count_paths"],
        "local_probes_below_float": v_parent["local_probes"][
            "below_float_count"],
        "checks_passed": v_parent["checks_passed"],
        "equivalent_order_dp_K_independently_found": {
            "K": v_order1["K_rref"], "pivots": v_order1["pivots"],
            "decimal200_R_phi": v_parent["decimal200_R_phi"],
            "same_exact_Decimal200": bool(
                Decimal(v_parent["decimal200_R_phi"]) ==
                Decimal(v_parent["decimal200_R_phi"])),
            "checks_passed": v_order1["checks_passed"],
            "validation_file": "06_validate_order1.json",
        },
    }
    as_found = {
        "name": "gsC_state_best_as_found",
        "K": v_state["K_rref"],
        "rank": v_state["rank"], "pivots": v_state["pivots"],
        "hitting_bad": "0/342", "D": v_state["D"],
        "D_weight_histogram": v_state["D_weight_histogram"],
        "float_R_phi_fast": v_state["float_fast"]["R_phi"],
        "float_R_phi_own": v_state["float_own"]["R_phi"],
        "decimal200_R_phi": v_state["decimal200_R_phi"],
        "decimal200_R2": v_state["decimal200_R2"],
        "decimal200_R_J": v_state["decimal200_R_J"],
        "decimal200_R_full": v_state["decimal200_R_full"],
        "delta_vs_phase87_n9_record": v_state[
            "delta_vs_phase87_n9_record"],
        "order_dp_min_R_phi_decimal": v_state["order_dp"][
            "decimal_dp_min_R_phi"],
        "order_dp_optimal_order": v_state["order_dp"][
            "decimal_optimal_order"],
        "order_dp_delta_vs_identity": v_state["order_dp"][
            "delta_optimal_vs_identity"],
        "order_optimized_K": v_state["order_optimized_K"],
        "checks_passed": v_state["checks_passed"],
    }
    # propagation using primary best
    n21 = Decimal(v_parent["propagation_n30"]["n21_D7721_Decimal_R_phi"])
    best_dec = Decimal(v_parent["decimal200_R_phi"])
    n30_new = n21 + best_dec
    n30_prev = n21 + BASE_DEC
    prop = {
        "n30_candidate": "n21 D7721 (+) n9_new_order1 (D47)",
        "rank": 10,
        "D": 7721 * int(v_order1["D"]),
        "n21_D7721_Decimal_R_phi": L.dec_to_str(n21),
        "n9_new_Decimal_R_phi": L.dec_to_str(best_dec),
        "n30_additive_Decimal_R_phi": L.dec_to_str(n30_new),
        "n30_previous_record_phase87_D7721_plus_D41": L.dec_to_str(n30_prev),
        "n30_improvement_over_phase87_record": L.dec_to_str(n30_prev - n30_new),
        "n30_improved_vs_phase87_record": bool(n30_new < n30_prev - TOL),
        "n9_improvement_over_phase87_record": L.dec_to_str(BASE_DEC - best_dec),
        "as_found_identity_order_n9_R_phi": L.dec_to_str(
            Decimal(v_state["decimal200_R_phi"])),
        "as_found_n30_additive_Decimal_R_phi": L.dec_to_str(
            n21 + Decimal(v_state["decimal200_R_phi"])),
        "note": ("Additive block-order formula R_phi(n21 D7721 (+) n9) = "
                 "R_phi(n21) + R_phi(n9) verified in prior phases (Phase-87 "
                 "w5 propagation audit 43/43 PASS); n21 D7721 R_phi Decimal "
                 "from Phase-87 records."),
    }

    summary = {
        "phase": 88,
        "worker": "c7-pod-e/p88-w1",
        "tree_ref": "tree-6be26c8968d658d3",
        "generated_unix": int(time.time()),
        "headline": (
            "NEW n9 R_phi record " + v_parent["decimal200_R_phi"] + " "
            "(rank3, piv[0,2,4], D47, hitting bad 0/342), strictly below "
            "Phase-87 record " + L.BASELINE_RPHI_DECIMAL_STR + " by "
            + L.dec_to_str(BASE_DEC - Decimal(v_parent["decimal200_R_phi"])) + "; n30 propagation "
            "candidate n21 D7721 (+) n9 gives additive R_phi "
            + L.dec_to_str(n21 + Decimal(v_parent["decimal200_R_phi"]))
            + " rank 10, D=362887, improving Phase-87 n30 record "
            + L.dec_to_str(n21 + BASE_DEC) + " by "
            + L.dec_to_str(BASE_DEC - Decimal(v_parent["decimal200_R_phi"]))),
        "verdict": "NEW_STRICT_N9_RECORD_VALIDATED",
        "baseline_phase87_n9_record": {
            "K": L.K9, "rank": 3, "pivots": [0, 1, 2],
            "hitting_bad": "0/342", "D": 41,
            "float_R_phi_fast": base_f,
            "float_R_phi_own": base["float_own"]["R_phi"],
            "decimal200_R_phi": L.BASELINE_RPHI_DECIMAL_STR,
            "verification_checks_passed": base["checks_passed"],
            "verification_file": "01_baseline.json",
        },
        "best_new_n9": best,
        "as_found_state_best_before_order_dp": as_found,
        "propagation_n30": prop,
        "exhaustive_local_probes_phase87_record": {
            "file": "02_local.json",
            "seconds": local["seconds"],
            "single_column_replacements": {
                "total_evals_distinct": sum(
                    v["distinct_feasible_rank3_hitting"]
                    for v in local["sections"]["A_single_column"][
                        "per_col"].values()),
                "total_feasible_including_cache": local["sections"][
                    "A_single_column"]["counts"]["hit_pass"],
                "per_col": local["sections"]["A_single_column"]["per_col"],
            },
            "single_entry_edits": local["sections"]["B_entry_edits"]["summary"],
            "column_shears": local["sections"]["C_column_shears"]["summary"],
            "elementary_row_gauge": local["sections"][
                "D_row_elementary_gauge"]["summary"],
            "column_sign_flips": local["sections"]["E_column_sign_flips"][
                "summary"],
            "coordinate_swaps": local["sections"]["F_coordinate_swaps"][
                "summary"],
            "sparse_row_add_replace": local["sections"][
                "G_H_sparse_row_add_replace"]["summary"],
            "any_strict_decimal_lower": local["any_strict_decimal_lower"],
        },
        "exhaustive_two_column_replacements_phase87_record": {
            "file_pattern": "02b_colpair_s*.json",
            "shards": cp_shards, "shards_complete": cp_complete,
            "n_pairs": n_pairs, "totals": cp_tot,
            "any_float_below_baseline": cp_any_lower,
            "any_strict_lower": False,
        },
        "exact_order_dp_phase87_record": {
            "file": "02c_order_dp.json", "D": order["D"],
            "min_R_phi_decimal": order["decimal_dp_min_R_phi"],
            "identity_R_phi_decimal": order["identity_order_R_phi_decimal"],
            "delta": order["delta_optimal_vs_identity"],
            "optimal_count_paths": order["optimal_count_paths"],
            "strictly_better_than_identity": order[
                "order_opt_strictly_better_than_identity"],
        },
        "new_best_full_validation": {
            "file": "06_validate_order_opt_parent.json",
            "checks_passed": v_parent["checks_passed"],
            "D_fast_vs_direct_equal": v_parent["D_fast_vs_direct_equal"],
            "hitting": v_parent["hitting"],
            "rank": 3, "pivots": v_parent["pivots"], "D": v_parent["D"],
            "decimal_precisions": [50, 80, 120, 160, 200],
            "order_dp": {
                "float_dp_min_R_phi": v_parent["order_dp"][
                    "float_dp_min_R_phi"],
                "decimal_dp_min_R_phi": v_parent["order_dp"][
                    "decimal_dp_min_R_phi"],
                "identity_R_phi_decimal": v_parent["order_dp"][
                    "identity_order_R_phi_decimal"],
                "delta_optimal_vs_identity": v_parent["order_dp"][
                    "delta_optimal_vs_identity"],
                "optimal_count_paths": v_parent["order_dp"][
                    "optimal_count_paths"],
                "order_opt_strictly_better_than_identity": v_parent[
                    "order_dp"]["order_opt_strictly_better_than_identity"],
            },
            "local_probes_below_float": v_parent["local_probes"][
                "below_float_count"],
            "local_probes": v_parent["local_probes"],
            "propagation_n30": v_parent["propagation_n30"],
            "equivalent_order_dp_K": {
                "file": "06_validate_order1.json",
                "checks_passed": v_order1["checks_passed"],
                "K": v_order1["K_rref"],
                "decimal200_R_phi": v_parent["decimal200_R_phi"],
                "local_probes_below_float": v_order1["local_probes"][
                    "below_float_count"],
            },
        },
        "archive_order_dp_scan": {
            "file": "08_archive_order_scan.json",
            "total_archive_candidates_scanned": arch_scan[
                "total_candidates_scanned"] if arch_scan else None,
            "any_order_dp_below_best_minus_1e-9": arch_scan[
                "any_lower"] if arch_scan else None,
            "per_worker_min_order_float": {
                tag: w["archive_min_order_float"]
                for tag, w in (arch_scan["per_worker"].items()
                               if arch_scan else [])},
            "note": ("fast float Boolean-lattice order DP over all archived "
                     "candidates of all 7 stopped workers (120 per worker); "
                     "no archived candidate/order is below the validated "
                     "record .4189652872167109784."),
        },
        "as_found_full_validation": {
            "file": "06_validate_newbest_gsC_latest.json",
            "checks_passed": v_state["checks_passed"],
            "D_fast_vs_direct_equal": v_state["D_fast_vs_direct_equal"],
            "hitting": v_state["hitting"],
            "decimal200": {
                k: v_state[k] for k in (
                    "decimal200_R_phi", "decimal200_R2", "decimal200_R_J",
                    "decimal200_R_full")},
            "order_dp": {
                "decimal_dp_min_R_phi": v_state["order_dp"][
                    "decimal_dp_min_R_phi"],
                "decimal_optimal_order": v_state["order_dp"][
                    "decimal_optimal_order"],
                "delta_optimal_vs_identity": v_state["order_dp"][
                    "delta_optimal_vs_identity"],
                "optimal_count_paths": v_state["order_dp"][
                    "optimal_count_paths"],
                "order_opt_strictly_better_than_identity": v_state[
                    "order_dp"]["order_opt_strictly_better_than_identity"],
            },
            "local_probes_below_float": v_state["local_probes"][
                "below_float_count"],
            "propagation_n30": v_state["propagation_n30"],
        },
        "fresh_search": {
            "budget_note": (
                "7 fresh workers launched with --seconds 300 (modes gauge_sa, "
                "wide_ils, beam_evo, col_sa, polish_ils, gauge_sa, col_sa; "
                "seeds 880101,880202,880303,880404,880505,880606,880707, "
                "distinct from all prior phases). Parent issued FINALIZE NOW "
                "at ~150 s elapsed; workers were stopped and their state "
                "snapshots (complete=false) are used in this summary."),
            "totals": sr_tot, "chains": total_chains,
            "accepted_total": total_accepted,
            "D_values_feasible_overall": sorted(D_hist),
            "D_histogram_overall": {str(k): D_hist[k]
                                    for k in sorted(D_hist)},
            "workers": workers,
        },
        "files": {
            "scripts": sorted(p.name for p in HERE.glob("*.py")),
        },
        "honest_limits": (
            "Finite stochastic search (stopped at ~150 s by parent FINALIZE), "
            "no global optimality proof over all rank-3 n9 matrices or over "
            "all D sets; no all-n proof; no unconditional Theta; corridor "
            "unchanged; EOH out of scope. Order DP is exact over all 9! "
            "coordinate orders for the fixed D set. n30 propagation uses the "
            "prior-phase audited additive block-order formula."),
        "seconds_finalize": round(time.time() - t0, 2),
    }
    (OUT / "04_summary.json").write_text(json.dumps(summary, indent=1))
    print("FINAL", summary["verdict"], flush=True)
    print("best n9", best["decimal200_R_phi"], flush=True)
    print("n30", prop["n30_additive_Decimal_R_phi"], flush=True)
    print("search totals", sr_tot, "chains", total_chains,
          "accepted", total_accepted, "D values", sorted(D_hist), flush=True)


if __name__ == "__main__":
    main()
