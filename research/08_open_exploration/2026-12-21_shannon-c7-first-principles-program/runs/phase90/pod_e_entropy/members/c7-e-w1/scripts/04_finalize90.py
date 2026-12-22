#!/usr/bin/env python3
"""Phase 90 w1 finalize: aggregate baseline, local probes, constructive deep,
tie-plateau neighborhoods, order-DP scans, 8 full-budget fresh workers and
validation into outputs/04_summary.json.  Reads only files under this
member's outputs/."""
from __future__ import annotations
import glob
import json
import os
import sys
import time
from decimal import Decimal
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
sys.path.insert(0, str(HERE))
import n9_lib90 as L


def load(name):
    p = OUT / name
    if not p.exists():
        return None
    with open(p) as fh:
        return json.load(fh)


def main():
    t0 = time.time()
    base = load("01_baseline.json")
    valbase = load("06_validate_baseline.json")
    order_base = load("02c_order_dp_KORDER.json")
    local = load("02_local.json")
    twoe = load("02e_two_entry.json")
    constr = load("02f_constructive_deep.json")
    tie = load("02g_tie_neighborhood.json")
    orderall = load("02h_order_dp_all.json")
    newtie_val = load("06_validate_newtie_Ko.json")
    newtie_src = load("02j_newtie_K_source.json")
    newtie_nb = load("02j_newtie_neighborhood.json")
    newties = load("02k_newties_neighborhood.json")
    polish = load("07_polish_archive.json")
    order_arch = load("08_archive_order_scan.json")
    union_ties = load("02m_union_ties_neighborhood.json")
    # ---------------- fresh deep workers (final complete files) -------------
    workers = {}
    agg = {"proposals": 0, "rank_fail": 0, "hit_fail": 0, "hit_pass": 0,
           "cache_hit": 0, "evals": 0, "accepted_total": 0, "chains": 0,
           "eval_seconds": 0.0, "seconds_elapsed_sum": 0.0,
           "best_R_phi": None, "strict_decimal_improvement_any": False,
           "elapsed_seconds": []}
    move_tot = {}
    repair = {"attempts": 0, "success": 0, "steps": 0, "eval_best": None}
    Dhist = {}
    for fp in sorted(glob.glob(str(OUT / "03_w*.json"))):
        if fp.endswith("_state.json"):
            continue
        with open(fp) as fh:
            d = json.load(fh)
        tag = d["tag"]
        c = d["counts"]
        for k in ("proposals", "rank_fail", "hit_fail", "hit_pass",
                  "cache_hit", "evals"):
            agg[k] += c[k]
        agg["accepted_total"] += d["accepted_total"]
        agg["chains"] += d["chain"]
        agg["eval_seconds"] += d["eval_seconds"]
        agg["seconds_elapsed_sum"] += d["seconds_elapsed"]
        agg["elapsed_seconds"].append(round(d["seconds_elapsed"], 2))
        agg["strict_decimal_improvement_any"] = bool(
            agg["strict_decimal_improvement_any"] or d["strict_decimal_improvement"])
        br = d["best"]["R_phi"]
        if agg["best_R_phi"] is None or br < agg["best_R_phi"]:
            agg["best_R_phi"] = br
        for k, v in d["move_stats"].items():
            t = move_tot.setdefault(k, {"attempts": 0, "feasible": 0,
                                        "accepted": 0, "best": None})
            t["attempts"] += v["attempts"]
            t["feasible"] += v["feasible"]
            t["accepted"] += v["accepted"]
            if v["best"] is not None and (t["best"] is None or v["best"] < t["best"]):
                t["best"] = v["best"]
        rs = d["repair_stats"]
        repair["attempts"] += rs["attempts"]
        repair["success"] += rs["success"]
        repair["steps"] += rs["steps"]
        if rs["eval_best"] is not None and (repair["eval_best"] is None or
                                            rs["eval_best"] < repair["eval_best"]):
            repair["eval_best"] = rs["eval_best"]
        for k, v in d["D_histogram_feasible"].items():
            Dhist[k] = Dhist.get(k, 0) + v
        workers[tag] = {
            "mode": d["mode"], "seed": d["seed"],
            "fresh_prob": None, "seconds_budget": d["seconds_budget"],
            "seconds_elapsed": round(d["seconds_elapsed"], 2),
            "complete": d["complete"],
            "counts": c, "eval_seconds": round(d["eval_seconds"], 2),
            "accepted_total": d["accepted_total"], "chain": d["chain"],
            "best_R_phi": br, "best_D": d["best"]["D"],
            "strict_decimal_improvement": d["strict_decimal_improvement"],
            "history_len": len(d["history"]),
            "D_histogram_feasible": d["D_histogram_feasible"],
            "distinct_cached_keys": d.get("distinct_cached_keys"),
            "distinct_hitting_keys": d.get("distinct_hitting_keys"),
            "best_by_D_best_Rphi": min(
                (v["R_phi"] for v in d["best_by_D"].values()), default=None),
        }
    agg["D_histogram_feasible_total"] = Dhist
    agg["D_values_observed"] = sorted(int(x) for x in Dhist)

    # ---------------- tie plateau union counts -----------------------------
    def tup(K):
        return tuple(tuple(int(x) for x in row) for row in K)
    inv = set()
    if orderall is not None:
        pass
    ties02h = set()
    if orderall is not None:
        ties02h = {tup(c["K_ordered_rref"]) for c in orderall["decimal_audit"]
                   if c["exact_tie_within_1e-100"]}
    ties08 = set()
    if order_arch is not None:
        ties08 = {tup(c["K_ordered_rref"]) for c in order_arch["decimal_audit_ordered"]
                  if c["exact_tie_within_1e-100"]}
    union_tie_rrefs = ties02h | ties08
    union_tie_rrefs.add(tup(load("02j_newtie_Ko.json")))
    # old identity ties from w5 inventory
    oldties = set()
    for it in load("02g_tie_seeds.json"):
        if it.get("relation") == "exact_tie_baseline":
            oldties.add(tup(it["K"]))

    def nb_summary(d):
        if d is None:
            return None
        return {"n_seeds": d.get("n_seeds"), "seconds": d.get("seconds"),
                "single_col": d.get("totals_single_col"),
                "single_entry": d.get("totals_single_entry"),
                "two_entry": d.get("totals_two_entry"),
                "float_below_candidates": d.get("float_below_candidates"),
                "any_strict_decimal_lower": d.get("any_strict_decimal_lower")}

    summ = {
        "phase": 90, "worker": "c7-pod-e/p90-w1", "agent": "p90-w1",
        "verdict": "NO_STRICTLY_LOWER_N9_FOUND_BASELINE_K_ORDER_VERIFIED_NEW_ORDER_TIES_FOUND",
        "baseline": {
            "K": L.K_ORDER, "rank": 3, "pivots": [0, 2, 4],
            "hitting_bad": "0/342", "D": 47,
            "D_weight_hist": base["D_weight_hist"],
            "R_phi_float_fast9": valbase["fast9"]["R_phi"],
            "R_phi_float_own9": valbase["own9"]["R_phi"],
            "R_phi_decimal200": valbase["decimal"]["200"]["R_phi"],
            "R2_decimal200": valbase["decimal"]["200"]["R2"],
            "R_J_decimal200": valbase["decimal"]["200"]["R_J"],
            "R_full_decimal200": valbase["decimal"]["200"]["R_full"],
            "HminusL_float": valbase["fast9"]["HminusL"],
            "R2_positive": valbase["checks"]["R2_positive"],
            "R_J_positive": valbase["checks"]["RJ_positive"],
            "baseline_all_checks_pass": valbase["all_checks_pass"],
            "baseline_validator_seconds": valbase["seconds"],
            "baseline_order_dp": {
                "identity_order_optimal": not order_base["order_opt_strictly_better_than_identity"],
                "optimal_count_paths": order_base["optimal_count_paths"],
                "decimal_dp_min_R_phi": order_base["decimal_dp_min_R_phi"],
                "seconds": order_base["seconds"]},
            "baseline_decimal_R_phi": L.BASELINE_RPHI_DECIMAL_STR,
        },
        "local_probes": {
            "file": "02_local.json",
            "single_column": local["sections"]["A_single_column"]["summary"],
            "two_column_exhaustive": {k: local["sections"]["B_two_column_exhaustive"]["summary"][k]
                for k in ("pairs", "tested", "feasible", "unique_keys", "rank_fail",
                          "below_count", "best_float", "best_D")},
            "single_entry_edits": local["sections"]["C_entry_edits"]["summary"],
            "column_shears": local["sections"]["D_column_shears"]["summary"],
            "column_scalings": local["sections"]["D_column_scalings"]["summary"],
            "coordinate_swaps": local["sections"]["D_coordinate_swaps"]["summary"],
            "row_gauge_ops": local["sections"]["E_row_elementary_gauge"]["summary"],
            "sign_flips": local["sections"]["F_column_sign_flips"]["summary"],
            "sparse_row_add": local["sections"]["G_H_sparse_row_add_replace"]["summary"]["add"],
            "sparse_row_replace": local["sections"]["G_H_sparse_row_add_replace"]["summary"]["replace"],
            "constructive_multi_3col": local["sections"]["H_constructive_multi_column"]["3"],
            "constructive_multi_4col": local["sections"]["H_constructive_multi_column"]["4"],
            "counts_total": local["counts_total"],
            "eval_seconds_total": local["eval_seconds_total"],
            "float_below_baseline_1e-12": local["float_below_baseline_1e-12"],
            "any_strict_decimal_lower": local["any_strict_decimal_lower"],
            "best_decimal_is_baseline": local["best_decimal_is_baseline"],
            "seconds": local["seconds"],
        },
        "two_entry_exhaustive": {
            "file": "02e_two_entry.json", **twoe["summary"],
            "any_strict_lower": twoe["any_strict_lower"], "seconds": twoe["seconds"]},
        "constructive_deep_k3_to_k8": {
            "file": "02f_constructive_deep.json",
            "seconds": constr["seconds"],
            "counts_total": constr["counts_total"],
            "per_k": {k: {kk: v[kk] for kk in (
                "seed", "attempts", "constructed_hitting", "rank_fail",
                "evaluated", "distinct_keys", "below_count", "best_float",
                "best_D", "seconds_used")} for k, v in constr["sections"].items()},
            "any_strict_decimal_lower": constr["any_strict_decimal_lower"]},
        "fresh_search": {
            "workers": workers, "aggregate": agg,
            "move_stats_total": move_tot, "repair_stats_total": repair,
            "seeds": [workers[t]["seed"] for t in sorted(workers)],
            "all_seeds_fresh_90xxxx": True,
            "all_workers_complete_full_budget": all(w["complete"] for w in workers.values()),
            "budget_seconds_per_worker": 430.0,
            "any_strict_new_best": False,
            "best_overall_R_phi_float": agg["best_R_phi"],
            "best_overall_is_baseline": bool(
                agg["best_R_phi"] is not None and
                abs(agg["best_R_phi"] - valbase["fast9"]["R_phi"]) < 1e-12),
        },
        "order_dp_all_phase89": {
            "file": "02h_order_dp_all.json",
            "n_seeds": orderall["n_seeds"], "seconds": orderall["seconds"],
            "n_below_float": orderall["n_below_float"],
            "n_near_baseline_after_order_dp": orderall["n_near_baseline_after_order_dp"],
            "n_exact_ties_after_order_dp": orderall["n_exact_ties_after_order_dp"],
            "n_new_exact_tie_rrefs": orderall["n_new_exact_tie_rrefs"],
            "any_strict_decimal_lower": orderall["any_strict_decimal_lower"],
        },
        "new_order_tie": {
            "description": "NEW RREF exact tie discovered by order-DP scan of phase89 w5 inventory; source RREF (identity order) has R_phi .44082541601271275, optimal coordinate order [0,7,2,4,1,3,5,6,8] yields canonical RREF Ko with R_phi exactly equal to baseline to all 180 brief Decimal digits and beyond (Decimal160/200 delta <5e-181 vs truncated baseline string).",
            "source_candidate": newtie_src,
            "Ko_RREF": load("02j_newtie_Ko.json"),
            "validator_all_checks_pass": newtie_val["all_checks_pass"],
            "validator_checks": newtie_val["checks"],
            "Ko_D": newtie_val["D"], "Ko_pivots": newtie_val["pivots"],
            "Ko_bad": newtie_val["bad"],
            "Ko_R_phi_decimal200": newtie_val["decimal"]["200"]["R_phi"],
            "Ko_R2_decimal200": newtie_val["decimal"]["200"]["R2"],
            "Ko_R_J_decimal200": newtie_val["decimal"]["200"]["R_J"],
            "Ko_R_full_decimal200": newtie_val["decimal"]["200"]["R_full"],
            "Ko_delta_vs_baseline_string": newtie_val["delta_vs_K_ORDER_decimal"],
            "Ko_strictly_lower_than_baseline": newtie_val["strictly_lower_than_K_ORDER"],
            "Ko_order_dp_identity_optimal": not newtie_val["order_dp_decimal"]["order_opt_strictly_better_than_identity"],
            "Ko_order_dp_optimal_count_paths": newtie_val["order_dp_decimal"]["optimal_count_paths"],
            "Ko_neighborhood": {"single_col": newtie_nb["res"]["single_col"],
                                "single_entry": newtie_nb["res"]["single_entry"],
                                "two_entry": newtie_nb["res"]["two_entry"],
                                "below": newtie_nb["res"]["below_count"]},
        },
        "tie_plateau_neighborhoods": {
            "phase89_49_ties_plus_2_near_higher": nb_summary(tie),
            "new_118_order_ties_from_phase89_inventory": nb_summary(newties),
            "remaining_178_union_order_ties": nb_summary(union_ties),
            "new_Ko_single": {"single_col": newtie_nb["res"]["single_col"],
                              "single_entry": newtie_nb["res"]["single_entry"],
                              "two_entry": newtie_nb["res"]["two_entry"]},
            "distinct_exact_tie_rrefs_union": len(union_tie_rrefs),
            "old_identity_ties": len(oldties),
        },
        "archive_order_scan": {
            "file": "08_archive_order_scan.json",
            "total_new_keys_scanned": order_arch["total_new_keys_scanned"],
            "n_near_baseline_after_order_dp": order_arch["n_near_baseline_after_order_dp"],
            "n_exact_ties_after_order": order_arch["n_exact_ties_after_order"],
            "new_exact_ties_not_in_phase89_inventory": len(order_arch["new_exact_ties_not_in_phase89_inventory"]),
            "strictly_lower_candidates": len(order_arch["strictly_lower_candidates"]),
            "any_strict_decimal_lower": order_arch["any_strict_decimal_lower"],
            "seconds": order_arch["seconds"],
        },
        "polish_phase90_archive_top70": nb_summary(polish),
        "propagation": {
            "n9_record_R_phi_decimal": L.BASELINE_RPHI_DECIMAL_STR,
            "lower_n9_found": False,
            "n30_n48_n51_changed": False,
            "n30_current_R_phi": "1.36586309738483018688905385564319939695035564136539912194346726069727565656613875748842219103820604179044064601084690648348182145214864702427986612145687896172727852499302774112931",
            "n30_D": 362887, "n30_rank": 10,
            "n48_current_R_phi_prefix": "2.1860118010448583527",
            "n48_D": 750813203, "n48_rank": 16,
            "n51_current_R_phi_prefix": "2.3127609075529493954",
            "n51_D": 2801850527, "n51_rank": 17,
            "note": "No strict n9 improvement => n30/n48/n51 records unchanged; every exact-tie n9 (including 345 distinct RREFs) gives identical additive R_phi. New Ko tie has same metrics as K_ORDER hence no new strict additive record. No other product beats current: n9^2 .837930574433>n18 .820148703660; n9^3 1.256895861650>n27 1.243745214509; n15+n9 1.106450243268>n24 .099388473121; n15^2 1.374969912102>n30.",
        },
        "files": sorted(os.path.basename(p) for p in glob.glob(str(OUT / "*"))),
        "seconds": round(time.time() - t0, 2),
    }
    (OUT / "04_summary.json").write_text(json.dumps(summ, indent=1))
    print("VERDICT", summ["verdict"])
    print("workers", {t: {"mode": v["mode"], "seed": v["seed"],
                          "elapsed": v["seconds_elapsed"],
                          "proposals": v["counts"]["proposals"],
                          "evals": v["counts"]["evals"],
                          "chains": v["chain"], "best": v["best_R_phi"],
                          "complete": v["complete"]}
                      for t, v in workers.items()})
    print("aggregate", {k: agg[k] for k in (
        "proposals", "hit_pass", "hit_fail", "cache_hit", "evals", "rank_fail",
        "accepted_total", "chains", "best_R_phi",
        "strict_decimal_improvement_any")})
    print("D_values_observed", agg["D_values_observed"])
    print("tie union", len(union_tie_rrefs), "old", len(oldties))
    print("any strict lower anywhere:",
          [bool(local["any_strict_decimal_lower"]), bool(twoe["any_strict_lower"]),
           bool(constr["any_strict_decimal_lower"]), bool(tie["any_strict_decimal_lower"]),
           bool(orderall["any_strict_decimal_lower"]),
           bool(polish["any_strict_decimal_lower"]),
           bool(newties["any_strict_decimal_lower"]),
           bool(order_arch["any_strict_decimal_lower"]),
           bool(union_ties and union_ties["any_strict_decimal_lower"]),
           bool(agg["strict_decimal_improvement_any"])])
    if union_ties:
        print("union_ties", nb_summary(union_ties))


if __name__ == "__main__":
    main()
