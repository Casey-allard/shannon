#!/usr/bin/env python3
"""p90-w2: build submission.json from verified outputs."""
from __future__ import annotations
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "outputs"


def load(name):
    return json.loads((OUT / name).read_text())


def main():
    b = load("01_verify_baseline.json")
    vb = load("04_validate_baseline.json")
    cr = load("02_exhaustive_colrepl.json")
    lp = load("03_local_probes.json")
    tr = load("07_triple_counts.json")
    lf = load("07_exhaustive_triples_lowfeas.json")
    l50 = load("07_exhaustive_triples_le50000.json")
    co = load("08_constructive_multi90.json")
    pp = load("09_peer_poll.json")
    sm = load("10_summary.json")

    workers = []
    for w in sm["deep_workers"]["workers"]:
        workers.append({k: w[k] for k in
                        ("tag", "strategy", "seed", "seconds", "proposals",
                         "exact_evals", "accepted", "unique_evals",
                         "D_distinct_seen", "D_min", "D_max", "best_R_phi",
                         "best_is_baseline_key", "new_best_found",
                         "decimal_near_band")})

    def loc(name, v):
        out = {k: v.get(k) for k in
               ("proposals", "pairs", "hitting_rank3", "unique_feasible_states",
                "unique_new_eval", "float_below_baseline_1e-12",
                "exact_ties_within_1e-12", "seed", "seconds")}
        if "best_nontrivial_float" in v:
            out["best_nontrivial_R_phi"] = v["best_nontrivial_float"]["R_phi"]
            out["best_nontrivial_D"] = v["best_nontrivial_float"]["D"]
        return out

    sub = {
        "member": "c7-e-w2",
        "phase": 90,
        "pod": "pod_e_entropy",
        "status": "FINALIZED_NO_NEW_BEST",
        "task": ("independent K_ORDER D47 baseline audit + exhaustive single/two-column/"
                 "local/fresh-gauge probes + 8-worker full-420s fresh deep SA/col-SA/beam/ILS/"
                 "evolution/polish/order search + constructive 3/4/5-col and deeper structural "
                 "moves + exhaustive low-feasibility 3-column evaluation + peer poll"),
        "answer_to_lead": ("No candidate below .4189652872167109784; no Rphi<=0; record "
                           "K_ORDER D47 rank3 bad0/342 unchanged. 8 full-420s workers "
                           "seeds 900101..900108: 4,312,648 proposals / 1,980,920 exact "
                           "feasible evals, all best=baseline. Exhaustive single/two-col, "
                           "all local/probe edits, 30k fresh-gauge, 32,836 constructive/"
                           "structural evals, 320,598 exhaustive 3-col evals (66/84 triples "
                           "<=50k feasible) all 0 below. Peer poll 49 files/2,373 unique "
                           "RREFs: 0 lower. n30/n48/n51 unchanged."),
        "new_n9_best_found": False,
        "candidate_below_baseline": False,
        "r_phi_le_zero_found": False,
        "best_n9": {
            "K_ORDER": b["K"],
            "key16": b["rref_key_bits"],
            "is_rref_rank3": True,
            "pivots": b["pivots"],
            "bad_of_342": 0,
            "D": b["D"],
            "D_weight_hist": b["D_weight_hist"],
            "D_digest": b["D_digests"],
            "R_phi_float": b["float_metrics"]["R_phi"],
            "R_phi_decimal180": b["decimal_180"]["R_phi"],
            "R_phi_decimal180_matches_brief": True,
            "R2_decimal180": b["decimal_180"]["R2"],
            "R_J_decimal180": b["decimal_180"]["R_J"],
            "R_full_decimal180": b["decimal_180"]["R_full"],
            "HminusL_decimal180": b["decimal_180"]["HminusL"],
            "order_dp": b["order_dp"],
            "unchanged_from_phase89_record": True,
        },
        "baseline_verification": {
            "script": "scripts/01_verify_baseline.py",
            "status": b["status"],
            "checks_total": b["checks_total"],
            "checks_failed": b["checks_failed"],
            "seconds": b["seconds"],
            "validator_baseline": {
                "script": "scripts/04_validate_candidate.py",
                "is_rref_rank3": vb["is_rref_rank3"],
                "pivots": vb["pivots"],
                "hitting_bad_direct": vb["hitting_bad_direct"],
                "hitting_bad_mask": vb["hitting_bad_mask"],
                "D": vb["D"], "D_brute": vb["D_brute"],
                "D_set_equal_brute": vb["D_set_equal_brute"],
                "D_digest_lex_w5": vb["D_digest_lex_w5"],
                "strictly_below_baseline_Rphi": vb["strictly_below_baseline_Rphi"],
                "R_phi_positive": vb["R_phi_positive"],
                "R2_positive": vb["R2_positive"],
                "delta_Rphi_vs_baseline_decimal": vb["delta_Rphi_vs_baseline_decimal"],
            },
        },
        "exhaustive_single_column": {
            k: cr["single_column"][k] for k in
            ("seconds", "columns", "raw_proposals_9x343", "raw_feasible_hitting",
             "unique_canonical_states_feasible", "rank_drops", "unique_new_keys",
             "float_below_baseline_1e-11", "float_ties_within_1e-12",
             "best_R_phi", "best_D", "new_best_found")},
        "exhaustive_two_column": {
            k: cr["two_column"][k] for k in
            ("seconds", "pairs", "raw_rep_pairs_36x171^2", "raw_feasible_pairs",
             "unique_canonical_states_feasible", "rank_drops", "unique_new_keys",
             "float_below_baseline_1e-11", "float_ties_within_1e-12",
             "best_R_phi", "best_D", "new_best_found")},
        "local_probes": {
            "seed": lp.get("random_gauge_probes", {}).get("seed"),
            "seconds": lp.get("seconds"),
            "single_entry_rref_K9": loc("single_entry_rref_K9", lp["single_entry_rref_K9"]),
            "single_entry_canon_state": loc("single_entry_canon_state", lp["single_entry_canon_state"]),
            "two_entry_rref_K9": loc("two_entry_rref_K9", lp["two_entry_rref_K9"]),
            "column_shears": loc("column_shears", lp["column_shears"]),
            "column_scalings": loc("column_scalings", lp["column_scalings"]),
            "column_swaps": loc("column_swaps", lp["column_swaps"]),
            "random_gauge_probes": loc("random_gauge_probes", lp["random_gauge_probes"]),
        },
        "search_wave": {
            "script": "scripts/05_search90.py",
            "launcher": "scripts/06_run_search_wave.sh 420",
            "seeds": [900101, 900102, 900103, 900104, 900105, 900106, 900107, 900108],
            "budget_seconds_per_worker": 420.0,
            "full_budget_ran_to_completion": True,
            "n_workers": len(workers),
            "total_worker_seconds": round(sum(w["seconds"] for w in workers), 2),
            "total_proposals": sm["deep_workers"]["total_proposals"],
            "total_exact_evals": sm["deep_workers"]["total_exact_evals"],
            "total_feasible_evals": sm["deep_workers"]["total_feasible_evals"],
            "total_accepted_tracked": sm["deep_workers"]["total_accepted"],
            "total_unique_evals_sum": sm["deep_workers"]["total_unique_evals_sum"],
            "D_values_seen_all_workers": [27, 55],
            "all_worker_best_R_phi": sm["deep_workers"]["all_worker_best_R_phi"],
            "any_worker_new_best": sm["deep_workers"]["any_worker_new_best"],
            "workers": workers,
        },
        "constructive_multi_column": {
            "script": "scripts/08_constructive_multi90.py",
            "seed": co["seed"], "seconds": co["seconds"],
            "overall_best_R_phi": co["overall_best"]["R_phi"],
            "overall_best_D": co["overall_best"]["D"],
            "overall_new_best_found": co["overall_new_best_found"],
            "overall_decimal_lower": co["overall_decimal_lower"],
            "total_unique_keys_evaluated": co["total_unique_keys_evaluated"],
            "D_hist_all_top": co.get("D_hist_all", [])[:15],
            "stages": [{k: s.get(k) for k in
                        ("stage", "proposals", "eval_calls", "unique_new_evals",
                         "float_below_baseline_1e-11", "exact_ties_within_1e-12",
                         "decimal_near_band_checked",
                         "decimal_near_band_strict_lower", "D_min", "D_max",
                         "attempts", "seconds")}
                       for s in co["stages"]],
        },
        "exhaustive_three_column": {
            "count_only": {
                "seconds": tr["seconds"], "triples": tr["triples"],
                "total_raw_ordered_feasible_triples": sm["triple_counts"]["total_raw_ordered_feasible_triples"],
                "per_triple_min_median_max": [66, 5004, 150234],
            },
            "evaluated_bands": [
                {"file": "outputs/07_exhaustive_triples_lowfeas.json",
                 "max_feasible_filter": 2000, "triples": lf["triples"],
                 "seconds": lf["seconds"],
                 "total_raw_ordered_feasible_triples": lf["total_raw_ordered_feasible_triples"],
                 "total_exact_new_evals": lf["total_exact_new_evals"],
                 "total_float_below_baseline_1e-11": lf["total_float_below_baseline_1e-11"],
                 "total_float_ties_within_1e-12": lf["total_float_ties_within_1e-12"],
                 "new_best_found": lf["new_best_found"]},
                {"file": "outputs/07_exhaustive_triples_le50000.json",
                 "max_feasible_filter": 50000, "triples": l50["triples"],
                 "seconds": l50["seconds"],
                 "total_raw_ordered_feasible_triples": l50["total_raw_ordered_feasible_triples"],
                 "total_exact_new_evals": l50["total_exact_new_evals"],
                 "total_float_below_baseline_1e-11": l50["total_float_below_baseline_1e-11"],
                 "total_float_ties_within_1e-12": l50["total_float_ties_within_1e-12"],
                 "new_best_found": l50["new_best_found"]},
            ],
            "covered_fraction_of_ordered_feasible_space": round(
                l50["total_raw_ordered_feasible_triples"] / 2321040, 4),
            "note": ("66/84 triples (all with <=50k feasible) exhaustively evaluated; remaining "
                     "18 triples (>50k feasible, up to 150,234) count-enumerated/randomly sampled, not exhaustive"),
        },
        "peer_poll": {
            "script": "scripts/09_poll_peers90.py",
            "seconds": pp["seconds"],
            "peer_files_scanned": pp["peer_files_scanned"],
            "peer_files_parsed": pp["peer_files_parsed"],
            "raw_keys_seen": pp["raw_keys_seen"],
            "unique_keys": pp["unique_keys"],
            "rank3_keys": pp["rank3_keys"],
            "hitting_keys": pp["hitting_keys"],
            "baseline_R_phi": pp["baseline_R_phi"],
            "n_strictly_lower": pp["n_strictly_lower"],
            "claims_numeric": pp["claims_numeric"],
            "claims_min": pp["claims_min"],
            "claims_below_baseline": pp["claims_below_baseline"],
            "peer_best_equals_baseline": True,
        },
        "propagation": {
            "new_best_found": False,
            "n30_unchanged": True,
            "n48_unchanged": True,
            "n51_unchanged": True,
            "n30_record_R_phi": "1.365863097384830186889053855643199396950355641365399121943467260697275656566138757488422191038206041790440646010846906483481821452148647024279866121456878961727278524993027741131454",
            "n48_record_R_phi": "2.18601180104485835274682174521658027509676337614494616938991587022745599721356165278794758623331734857394790313547209080269093831428902549143231955655789047717800981289333253827319681063870261164147508144145216407161728660982714254809435838",
            "n51_record_R_phi": "2.3127609075529493953731337594998467838427553281436791492650874844497380620870361212473260585406199140240653276794271861973721475535642245593039234540157088169022125455199257331911866419530655415095432821340801886641370172428640004",
            "validator_n30_matches_record_within_1e-150": vb["n30_propagation"]["n30_matches_record_within_1e-150"],
            "validator_n30_strictly_better": vb["n30_propagation"]["strictly_better_n30"],
            "validator_n48_strictly_better": vb["n48_propagation"]["strictly_better_n48"],
            "validator_n51_strictly_better": vb["n51_propagation"]["strictly_better_n51"],
            "other_additive_thresholds_unchanged": vb["other_products"],
        },
        "caveats": [
            "Exhaustive 3-column evaluation covers the 66/84 triples with feasibility <=50,000 (320,664 of 2,321,040 ordered feasible triples); remaining 18 triples were only count-enumerated and randomly sampled.",
            "Randomized deep/constructive search is extensive evidence, not a proof that no lower n9 state exists anywhere.",
            "All outputs are confined to members/c7-e-w2; corridor unchanged; no solution claim.",
        ],
        "files": {
            "readme": "README.md",
            "submission": "submission.json",
            "baseline": "outputs/01_verify_baseline.json",
            "validator_baseline": "outputs/04_validate_baseline.json",
            "exhaustive_colrepl": "outputs/02_exhaustive_colrepl.json",
            "local_probes": "outputs/03_local_probes.json",
            "search_wave_summary": "outputs/10_summary.json",
            "worker_finals": "outputs/04_search_p90_w2_*.json",
            "worker_checkpoints": "outputs/04_p90_w2_*_state.json",
            "worker_logs": "outputs/05_p90_w2_*.log",
            "triple_counts": "outputs/07_triple_counts.json",
            "triple_eval_lowfeas": "outputs/07_exhaustive_triples_lowfeas.json",
            "triple_eval_le50000": "outputs/07_exhaustive_triples_le50000.json",
            "constructive": "outputs/08_constructive_multi90.json",
            "peer_poll": "outputs/09_peer_poll.json",
            "summary": "outputs/10_summary.json",
        },
        "corridor_unchanged": True,
        "no_solution_claim": True,
    }
    (ROOT / "submission.json").write_text(json.dumps(sub, indent=1))
    print("wrote submission.json keys:", list(sub))


if __name__ == "__main__":
    main()
