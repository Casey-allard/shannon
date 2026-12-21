"""Read all captured outputs in this directory and emit outputs/summary.json."""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "outputs")


def load(name):
    with open(os.path.join(OUT, name)) as f:
        return json.load(f)


def main():
    seed = load("seed_analysis.json")
    covers = load("cover_analysis.json")
    lns = load("lns_exact_covers.json")
    windows = load("window_exploration.json")
    sample = load("test_windows_sample.json")
    plateau = load("plateau_scan.json")
    ver_seed = load("verification_seed_d5_M367.json")
    ver_plat = load("plateau_neighbors_verification.json")

    res = sample["results"]
    max_rand = max(r["bis_rand"] for r in res)
    mindeg_equal = sum(1 for r in res if r["bis_mindeg"] == r["R"])
    mindeg_gt = sum(1 for r in res if r["bis_mindeg"] > r["R"])
    summary = {
        "agent": "lq-p1-w02",
        "pod": "pod1_lower_records",
        "dimension": 5,
        "certified_baseline": "3.2588407547461085",
        "minimal_M_to_beat_certified_baseline": 368,
        "best_verified_M": 367,
        "improvement_found": False,
        "new_witness_above_367": None,
        "note": "The only verified M=367 object is the read-only seed (copied inputs only); no witness >367 was constructed. Best verified M=367 does NOT beat the certified baseline (367 < 367.54938007497844 = baseline^5).",
        "seed_verification": {
            "input": "seeds/d5_M367.txt (read-only)",
            "seed_sha256": seed["seed_sha256"],
            "M": ver_seed["M"],
            "pass": ver_seed["pass"],
            "method_A_bitmask_conflicts": ver_seed["method_A_bitmask"]["conflicts"],
            "method_B_direct_conflicting_pairs": ver_seed["method_B_direct"]["conflicting_pairs"],
            "pairs_checked": ver_seed["method_B_direct"]["pairs_checked"],
            "beats_certified_baseline": ver_seed["rate_comparison"]["beats_certified_baseline"],
            "M_to_the_1_over_5": ver_seed["rate_comparison"]["M_to_the_1_over_d_decimal"],
        },
        "seed_structure": {
            "max_coverage_count": seed["max_coverage_count"],
            "free_vertices_cnt0": seed["free_vertices_cnt0"],
            "coverage_histogram": seed["coverage_histogram"],
            "private_size_histogram": seed["private_size_histogram"],
            "exact_single_point_exchange_max": seed["exact_single_point_exchange_max"],
            "exact_single_point_exchange_histogram": seed["exact_single_point_exchange_histogram"],
            "distinct_cover_sets": covers["distinct_cover_sets"],
            "distinct_cover_sets_by_size": covers["distinct_cover_sets_by_size"],
        },
        "exact_single_cover_set_LNS": {
            "destroy_moves_solved": lns["n_destroy_moves"],
            "trivial_skipped_because_|F|<=|R|": covers["distinct_cover_sets"] - lns["n_destroy_moves"],
            "node_budget": lns["node_budget"],
            "aborted": lns["aborted_count"],
            "improving_moves": lns["improving_count"],
            "mis_minus_c_by_c": lns["mis_minus_c_by_c"],
            "interpretation": "For every one of the 16,031 non-trivial cover sets R (|R|<=10), the exact maximum independent set of the freed pool F_R={v:cover(v) subset R} has size exactly |R|. No 1-for-k or k-for-(k+1) improving move of this form exists from the seed.",
        },
        "window_statistics": {
            "radius2_all_16807_centers": windows["radius2"],
            "4d_fibers": {"R_range": windows["4d_fibers"]["R_range"], "F_range": windows["4d_fibers"]["F_range"]},
            "slabs_w2": {"R_range": [min(s[0] for s in windows["slabs_w2"]), max(s[0] for s in windows["slabs_w2"])], "F_range": [min(s[1] for s in windows["slabs_w2"]), max(s[1] for s in windows["slabs_w2"])]},
            "slabs_w3": {"R_range": [min(s[0] for s in windows["slabs_w3"]), max(s[0] for s in windows["slabs_w3"])], "F_range": [min(s[1] for s in windows["slabs_w3"]), max(s[1] for s in windows["slabs_w3"])]},
            "3d_fibers": {"R_range": windows["3d_fibers"]["R_range"], "F_range": windows["3d_fibers"]["F_range"]},
            "2d_fibers": {"R_range": windows["2d_fibers"]["R_range"], "F_range": windows["2d_fibers"]["F_range"]},
        },
        "radius2_sample_repair": {
            "n_centers_tested": len(res),
            "centers": [r["center"] for r in res],
            "|R|_list": [r["R"] for r in res],
            "|F|_list": [r["F"] for r in res],
            "randomized_greedy_300_best_max": max_rand,
            "mindeg_greedy_equal_to_|R|_count": mindeg_equal,
            "mindeg_greedy_below_|R|_count": len(res) - mindeg_equal - mindeg_gt,
            "mindeg_greedy_strictly_above_|R|_count": mindeg_gt,
            "rand_greedy_min": min(r["bis_rand"] for r in res),
            "rand_greedy_max": max_rand,
            "improvement_found": False,
            "interpretation": "On 20 sampled radius-2 windows the dynamic min-degree greedy repair from scratch equals |R| in 18/20 cases and falls short in 2/20 (67 vs |R|=69 at center 4433; 69 vs |R|=70 at center 5333); random-order greedy reaches only 46-55. No repair exceeded |R| in any sampled window (so no M=368 candidate).",
        },
        "plateau_exploration": {
            "alternative_MIS_counts_by_|R|": plateau["alt_mis_counts_by_R_size"],
            "total_equal_size_moves_with_multiplicity": plateau["total_moves"],
            "cover_sets_with_alternatives": plateau["cover_sets_with_alternatives"],
            "unique_neighboring_367_states": plateau["unique_neighbor_states"],
            "all_27_neighbors_verified": ver_plat["all_pass"],
            "neighbor_verification_conflicts_all_zero": ver_plat["all_pass"],
            "interpretation": "Exact enumeration of all maximum independent sets of every freed pool F_R (|R|<=10) gives 1,993 alternative equal-size replacements; these produce exactly 27 distinct neighboring 367-point independent sets (all independently 0-conflict verified). Plateau enumeration beyond depth 1 and BFS were not run within the interrupted session.",
        },
        "conclusion": "No verified M>=368 independent set in Z_7^5 was found. Best verified M remains 367 (the seed), which is an intermediate record only and is NOT above the certified baseline. The saved exact negative evidence covers all single-cover-set destroy moves and depth-1 plateau moves from this seed plus sampled radius-2 repairs; it is not a proof that alpha(C7^5)=367.",
    }
    with open(os.path.join(OUT, "summary.json"), "w") as f:
        json.dump(summary, f, indent=1)
        f.write("\n")
    print(json.dumps({
        "best_verified_M": summary["best_verified_M"],
        "improvement_found": summary["improvement_found"],
        "single_cover_set_moves": lns["n_destroy_moves"],
        "improving_moves": lns["improving_count"],
        "plateau_total_moves": plateau["total_moves"],
        "plateau_unique_neighbors": plateau["unique_neighbor_states"],
        "neighbors_verified": ver_plat["all_pass"],
        "radius2_sample_mindeg_equal_count": mindeg_equal,
    }, indent=1))


if __name__ == "__main__":
    main()
