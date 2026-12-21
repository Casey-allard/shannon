"""Consolidate captured Round-2 d=6 outputs into outputs/summary.json."""
import hashlib
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "outputs")


def load(name):
    with open(os.path.join(OUT, name)) as f:
        return json.load(f)


def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    sa = load("seed6_analysis.json")
    ex = load("exact_small6_c4.json")
    vs = load("verification_seed_d6_M1120.json")
    sh = load("shared_verifier_start_d6_M1120.json")
    summary = {
        "agent": "lq-p1-w02",
        "pod": "pod1_d6_push",
        "round": "Round 2 (R2-1, task-29, tree-cf3b9aaf4be9b9c1)",
        "dimension": 6,
        "start_witness": "runs/round2/pod1_d6_push/START_d6_M1120.json",
        "start_sha256": sa["start_sha256"],
        "certified_baseline": "3.2588407547461085",
        "baseline_pow_6_decimal": vs["rate_comparison"]["baseline_pow_d_decimal"],
        "minimal_M_to_beat_certified_baseline": vs["rate_comparison"]["minimal_M_to_beat"],
        "M_to_the_1_over_6": vs["rate_comparison"]["M_to_the_1_over_d_decimal"],
        "best_verified_M": 1120,
        "improvement_found": False,
        "new_witness_above_1120": None,
        "note": "Only the read-only start witness is verified at M=1120. No d6 M>1120 independent set was constructed. M=1120 is below the certified baseline: 1120 < 1197.7848991700071 = baseline^6; minimal M to beat = 1198.",
        "start_verification": {
            "own_two_method_verifier": {
                "pass": vs["pass"],
                "method_A_bitmask_conflicts": vs["method_A_bitmask"]["conflicts"],
                "method_B_direct_conflicting_pairs": vs["method_B_direct"]["conflicting_pairs"],
                "pairs_checked": vs["method_B_direct"]["pairs_checked"],
                "distinct": vs["distinct"],
                "beats_certified_baseline": vs["rate_comparison"]["beats_certified_baseline"],
            },
            "shared_pod6_verifier": {
                "summary": sh.get("summary"),
                "tool_version": sh.get("version"),
                "all_ok": all(r.get("ok") for r in sh.get("results", [])) if isinstance(sh.get("results"), list) else None,
            },
        },
        "seed_structure": {
            "M": sa["M"],
            "conflicts_direct": sa["conflicts_direct"],
            "pairs": sa["pairs"],
            "free_vertices_cnt0": sa["free_vertices_cnt0"],
            "max_coverage_count": sa["max_coverage_count"],
            "coverage_histogram": sa["coverage_histogram"],
            "distinct_cover_sets": sa["distinct_cover_sets"],
            "distinct_cover_sets_by_size": sa["distinct_cover_sets_by_size"],
            "group_size_histogram": sa["group_size_histogram"],
            "single_cover_extras_max_by_c": {c: v["max_extra"] for c, v in sa["freed_extras_by_cover_size"].items()},
            "c1_private_extras_hist": sa["freed_extras_by_cover_size"]["1"]["hist"],
            "extras_computed_for_c_le_12": sum(v["count_cover_sets"] for c, v in sa["freed_extras_by_cover_size"].items() if int(c) <= 12),
            "skipped_cover_sets_c_gt_12": len(sa["skipped_cover_sets_c_gt_12"]),
        },
        "exact_single_cover_set_LNS_c_le_4": {
            "candidates": ex["candidates"],
            "solved_nontrivial": ex["solved_nontrivial"],
            "trivial_skipped_|F|<=|R|": ex["candidates"] - ex["solved_nontrivial"],
            "node_budget": ex["node_budget"],
            "aborted": ex["aborted"],
            "improvements_found": ex["improvements_found"],
            "best_delta": ex["best_delta"],
            "MIS_minus_c_by_c": ex["MIS_minus_c_by_c"],
            "interpretation": "For every cover set R of the M=1120 seed with |R|<=4 (all 16,102), the freed pool F_R={u:cover(u) subset R} has exact maximum independent set size exactly |R|. 15,216 were non-trivial and solved by bitset B&B (0 node-budget aborts); 886 singleton R had |F_R|=1. Hence no 1-for-k or k-for-(k+1) improving move of single-cover-set form with |R|<=4 exists from the seed.",
            "elapsed_sec": ex["elapsed_sec"],
        },
        "work_not_completed_before_wrapup": [
            "exact single-cover-set destroy moves for cover sizes c=5..12 (95,050 cover sets) and c=13..19 (1,776 cover sets): only extras statistics were computed, not MIS",
            "unions of 2-3 cover sets as destroy moves R",
            "plateau equal-size move enumeration / plateau walk from M=1120",
            "randomized larger LNS windows (e.g. radius-2 balls in Z_7^6) and tabu/simulated-annealing restarts",
            "a fast heuristic repair pass over c=5..12 cover-set freed pools (not launched before the stop order)",
        ],
        "conclusion": "Round-2 wrap-up: no verified d6 M>1120 witness was found. Best verified M remains 1120 (the START witness, re-verified 0-conflict by our two-method verifier and by the shared Pod-6 verifier). The captured exact negative evidence is limited to all single-cover-set destroy moves of size |R|<=4 from the M=1120 seed, plus full seed coverage/cover-set statistics. This is not a proof that M=1120 is optimal or maximal.",
    }
    with open(os.path.join(OUT, "summary.json"), "w") as f:
        json.dump(summary, f, indent=1)
        f.write("\n")
    print(json.dumps({"best_verified_M": summary["best_verified_M"], "improvement_found": summary["improvement_found"], "c4_solved": ex["solved_nontrivial"], "c4_improvements": ex["improvements_found"]}, indent=1))


if __name__ == "__main__":
    main()
