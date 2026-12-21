#!/usr/bin/env python3
"""Aggregate exact census outputs for lq-p3-w20 and compute artifact hashes."""
from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path

import z7lib as z

HERE = Path(__file__).resolve().parent


def load(name):
    return json.loads((HERE / name).read_text(encoding="utf-8"))


def main():
    closed = z.build_closed_masks()
    seed_ids = [z.encode(p) for p in z.parse_seed()]
    seed_ver = z.verify_ids_double(seed_ids, closed)
    assert seed_ver["both_zero_conflict"] and len(seed_ids) == 108
    B = Fraction(32588407547461085, 10 ** 16)
    baseline = {str(M): {"beats_baseline": Fraction(M) > B ** 4,
                         "root_float": float(Fraction(M)) ** (1 / 4)}
                for M in (108, 109, 110, 111, 112, 113)}
    loc = load("exact_local_r3.json")
    loc_recs = []
    for rec in loc["records"]:
        loc_recs.append({k: rec[k] for k in (
            "r", "combinations_enumerated", "pools_with_size_gt_r", "exact_bitset_mis_solves",
            "max_candidate_pool_size", "max_alpha", "max_excess_alpha_minus_r",
            "max_total_size_found", "exhaustive_for_this_r", "elapsed_s")})
    br = load("exact_blocker_repair.json")
    tw = load("twisted_translations.json")
    sa = load("slice_lns_axis.json")
    sf = load("slice_lns_affine100.json")
    lp = load("lp_fiber_result.json")
    mp = load("milp_probe20.json")
    lns = []
    for tag in ("trajA", "trajB", "trajC", "trajD"):
        d = load(f"lns_walk_{tag}.json")
        lns.append({k: d[k] for k in (
            "tag", "rng_seed", "steps_completed", "best_M", "gain_events",
            "accepted_ties_to_new_state", "same_state_proposals", "distinct_states_visited",
            "exact_pool_cache_entries", "elapsed_s")})
    aggregate = {
        "agent": "lq-p3-w20",
        "tree": "tree-cf3b9aaf4be9b9c1",
        "tasks": "lq-pod3",
        "shared_task": "task-24",
        "seed": {
            "path": str(z.SEED_PATH),
            "sha256": z.seed_sha256(),
            "M": 108,
            "double_verification": seed_ver,
        },
        "best_verified_M_overall": 108,
        "found_ge_109": False,
        "found_ge_113": False,
        "new_witnesses": [],
        "exact_baseline_check": baseline,
        "exact_local_r1_to_r3": loc_recs,
        "blocker_repair": {
            "unique_single_vertex_blocker_sets_tested": br["unique_single_vertex_blocker_sets_tested"],
            "hist_excess_alpha_minus_R": br["hist_excess_alpha_minus_R"],
            "best_M": br["best_M"],
        },
        "twisted_translation_union": {
            "automorphisms_tested": tw["automorphisms_tested"],
            "histogram_union_alpha": tw["histogram_union_alpha"],
            "best_M": tw["best_M"],
        },
        "slice_lns": {
            "axis": {"slices_tested": sa["slices_tested"], "hist_gain": sa["hist_gain"], "max_pool_size": sa["max_pool_size"], "best_M": sa["best_M"]},
            "affine_100_directions": {"slices_tested": sf["slices_tested"], "hist_gain": sf["hist_gain"], "max_pool_size": sf["max_pool_size"], "best_M": sf["best_M"]},
        },
        "lns_plateau_walk": lns,
        "lp_fiber_upper_bound": {"lp_upper_bound": lp["lp_upper_bound"], "ceil_lp": lp["ceil_lp"], "status": lp["status"], "solver": "SciPy HiGHS LP"},
        "milp_global_probe": {"status": mp["status"], "status_message": mp["status_message"], "time_limit_s": mp["time_limit_s"], "feasible_M": mp["chosen_M_from_threshold"], "mip_dual_bound_minus_sum": mp["mip_dual_bound"], "mip_gap": mp["mip_gap"], "note": "probe only; not used for optimality or record claim"},
        "hashes_sha256": {},
    }
    for p in sorted(HERE.iterdir()):
        if p.is_file() and p.name != "aggregate_results.json" and p.suffix in (".py", ".json", ".log", ".md"):
            aggregate["hashes_sha256"][p.name] = hashlib.sha256(p.read_bytes()).hexdigest()
    z.write_json(HERE / "aggregate_results.json", aggregate)
    print(json.dumps({k: v for k, v in aggregate.items() if k not in ("hashes_sha256", "seed", "exact_local_r1_to_r3")}, indent=2))


if __name__ == "__main__":
    main()
