#!/usr/bin/env python3
"""Consolidate the exact attempt ledger for lq-p3-w21 from result JSON files."""
import hashlib
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))


def load(name):
    with open(os.path.join(HERE, "results", name), "r", encoding="utf-8") as f:
        return json.load(f)


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    seed = load("seed_structure.json")
    k1 = load("exchange_K1.json")
    k2 = load("exchange_K2.json")
    k3 = load("exchange_K3.json")
    lns = {}
    for kind in ("slabs", "layers", "slices"):
        d = load(f"lns_milp_{kind}.json")
        fam = d["families"][0]
        lns[kind] = {
            "n_regions": fam["n_regions"],
            "status_hist": fam["status_hist"],
            "max_F": fam["max_F"],
            "max_alpha_minus_r": fam["max_alpha_minus_r"],
            "positive_gain_regions": len(fam["positive_gain_regions"]),
            "wall_seconds": fam["wall_seconds"],
            "best": d["best"],
        }
    small = load("exchange_smallR_summary.json")

    ledger = {
        "agent": "lq-p3-w21",
        "timeline_tree": "tree-cf3b9aaf4be9b9c1",
        "task_group": "lq-pod3",
        "shared_task": "task-24",
        "d": 5,
        "seed": {
            "path": "seeds/d5_M367.txt",
            "sha256": seed["seed_sha256"],
            "M": seed["M"],
            "exact_independence": {
                "bitmask_closed_neighborhoods": "PASS (N[p] & S == {p} for all 367 p)",
                "direct_cyclic_pairwise": "PASS (67161 pairs, min Chebyshev cyclic separation 2)",
            },
        },
        "seed_structure": {
            "outside_vertices": seed["outside_vertices"],
            "conflict_count_hist_outside": seed["conflict_count_hist_outside"],
            "candidate_pool_sizes_le_k": seed["candidate_pool_sizes_le_k"],
            "outside_conflict_graph": seed["outside_conflict_graph"],
            "one_d_slices": seed["one_d_slices"],
            "two_d_slices_fix3": seed["two_d_slices_fix3"],
            "two_coord_fibers_fix2": seed["two_coord_fibers_fix2"],
        },
        "exchange_milp_seed_plus_pool_K": {
            "K1": {k: k1[k] for k in ("pool_size_outside", "nvar", "conflict_edge_constraints", "status", "objective_max_size", "solve_seconds", "mip_node_count", "selected_verified_independent")},
            "K2": {k: k2[k] for k in ("pool_size_outside", "nvar", "conflict_edge_constraints", "status", "objective_max_size", "solve_seconds", "mip_node_count", "selected_seed", "selected_outside", "removed_seed_ids", "selected_verified_independent")},
            "K3": {k: k3[k] for k in ("pool_size_outside", "nvar", "conflict_edge_constraints", "status", "solve_seconds", "mip_node_count", "mip_dual_bound", "mip_gap", "selected_total", "max_selected_fraction")},
            "note": "K1 and K2 proved optimal 367 (max independent set in seed union candidates). K3 hit the 240 s solver time limit with HiGHS dual bound 373 and an unhelpful incumbent 63; status='time_limit', not a certificate of optimality or infeasibility.",
        },
        "exact_destroy_reoptimize_lns": lns,
        "exhaustive_small_removal": {
            "K": small["Kmax"],
            "distinct_conflict_sets_by_size": small["distinct_conflict_sets_by_size"],
            "by_k": [{k: v for k, v in s.items() if k not in ("max_P_pts", "best_examples")} for s in small["by_k"]],
            "note": "Every R of size k that is a union of conflict sets C(v) of outside vertices was enumerated and P(R)={v outside: C(v) subset R} solved for MIS exactly by bitset branch-and-bound. No gain >0 for k<=3.",
        },
        "best_exact_size_found": 367,
        "baseline_beating_witness_found": False,
        "best_witness": None,
        "conclusion": "No independent set of size >=368 was found in Z7^5. The seed 367 is exactly verified. Exact MILP proved no improvement inside every 49-cell C7^2 slice, every 343-cell C7^3 slab, every 2401-cell C7^4 layer, the K<=2 conflict-exchange pools, and exhaustive removals of <=3 seed vertices. K=3 full-pool exchange MILP and width-2/3 coordinate-band LNS remain undecided (not run to optimality).",
    }
    out_path = os.path.join(HERE, "results", "attempt_ledger.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(ledger, f, indent=2, sort_keys=True)
    print("wrote", out_path)

    # hashes of all deliverable files
    hashes = {}
    for fname in sorted(os.listdir(HERE)):
        p = os.path.join(HERE, fname)
        if os.path.isfile(p):
            hashes[fname] = sha256(p)
    for sub in ("results",):
        for fname in sorted(os.listdir(os.path.join(HERE, sub))):
            p = os.path.join(HERE, sub, fname)
            if os.path.isfile(p):
                hashes[f"{sub}/{fname}"] = sha256(p)
    with open(os.path.join(HERE, "results", "file_hashes.json"), "w", encoding="utf-8") as f:
        json.dump(hashes, f, indent=2, sort_keys=True)
    print("hashed", len(hashes), "files")


if __name__ == "__main__":
    main()
