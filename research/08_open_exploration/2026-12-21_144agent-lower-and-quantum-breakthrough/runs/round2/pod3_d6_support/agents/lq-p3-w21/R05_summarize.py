#!/usr/bin/env python3
"""Consolidate Round-2 attempt ledger and file hashes."""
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
    st = load("seed_structure.json")
    scan = load("lns_scan.json")
    lns = {}
    for tag, fn in [("fix3", "lns_milp_fix3.json"), ("fix2", "lns_milp_fix2.json"),
                    ("fix1_probe", "lns_milp_fix1_probe.json")]:
        try:
            d = load(fn)
        except FileNotFoundError:
            continue
        fam = d["families"][0]
        lns[tag] = {
            "n_solved": fam["n_solved"], "status_hist": fam["status_hist"],
            "max_alpha_minus_r_known": fam["max_alpha_minus_r_known"],
            "positive_gain": len(fam["positive_gain"]),
            "wall_seconds": fam["wall_seconds"],
            "best_known_gain_examples": fam["best_known_gain_examples"][:3],
        }
    small = load("exchange_smallR_summary.json")
    ledger = {
        "agent": "lq-p3-w21", "pod": "pod3_d6_support",
        "timeline_tree": "tree-cf3b9aaf4be9b9c1", "task_group": "lq-pod3",
        "shared_task": "task-31",
        "round": 2,
        "base_witness": st["base_witness"],
        "exact_checks": st["exact_checks"],
        "seed_structure": {
            "outside_vertices": st["outside_vertices"],
            "conflict_count_hist_outside": st["conflict_count_hist_outside"],
            "min_conflicts_outside": st["min_conflicts_outside"],
            "max_conflicts_outside": st["max_conflicts_outside"],
            "outside_conflict_graph": st["outside_conflict_graph"],
            "candidate_pool_sizes_le_k_outside": st["candidate_pool_sizes_le_k_outside"],
        },
        "lns_scan": {k: {kk: v[kk] for kk in ("n_regions", "max_r", "max_F", "sum_F")} for k, v in scan["families"].items()},
        "lns_milp": lns,
        "exhaustive_small_removal_k_le_2": small,
        "best_exact_size_found": 1120,
        "improvement_witness_found": False,
        "best_witness": None,
        "conclusion": ("No independent set of size >1120 was found. Base M=1120 verified exact. "
                       "All 214 C7^3 slices and all 233 C7^4 slabs with F>r solved to HiGHS optimality with no gain "
                       "(max gains 0 and -4; all remaining slices/slabs have alpha(F)<=F<=r trivially). "
                       "Exhaustive small removals k<=2 (234 single-blocker and 28581 pair candidates) max gain 0. "
                       "Five-dimensional layer MILP probe (3 of 42 regions with F>r) hit the 20 s wall time limit with poor incumbents; "
                       "bands scanned but not MILP-solved. No global optimality claim."),
    }
    with open(os.path.join(HERE, "results", "attempt_ledger.json"), "w", encoding="utf-8") as f:
        json.dump(ledger, f, indent=2, sort_keys=True)
    hashes = {}
    for fname in sorted(os.listdir(HERE)):
        p = os.path.join(HERE, fname)
        if os.path.isfile(p):
            hashes[fname] = sha256(p)
    for fname in sorted(os.listdir(os.path.join(HERE, "results"))):
        p = os.path.join(HERE, "results", fname)
        if os.path.isfile(p):
            hashes["results/" + fname] = sha256(p)
    with open(os.path.join(HERE, "results", "file_hashes.json"), "w", encoding="utf-8") as f:
        json.dump(hashes, f, indent=2, sort_keys=True)
    print("wrote attempt_ledger.json; hashed", len(hashes), "files")


if __name__ == "__main__":
    main()
