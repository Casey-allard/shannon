#!/usr/bin/env python3
"""Exhaustive exact seed-deletion LNS for r = 1,2,3 (and optional larger r).

For R a subset of seed positions, let
  Cand(R) = {v outside seed : B(v) subset R},
where B(v) is the set of seed points conflicting with v.

The best independent set obtainable by deleting exactly R's conflicts and
replacing with outside vertices is 108 - |R| + alpha(Cand(R)).  Hence an
improving independent set with blocker set R exists iff alpha(Cand(R)) > |R|.
For a fixed small r we enumerate ALL C(108,r) choices of R, solve alpha exactly
with bitset branch-and-bound, and record the census.  Any improvement is
verified by the two independent exact methods and written as a witness.
"""
from __future__ import annotations

import argparse
import datetime as dt
import itertools
import json
import time
from collections import Counter

import z7lib as z
from mis_bitset import max_independent_set, mask_to_vertices


def prepare():
    closed = z.build_closed_masks()
    seed_ids = [z.encode(p) for p in z.parse_seed()]
    seed_pos = {gid: k for k, gid in enumerate(seed_ids)}
    seed_mask = 0
    for gid in seed_ids:
        seed_mask |= 1 << gid
    full = (1 << z.NV) - 1
    outside_mask = full ^ seed_mask
    outside = [v for v in range(z.NV) if v not in seed_pos]

    groups: dict[int, list[int]] = {}
    blocker_mask: dict[int, int] = {}
    for v in outside:
        bm = 0
        m = closed[v] & seed_mask
        while m:
            b = m & -m
            gid = b.bit_length() - 1
            bm |= 1 << seed_pos[gid]
            m ^= b
        assert bm != 0
        blocker_mask[v] = bm
        groups.setdefault(bm, []).append(v)
    return closed, seed_ids, seed_pos, seed_mask, outside, outside_mask, groups, blocker_mask


def candidate_vertices(Rmask: int, groups: dict[int, list[int]]) -> list[int]:
    out: list[int] = []
    sub = Rmask
    while sub:
        if sub in groups:
            out.extend(groups[sub])
        sub = (sub - 1) & Rmask
    out.sort()
    return out


def solve_candidate_pool(cand: list[int], closed: list[int], outside_mask: int) -> tuple[int, list[int], int]:
    """Exact alpha of the conflict graph induced by cand (outside seed)."""
    n = len(cand)
    if n == 0:
        return 0, [], 1
    local = {gid: i for i, gid in enumerate(cand)}
    # Work in the complement (compatibility graph) and find a maximum clique.
    comp = [0] * n
    for i, gid in enumerate(cand):
        # Non-neighbours among outside vertices, intersected with the pool.
        gm = outside_mask & ~closed[gid]
        m = gm
        row = 0
        while m:
            b = m & -m
            j = local.get(b.bit_length() - 1)
            if j is not None:
                row |= 1 << j
            m ^= b
        comp[i] = row
    # max_independent_set expects conflict masks; conflict among outside is closed minus self.
    conflict = [0] * n
    for i, gid in enumerate(cand):
        gm = closed[gid] & outside_mask
        m = gm
        row = 0
        while m:
            b = m & -m
            j = local.get(b.bit_length() - 1)
            if j is not None:
                row |= 1 << j
            m ^= b
        conflict[i] = row
    # Use max_clique on comp directly (same as max_independent_set(conflict), avoiding recompute).
    from mis_bitset import max_clique
    omega, mask = max_clique(comp, n)
    return omega, [cand[i] for i in mask_to_vertices(mask)], 1


def write_witness_if_improved(candidates_by_size: dict) -> None:
    pass


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--max-r", type=int, default=3)
    ap.add_argument("--tag", default="exact_local")
    args = ap.parse_args()

    t0 = time.time()
    ts = dt.datetime.now(dt.timezone.utc).isoformat()
    closed, seed_ids, seed_pos, seed_mask, outside, outside_mask, groups, blocker_mask = prepare()
    seed_set = set(seed_ids)
    best_overall = 108
    best_solution = seed_ids[:]
    records = []
    for r in range(1, args.max_r + 1):
        tr = time.time()
        total = 0
        pools_gt_r = 0
        mis_runs = 0
        max_pool = 0
        max_alpha = 0
        max_excess = -10**9
        max_total = 108
        best_R_alpha = None
        hist_pool = Counter()
        hist_alpha = Counter()
        hist_total = Counter()
        improvement_found = None
        best_size_any = 108
        best_any_ids = seed_ids[:]
        for R in itertools.combinations(range(108), r):
            total += 1
            Rmask = 0
            for k in R:
                Rmask |= 1 << k
            cand = candidate_vertices(Rmask, groups)
            npool = len(cand)
            if npool > max_pool:
                max_pool = npool
            hist_pool[min(npool, 100)] += 1
            if npool <= r:
                alpha = npool  # alpha <= |pool| <= r, no need to solve
                chosen = [] if False else cand
            else:
                pools_gt_r += 1
                alpha, chosen, _ = solve_candidate_pool(cand, closed, outside_mask)
                mis_runs += 1
            if alpha > max_alpha:
                max_alpha = alpha
            excess = alpha - r
            if excess > max_excess:
                max_excess = excess
                best_R_alpha = {"R_positions": list(R), "R_global_ids": [seed_ids[k] for k in R], "alpha": alpha, "pool": npool, "chosen_global_ids": chosen}
            hist_alpha[min(alpha, 100)] += 1
            total_size = 108 - r + alpha
            hist_total[min(total_size, 108)] += 1
            if total_size > max_total:
                max_total = total_size
            if total_size > best_size_any:
                best_size_any = total_size
                kept = [seed_ids[k] for k in range(108) if k not in set(R)]
                best_any_ids = kept + chosen
            if alpha > r:
                # Construct, exactly verify, and save prominently.
                kept = [seed_ids[k] for k in range(108) if k not in set(R)]
                sol_ids = kept + chosen
                ver = z.verify_ids_double(sol_ids, closed)
                assert ver["both_zero_conflict"], ver
                assert len(sol_ids) == total_size
                improvement_found = {
                    "r": r,
                    "R_positions": list(R),
                    "R_global_ids": [seed_ids[k] for k in R],
                    "alpha": alpha,
                    "chosen_global_ids": chosen,
                    "M": len(sol_ids),
                    "verification": ver,
                }
                if len(sol_ids) > best_overall:
                    best_overall = len(sol_ids)
                    best_solution = sol_ids
                break
        rec = {
            "r": r,
            "combinations_enumerated": total,
            "pools_with_size_gt_r": pools_gt_r,
            "exact_bitset_mis_solves": mis_runs,
            "max_candidate_pool_size": max_pool,
            "max_alpha": max_alpha,
            "max_excess_alpha_minus_r": max_excess,
            "max_total_size_found": max_total,
            "exhaustive_for_this_r": improvement_found is None,
            "hist_pool_capped_at_100": {str(k): v for k, v in sorted(hist_pool.items())},
            "hist_alpha_capped_at_100": {str(k): v for k, v in sorted(hist_alpha.items())},
            "hist_total_capped_at_108": {str(k): v for k, v in sorted(hist_total.items())},
            "best_excess_example": best_R_alpha,
            "improvement_found": improvement_found,
            "elapsed_s": time.time() - tr,
        }
        records.append(rec)
        print(json.dumps({k: v for k, v in rec.items() if k not in ("hist_pool_capped_at_100", "hist_alpha_capped_at_100", "hist_total_capped_at_108")}, indent=2), flush=True)
        if improvement_found is not None:
            # Witness written below at current best.
            break

    out = {
        "script": "exact_local.py",
        "timestamp_utc": ts,
        "elapsed_s": time.time() - t0,
        "seed_sha256": z.seed_sha256(),
        "seed_M": 108,
        "max_r_attempted": args.max_r,
        "records": records,
        "best_overall_M": best_overall,
        "best_overall_verification": z.verify_ids_double(best_solution, closed),
    }
    if best_overall > 108:
        pts = [list(z.decode(i)) for i in best_solution]
        wf = z.HERE / f"lq-p3-w20-discrete_z7-d4-M{best_overall}-v1.json"
        out["witness_file"] = str(wf)
        z.write_json(wf, {
            "witness_id": f"lq-p3-w20-d4-M{best_overall}-v1",
            "kind": "discrete_z7",
            "d": 4,
            "claimed_M": best_overall,
            "points": pts,
            "source": {
                "pod": "pod3_blowup",
                "agent": "lq-p3-w20",
                "method": "exact seed-deletion LNS with exhaustive small-R enumeration and bitset MIS repair",
            },
            "notes": "Exact integer-coordinate independent set obtained from seed M=108 by an improving exact repair; verified by centers-bitset closed-neighborhood and direct pairwise methods.",
        })
    outp = z.HERE / f"{args.tag}.json"
    z.write_json(outp, out)
    print(json.dumps({"best_overall_M": best_overall, "self_verified": out["best_overall_verification"]["both_zero_conflict"], "output": str(outp)}, indent=2))


if __name__ == "__main__":
    main()
