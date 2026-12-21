#!/usr/bin/env python3
"""Exact repair for every distinct blocker set R=B(v) of an outside vertex.

This extends the exhaustive r<=3 seed-deletion census to all blocker sets that
arise from a single outside vertex (sizes 1..9), including sets of size >=4.
For each distinct R, Cand(R) = {outside u : B(u) subset R} and we solve
alpha(Cand(R)) exactly by bitset branch-and-bound.  If alpha > |R|, replacing
the |R| conflicting seed points by the independent set in Cand(R) increases
108 to 108-|R|+alpha.
"""
from __future__ import annotations

import datetime as dt
import json
import time
from collections import Counter
from pathlib import Path

import z7lib as z
from exact_local import prepare, candidate_vertices, solve_candidate_pool


def main():
    t0 = time.time()
    ts = dt.datetime.now(dt.timezone.utc).isoformat()
    closed, seed_ids, seed_pos, seed_mask, outside, outside_mask, groups, blocker_mask = prepare()
    unique_R = {}
    for v in outside:
        bm = blocker_mask[v]
        unique_R.setdefault(bm, []).append(v)
    records = []
    best_size = 108
    best_ids = seed_ids[:]
    best_info = None
    hist_excess = Counter()
    for idx, (Rmask, witnesses) in enumerate(sorted(unique_R.items(), key=lambda kv: (kv[0].bit_count(), kv[0]))):
        r = Rmask.bit_count()
        R_positions = [k for k in range(108) if (Rmask >> k) & 1]
        cand = candidate_vertices(Rmask, groups)
        n = len(cand)
        alpha, chosen, _ = solve_candidate_pool(cand, closed, outside_mask)
        excess = alpha - r
        hist_excess[str(excess)] += 1
        total = 108 - r + alpha
        # The optimum chosen replacement may use only a subset of R as blockers.
        used_mask = 0
        for gid in chosen:
            used_mask |= blocker_mask[gid]
        r_used = used_mask.bit_count()
        actual_total = 108 - r_used + alpha
        rec = {
            "R_positions": R_positions,
            "R_global_ids": [seed_ids[k] for k in R_positions],
            "R_size": r,
            "witness_outside_global_ids": witnesses,
            "candidate_pool": cand,
            "candidate_pool_size": n,
            "alpha_exact": alpha,
            "excess": excess,
            "resulting_total": total,
            "actual_used_blocker_count": r_used,
            "actual_resulting_total": actual_total,
            "chosen_global_ids": chosen,
        }
        if total >= 108 or excess >= 0 or actual_total >= 108:
            records.append(rec)
        if actual_total > best_size:
            used_positions = [k for k in range(108) if (used_mask >> k) & 1]
            kept = [seed_ids[k] for k in range(108) if k not in set(used_positions)]
            sol = kept + chosen
            ver = z.verify_ids_double(sol, closed)
            assert ver["both_zero_conflict"] and len(sol) == actual_total
            best_size = actual_total
            best_ids = sol
            best_info = rec
            best_info["verification"] = ver
            print(f"IMPROVED M={actual_total} via R size {r}, used {r_used}, pool {n}, alpha {alpha}", flush=True)
        elif total == 108 and best_info is None:
            best_info = rec
    out = {
        "script": "exact_blocker_repair.py",
        "timestamp_utc": ts,
        "elapsed_s": time.time() - t0,
        "seed_sha256": z.seed_sha256(),
        "unique_single_vertex_blocker_sets_tested": len(unique_R),
        "hist_excess_alpha_minus_R": {str(k): v for k, v in sorted(hist_excess.items(), key=lambda kv: int(kv[0]))},
        "best_M": best_size,
        "best_info": best_info,
        "records_total_ge_108_or_excess_nonneg": records,
        "best_final_verification": z.verify_ids_double(best_ids, closed),
    }
    if best_size > 108:
        wf = z.HERE / f"lq-p3-w20-discrete_z7-d4-M{best_size}-v1.json"
        out["witness_file"] = str(wf)
        z.write_json(wf, {
            "witness_id": f"lq-p3-w20-d4-M{best_size}-v1",
            "kind": "discrete_z7", "d": 4, "claimed_M": best_size,
            "points": [list(z.decode(i)) for i in best_ids],
            "source": {"pod": "pod3_blowup", "agent": "lq-p3-w20", "method": "exact repair of a single outside vertex blocker set; bitset MIS"},
            "notes": "Exact integer independent set in Z7^4, zero conflicts by centers-bitset and direct pairwise verification.",
        })
    outp = z.HERE / "exact_blocker_repair.json"
    z.write_json(outp, out)
    print(json.dumps({k: v for k, v in out.items() if k not in ("records_total_ge_108_or_excess_nonneg", "best_final_verification")}, indent=2))
    print("best_final_verification:", out["best_final_verification"]["M"], out["best_final_verification"]["both_zero_conflict"])


if __name__ == "__main__":
    main()
