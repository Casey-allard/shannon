#!/usr/bin/env python3
"""Aggregate completed two-layer band MILP release outputs into results.json.

Reads every output/band_*.json that finished before the Round-2 wrap-up.
No computation is performed here beyond aggregation and hash reporting.
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE / "output"


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    records = []
    witnesses = []
    for p in sorted(OUT.glob("band_*.json")):
        with open(p) as f:
            rec = json.load(f)
        rec["tag"] = p.stem.replace("band_", "")
        rec["output_file"] = p.name
        rec["output_sha256"] = sha256_file(p)
        records.append(rec)
        if rec.get("improved_over_1120"):
            witnesses.append({"path": rec.get("witness_path"), "d": 6,
                              "M": rec.get("incumbent_total_M"), "kind": "discrete_z7",
                              "sha256": rec.get("witness_sha256")})
    planned = [(j, c) for j in range(6) for c in range(7)]
    done_tags = {r["tag"] for r in records}
    missing = []
    for j, c in planned:
        tag = f"c{j}_v{c}_{(c + 1) % 7}"
        if tag not in done_tags:
            missing.append({"coord": j, "c": c, "band_values": [c, (c + 1) % 7], "tag": tag})
    n = len(records)
    opt = [r for r in records if r["milp"]["status"] == 0]
    tmo = [r for r in records if r["milp"]["status"] == 1]
    other = [r for r in records if r["milp"]["status"] not in (0, 1)]
    best_M = 1120
    for r in records:
        if r.get("incumbent_total_M") is not None and r["milp"]["status"] in (0, 1):
            best_M = max(best_M, r["incumbent_total_M"])

    cand_counts = {}
    cc_path = HERE / "band_candidate_counts.json"
    if cc_path.exists():
        with open(cc_path) as f:
            cand_counts = json.load(f)

    results = {
        "agent": "lq-p3-w05",
        "pod": "pod3_d6_support",
        "task": "task-31 / R2-1 / R2-4: 2-layer band MILP releases around d6 M=1120",
        "timeline_tree": "tree-cf3b9aaf4be9b9c1",
        "shared_task": "task-31",
        "status": "killed (no band improvement >1120 found; partial exactness: 3/42 band optima proved, 4 time-limited, 35 not completed at wrap-up)",
        "base_witness": "runs/round2/pod3_d6_support/common/base/witness_d6_M1120.json",
        "base_M": 1120,
        "target_threshold_M": 1198,
        "formulation": "For axis j and adjacent cyclic value band {c,c+1 mod 7}: freeze the M=1120 "
                       "points with x_j outside the band; candidate pool = band vertices not in the "
                       "closed 3^6-neighborhood of any frozen point; exact conflict graph among "
                       "candidates (cyclic L_inf<=1); maximize sum x_v, x binary, x_u+x_v<=1 per "
                       "conflict edge via scipy.optimize.milp (HiGHS). Total = frozen + band optimum.",
        "time_limits_requested": {"coord0_s": 120.0, "other_coords_s": 45.0},
        "time_limit_note": "HiGHS time_limit behaves as CPU/solver time; under concurrent campaign load "
                           "(load average ~350 across 141 Python processes) wall times were 3-5x larger; "
                           "the orchestration wrapper killed subprocesses at tlim+180 s wall, so the 35 "
                           "unfinished bands have no record (not negative results).",
        "summaries": {
            "n_planned": 42,
            "n_completed": n,
            "n_missing": len(missing),
            "n_milp_status_optimal": len(opt),
            "n_milp_status_time_limit": len(tmo),
            "n_other_status": len(other),
            "proved_no_improvement_bands": [r["tag"] for r in opt
                                            if not r["improved_over_1120"]],
            "timed_out_bands": [r["tag"] for r in tmo],
            "n_improvements": len(witnesses),
            "best_M_found": best_M,
            "improves_over_1120": best_M > 1120,
        },
        "witnesses": witnesses,
        "records": records,
        "missing_bands": missing,
        "candidate_counts_all42": cand_counts,
        "blocker_ledger": [
            {"band": r["tag"], "milp_status": r["milp"]["status"],
             "incumbent": r.get("incumbent"),
             "dual_bound": r["milp"].get("mip_dual_bound"),
             "mip_gap": r["milp"].get("mip_gap"),
             "nodes": r["milp"].get("mip_node_count"),
             "solve_time_s": r["milp"].get("solve_time_s")}
            for r in records if r["milp"]["status"] != 0
        ] + [{"band": m["tag"], "status": "not_completed_at_wrapup"} for m in missing],
    }
    with open(HERE / "results.json", "w") as f:
        json.dump(results, f, indent=1, sort_keys=True)
        f.write("\n")
    print(json.dumps(results["summaries"], indent=1))
    print("wrote results.json records=", n)


if __name__ == "__main__":
    main()
