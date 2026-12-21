#!/usr/bin/env python3
"""Aggregate exact MILP outcomes for lq-p1-w04 into outputs/summary.json.

Re-verifies every recovered solution file with the two-method exact verifier
and records solver statuses / dual bounds / gaps honestly.
"""
import argparse
import datetime
import decimal
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import c7common as C  # noqa: E402

# Primary runs corresponding to the assignment (d2/d3 validation, d4 validation, d5 attempt)
PRIMARY_RUNS = [
    ("d2", "d2_allcuts"),
    ("d3", "d3_allcuts_v2"),
    ("d4", "d4_allcuts_v2"),
    ("d5", "d5_allcuts_t60"),
]
# Auxiliary validation runs (d2 without any global alpha_d cut; d3 without global alpha_3 cut)
AUX_RUNS = [
    ("d2_first_principles_no_global_cut", "d2_cuts1"),
    ("d3_no_global_cut", "d3_cuts12"),
]
SEED_INFO = {
    4: {"seed_file": "d4_M108.txt", "seed_M": 108},
    5: {"seed_file": "d5_M367.txt", "seed_M": 367},
}
BASELINE = "3.2588407547461085"


def summarize_run(od, tag):
    rp = os.path.join(od, f"{tag}_result.json")
    with open(rp, "r", encoding="utf-8") as f:
        r = json.load(f)
    rf = r["result_fields"]
    entry = {
        "tag": tag,
        "d": r["d"],
        "result_path": f"outputs/{tag}_result.json",
        "solve_seconds": r["solve_seconds"],
        "time_limit_requested_seconds": r["header"]["args"]["time_limit"],
        "model": {
            "n_vars": r["header"]["model"]["n_vars"],
            "n_rows": r["header"]["model"]["n_rows"],
            "n_nonzeros": r["header"]["model"]["n_nonzeros"],
            "cuts": r["header"]["model"]["cuts"],
            "fix_origin": r["header"]["model"]["fix_origin"],
            "n_forced_zero_besides_origin": r["header"]["model"]["n_forced_zero_besides_origin"],
            "model_sha256": r["header"]["model"]["model_sha256"],
        },
        "solver_fields": rf,
        "solver_status_scipy": rf["status"],
        "solver_success": rf["success"],
        "solver_message": rf["message"],
        "objective_fun": rf["fun"],
        "mip_dual_bound_on_neg_sum_x": rf["mip_dual_bound"],
        "mip_gap": rf["mip_gap"],
        "mip_node_count": rf["mip_node_count"],
        "seed_report": r["header"].get("seed_report"),
        "solution_recovered": r["solution_recovered"],
    }
    if rf["mip_dual_bound"] is not None:
        entry["valid_upper_bound_on_M"] = float(-rf["mip_dual_bound"])
    else:
        entry["valid_upper_bound_on_M"] = None
    if rf["fun"] is not None:
        entry["incumbent_cardinality"] = int(round(-rf["fun"]))
    else:
        entry["incumbent_cardinality"] = None
    sp = os.path.join(od, f"{tag}_solution.json")
    if os.path.exists(sp):
        with open(sp, "r", encoding="utf-8") as f:
            sol = json.load(f)
        v, _ = C.verify_discrete(sol["points"], sol["d"], claimed_M=sol["claimed_M"])
        entry["solution_path"] = f"outputs/{tag}_solution.json"
        entry["recovered_points_M"] = len(sol["points"])
        entry["independent_reverification_pass"] = v["pass"]
        entry["independent_reverification"] = {
            "method_bitmask_pass": v["method_bitmask"]["pass"],
            "method_pairs_pass": v["method_pairs"]["pass"],
            "points_sha256_canonical": v["points_sha256_canonical"],
            "M": v["M"],
        }
        entry["stored_points_sha256_matches_recomputed"] = (
            sol["exact_verification"]["points_sha256_canonical"]
            == v["points_sha256_canonical"]
        )
    else:
        entry["solution_path"] = None
        entry["recovered_points_M"] = None
        entry["independent_reverification_pass"] = None
    return entry


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--outputs-dir", default=os.path.join(HERE, "..", "outputs"))
    args = ap.parse_args()
    od = os.path.abspath(args.outputs_dir)

    with open(os.path.join(od, "seed_checks_d4_d5.json"), "r", encoding="utf-8") as f:
        seed_checks = json.load(f)

    out = {
        "agent": "lq-p1-w04",
        "pod": "pod1_lower_records",
        "generated_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "certified_baseline_to_beat": BASELINE,
        "target_M_to_beat_baseline": {"d5": 368, "d4_validation": 113},
        "seed_exact_checks": {},
        "milp_runs": {},
        "auxiliary_milp_runs": {},
        "best_verified_M": {},
        "new_records_claimed": [],
        "honest_notes": [
            "No new lower-bound record was obtained. No d5 solution of size >= 368 was found or returned; no witness_*.json was created.",
            "d2: HiGHS returned Optimal (gap 0) with objective 10 using only cliques + 1-D line cuts (run d2_cuts1, no global alpha_2 cut); exact recovered points independently re-verified. This reproduces alpha(C7^2)=10.",
            "d3: HiGHS returned Optimal (gap 0) with objective 33 for run d3_allcuts_v2. That model includes the valid global row sum x <= 33 (classical alpha(C7^3)=33); the independent-run d3_cuts12 without that row reached only primal 32 / dual bound 36 in 120 s (gap 12.5%, 637 nodes), so it does not by itself close alpha(C7^3).",
            "d4: time limit 240 s; HiGHS status Time limit reached, incumbent M=91, dual bound 121 (floor 121), gap 32.97%, 15 nodes. The campaign seed of size 108 is feasible for every model constraint (0 violated rows, max clique occupancy 1.0) but was NOT passed as a warm start because scipy.optimize.milp exposes no MIP start. The MILP therefore did not reproduce the seed and proves nothing about alpha(C7^4).",
            "d5: requested time_limit 60 s; wall/solve_seconds 153.82 s; HiGHS log reports 'Presolve: Time limit reached' at 153.24 s with 0 nodes and 0 LP iterations. No incumbent, no dual bound, no solution file. The d5 campaign seed (367) was checked in-model: translated by its first point, 0 constraints violated, max clique occupancy 1.0.",
            "The d4/d5 MILP results are time-limited solver evidence, not optimality proofs. Only the d2 (10) and d3 (33, subject to the classical alpha_3=33 row) HiGHS statuses are Optimal.",
        ],
    }

    for fn, s in seed_checks["seeds"].items():
        out["seed_exact_checks"][fn] = {
            "d": s["d"],
            "parsed_M": s["parsed_M"],
            "pass": s["pass"],
            "file_sha256": s["file_sha256"],
            "method_bitmask_pass": s["verification"]["method_bitmask"]["pass"],
            "method_pairs_pass": s["verification"]["method_pairs"]["pass"],
        }

    for d_label, tag in PRIMARY_RUNS:
        out["milp_runs"][d_label] = summarize_run(od, tag)
    for d_label, tag in AUX_RUNS:
        out["auxiliary_milp_runs"][d_label] = summarize_run(od, tag)

    # Best exact-verified M per d = max over verified seed points and verified recovered points.
    best = {}
    for d in (4, 5):
        s = seed_checks["seeds"][SEED_INFO[d]["seed_file"]]
        best[d] = {
            "best_verified_M": s["parsed_M"],
            "source": f"campaign seed {SEED_INFO[d]['seed_file']} (read-only), independently exact-verified in outputs/seed_checks_d4_d5.json",
            "seed_verified": s["pass"],
            "beats_current_record": False,
            "optimality_proof_runs": [],
        }
    all_entries = list(out["milp_runs"].items()) + list(out["auxiliary_milp_runs"].items())
    for label, e in all_entries:
        d = e["d"]
        if not (e["independent_reverification_pass"] and e["recovered_points_M"]):
            continue
        recM = e["recovered_points_M"]
        if d not in best:
            best[d] = {
                "best_verified_M": recM,
                "source": f"MILP recovered solution outputs/{e['tag']}_solution.json (solver status: {e['solver_message']})",
                "beats_current_record": False,
                "optimality_proof_runs": [],
            }
        elif recM > best[d]["best_verified_M"]:
            best[d]["best_verified_M"] = recM
            best[d]["source"] = f"MILP recovered solution outputs/{e['tag']}_solution.json (solver status: {e['solver_message']})"
        # exact optimality proof for the global best value
        if (e["solver_status_scipy"] == 0 and e["mip_gap"] == 0.0
                and recM == best[d]["best_verified_M"]):
            best[d]["optimality_proof_runs"].append(e["tag"])

    with decimal.localcontext() as ctx:
        ctx.prec = 80
        base = decimal.Decimal(BASELINE)
        for d, b in best.items():
            M = b["best_verified_M"]
            bp = base ** d
            b["baseline_power_d"] = str(bp)[:24]
            b["beats_baseline"] = bool(decimal.Decimal(M) > bp)
            b["M_root_d_float"] = float(M) ** (1.0 / d)
            b["min_M_to_beat_baseline"] = int(bp) + 1
            b["highs_optimal_gap0_runs"] = list(b["optimality_proof_runs"])
            if b["optimality_proof_runs"]:
                b["optimality_proof_note"] = (
                    "HiGHS returned Optimal (gap 0) for run(s) "
                    + ", ".join(b["optimality_proof_runs"])
                    + "; recovered points independently re-verified by bitmask and pairwise methods"
                )
            b["caveat"] = {
                2: "Clean from-scratch solve d2_cuts1 uses only clique inequalities, 1-D line cuts (<=3) and the WLOG origin fix; it confirms alpha(C7^2)=10.",
                3: "Optimal-33 run d3_allcuts_v2 includes the classical bound alpha(C7^3)<=33 as the global row sum x <= 33. The auxiliary run d3_cuts12 without that row was time-limited at 120 s (incumbent 32, valid upper bound 36, gap 12.5%, 637 nodes). So d3 proves the bound is attained/consistent, not alpha(C7^3)<=33 from scratch.",
                4: "NOT solved: 240 s time limit, HiGHS incumbent 91, dual bound 121, gap 32.97%, 15 nodes. Best verified M=108 is the campaign seed, not produced by this MILP. MILP proves no new d4 record.",
                5: "NOT solved: time limit reached during presolve (requested 60 s, wall 153.82 s), 0 nodes, 0 LP iterations, no incumbent, no dual bound, no solution recovered. Best verified M=367 is the campaign seed; no M>=368 witness.",
            }[d]
            b["proven_optimal_from_scratch_by_our_milp"] = bool(d == 2)
    out["best_verified_M"] = {str(k): v for k, v in sorted(best.items())}
    out["milp_no_record_statement"] = (
        "Best exact-verified sizes on disk remain the campaign seeds d4=108 and d5=367 "
        "(d2=10 and d3=33 reproduced/proven by the MILP). No MILP run produced M >= 368 in d=5 "
        "or M >= 113 in d=4; no witness_*.json record was created."
    )
    outp = os.path.join(od, "summary.json")
    with open(outp, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2, sort_keys=True)
        f.write("\n")
    print(json.dumps(out, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    sys.exit(main())
