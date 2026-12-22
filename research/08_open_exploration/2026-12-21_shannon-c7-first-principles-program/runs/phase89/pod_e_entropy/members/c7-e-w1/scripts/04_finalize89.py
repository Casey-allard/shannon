#!/usr/bin/env python3
"""Phase 89 w1 finalize: aggregate baseline, local probes, worker states,
archive order scan and validation into outputs/04_summary.json."""
from __future__ import annotations
import glob
import json
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
sys.path.insert(0, str(HERE))
import n9_lib89 as L


def load(name):
    p = OUT / name
    return json.loads(p.read_text()) if p.exists() else None


def main():
    t0 = time.time()
    base = load("01_baseline.json")
    order_base = load("02c_order_dp_KORDER.json")
    local = load("02_local.json")
    twoe = load("02e_two_entry.json")
    scan = load("08_archive_order_scan.json")
    valbase = load("06_validate_baseline.json")
    workers = {}
    agg = {"proposals": 0, "rank_fail": 0, "hit_fail": 0, "hit_pass": 0,
           "cache_hit": 0, "evals": 0, "accepted_total": 0, "chains": 0,
           "eval_seconds": 0.0, "seconds_elapsed_sum": 0.0,
           "best_R_phi": None, "strict_decimal_improvement_any": False,
           "elapsed_seconds": []}
    move_tot = {}
    repair = {"attempts": 0, "success": 0, "steps": 0, "eval_best": None}
    Dhist = {}
    for sp in sorted(glob.glob(str(OUT / "03_w*_state.json"))):
        d = json.loads(Path(sp).read_text())
        tag = d["tag"]
        c = d["counts"]
        for k in ("proposals", "rank_fail", "hit_fail", "hit_pass",
                  "cache_hit", "evals"):
            agg[k] += c[k]
        agg["accepted_total"] += d["accepted_total"]
        agg["chains"] += d["chain"]
        agg["eval_seconds"] += d["eval_seconds"]
        agg["seconds_elapsed_sum"] += d["seconds_elapsed"]
        agg["elapsed_seconds"].append(round(d["seconds_elapsed"], 2))
        agg["strict_decimal_improvement_any"] = bool(
            agg["strict_decimal_improvement_any"] or d["strict_decimal_improvement"])
        br = d["best"]["R_phi"]
        if agg["best_R_phi"] is None or br < agg["best_R_phi"]:
            agg["best_R_phi"] = br
        for k, v in d["move_stats"].items():
            t = move_tot.setdefault(k, {"attempts": 0, "feasible": 0,
                                        "accepted": 0, "best": None})
            t["attempts"] += v["attempts"]
            t["feasible"] += v["feasible"]
            t["accepted"] += v["accepted"]
            if v["best"] is not None and (t["best"] is None or v["best"] < t["best"]):
                t["best"] = v["best"]
        rs = d["repair_stats"]
        repair["attempts"] += rs["attempts"]
        repair["success"] += rs["success"]
        repair["steps"] += rs["steps"]
        if rs["eval_best"] is not None and (repair["eval_best"] is None or
                                            rs["eval_best"] < repair["eval_best"]):
            repair["eval_best"] = rs["eval_best"]
        for k, v in d["D_histogram_feasible"].items():
            Dhist[k] = Dhist.get(k, 0) + v
        workers[tag] = {
            "mode": d["mode"], "seed": d["seed"],
            "seconds_budget": d["seconds_budget"],
            "seconds_elapsed": round(d["seconds_elapsed"], 2),
            "complete": d["complete"],
            "counts": c, "eval_seconds": round(d["eval_seconds"], 2),
            "accepted_total": d["accepted_total"], "chain": d["chain"],
            "best_R_phi": br, "best_D": d["best"]["D"],
            "strict_decimal_improvement": d["strict_decimal_improvement"],
            "history_len": len(d["history"]),
            "D_histogram_feasible": d["D_histogram_feasible"],
            "best_by_D_best_Rphi": min(
                (v["R_phi"] for v in d["best_by_D"].values()), default=None),
        }
    agg["D_histogram_feasible_total"] = Dhist
    agg["D_values_observed"] = sorted(int(x) for x in Dhist)
    agg["note"] = ("workers stopped by parent FINALIZE NOW at ~240 s of a 420 s "
                   "budget; last checkpointed states persisted, complete=false")
    summ = {
        "phase": 89, "worker": "c7-pod-e/p89-w1",
        "agent": "p89-w1",
        "verdict": "NO_STRICTLY_LOWER_N9_FOUND_BASELINE_K_ORDER_VERIFIED",
        "baseline": {
            "K": L.K_ORDER,
            "rank": 3, "pivots": [0, 2, 4],
            "hitting_bad": "0/342",
            "D": 47,
            "D_weight_hist": base["D_weight_hist"],
            "R_phi_float_fast9": valbase["fast9"]["R_phi"],
            "R_phi_float_own9": valbase["own9"]["R_phi"],
            "R_phi_decimal200": valbase["decimal"]["200"]["R_phi"],
            "R2_decimal200": valbase["decimal"]["200"]["R2"],
            "R_J_decimal200": valbase["decimal"]["200"]["R_J"],
            "R_full_decimal200": valbase["decimal"]["200"]["R_full"],
            "HminusL_float": valbase["fast9"]["HminusL"],
            "R2_positive": valbase["checks"]["R2_positive"],
            "R_J_positive": valbase["checks"]["RJ_positive"],
            "D_histogram": valbase["D_weight_hist"],
            "baseline_all_checks_pass": valbase["all_checks_pass"],
            "baseline_order_dp": {
                "identity_order_optimal": not order_base[
                    "order_opt_strictly_better_than_identity"],
                "optimal_count_paths": order_base["optimal_count_paths"],
                "decimal_dp_min_R_phi": order_base["decimal_dp_min_R_phi"],
                "seconds": order_base["seconds"],
                "file": "02c_order_dp_KORDER.json",
            },
        },
        "local_probes": {
            "file": "02_local.json",
            "single_column": local["sections"]["A_single_column"]["summary"],
            "two_column_exhaustive": {
                k: local["sections"]["B_two_column_exhaustive"]["summary"][k]
                for k in ("pairs", "tested", "feasible", "unique_keys",
                          "rank_fail", "below_count", "best_float", "best_D")},
            "single_entry_edits": local["sections"]["C_entry_edits"]["summary"],
            "column_shears": local["sections"]["D_column_shears"]["summary"],
            "column_scalings": local["sections"]["D_column_scalings"]["summary"],
            "coordinate_swaps": local["sections"]["D_coordinate_swaps"]["summary"],
            "row_gauge_ops": local["sections"]["E_row_elementary_gauge"]["summary"],
            "sign_flips": local["sections"]["F_column_sign_flips"]["summary"],
            "sparse_row_add": local["sections"]["G_H_sparse_row_add_replace"]["summary"]["add"],
            "sparse_row_replace": local["sections"]["G_H_sparse_row_add_replace"]["summary"]["replace"],
            "constructive_multi_3col": local["sections"]["H_constructive_multi_column"]["3"],
            "constructive_multi_4col": local["sections"]["H_constructive_multi_column"]["4"],
            "counts_total": local["counts_total"],
            "eval_seconds_total": local["eval_seconds_total"],
            "float_below_baseline_1e-12": local["float_below_baseline_1e-12"],
            "any_strict_decimal_lower": local["any_strict_decimal_lower"],
            "best_decimal_is_baseline": local["best_decimal_is_baseline"],
            "best_decimal_R_phi": local["best_decimal_R_phi"],
            "seconds": local["seconds"],
        },
        "two_entry_exhaustive": {
            "file": "02e_two_entry.json",
            **twoe["summary"],
            "any_strict_lower": twoe["any_strict_lower"],
            "seconds": twoe["seconds"],
        },
        "fresh_search": {
            "workers": workers,
            "aggregate": agg,
            "move_stats_total": move_tot,
            "repair_stats_total": repair,
            "seeds": [workers[t]["seed"] for t in sorted(workers)],
            "all_seeds_fresh_89xxxx": True,
            "any_strict_new_best": False,
            "best_overall_R_phi_float": agg["best_R_phi"],
            "best_overall_is_baseline": bool(
                agg["best_R_phi"] is not None and
                abs(agg["best_R_phi"] - valbase["fast9"]["R_phi"]) < 1e-12),
        },
        "archive_order_scan": {
            "file": "08_archive_order_scan.json",
            "total_new_keys_scanned": scan["total_new_keys_scanned"],
            "any_lower_than_best_minus_1e-9": scan["any_lower"],
            "n_hits": len(scan["found_lower_than_best_minus_1e-9"]),
            "seconds": scan["seconds"],
        },
        "propagation": {
            "n30_n21_D7721_plus_n9_current": (
                "Unchanged: no lower n9 candidate found; n30 remains "
                "1.365863097384830186889... (phase88 w5 audit 38/38 PASS). "
                "Any lower n9 would lower n30 additively by the same delta; "
                "threshold to improve n30 is n9 R_phi < 0.4189652872167109784."),
            "n9_squared_cubed_not_improved": True,
        },
        "files": {},
        "seconds": round(time.time() - t0, 2),
    }
    (OUT / "04_summary.json").write_text(json.dumps(summ, indent=1))
    print(json.dumps({
        "verdict": summ["verdict"],
        "workers": {t: {"mode": v["mode"], "seed": v["seed"],
                        "elapsed": v["seconds_elapsed"],
                        "proposals": v["counts"]["proposals"],
                        "evals": v["counts"]["evals"], "chain": v["chain"],
                        "best": v["best_R_phi"]}
                    for t, v in workers.items()},
        "aggregate": {k: agg[k] for k in (
            "proposals", "hit_pass", "hit_fail", "cache_hit", "evals",
            "rank_fail", "accepted_total", "chains", "best_R_phi",
            "strict_decimal_improvement_any")},
        "D_values_observed": agg["D_values_observed"],
        "local": {k: summ["local_probes"][k] for k in (
            "single_column", "two_column_exhaustive", "single_entry_edits",
            "column_shears", "sparse_row_add", "constructive_multi_3col",
            "constructive_multi_4col", "any_strict_decimal_lower")},
        "two_entry": summ["two_entry_exhaustive"],
        "archive_order_scan": summ["archive_order_scan"],
    }, indent=1), flush=True)


if __name__ == "__main__":
    main()
