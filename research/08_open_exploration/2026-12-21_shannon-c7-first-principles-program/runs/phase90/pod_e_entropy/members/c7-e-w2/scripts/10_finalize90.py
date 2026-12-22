#!/usr/bin/env python3
"""p90-w2: aggregate all phase90 outputs into outputs/10_summary.json and
print a compact report used to author README.md / submission.json."""
from __future__ import annotations
import glob, json, os, sys, time
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"


def load(p, default=None):
    try:
        return json.loads(Path(p).read_text())
    except Exception:
        return default


def main():
    t0 = time.time()
    baseline = load(OUT / "01_verify_baseline.json", {})
    valb = load(OUT / "04_validate_baseline.json", {})
    colrepl = load(OUT / "02_exhaustive_colrepl.json", {})
    local = load(OUT / "03_local_probes.json", {})
    triples = load(OUT / "07_triple_counts.json", {})
    triple_evals = []
    for f in sorted(glob.glob(str(OUT / "07_exhaustive_triples_*.json"))):
        d = load(f, {})
        if not d or d.get("count_only"):
            continue
        bests = [r.get("best") for r in d.get("results", []) if r.get("best")]
        bests.sort(key=lambda x: x["R_phi"])
        triple_evals.append({
            "file": os.path.basename(f),
            "seconds": d.get("seconds"),
            "triples": d.get("triples"),
            "total_raw_ordered_feasible_triples": d.get("total_raw_ordered_feasible_triples"),
            "total_exact_new_evals": d.get("total_exact_new_evals"),
            "total_float_below_baseline_1e-11": d.get("total_float_below_baseline_1e-11"),
            "total_float_ties_within_1e-12": d.get("total_float_ties_within_1e-12"),
            "new_best_found": d.get("new_best_found"),
            "global_best_nontrivial_R_phi": bests[0]["R_phi"] if bests else None,
            "global_best_nontrivial_D": bests[0]["D"] if bests else None,
            "triples_list": [r["triple"] for r in d.get("results", [])],
        })
    constr = load(OUT / "08_constructive_multi90.json", {})
    poll = load(OUT / "09_peer_poll.json", {})

    # Final worker summaries
    workers = []
    for f in sorted(glob.glob(str(OUT / "04_search_p90_w2_*.json"))):
        d = load(f, {})
        workers.append({
            "file": os.path.basename(f),
            "tag": d.get("tag"), "strategy": d.get("strategy"), "seed": d.get("seed"),
            "seconds": d.get("seconds"), "proposals": d.get("proposals"),
            "exact_evals": d.get("exact_evals"),
            "feasible_evals": d.get("feasible_evals"),
            "accepted": d.get("accepted"), "unique_evals": d.get("unique_evals"),
            "D_distinct_seen": d.get("D_distinct_seen"),
            "D_min": d.get("D_min"), "D_max": d.get("D_max"),
            "D_hist_top": d.get("D_hist_top"),
            "baseline_R_phi": d.get("baseline_R_phi"),
            "best_R_phi": d.get("best_R_phi"),
            "best_delta_vs_baseline_float": d.get("best_delta_vs_baseline_float"),
            "best_is_baseline_key": d.get("best_is_baseline_key"),
            "new_best_found": d.get("new_best_found"),
            "best_state": d.get("best_state"),
            "best_key": d.get("best_key"),
            "best_float_metrics": d.get("best_float_metrics"),
            "decimal_near_band": {k: d.get("decimal_near_band", {}).get(k)
                                  for k in ("checked", "strict_lower_count",
                                            "exact_tie_count", "near_higher_count")},
            "has_best_decimal_validation": "best_decimal_validation" in d,
            "polish_sweeps": d.get("polish_sweeps"),
            "polish_local_optima": d.get("polish_local_optima"),
            "beam_generations": d.get("beam_generations"),
        })
    # checkpoints for workers whose final has not landed yet
    ckpts = []
    finals_tags = {w["tag"] for w in workers}
    for f in sorted(glob.glob(str(OUT / "04_p90_w2_*_state.json"))):
        d = load(f, {})
        ckpts.append({"file": os.path.basename(f), "tag": d.get("tag"),
                      "elapsed": d.get("elapsed"), "proposals": d.get("proposals"),
                      "exact_evals": d.get("exact_evals"),
                      "best_R_phi": d.get("best_R_phi"),
                      "final_present": d.get("tag") in finals_tags,
                      "status": d.get("status")})

    total_proposals = sum(w["proposals"] or 0 for w in workers)
    total_evals = sum(w["exact_evals"] or 0 for w in workers)
    total_feasible = sum(w["feasible_evals"] or 0 for w in workers)
    total_accepted = sum(w["accepted"] or 0 for w in workers)
    total_unique = sum(w["unique_evals"] or 0 for w in workers)
    all_worker_best = min((w["best_R_phi"] for w in workers if w["best_R_phi"] is not None),
                          default=None)
    any_worker_new_best = any(bool(w["new_best_found"]) for w in workers)
    constr_new_best = bool(constr.get("overall_new_best_found"))
    colrepl_new_best = bool(colrepl.get("new_best_found"))
    new_best_any = bool(any_worker_new_best or constr_new_best or colrepl_new_best)

    # constructive stage summary
    cstages = []
    for s in constr.get("stages", []):
        cstages.append({k: s.get(k) for k in
                        ("stage", "proposals", "eval_calls", "unique_new_evals",
                         "float_below_baseline_1e-11", "exact_ties_within_1e-12",
                         "decimal_near_band_checked",
                         "decimal_near_band_strict_lower", "D_min", "D_max",
                         "attempts", "seconds")})

    # local probes summary
    loc = {}
    for k, v in local.items():
        if isinstance(v, dict) and ("proposals" in v or "unique_feasible_states" in v):
            loc[k] = {kk: v.get(kk) for kk in
                      ("proposals", "pairs", "hitting_rank3", "unique_feasible_states",
                       "unique_new_eval", "float_below_baseline_1e-12",
                       "exact_ties_within_1e-12", "seed", "seconds")}
            if "best_nontrivial_float" in v:
                loc[k]["best_nontrivial_R_phi"] = v["best_nontrivial_float"]["R_phi"]
                loc[k]["best_nontrivial_D"] = v["best_nontrivial_float"]["D"]

    summary = {
        "label": "p90-w2 aggregate summary",
        "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "phase": 90,
        "member": "c7-e-w2",
        "baseline": {
            "K_ORDER": [[int(x) for x in r] for r in baseline.get("K", [])],
            "status": baseline.get("status"),
            "checks_total": baseline.get("checks_total"),
            "checks_failed": baseline.get("checks_failed"),
            "D": baseline.get("D"),
            "pivots": baseline.get("pivots"),
            "hit_hist": baseline.get("hit_hist"),
            "D_weight_hist": baseline.get("D_weight_hist"),
            "R_phi_decimal180": baseline.get("decimal_180", {}).get("R_phi"),
            "R_phi_float": baseline.get("float_metrics", {}).get("R_phi"),
            "R2_float": baseline.get("float_metrics", {}).get("R2"),
            "R_J_float": baseline.get("float_metrics", {}).get("R_J"),
            "R_full_float": baseline.get("float_metrics", {}).get("R_full"),
            "order_dp": baseline.get("order_dp"),
        },
        "validator_baseline": {
            "is_rref_rank3": valb.get("is_rref_rank3"),
            "pivots": valb.get("pivots"),
            "hitting_bad_direct": valb.get("hitting_bad_direct"),
            "hitting_bad_mask": valb.get("hitting_bad_mask"),
            "D": valb.get("D"), "D_brute": valb.get("D_brute"),
            "D_set_equal_brute": valb.get("D_set_equal_brute"),
            "D_digest_lex_w5": valb.get("D_digest_lex_w5"),
            "R_phi_positive": valb.get("R_phi_positive"),
            "R2_positive": valb.get("R2_positive"),
            "strictly_below_baseline_Rphi": valb.get("strictly_below_baseline_Rphi"),
            "delta_Rphi_vs_baseline_decimal": valb.get("delta_Rphi_vs_baseline_decimal"),
            "n30_strictly_better": valb.get("n30_propagation", {}).get("strictly_better_n30"),
            "n30_matches_record_within_1e-150": valb.get("n30_propagation", {}).get("n30_matches_record_within_1e-150"),
            "n48_strictly_better": valb.get("n48_propagation", {}).get("strictly_better_n48"),
            "n51_strictly_better": valb.get("n51_propagation", {}).get("strictly_better_n51"),
        },
        "exhaustive_colrepl": {
            "seconds": colrepl.get("seconds"),
            "new_best_found": colrepl.get("new_best_found"),
            "single": {k: colrepl.get("single_column", {}).get(k) for k in
                       ("seconds", "raw_proposals_9x343", "raw_feasible_hitting",
                        "unique_canonical_states_feasible", "rank_drops",
                        "unique_new_keys", "float_below_baseline_1e-11",
                        "float_ties_within_1e-12", "best_R_phi", "best_D")},
            "two": {k: colrepl.get("two_column", {}).get(k) for k in
                    ("seconds", "raw_rep_pairs_36x171^2", "raw_feasible_pairs",
                     "unique_canonical_states_feasible", "rank_drops",
                     "unique_new_keys", "float_below_baseline_1e-11",
                     "float_ties_within_1e-12", "best_R_phi", "best_D")},
        },
        "local_probes": loc,
        "triple_counts": {
            "seconds": triples.get("seconds"), "triples": triples.get("triples"),
            "count_only": triples.get("count_only"),
            "total_raw_ordered_feasible_triples": sum(
                r.get("raw_ordered_feasible_triples", 0)
                for r in triples.get("results", [])),
        },
        "exhaustive_triple_evaluations": triple_evals,
        "constructive": {
            "seconds": constr.get("seconds"),
            "seed": constr.get("seed"),
            "overall_new_best_found": constr.get("overall_new_best_found"),
            "overall_decimal_lower": constr.get("overall_decimal_lower"),
            "overall_best_R_phi": constr.get("overall_best", {}).get("R_phi"),
            "overall_best_D": constr.get("overall_best", {}).get("D"),
            "stages": cstages,
            "total_unique_keys_evaluated": constr.get("total_unique_keys_evaluated"),
            "D_hist_all": constr.get("D_hist_all"),
        },
        "deep_workers": {
            "n_workers": len(workers),
            "workers": workers,
            "total_proposals": total_proposals,
            "total_exact_evals": total_evals,
            "total_feasible_evals": total_feasible,
            "total_accepted": total_accepted,
            "total_unique_evals_sum": total_unique,
            "all_worker_best_R_phi": all_worker_best,
            "any_worker_new_best": any_worker_new_best,
            "new_best_any": new_best_any,
        },
        "worker_checkpoints_present": ckpts,
        "peer_poll": {k: poll.get(k) for k in
                      ("seconds", "peer_files_scanned", "unique_keys", "rank3_keys",
                       "hitting_keys", "baseline_R_phi", "n_strictly_lower",
                       "claims_numeric", "claims_min", "claims_below_baseline")},
        "headline": {
            "strict_strict_lower_than_baseline_found": new_best_any,
            "baseline_R_phi": baseline.get("float_metrics", {}).get("R_phi"),
            "best_R_phi_found": all_worker_best,
            "n30_changed": False,
            "n48_changed": False,
            "n51_changed": False,
        },
        "seconds": round(time.time() - t0, 2),
    }
    p = OUT / "10_summary.json"
    tmp = p.with_suffix(".tmp")
    tmp.write_text(json.dumps(summary, indent=1))
    tmp.replace(p)
    print(json.dumps({k: summary[k] for k in
                      ("headline", "triple_counts", "peer_poll")}, indent=1))
    print("workers:", len(workers), "proposals:", total_proposals,
          "evals:", total_evals, "feasible:", total_feasible,
          "accepted:", total_accepted, "unique_sum:", total_unique,
          "all_worker_best:", all_worker_best, "new_best_any:", new_best_any)
    for w in workers:
        print(" ", w["tag"], w["strategy"], w["seed"], "sec", w["seconds"],
              "prop", w["proposals"], "ev", w["exact_evals"],
              "acc", w["accepted"], "D", w["D_min"], "-", w["D_max"],
              "best", w["best_R_phi"], "new", w["new_best_found"])
    for s in cstages:
        print("  constr", s)
    return 0


if __name__ == "__main__":
    sys.exit(main())
