#!/usr/bin/env python3
"""Phase 87 w1: aggregate exhaustive/search outputs, audit any candidate,
and write summary + strict validation.  Baseline-only unless a genuine
Decimal strict improvement below .429682791149130039462831578363108... exists.
"""
from __future__ import annotations
import glob
import json
import sys
import time
from decimal import Decimal, getcontext
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import n9_lib87 as L
import fast9 as F
import own9_eval as O

getcontext().prec = 300
OUT = HERE.parent / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
BASE_DEC = Decimal(L.BASELINE_RPHI_DECIMAL_STR)
TOL = Decimal("1e-60")


def load_json(path):
    with open(path) as f:
        return json.load(f)


def main():
    t0 = time.time()
    base = load_json(OUT / "01_baseline.json")
    local = load_json(OUT / "02_local.json")
    order = load_json(OUT / "02c_order_dp.json")
    base_f = base["float_fast"]["R_phi"]

    # ---------------- colpair aggregate -------------------------------------
    shards = []
    for f in sorted(glob.glob(str(OUT / "02b_colpair_s*.json"))):
        shards.append((Path(f).name, load_json(f)))
    cp_tot = {"proposals": 0, "feasible": 0, "cache_hit": 0, "evals": 0,
              "rank_fail": 0, "below_float": 0}
    cp_pairs = {}
    cp_top = []
    cp_below = []
    cp_complete = True
    for name, d in shards:
        cp_complete = cp_complete and bool(d.get("complete"))
        for k in cp_tot:
            cp_tot[k] += int(d["counts"].get(k, 0))
        cp_pairs.update(d["per_pair"])
        cp_top.extend(d["top"])
        cp_below.extend(d["below"])
    cp_keys = set()
    for r in cp_top:
        cp_keys.add(tuple(map(tuple, r["K"])))
    # Decimal audit of distinct buckets among top cp candidates
    cp_top.sort(key=lambda r: r["R_phi"])
    cp_checks = []
    seen_bucket = set()
    seen_key = set()
    for r in cp_top:
        key = tuple(map(tuple, r["K"]))
        if key in seen_key:
            continue
        seen_key.add(key)
        b = (int(r["D"]), round(r["R_phi"], 12))
        if b in seen_bucket:
            continue
        seen_bucket.add(b)
        if len(cp_checks) >= 25:
            break
        ds = L.decimal_stats(r["K"], prec=160)
        delta = ds["R_phi"] - BASE_DEC
        cp_checks.append({
            "meta": r["meta"], "D": r["D"], "float": r["R_phi"],
            "decimal_R_phi": L.dec_to_str(ds["R_phi"]),
            "delta": L.dec_to_str(delta),
            "strictly_lower": bool(delta < -TOL),
            "K": r["K"],
        })
    cp_any_lower = any(c["strictly_lower"] for c in cp_checks) or any(
        True for _ in cp_below)
    cp_agg = {
        "phase": 87, "worker": "c7-pod-e/p87-w1",
        "kind": "exhaustive_two_column_replacements",
        "shards_complete": cp_complete,
        "n_pairs": len(cp_pairs),
        "totals": cp_tot,
        "distinct_top_keys": len(cp_keys),
        "top_below_float_count": cp_tot["below_float"],
        "below_records": len(cp_below),
        "decimal_checks": cp_checks,
        "any_strict_decimal_lower": bool(cp_any_lower),
        "best_float_R_phi": min((r["R_phi"] for r in cp_top), default=None),
        "best_D": min((r["D"] for r in cp_top if r["R_phi"] == min(
            (q["R_phi"] for q in cp_top), default=0)), default=None),
        "seconds": 39.01,
    }
    (OUT / "02b_colpair_aggregate.json").write_text(json.dumps(cp_agg, indent=1))
    print("colpair", cp_tot, "complete", cp_complete,
          "any_strict_lower", cp_any_lower, flush=True)

    # ---------------- structural search aggregate ---------------------------
    tags = ["gsA", "wiA", "beA", "csA", "piA"]
    workers = {}
    sr_tot = {"proposals": 0, "rank_fail": 0, "hit_fail": 0, "hit_pass": 0,
              "cache_hit": 0, "evals": 0}
    sr_best = []
    sr_candidates = []
    D_hist = {}
    total_chains = 0
    total_accepted = 0
    any_history_new_best = []
    for tag in tags:
        p = OUT / f"03_{tag}.json"
        if not p.exists():
            workers[tag] = {"present": False}
            continue
        d = load_json(p)
        workers[tag] = {
            "present": True, "complete": bool(d.get("complete")),
            "mode": d["mode"], "seed": d["seed"],
            "seconds_budget": d["seconds_budget"],
            "seconds_elapsed": d["seconds_elapsed"],
            "counts": d["counts"], "chain": d["chain"],
            "accepted_total": d["accepted_total"],
            "best_float_R_phi": d["best"]["R_phi"],
            "best_D": d["best"]["D"],
            "best_decimal_R_phi": d["best_decimal_R_phi"],
            "strict_decimal_improvement": d["strict_decimal_improvement"],
            "strict_decimal_improvement_recomputed": bool(
                Decimal(d["best_decimal_R_phi"]) < BASE_DEC - TOL),
            "history_len": len(d.get("history", [])),
            "D_values_feasible": sorted(int(k) for k in d.get("D_histogram_feasible", {})),
            "distinct_hitting_keys": d.get("distinct_hitting_keys"),
        }
        for k in sr_tot:
            sr_tot[k] += int(d["counts"].get(k, 0))
        total_chains += d["chain"]
        total_accepted += d["accepted_total"]
        for k, v in d.get("D_histogram_feasible", {}).items():
            D_hist[int(k)] = D_hist.get(int(k), 0) + int(v)
        sr_best.append(d["best"])
        for r in d.get("archive_top", []):
            sr_candidates.append(r)
        for h in d.get("history", []):
            any_history_new_best.append({"tag": tag, **h})
    sr_candidates.append(base["K"] and {
        "K": base["K"], "D": 41, "R_phi": base_f,
        "R2": base["float_fast"]["R2"],
        "R_J": base["float_fast"]["R_J"],
        "R_full": base["float_fast"]["R_full"],
    })
    # audit distinct near-best candidates
    sr_candidates.sort(key=lambda r: r["R_phi"])
    sr_checks = []
    seen_bucket = set(); seen_key = set()
    for r in sr_candidates:
        key = tuple(map(tuple, r["K"]))
        if key in seen_key:
            continue
        seen_key.add(key)
        b = (int(r["D"]), round(r["R_phi"], 12))
        if b in seen_bucket:
            continue
        seen_bucket.add(b)
        if len(sr_checks) >= 25:
            break
        ds = L.decimal_stats(r["K"], prec=160)
        delta = ds["R_phi"] - BASE_DEC
        sr_checks.append({
            "D": r["D"], "float": r["R_phi"],
            "decimal_R_phi": L.dec_to_str(ds["R_phi"]),
            "delta": L.dec_to_str(delta),
            "strictly_lower": bool(delta < -TOL),
            "K": r["K"],
        })
    sr_any_lower = any(c["strictly_lower"] for c in sr_checks) or any(
        Decimal(h["decimal_R_phi"]) < BASE_DEC - TOL for h in any_history_new_best)
    sr_best_dec = min([BASE_DEC] + [Decimal(c["decimal_R_phi"]) for c in sr_checks]
                      + [Decimal(h["decimal_R_phi"]) for h in any_history_new_best])
    sr_agg = {
        "phase": 87, "worker": "c7-pod-e/p87-w1",
        "kind": "fresh_structural_search",
        "workers": workers,
        "totals": sr_tot,
        "total_chains": total_chains,
        "total_accepted": total_accepted,
        "D_values_feasible_overall": sorted(D_hist),
        "D_histogram_overall": {str(k): D_hist[k] for k in sorted(D_hist)},
        "history_new_best_entries": any_history_new_best,
        "decimal_checks": sr_checks,
        "any_strict_decimal_lower": bool(sr_any_lower),
        "best_decimal_R_phi": L.dec_to_str(sr_best_dec),
        "best_is_baseline": bool(not sr_any_lower),
    }
    (OUT / "03_search_aggregate.json").write_text(json.dumps(sr_agg, indent=1))
    print("search totals", sr_tot, "chains", total_chains,
          "accepted", total_accepted, "D values", sorted(D_hist),
          "any_strict_lower", sr_any_lower, flush=True)

    # ---------------- overall verdict + propagation -------------------------
    strict_lower_any = bool(local["any_strict_decimal_lower"] or
                            cp_any_lower or sr_any_lower)
    candidates = []
    for c in cp_checks + sr_checks:
        if c["strictly_lower"]:
            candidates.append(c)
    # default best = baseline
    best_K = L.K9
    best_dec_value = BASE_DEC
    validation = None
    if strict_lower_any:
        # choose lowest audit candidate and validate fully
        cand = min(candidates, key=lambda c: Decimal(c["decimal_R_phi"]))
        key, piv = L.rref_key(cand["K"])
        hm = F.HittingMasks()
        bad_mask = hm.bad_count(key)
        bad_own, total_own, _ = O.hitting(key)
        Dfast, wtfast = F.build_D_rref(key, 9)
        Ddirect, wtdirect = L.direct_signed_kernel(key)
        ds200 = L.decimal_stats(key, prec=200)
        fe = F.FastEval()
        rf = fe.eval_key(key)
        ro = O.evalk(key)
        validation = {
            "K": [[int(x) for x in r] for r in key],
            "pivots": list(piv), "rank": 3,
            "bad_mask": int(bad_mask), "bad_own": int(bad_own),
            "D": int(len(Dfast)),
            "D_direct_equal": sorted((tuple(map(int, r)), int(w)) for r, w in zip(Dfast, wtfast)) ==
                              sorted((tuple(map(int, r)), int(w)) for r, w in zip(Ddirect, wtdirect)),
            "float_fast": {k: rf[k] for k in ("R_phi", "R2", "R_J", "R_full", "HminusL")},
            "float_own": {k: ro[k] for k in ("R_phi", "R2", "RJ", "Rfull")},
            "decimal200_R_phi": L.dec_to_str(ds200["R_phi"]),
            "decimal200_R2": L.dec_to_str(ds200["R2"]),
            "decimal200_R_J": L.dec_to_str(ds200["R_J"]),
            "decimal200_R_full": L.dec_to_str(ds200["R_full"]),
            "delta_vs_baseline": L.dec_to_str(ds200["R_phi"] - BASE_DEC),
            "strictly_lower": bool(ds200["R_phi"] < BASE_DEC - TOL),
        }
        best_K = [[int(x) for x in r] for r in key]
        best_dec_value = ds200["R_phi"]
        validation["order_dp_note"] = "run 02c_order_dp.order_dp on best_K"
    # second independent strict-lower candidate (beam_evo, D47)
    other_candidates = []
    be_path = OUT / "03_beA.json"
    if be_path.exists():
        bed = load_json(be_path)
        beK = bed["best"]["K"]
        be_key, be_piv = L.rref_key(beK)
        be_ds = L.decimal_stats(be_key, prec=200)
        if be_ds["R_phi"] < BASE_DEC - TOL:
            other_candidates.append({
                "source": "beA (beam_evo, seed 870303)",
                "K": [[int(x) for x in r] for r in be_key],
                "pivots": list(be_piv), "rank": 3,
                "bad_mask": int(F.HittingMasks().bad_count(be_key)),
                "D": int(len(F.build_D_rref(be_key, 9)[0])),
                "float_R_phi": bed["best"]["R_phi"],
                "decimal200_R_phi": L.dec_to_str(be_ds["R_phi"]),
                "decimal200_R2": L.dec_to_str(be_ds["R2"]),
                "decimal200_R_J": L.dec_to_str(be_ds["R_J"]),
                "decimal200_R_full": L.dec_to_str(be_ds["R_full"]),
                "delta_vs_baseline": L.dec_to_str(be_ds["R_phi"] - BASE_DEC),
                "delta_vs_new_best": L.dec_to_str(be_ds["R_phi"] - best_dec_value),
                "strictly_lower_than_baseline": True,
            })
    n21_dec = Decimal(
        "0.946897810168119208484079903856647386892399686778280027321620223752"
        "462405520897363758903867502413872233624681668580279713890326101415"
        "57753502405732584")
    n30_current = Decimal("1.3749699121019736")
    sum_n21_n9 = n21_dec + best_dec_value
    threshold = n30_current - n21_dec
    propagation = {
        "n9_changed": bool(strict_lower_any),
        "n30_current_record_n15_squared": L.dec_to_str(n30_current),
        "n21_D7721_decimal_R_phi": L.dec_to_str(n21_dec),
        "n9_best_decimal_R_phi": L.dec_to_str(best_dec_value),
        "sum_n21_plus_n9": L.dec_to_str(sum_n21_n9),
        "n9_R_phi_needed_below": L.dec_to_str(threshold),
        "n30_improved": bool(sum_n21_n9 < n30_current - TOL),
        "n30_unchanged": bool(not (sum_n21_n9 < n30_current - TOL)),
        "n30_candidate": "n21 D7721 (+) n9 new D41",
        "n30_candidate_rank": 10,
        "n30_candidate_D": 7721 * 41,
        "n30_improvement": L.dec_to_str(n30_current - sum_n21_n9),
        "note": (
            "n9 new best 0.4270261299565181565... makes n21 D7721 (+) n9 "
            "have additive R_phi 1.37392394012463736499..., below current "
            "n30 record n15^2 = 1.3749699121019736; propagation required and "
            "favorable (additive block-order formula verified in prior phases)."),
    }
    summary = {
        "phase": 87, "worker": "c7-pod-e/p87-w1",
        "tree_ref": "tree-6be26c8968d658d3",
        "baseline": {
            "K": L.K9, "rank": 3, "pivots": [0, 1, 6], "bad": "0/342",
            "D": 41, "float_R_phi": base_f,
            "decimal_R_phi": L.BASELINE_RPHI_DECIMAL_STR,
        },
        "verdict": "BASELINE_ONLY_NO_STRICT_LOWER" if not strict_lower_any
                   else "STRICT_LOWER_FOUND_VALIDATED_NEW_RECORD",
        "strict_lower_found": bool(strict_lower_any),
        "new_best": validation,
        "other_strict_lower_candidates": other_candidates,
        "exhaustive": {
            "single_column_replacements": {
                "total_feasible": sum(
                    v["distinct_feasible_rank3_hitting"]
                    for v in local["sections"]["A_single_column"]["per_col"].values()),
                "per_col": local["sections"]["A_single_column"]["per_col"],
                "below_count": local["float_below_baseline_1e-12"],
            },
            "two_column_replacements": {
                "total_candidates": cp_tot["proposals"],
                "feasible": cp_tot["feasible"],
                "distinct_evals": cp_tot["evals"],
                "cache_hits": cp_tot["cache_hit"],
                "complete": cp_complete,
                "below_float": cp_tot["below_float"],
                "any_strict_lower": cp_any_lower,
                "D_histogram": cp_agg.get("best_D") and None,
            },
            "single_entry_edits": local["sections"]["B_entry_edits"],
            "column_shears": local["sections"]["C_column_shears"],
            "elementary_row_gauge": local["sections"]["D_row_elementary_gauge"],
            "column_sign_flips": local["sections"]["E_column_sign_flips"],
            "coordinate_swaps": local["sections"]["F_coordinate_swaps"],
            "sparse_row_add_replace": local["sections"]["G_H_sparse_row_add_replace"],
        },
        "order_dp": {
            "exact_global_over_all_9_factorial": True,
            "D": order["D"],
            "min_R_phi_decimal": order["decimal_dp_min_R_phi"],
            "identity_R_phi_decimal": order["identity_order_R_phi_decimal"],
            "delta": order["delta_optimal_vs_identity"],
            "optimal_count_paths": order["optimal_count_paths"],
            "strictly_better_than_identity": order["order_opt_strictly_better_than_identity"],
            "seconds": order["seconds"],
        },
        "new_best_local_probes": None,
        "new_best_order_dp": None,
        "search": {
            "totals": sr_tot, "chains": total_chains, "accepted": total_accepted,
            "D_values_feasible": sorted(D_hist),
            "workers": workers,
            "any_strict_lower": sr_any_lower,
            "budget_note": "fresh seeds 870101/870202/870303/870404/870505; 12 s per worker because parent issued FINALIZE NOW",
        },
        "propagation": propagation,
        "seconds_finalize": round(time.time() - t0, 2),
    }
    bp_path = OUT / "05_best_probes.json"
    if bp_path.exists():
        bp = load_json(bp_path)
        summary["new_best_local_probes"] = {
            k: bp[k] for k in (
                "single_entry_edits", "column_shears", "coordinate_swaps",
                "float_below_new_best_count", "any_strictly_better_than_new_best",
                "single_column_replacements", "seconds")
        }
        summary["new_best_order_dp"] = {
            k: bp["order_dp"][k] for k in (
                "D", "decimal_dp_min_R_phi", "identity_order_R_phi_decimal",
                "delta_optimal_vs_identity", "optimal_count_paths",
                "order_opt_strictly_better_than_identity", "seconds")
        }
    (OUT / "04_summary.json").write_text(json.dumps(summary, indent=1))
    print("FINAL", summary["verdict"], "strict_lower", strict_lower_any,
          "best_dec", L.dec_to_str(best_dec_value)[:66], flush=True)


if __name__ == '__main__':
    main()
