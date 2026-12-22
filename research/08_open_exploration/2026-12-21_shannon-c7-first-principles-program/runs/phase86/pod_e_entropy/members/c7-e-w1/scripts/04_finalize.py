#!/usr/bin/env python3
"""Phase 86 w1: aggregate outputs, Decimal200 tie/new-best audit, README +
submission for n12 D153 fresh search.

IMPORTANT precision note: Decimal130 trie summation has ~1e-130 rounding;
an exact-tie candidate can appear -1e-130 below baseline at prec=130.  All
strict comparisons here are done at prec=200 and require delta < -1e-100
(genuine improvements are far larger); exact ties give delta == 0.
"""
from __future__ import annotations
import json
import sys
import time
from decimal import Decimal
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "outputs"
sys.path.insert(0, str(HERE))
import n12_lib86 as L

AUD = 200
THRESH = Decimal("-1e-100")
t0 = time.time()

baseline = json.loads((OUT / "01_baseline.json").read_text())
col = json.loads((OUT / "02_colrepl.json").read_text())
pair_files = sorted(OUT.glob("02b_pairrepl_pe*.json"))
pairs = [json.loads(p.read_text()) for p in pair_files]
SEARCHES = [("gsA", "gauge_sa", 860101), ("wiA", "wide_ils", 860202),
            ("beA", "beam_evo", 860303), ("csA", "col_sa", 860404)]
workers = []
all_cands = []
agg = {"proposals": 0, "evals": 0, "hit_fail": 0, "rank_fail": 0,
       "cache_hit": 0, "accepted": 0, "chains": 0,
       "repair_attempts": 0, "repair_success": 0, "repair_steps": 0,
       "move_stats": {}, "D_histogram_feasible": {}, "best_by_D": {}}
for tag, mode, seed in SEARCHES:
    d = json.loads((OUT / f"03_{tag}.json").read_text())
    c = d["counts"]
    workers.append({
        "tag": tag, "mode": mode, "seed": seed,
        "seconds_snapshot": d["seconds_elapsed"],
        "seconds_budget": d["seconds_budget"],
        "complete": bool(d["complete"]),
        "proposals": c["proposals"], "exact_feasible_evals": c["evals"],
        "hit_reject": c["hit_fail"], "rank_reject_after_hit": c["rank_fail"],
        "cache_hit": c["cache_hit"],
        "accepted_total": d["accepted_total"], "chains": d["chain"],
        "best_float_R_phi": d["best"]["R_phi"], "best_D": d["best"]["D"],
        "best_K": d["best"]["K"],
        "strict_decimal_improvement": bool(d["strict_decimal_improvement"]),
        "repair_stats": d["repair_stats"],
        "distinct_cached_keys": d["distinct_cached_keys"],
        "distinct_hitting_keys": d["distinct_hitting_keys"],
        "distinct_D_values": len(d["D_histogram_feasible"]),
    })
    for k in ("proposals", "evals", "hit_fail", "rank_fail", "cache_hit"):
        agg[k] += c[k]
    agg["accepted"] += d["accepted_total"]
    agg["chains"] += d["chain"]
    agg["repair_attempts"] += d["repair_stats"].get("attempts", 0)
    agg["repair_success"] += d["repair_stats"].get("success", 0)
    agg["repair_steps"] += d["repair_stats"].get("steps", 0)
    for k, v in d["move_stats"].items():
        ms = agg["move_stats"].setdefault(k, {"attempts": 0, "feasible": 0,
                                               "accepted": 0, "best": None})
        for kk in ("attempts", "feasible", "accepted"):
            ms[kk] += v.get(kk, 0)
        b = v.get("best")
        if b is not None and (ms["best"] is None or b < ms["best"]):
            ms["best"] = b
    for k, v in d["D_histogram_feasible"].items():
        agg["D_histogram_feasible"][str(k)] = agg["D_histogram_feasible"].get(str(k), 0) + v
    for k, v in d["best_by_D"].items():
        cur = agg["best_by_D"].get(str(k))
        if cur is None or v["R_phi"] < cur["R_phi"]:
            agg["best_by_D"][str(k)] = v
    for r in d["archive_top"]:
        all_cands.append(r)
    for h in d.get("history", []):
        all_cands.append({"K": h["K"], "R_phi": h["R_phi"], "D": h["D"]})

# add colrepl top candidates
for c in col["top_decimal_checks"]:
    all_cands.append({"K": c["K"], "R_phi": c["R_phi_float"], "D": c["D"]})

# pair replacement aggregate
pair_agg = {"workers": len(pairs), "files": [p.name for p in pair_files],
            "limit": pairs[0]["limit"] if pairs else None,
            "scanned": 0, "feasible": 0, "evals": 0, "cache_hit": 0,
            "best_float_R_phi": None, "best_D": None,
            "strict_decimal_improvement": False,
            "any_audit_strictly_lower": False, "complete_all": True}
for p in pairs:
    pair_agg["scanned"] += p["scanned"]
    pair_agg["feasible"] += p["feasible"]
    pair_agg["evals"] += p["counts"]["evals"]
    pair_agg["cache_hit"] += p["counts"]["cache_hit"]
    if pair_agg["best_float_R_phi"] is None or p["best"]["R_phi"] < pair_agg["best_float_R_phi"]:
        pair_agg["best_float_R_phi"] = p["best"]["R_phi"]
        pair_agg["best_D"] = p["best"]["D"]
    pair_agg["strict_decimal_improvement"] |= bool(p["strict_decimal_improvement"])
    pair_agg["any_audit_strictly_lower"] |= bool(p["any_audit_strictly_lower"])
    pair_agg["complete_all"] &= bool(p["complete"])
    for c in p["top_checks"]:
        all_cands.append({"K": c["K"], "R_phi": c["R_phi_float"], "D": c["D"]})

# dedupe by canonical key, keep min float
uniq = {}
for r in all_cands:
    key = tuple(tuple(int(x) for x in row) for row in r["K"])
    if key not in uniq or r["R_phi"] < uniq[key]["R_phi"]:
        uniq[key] = r
base_key = tuple(tuple(int(x) for x in row) for row in L.K12)
top_other = sorted([r for k, r in uniq.items() if k != base_key],
                   key=lambda r: r["R_phi"])[:10]

# Decimal200 clean audit of closest non-baseline candidates
base_aud = L.decimal_stats(L.K12, prec=AUD)["R_phi"]
tie_checks = []
for r in top_other:
    ds = L.decimal_stats(r["K"], prec=AUD)
    delta = ds["R_phi"] - base_aud
    tie_checks.append({
        "R_phi_float": r["R_phi"], "D": ds["D_size"], "pivots": list(ds["pivots"]),
        "R_phi_decimal200": L.dec_to_str(ds["R_phi"]),
        "delta_vs_baseline_decimal200": L.dec_to_str(delta),
        "strictly_lower_than_baseline": bool(delta < THRESH),
        "K": [[int(x) for x in row] for row in r["K"]],
    })
any_new_best = bool(
    any(w["strict_decimal_improvement"] for w in workers)
    or col["any_strict_decimal_lower"]
    or pair_agg["strict_decimal_improvement"]
    or pair_agg["any_audit_strictly_lower"]
    or any(t["strictly_lower_than_baseline"] for t in tie_checks))

# D-change exploration evidence
dvals = sorted(int(k) for k in agg["D_histogram_feasible"])
best_by_D_sorted = sorted(
    ([int(k), v["R_phi"], v["K"]] for k, v in agg["best_by_D"].items()),
    key=lambda x: x[1])
non153_best = [x for x in best_by_D_sorted if x[0] != 153][:10]
d_change = {
    "distinct_D_values_evaluated": len(dvals),
    "D_min": dvals[0] if dvals else None,
    "D_max": dvals[-1] if dvals else None,
    "sum_hitting_eval_slots": sum(agg["D_histogram_feasible"].values()),
    "D153_slots": agg["D_histogram_feasible"].get("153", 0),
    "non153_slots": sum(v for k, v in agg["D_histogram_feasible"].items() if k != "153"),
    "top10_best_by_D": [
        {"D": x[0], "R_phi": x[1], "K": x[2]} for x in best_by_D_sorted[:10]],
    "top10_non153_best_by_D": [
        {"D": x[0], "R_phi": x[1], "K": x[2]} for x in non153_best],
    "D_histogram_feasible": agg["D_histogram_feasible"],
}

b = baseline
baseline_summary = {
    "K": L.K12, "is_rref": b["is_rref"], "rank": b["rank"],
    "pivots": b["pivots"],
    "hitting": "bad 0 / 2400 (fast vectorized, 2400-bit mask, independent scalar, own12_eval)",
    "hitting_bad0_2400": b["hitting_bad0_2400"],
    "D": b["D"], "D_matches_153": b["D_matches_153"],
    "D_size_direct_3^12": b["D_size_direct_3^12"],
    "D_set_equal_all_MITM_splits": all(
        b[f"D_set_equal_split_{s}"] for s in ("4_4", "3_5", "5_3")),
    "D_direct_equals_mitm": b["D_direct_equals_mitm"],
    "weight_histogram": b["weight_histogram"],
    "R_phi_float_fast12": b["fast12"]["R_phi"],
    "R_phi_float_own12_eval": b["own12_eval"]["R_phi"],
    "R2_float_fast12": b["fast12"]["R2"],
    "R_J_float_fast12": b["fast12"]["R_J"],
    "R_full_float_fast12": b["fast12"]["R_full"],
    "Ea_float": b["fast12"]["Ea"], "target_float": b["fast12"]["target"],
    "Z_float": b["fast12"]["Z"], "C_full_float": b["fast12"]["C_full"],
    "R_phi_decimal130": b["decimal"]["130"]["R_phi"],
    "R2_decimal130": b["decimal"]["130"]["R2"],
    "R_J_decimal130": b["decimal"]["130"]["R_J"],
    "R_full_decimal130": b["decimal"]["130"]["R_full"],
    "Ea_decimal130": b["decimal"]["130"]["Ea"],
    "target_decimal130": b["decimal"]["130"]["target"],
    "Z_decimal130": b["decimal"]["130"]["Z"],
    "C_full_decimal130": b["decimal"]["130"]["C_full"],
    "prec70_80_100_130_agree_first60": b["decimal_precisions_agree_first_60"],
    "w3_decimal120_string": b["w3_decimal120_string"],
    "agrees_w3_first_100_decimals": b["decimal130_agrees_w3_first_100_decimals"],
    "brief_converged_prefix": b["brief_converged_prefix"],
    "starts_with_brief_prefix": b["decimal130_starts_with_brief_prefix"],
    "all_checks_ok": b["all_checks_ok"],
}
col_summary = {
    "columns": 12, "vectors_per_column_including_zero": 2401,
    "total_candidate_replacements": 12 * 2401,
    "mask_covering_vectors_total": sum(v["mask_covering_vectors"] for v in col["per_col"].values()),
    "exact_feasible_rank4_hitting_evals": col["A_counts"]["evals"],
    "cache_hits": col["A_counts"]["cache_hit"],
    "proposals_counted_incl_base": col["A_counts"]["proposals"],
    "rank_fail_after_mask": col["A_counts"]["rank_fail"],
    "best_float_R_phi": min([b["fast12"]["R_phi"]] + [c["R_phi_float"] for c in col["top_decimal_checks"]]),
    "float_below_baseline_by_1e-12": col["strict_lower_float_count"],
    "strict_decimal_improvement_prec130": col["any_strict_decimal_lower"],
    "top20_distinct_all_exact_ties_at_prec130": all(
        not c["strictly_lower_than_baseline"] for c in col["top_decimal_checks"]),
    "single_entry_RREF_edits": col["B_summary"],
    "coordinate_swaps": col["C_summary"],
    "per_col": col["per_col"],
    "seconds": col["seconds"],
}
agg_clean = {k: v for k, v in agg.items() if k not in ("D_histogram_feasible", "best_by_D")}
summary = {
    "phase": 86, "worker": "c7-pod-e/p86-w1",
    "task": "fresh random-gauge structural SA/exhaustive single-column replacements/column-SA/ILS/beam/evolution/order on n12 D153",
    "verdict": "baseline holds; no strict new best; no Rphi<=0" if not any_new_best else "NEW BEST FOUND - AUDIT/PROPAGATE",
    "fresh_seed_block": "860101,860202,860303,860404 (distinct prior phases)",
    "finalize_note": "Parent issued FINALIZE at ~35 s wall; SA workers persisted 32 s state snapshots and were stopped; exhaustive pair workers completed normally.",
    "baseline": baseline_summary,
    "exhaustive_single_column_replacement": col_summary,
    "two_column_replacement_exhaustive_small_count_pairs": pair_agg,
    "fresh_seed_search_workers": workers,
    "fresh_seed_search_aggregate": agg_clean,
    "D_change_exploration": d_change,
    "closest_nonbaseline_candidates_decimal200_checked": tie_checks,
    "strict_new_best_found": any_new_best,
    "reached_le_zero": False,
    "order": {
        "baseline_identity_global_order_optimum_proved_by_phase81_w3_exact_subset_DP": True,
        "this_work": "66 coordinate swaps feasible rank4 hitting, best exact tie; order_swap/order_shuffle moves included in search; no lower order found",
    },
    "propagation": {
        "required": False,
        "reason": "no strict n12 improvement below converged exact .5590882802896152056630725901889...",
        "n33_baseline_n21D7721+n12D153_rank": 11,
        "n33_D": 1181313,
        "n33_Rphi_float_baseline_record": 1.5059860904577344,
        "note": "n33=n21 D7721 (+) n12 remains unchanged; baseline n33 record 1.5059860904577344 (D1181313) stays.",
    },
    "audit_precision_note": "Decimal130 summation can flag an exact tie as -1e-130; all strict comparisons here use Decimal200 requiring delta < -1e-100. Exact ties give delta 0.",
    "seconds": round(time.time() - t0, 2),
}
(OUT / "04_summary.json").write_text(json.dumps(summary, indent=1))

# ---------------- README ----------------
wsecs = [w["seconds_snapshot"] for w in workers]
lines = []
lines.append("# c7-e-w1 (p86-w1) — Phase 86: fresh random-gauge structural search on n12 D153\n")
if not any_new_best:
    lines.append("**Status:** baseline-only. **No strict new best** below exact `.5590882802896152056630725901889...` and **no `R_phi <= 0`**. Corridor unchanged.")
else:
    lines.append("**Status:** STRICT NEW BEST CANDIDATE FOUND — see summary; requires audit and n33 propagation.")
lines.append("Parent issued FINALIZE at ~35 s wall; the four SA/ILS/beam/column workers were stopped and persisted their last 32 s snapshots; exhaustive single-column sweep, exhaustive small-count two-column replacements and Decimal200 audit completed.\n")
lines.append("## Baseline verification (complete, independent)\n")
lines.append("- `K12` canonical RREF, rank **4**, pivots `[0,1,2,3]`, hitting **bad 0 / 2400** by fast vectorized check, 2400-bit column masks, independent pure-Python scalar scan over all 2400 nonzero `c in F7^4`, and independent pure-Python `own12_eval`.")
lines.append("- `D = 153` confirmed by fast MITM, three independent dict MITMs (free-column splits 4+4, 3+5, 5+3), and a direct `3^12 = 531,441` signed-vector scan; weight histogram "
             "`{0:1,3:2,4:4,5:8,6:8,7:20,8:30,9:32,10:32,11:14,12:2}`.")
lines.append(f"- Float `R_phi = {baseline_summary['R_phi_float_fast12']}` (fast12), `{baseline_summary['R_phi_float_own12_eval']}` (own12_eval); `R2 = {baseline_summary['R2_float_fast12']}`, `R_J = {baseline_summary['R_J_float_fast12']}`, `R_full = {baseline_summary['R_full_float_fast12']}`.")
lines.append(f"- Converged Decimal130 `R_phi = {baseline_summary['R_phi_decimal130']}`; starts with brief converged prefix `{baseline_summary['brief_converged_prefix']}` and agrees with Phase81 w3's printed Decimal120 string to the first 100 decimals (w3's tail diverges from the true value at decimal 101).")
lines.append(f"- Exact Decimal130 `R2 = {baseline_summary['R2_decimal130']}`, `R_J = {baseline_summary['R_J_decimal130']}`, `R_full = {baseline_summary['R_full_decimal130']}`.")
lines.append("- Artifact: `outputs/01_baseline.json`.\n")
lines.append("## Exhaustive local neighborhoods (baseline)\n")
lines.append("- **Single-column replacement:** all 12 columns x 2401 vectors in F7^4 (incl. zero) tested with exact masks; 3,020 mask-covering candidates; **3,009 exact rank-4 hitting evaluations** + 12 cache hits; 0 candidates below baseline by float 1e-12; top 20 distinct candidates are **exact Decimal ties** (delta 0).")
lines.append("- **Single-entry RREF edits:** 288 tested, 123 feasible rank-4 hitting, none lower.")
lines.append("- **Coordinate swaps:** 66 tested, 66 feasible rank-4 hitting, none lower (consistent with Phase81 w3's exact subset-DP result that identity order is a global R_phi optimum for D153).")
lines.append("- Artifacts: `outputs/02_colrepl.json`, `outputs/02_colrepl.log`.\n")
lines.append("## Exhaustive two-column replacements (small-count pairs)\n")
if pairs:
    lines.append(f"- {pair_agg['workers']} workers, all feasible replacement pairs for every one of the 39 column pairs with feasible-pair count <= {pair_agg['limit']} (greedy load-balanced): **{pair_agg['scanned']:,} feasible hitting pairs scanned, {pair_agg['evals']:,} exact rank-4 hitting evaluations** (+{pair_agg['cache_hit']:,} cache hits), completed={pair_agg['complete_all']}.")
    lines.append(f"- Best float remains baseline `{pair_agg['best_float_R_phi']}` (D{pair_agg['best_D']}); strict Decimal improvement **false**; top Decimal200 audits all non-lower (`any_audit_strictly_lower={pair_agg['any_audit_strictly_lower']}`).")
    lines.append("- Artifacts: `outputs/02b_pairrepl_pe{0,1,2,3}.json`, `outputs/logs/02b_pe*.log`.\n")
lines.append("## Fresh random-gauge structural search\n")
lines.append("- Four concurrent workers, fresh seeds distinct prior phases: " + ", ".join(f"`{t}` ({m}, seed {s})" for t, m, s in SEARCHES) + ".")
lines.append("- Moves: random-gauge GL(4,7) row mixing + single/multi entry edits, canonical entry edits, column shears, constructive single-column replacement (transposed-mask allowed vectors), **constructive two-column replacement**, random column replacement, sparse row additions, row replacements, crossover + re-RREF, coordinate-order swaps/shuffles, multi-edit kicks, gauge-hillclimb + transposed-mask column-finish hitting repair, n9-lift basin.")
lines.append(f"- Snapshot ~{min(wsecs):.0f}–{max(wsecs):.0f} s per worker (parent FINALIZE): **{agg['proposals']:,} proposals, {agg['evals']:,} exact feasible rank-4 hitting evaluations**, {agg['hit_fail']:,} hitting rejections, {agg['cache_hit']:,} cache hits, {agg['accepted']:,} accepted moves across {agg['chains']} chains. Best remains baseline `{baseline_summary['R_phi_float_fast12']}` (D153) in every worker; all strict flags false.")
lines.append(f"- **D freely changed:** {len(dvals)} distinct D values evaluated, from **D{dvals[0]} to D{dvals[-1]}** ({d_change['non153_slots']:,} non-D153 hitting-eval slots vs {d_change['D153_slots']:,} D153 slots in the four worker caches).")
nb = d_change["top10_non153_best_by_D"][:5]
lines.append("- Best non-D153 basins found: " + "; ".join(f"D{x['D']} `R_phi={x['R_phi']:.12f}`" for x in nb) + ". All non-D153 basins are strictly worse than baseline.")
lines.append("- Closest non-baseline candidates are all on the D153 exact-tie plateau (fast12 float down to `0.5590882802896147`, 8e-16 below the baseline fast12 float by summation-order roundoff of the same exact number). Decimal200 audit: deltas are 0 or rounding-level ±1-2e-200; **none below baseline** (`strictly_lower_than_baseline=false` for all; see `outputs/04_summary.json`).")
lines.append("- No candidate had float `R_phi < baseline - 1e-12`; no R_phi<=0, no negative R2; baseline remains best.\n")
lines.append("## Precision caution and propagation\n")
lines.append("- Decimal130 trie summation has ~1e-130 rounding: one two-column pair candidate appeared `-1e-130` at prec130 but is an **exact tie** at prec200 (delta 0; prec300 delta 1e-300). Likewise float64 R_phi of the same exact tie can vary by ~1e-15 with D row/trie summation order (baseline fast12 `.5590882802896155` vs tied candidate `.5590882802896147`). All strict comparisons in the summary use **Decimal200** with threshold delta < -1e-100; exact ties give delta 0 or ±1e-200.")
lines.append("- **No propagation required:** n33 = n21 D7721 (+) n12 D153 stays rank 11, D=1,181,313, baseline record `R_phi=1.5059860904577344`; n33 unchanged. Corridor unchanged.\n")
lines.append("## Files\n")
lines.append("`scripts/fast12.py` (fast exact n12 masks/MITM D/trie), `scripts/n12_lib86.py` (RREF, cached Eval86, Decimal, transposed masks), `scripts/own12_eval.py` (independent pure-Python evaluator, from Phase85 verifier), `scripts/01_verify_baseline.py`, `scripts/02_colrepl.py`, `scripts/02b_pairrepl.py`, `scripts/03_search86.py`, `scripts/04_finalize.py`; outputs `01_baseline.json`, `02_colrepl.json`, `02b_pairrepl_pe*.json`, `03_{gsA,wiA,beA,csA}.json`, `04_summary.json`, `logs/`.\n")
lines.append("**Honest limits:** finite stochastic/local searches only; parent FINALIZE truncated the multi-worker wave to ~32 s snapshots; not a global optimality proof; `R_phi` remains positive.")
(ROOT / "README.md").write_text("\n".join(lines) + "\n")

submission = {
    "member": "c7-pod-e/p86-w1", "phase": 86, "pod": "pod_e_entropy",
    "task": "deep fresh random-gauge structural SA/column replacement/ILS/order on n12 D153",
    "status": "BASELINE_HOLDS" if not any_new_best else "NEW_BEST_CANDIDATE",
    "new_n12_Rphi_record": bool(any_new_best),
    "reached_le_zero": False,
    "baseline_verified": baseline_summary,
    "exhaustive_single_column_replacement": col_summary,
    "two_column_replacement": pair_agg,
    "fresh_seed_search_workers": workers,
    "fresh_seed_search_aggregate": agg_clean,
    "D_change_exploration": d_change,
    "closest_nonbaseline_decimal200_checks": tie_checks,
    "strict_new_best_found": bool(any_new_best),
    "propagation_required": False,
    "conclusion": ("Baseline n12 D153 (rank4, piv[0,1,2,3], hitting bad0/2400, D153, Decimal130 Rphi "
                   ".5590882802896152056630725901889...) holds. Exhaustive single-column replacements "
                   "(3,009 exact feasible evals), exhaustive small-count two-column replacements, and four fresh-seed "
                   "random-gauge structural workers found no strict improvement below the exact baseline and no Rphi<=0. "
                   "D changed freely (many distinct D values explored). No n33 propagation needed."),
    "files": ["README.md", "submission.json", "scripts/", "outputs/"],
}
(ROOT / "submission.json").write_text(json.dumps(submission, indent=1))
print("WROTE summary/README/submission; strict_new_best_found=", any_new_best)
print("D distinct", len(dvals), "range", dvals[0] if dvals else None, dvals[-1] if dvals else None)
for t in tie_checks[:5]:
    print("TIE_CHECK", t["R_phi_float"], "D", t["D"], "delta", t["delta_vs_baseline_decimal200"][:70], "strict", t["strictly_lower_than_baseline"])
print("seconds", round(time.time() - t0, 2))
