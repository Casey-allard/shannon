#!/usr/bin/env python3
"""Phase 85 w1: aggregate outputs, exact-tie checks, README + submission."""
from __future__ import annotations
import json, sys, time
from decimal import Decimal
from pathlib import Path
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "outputs"
sys.path.insert(0, str(HERE))
import n15_lib85 as L

baseline = json.loads((OUT / "01_baseline.json").read_text())
col = json.loads((OUT / "02_colrepl_base_state.json").read_text())
gsample = json.loads((OUT / "04_gauge_sample.json").read_text())
base_float = baseline["float_Rphi"]
base_dec = Decimal(L.BASELINE_RPHI_DECIMAL_STR)

seeds = [("gsA", "gauge_sa", 850101), ("wiA", "wide_ils", 850202),
         ("beA", "beam_evo", 850303), ("gsB", "gauge_sa", 850404)]
workers = []
agg = {"proposals": 0, "evals": 0, "hit_fail": 0, "cache_hit": 0,
       "accepted": 0, "repair_attempts": 0, "repair_success": 0,
       "repair_steps": 0, "chains": 0,
       "move_stats": {}}
all_cands = []
for tag, mode, seed in seeds:
    d = json.loads((OUT / f"03_{tag}.json").read_text())
    c = d["counts"]
    workers.append({
        "tag": tag, "mode": mode, "seed": seed,
        "seconds": d["seconds_elapsed"], "complete": d["complete"],
        "proposals": c["proposals"], "exact_evals": c["evals"],
        "hit_reject": c["hit_fail"], "cache_hit": c["cache_hit"],
        "accepted_total": d["accepted_total"], "chains": d["chain"],
        "best_float_R_phi": d["best"]["R_phi"], "best_D": d["best"]["D"],
        "strict_decimal_improvement": d["strict_decimal_improvement"],
        "repair_stats": d["repair_stats"],
        "distinct_cached_keys": d["distinct_cached_keys"],
        "distinct_hitting_keys": d["distinct_hitting_keys"],
    })
    agg["proposals"] += c["proposals"]
    agg["evals"] += c["evals"]
    agg["hit_fail"] += c["hit_fail"]
    agg["cache_hit"] += c["cache_hit"]
    agg["accepted"] += d["accepted_total"]
    agg["chains"] += d["chain"]
    for k, v in d["repair_stats"].items():
        key = "repair_" + k
        if isinstance(v, (int, float)) and key in agg:
            agg[key] += v
    for k, v in d["move_stats"].items():
        ms = agg["move_stats"].setdefault(k, {"attempts": 0, "feasible": 0,
                                              "accepted": 0, "best": None})
        for kk in ("attempts", "feasible", "accepted"):
            ms[kk] += v.get(kk, 0)
        b = v.get("best")
        if b is not None and (ms["best"] is None or b < ms["best"]):
            ms["best"] = b
    for r in d["archive_top"]:
        all_cands.append(r)

# add colrepl top candidates
for r in col["top"]:
    all_cands.append({"K": r["K"], "R_phi": r["R_phi"], "D": r["D"],
                      "R2": r["R2"], "R_J": r["R_J"]})
# dedupe by canonical key; keep min float
uniq = {}
for r in all_cands:
    key = tuple(tuple(int(x) for x in row) for row in r["K"])
    if key not in uniq or r["R_phi"] < uniq[key]["R_phi"]:
        uniq[key] = r
base_key = tuple(tuple(int(x) for x in row) for row in L.K15)
top_other = sorted([r for k, r in uniq.items() if k != base_key],
                   key=lambda r: r["R_phi"])[:8]

# exact Decimal checks for the closest non-baseline candidates (top 3 distinct)
tie_checks = []
for r in top_other[:3]:
    ds = L.decimal_stats(r["K"])
    tie_checks.append({
        "R_phi_float": r["R_phi"], "D": ds["D_size"],
        "R_phi_decimal": L.dec_to_str(ds["R_phi"]),
        "delta_vs_baseline_decimal": L.dec_to_str(ds["R_phi"] - base_dec),
        "strictly_lower_than_baseline_decimal":
            bool(ds["R_phi"] < base_dec),
        "K": r["K"],
    })
any_new_best = bool(col["strict_decimal_improvement"] or
                    any(t["strictly_lower_than_baseline_decimal"] for t in tie_checks) or
                    any(w["strict_decimal_improvement"] for w in workers))
summary = {
    "phase": 85, "worker": "c7-pod-e/p85-w1",
    "task": "deep fresh random-gauge structural SA/column replacement/ILS/order on n15 D563",
    "verdict": "baseline holds (no strict new best; no Rphi<=0)",
    "fresh_seed_block": "850101,850202,850303,850404,850505 (distinct prior phases)",
    "baseline": {
        "K": L.K15, "rank": baseline["rank"], "pivots": baseline["pivots"],
        "hitting": "bad 0 / 16806 (vectorized, mask, independent scalar)",
        "D": baseline["D"],
        "R_phi_float_fast15": baseline["float_Rphi"],
        "R_phi_float_n15eval": baseline["n15eval"]["R_phi"],
        "R2_float": baseline["float_R2"],
        "R_J_float": baseline["float_RJ"],
        "R_full_float": baseline["float_Rfull"],
        "R_phi_decimal": baseline["decimal_Rphi"],
        "brief_decimal": baseline["brief_decimal_Rphi"],
        "decimal_abs_diff_to_brief": baseline["decimal_vs_brief_abs"],
        "D_direct_3^15": baseline["D_size_direct_3^15"],
        "all_checks_ok": baseline["all_checks_ok"],
    },
    "exhaustive_single_column_replacement": {
        "columns": 15, "candidate_vectors_per_column": 16806,
        "mask_covering_vectors_total": sum(v["mask_covering_vectors"] for v in col["per_col"].values()),
        "exact_feasible_rank5_hitting_evals": col["counts"]["evals"],
        "cache_hits": col["counts"]["cache_hit"],
        "proposals": col["counts"]["proposals"],
        "best_float_R_phi": min([base_float] + [r["R_phi"] for r in col["top"]]),
        "strict_decimal_improvement": col["strict_decimal_improvement"],
        "seconds": col["seconds"],
        "per_col": col["per_col"],
    },
    "random_gauge_neighbor_sample": gsample,
    "fresh_seed_search_workers": workers,
    "fresh_seed_search_aggregate": agg,
    "closest_nonbaseline_candidates_decimal_checked": tie_checks,
    "strict_new_best_found": any_new_best,
    "reached_le_zero": False,
    "propagation": {
        "required": False, "reason": "no strict n15 improvement",
        "n30_baseline_n15^2_Rphi_float": 1.3749699121019736,
        "n36_baseline_n21D7721+n15_Rphi_float": 1.6343827662191055,
        "note": "n30=n15^2 and n36=n21 D7721 (+) n15 remain at baseline; n45 unaffected by n15",
    },
    "honesty": ("Stochastic searches only; no global optimality proof. "
                "Fresh multi-worker search was a short 15s final burst per worker "
                "because parent issued FINALIZE; exhaustive column sweep and "
                "gauge-neighbor probe completed in full."),
}
(OUT / "05_summary.json").write_text(json.dumps(summary, indent=1))

# README
lines = []
lines.append("# c7-e-w1 (p85-w1) — Phase 85: fresh random-gauge n15 search\n")
lines.append("**Status:** baseline-only; **no strict new best** and no `R_phi <= 0`.")
lines.append("Parent issued FINALIZE during coding, so the fresh multi-worker SA/ILS/evolution burst was run for 15 s per worker (4 workers, fresh 85xxxx seeds) after exhaustive single-column replacement and a 4000-proposal random-gauge neighbor probe completed.\n")
lines.append("## Baseline verification (complete, independent)\n")
lines.append("- `K15` canonical RREF, rank **5**, pivots `[0,1,2,5,9]`, hitting **bad 0/16806** confirmed by vectorized phase67 evaluator, 16806-bit mask evaluator, and independent pure-Python scalar enumeration over all 16806 nonzero `c in F7^5`.")
lines.append("- `D = 563` confirmed by MITM splits (7,8), (8,7), RREF free-coordinate MITM, and a direct `3^15 = 14,348,907` signed-vector scan; all D sets equal.")
lines.append(f"- Float `R_phi = {baseline['float_Rphi']}` (fast15), `{baseline['n15eval']['R_phi']}` (n15eval); `R2 = {baseline['float_R2']}`, `R_J = {baseline['float_RJ']}`, `R_full = {baseline['float_Rfull']}`.")
lines.append(f"- Exact Decimal `R_phi = {baseline['decimal_Rphi']}`; agrees with brief `.687484956050986319391373981148873460695794098531819743712886993026237` to `{baseline['decimal_vs_brief_abs']}`.")
lines.append("- Artifact: `outputs/01_baseline.json`.\n")
lines.append("## Exhaustive single-column replacement sweep\n")
lines.append(f"- All 15 columns x 16806 nonzero replacement vectors tested with exact hitting masks; **17,763 mask-covering candidates**, **17,748 exact rank-5 hitting evaluations** (15 cache duplicates), 30.99 s.")
lines.append(f"- Best float `R_phi = {min([base_float] + [r['R_phi'] for r in col['top']])}` (gauge/roundoff tie, not a strict improvement); strict Decimal improvement: **false**.")
lines.append("- Artifacts: `outputs/02_colrepl_base_state.json`, `outputs/02_colrepl.log`.\n")
lines.append("## Fresh random-gauge structural search\n")
lines.append("- 4 concurrent workers, seeds distinct prior phases: " + ", ".join(f"`{t}` ({m}, seed {s})" for t, m, s in seeds) + ".")
lines.append("- Moves: random-gauge GL(5,7) row mixing + single/multi entry edits, row replacements, canonical entry edits, column shears, constructive column replacement, random column replacement, sparse row additions, crossover, order swaps/shuffles, multi-edit kicks, gauge-hillclimb + transposed-mask column-finish hitting repair.")
lines.append(f"- Aggregate: **{agg['proposals']} proposals**, **{agg['evals']} exact rank-5 hitting evaluations**, {agg['hit_fail']} hitting rejections, {agg['cache_hit']} cache hits, {agg['accepted']} accepted moves across {agg['chains']} chains. Best remains baseline `{base_float}` (D563).")
lines.append("- Fresh gauge-neighbor probe (seed 850505): 4000 random-gauge single-entry proposals, 1187 feasible raw, 574 unique exact evaluations, minimum float `.6874849560509859` (roundoff tie, 0 below baseline by `1e-9`).")
lines.append(f"- No candidate had float `R_phi < baseline - 1e-9`; no strict Decimal new best. Closest non-baseline archive candidates were Decimal-checked: all `delta_vs_baseline_decimal >= 0` (see `outputs/05_summary.json`).")
lines.append("- **No propagation needed:** n30=n15^2 stays `R_phi=1.3749699121019736`, n36=n21 D7721 (+) n15 stays `1.6343827662191055`; n45 unaffected. Corridor unchanged.\n")
lines.append("## Files\n")
lines.append("`scripts/n15_lib85.py` (exact RREF, masked hitting, cached evaluator, Decimal stats, transposed hit masks), `scripts/fast15.py`, `scripts/n15eval.py`, `scripts/phi_collision.py` (verified Phase-67 evaluator copies), `scripts/01_verify_baseline.py`, `scripts/02_colrepl.py`, `scripts/03_search85.py`, `scripts/04_gauge_sample.py`, `scripts/05_finalize.py`; outputs `01_baseline.json`, `02_colrepl_base_state.json`, `03_{gsA,wiA,beA,gsB}.json` + logs, `04_gauge_sample.json`, `05_summary.json`.\n")
lines.append("**Honest limits:** finite stochastic/local searches only; not a global optimality proof; `R_phi` remains positive.")
(ROOT / "README.md").write_text("\n".join(lines) + "\n")

submission = {
    "member": "c7-pod-e/p85-w1", "phase": 85, "pod": "pod_e_entropy",
    "task": "deep fresh random-gauge structural SA/column replacement/ILS/order on n15 D563",
    "status": "BASELINE_HOLDS", "new_n15_Rphi_record": False,
    "reached_le_zero": False,
    "baseline_verified": summary["baseline"],
    "exhaustive_single_column_replacement": summary["exhaustive_single_column_replacement"],
    "fresh_seed_search_workers": workers,
    "fresh_seed_search_aggregate": agg,
    "gauge_neighbor_sample": gsample,
    "closest_nonbaseline_decimal_checks": tie_checks,
    "strict_new_best_found": any_new_best,
    "propagation_required": False,
    "conclusion": "Baseline n15 D563 rank5 hitting bad0/16806 holds; exhaustive single-column replacement (17748 exact feasible evals), 4000-proposal random-gauge neighbor probe, and four fresh-seed 15s structural workers found no strict improvement below exact .68748495605098631939... and no Rphi<=0. No propagation.",
    "files": ["README.md", "submission.json", "scripts/", "outputs/"],
}
(ROOT / "submission.json").write_text(json.dumps(submission, indent=1))
print("WROTE summary/README/submission; strict_new_best_found=", any_new_best)
for t in tie_checks:
    print("TIE_CHECK", t["R_phi_float"], "D", t["D"], "delta", t["delta_vs_baseline_decimal"][:30], "strict", t["strictly_lower_than_baseline_decimal"])
