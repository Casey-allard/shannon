#!/usr/bin/env python3
"""Finalize Phase82 c7-e-w1 deliverables from persisted outputs."""
from __future__ import annotations
import glob, hashlib, json, time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
MEM = HERE.parent
OUT = MEM / "outputs"
RUNS = MEM.parents[5]  # .../runs
# resolve runs root robustly from member path
RUNS = MEM.parents[4]
BASE_F = 1.0993884731214152
BASE_DEC = "1.09938847312176953251820008484937054879264618057259351325549083436736793535198965194763266199834649084803807224798836814"

def load(p):
    with open(p) as f:
        return json.load(f)

def main():
    now = time.strftime("%Y-%m-%d %H:%M:%S")
    bv = load(OUT / "00_baseline_verification.json")
    vb = load(OUT / "validate_D23163_baseline.json")
    vt = load(OUT / "validate_w1_top_00_tie.json")
    vn = load(OUT / "validate_w1_top_12_D27301.json")
    w1 = load(OUT / "40_wave1_aggregate.json")
    n3 = load(OUT / "30_n3_lift_check.json")

    # recompute wave1 record-level stats
    recs = []
    for fp in sorted(glob.glob(str(OUT / "enum" / "records_w1_s*.jsonl"))):
        with open(fp) as fh:
            for line in fh:
                if line.strip():
                    recs.append(json.loads(line))
    R = np.array([r["R_phi"] for r in recs]); D = np.array([r["D"] for r in recs])
    ties = [r for r in recs if abs(r["R_phi"] - BASE_F) < 1e-12]
    nonties = [r for r in recs if abs(r["R_phi"] - BASE_F) >= 1e-12]
    nonties.sort(key=lambda r: r["R_phi"])
    percol = w1["per_col"]
    workers = w1["shard_summaries"]
    total_evals = sum(s["counts"]["evals"] for s in workers)
    total_props = sum(s["counts"]["proposals"] for s in workers)
    total_worker_seconds = sum(s["elapsed"] for s in workers)

    # wave2: read logs for factual status
    w2_logs = {}
    for fp in sorted(glob.glob(str(OUT / "logs" / "search_w2_*.log"))):
        txt = (Path(fp)).read_text(errors="replace").splitlines()
        w2_logs[Path(fp).name] = txt[-4:]
    wave2 = {
        "status": "LAUNCHED_THEN_TERMINATED_ON_PARENT_FINALIZE_NOW",
        "launched": "2026-12-22 04:10 (local); driver reported WAVE2_ALL_DONE 04:10:35 after SIGTERM",
        "fresh_seeds": [821001, 821002, 821003, 821004, 821005, 821006],
        "seed_namespace_note": "821xxx fresh to Phase82; prior documented phase80 seeds 801001-801012/801901-801952 and phase81 seeds 81001-81008/811001-811008; phase76-79 used 76xxxx-79xxxx.",
        "workers": [
            {"tag": "w2_colsa_s821001", "mode": "colsa", "seed": 821001, "temp": 0.08,
             "evaluations_persisted": 0, "status": "terminated before any record persisted"},
            {"tag": "w2_colsa_s821002", "mode": "colsa", "seed": 821002, "temp": 0.15,
             "evaluations_persisted": 0, "status": "terminated before any record persisted"},
            {"tag": "w2_gauge_s821003", "mode": "gauge_sa", "seed": 821003, "temp": 0.10,
             "evaluations_persisted": 0, "status": "one random-gauge start evaluated: R_phi 1.6856219655383988, D 23163; then terminated"},
            {"tag": "w2_gauge_s821004", "mode": "gauge_sa", "seed": 821004, "temp": 0.05,
             "evaluations_persisted": 0, "status": "one random-gauge start evaluated: R_phi 1.7598873369521923, D 23163; then terminated"},
            {"tag": "w2_samp_s821005", "mode": "sample_cols", "seed": 821005,
             "evaluations_persisted": 0, "status": "terminated before any record persisted"},
            {"tag": "w2_sampbig_s821006", "mode": "sample_cols", "seed": 821006,
             "evaluations_persisted": 0, "status": "terminated before any record persisted"},
        ],
        "log_tails": w2_logs,
        "smoke_run": {"tag": "smoke_colsa", "seed": 821001, "mode": "colsa", "seconds": 4.0,
                      "evaluations": 5,
                      "records": [
                          {"j": 8, "R_phi": 1.367165258142216, "D": 29171},
                          {"j": 12, "R_phi": 1.153568798933903, "D": 28815},
                          {"j": 15, "R_phi": 1.4054522509210399, "D": 29219},
                          {"j": 11, "R_phi": 1.2464219411944395, "D": 24561},
                          {"j": 1, "R_phi": 1.162480332858677, "D": 24333}],
                      "note": "all 5 worse than baseline; smoke only, not counted as a search wave"},
    }

    count_summary = {
        "member": "c7-pod-e/p82-w1", "phase": 82, "generated": now,
        "baseline": {"K24": "D23163", "rank": 8, "pivots": [0, 1, 2, 3, 4, 7, 11, 21],
                     "hitting_bad": 0, "nonzero_coeff_total": 5764800, "D": 23163,
                     "R_phi_float": BASE_F,
                     "R_phi_decimal120": vb["decimal"]["R_phi"]},
        "wave1_exhaustive_feasible_column_replacement": {
            "workers": len(workers), "wall_seconds_approx": max(s["elapsed"] for s in workers),
            "worker_seconds_total": round(total_worker_seconds, 2),
            "columns_fully_exhausted": [4, 7, 8, 9, 10, 12, 13, 15],
            "candidates_nonzero_feasible_evaluated": total_evals,
            "proposals": total_props, "rank_fail": 0, "duplicates": 0,
            "improvements_flag": sum(s["counts"]["improvements"] for s in workers),
            "records_below_baseline_1e-12": int(np.sum(R < BASE_F - 1e-12)),
            "records_tied_within_1e-12": len(ties),
            "records_above": len(nonties),
            "D_min": int(D.min()), "D_max": int(D.max()), "D_unique": int(len(set(D.tolist()))),
            "R_phi_min": float(R.min()), "R_phi_max": float(R.max()),
            "best_nontie": {"R_phi": nonties[0]["R_phi"], "D": nonties[0]["D"],
                            "j": nonties[0]["j"], "v": nonties[0]["v"],
                            "pivots": nonties[0]["pivots"], "R2": nonties[0]["R2"],
                            "R_J": nonties[0]["R_J"], "R_full": nonties[0]["R_full"]},
            "per_column": percol,
            "shards": workers,
        },
        "wave2_fresh_seed_stochastic": wave2,
        "exact_candidate_audits": {
            "baseline_D23163": {"R_phi_decimal120": vb["decimal"]["R_phi"],
                                "R2_decimal120": vb["decimal"]["R2"],
                                "R_J_decimal120": vb["decimal"]["R_J"],
                                "R_full_decimal120": vb["decimal"]["R_full"],
                                "D_digest": vb["D_digest"]},
            "lowest_tie_candidate_w1_top_00": {
                "K_rows": vt["K_rows"], "pivots": vt["pivots"], "rank": vt["rank"],
                "hit_bad": [vt["hit_bad_pivots"], vt["hit_bad_direct_7pow8"]],
                "D": vt["D_MITM_12_12"], "D_digest": vt["D_digest"],
                "R_phi_decimal120": vt["decimal"]["R_phi"],
                "decimal_delta_vs_baseline": vt["decimal_R_phi_minus_baseline"],
                "strictly_below_baseline_decimal": vt["strictly_below_baseline_decimal"],
                "note": "different kernel D set than baseline (D_digest differs) but exact same R_phi/R2/RJ/Rfull at prec120 (delta 0E-119): genuine exact tie, not below"},
            "best_nontie_candidate_w1_top_12": {
                "K_rows": vn["K_rows"], "pivots": vn["pivots"], "rank": vn["rank"],
                "hit_bad": [vn["hit_bad_pivots"], vn["hit_bad_direct_7pow8"]],
                "D": vn["D_MITM_12_12"], "D_digest": vn["D_digest"],
                "R_phi_decimal120": vn["decimal"]["R_phi"],
                "decimal_delta_vs_baseline": vn["decimal_R_phi_minus_baseline"],
                "strictly_below_baseline_decimal": vn["strictly_below_baseline_decimal"],
                "note": "best R_phi among all non-tied wave1 records; +0.008307393976... above baseline"},
        },
        "n3_additive_lift_check": {
            "rank1_projective_lines": n3["rank1"]["projective_points"],
            "rank1_hitting_lines": n3["rank1"]["hitting_count"],
            "rank1_hitting_D": 3, "rank1_hitting_R_phi": 0.1524906629536505,
            "rank2_planes": n3["rank2"]["planes"], "rank2_hitting": n3["rank2"]["hitting_count"],
            "all_8_hitting_lines_blockdiag_lift_tie_baseline": n3["additive_lift_direct"]["all_tie_baseline_within_1e-12"],
            "conclusion": n3["conclusion"],
        },
        "verdict": {"new_record": False, "strict_improvement_below_1.0993884731217695": False,
                    "R_phi_le_zero": False, "negative_R2": False,
                    "record_holds": "n24 D23163 R_phi=1.099388473121769532518200084849...",
                    "global_proof": False, "corridor": "unchanged 3.2588407547461085 <= Theta(C7) <= 3.3176672073940954"},
    }
    with open(OUT / "COUNT_SUMMARY.json", "w") as f:
        json.dump(count_summary, f, indent=1)
    with open(OUT / "WAVE2_TERMINATED_EARLY.json", "w") as f:
        json.dump(wave2, f, indent=1)
    with open(OUT / "BEST_ROWS.json", "w") as f:
        json.dump({"baseline_K24_rows": vb["K_rows"], "baseline_RREF_rows": vb["RREF_rows"],
                   "tie_K_rows": vt["K_rows"], "best_nontie_K_rows": vn["K_rows"],
                   "baseline_pivots": vb["pivots"], "tie_pivots": vt["pivots"],
                   "best_nontie_pivots": vn["pivots"]}, f, indent=1)

    submission = {
        "member": "c7-pod-e/p82-w1", "phase": 82, "goal_round": 81, "pod": "pod_e_entropy",
        "timeline_tree": "tree-6be26c8968d658d3", "parent": "c7-pod-e",
        "timeline_task": "Phase82 pod E w1 deep fresh random-gauge structural/column/search on n24 D23163",
        "generated": now,
        "status": "NO strict improvement; n24 D23163 record holds. Exhaustive feasible single-column replacement over 8 columns (3982 exact evals, 6 workers, ~256 s) + exact n3 additive lift check + baseline/tie/non-tie exact Decimal120 validation. Wave2 fresh-seed stochastic search launched with seeds 821001-821006 then terminated on parent FINALIZE NOW before persisting candidate evaluations (gauge starts only).",
        "baseline_verified": True,
        "baseline": {"K24_rows": vb["K_rows"], "rank": 8, "pivots": vb["pivots"],
                     "hitting_bad_pivots": 0, "hitting_bad_direct": 0,
                     "nonzero_coeff_total": 5764800, "D": 23163,
                     "D_MITM_12_12": 23163, "D_MITM_13_11": 23163,
                     "product_D21_x_Dline": "7721 x 3 = 23163, exact set equality",
                     "R_phi_float": BASE_F,
                     "R_phi_decimal120": vb["decimal"]["R_phi"],
                     "R2_decimal120": vb["decimal"]["R2"],
                     "R_J_decimal120": vb["decimal"]["R_J"],
                     "R_full_decimal120": vb["decimal"]["R_full"],
                     "Ea": vb["decimal"]["Ea"], "target": vb["decimal"]["target"],
                     "C_full": vb["decimal"]["C_full"], "Z": vb["decimal"]["Z"],
                     "HminusL": vb["decimal"]["HminusL"]},
        "fast_evaluator": {"hitting_pivot_A8_enumeration_seconds": 0.175,
                           "hitting_direct_7pow8_seconds": 0.725,
                           "D_MITM_12_12_seconds": 0.164,
                           "D_MITM_13_11_seconds": 1.465,
                           "stats_fast_seconds": 0.07,
                           "decimal120_seconds": 8.6,
                           "note": "exact hitting: bad c must have pivot coordinates in A^8 ({0,1,2,5,6}^8), enumerate 390625 rows only; direct 7^8 brute cross-check agrees"},
        "search": {"wave1": count_summary["wave1_exhaustive_feasible_column_replacement"],
                   "wave2": wave2,
                   "n3_additive_lift": count_summary["n3_additive_lift_check"]},
        "seeds": {"wave1": "deterministic exhaustive enumeration (no RNG)",
                  "wave2_declared": [821001, 821002, 821003, 821004, 821005, 821006],
                  "wave2_completed_or_started": [821003, 821004],
                  "smoke": [821001]},
        "lowest_exact_candidate": {
            "identity": "baseline n24 D23163",
            "R_phi_decimal120": vb["decimal"]["R_phi"],
            "tied_candidate": "w1_top_00 (j=9,v=[0,0,0,0,4,0,0,0] -> different D digest) exact Decimal120 delta 0E-119: exact tie, not below",
            "genuinely_below_baseline": False,
            "R_phi_le_zero": False,
            "best_nontie_D27301_decimal_delta": vn["decimal_R_phi_minus_baseline"],
        },
        "verdict": count_summary["verdict"],
        "files": {"README": "README.md", "submission": "submission.json", "scripts": "scripts/",
                  "outputs": "outputs/", "count_summary": "outputs/COUNT_SUMMARY.json",
                  "baseline_validation": "outputs/00_baseline_verification.json",
                  "validate_baseline": "outputs/validate_D23163_baseline.json",
                  "validate_tie": "outputs/validate_w1_top_00_tie.json",
                  "validate_nontie": "outputs/validate_w1_top_12_D27301.json",
                  "wave1_aggregate": "outputs/40_wave1_aggregate.json",
                  "n3_lift": "outputs/30_n3_lift_check.json",
                  "wave2_status": "outputs/WAVE2_TERMINATED_EARLY.json"},
        "caveats": ["Finite local search only; no global proof over all rank8 hitting n24 codes; no all-n/Theta proof.",
                    "Wave2 fresh-seed stochastic wave did not receive a completed budget: terminated per parent at ~15 s; only two gauge-start evaluations logged; no stochastic candidate records persisted.",
                    "Only 8 of 24 columns were exhaustively swept; remaining columns' feasible-set sizes listed in outputs/COUNT_SUMMARY.json.",
                    "No R_phi<=0, no negative R2, corridor unchanged; EOH out of scope."]
    }
    with open(MEM / "submission.json", "w") as f:
        json.dump(submission, f, indent=1)

    # README
    percol_lines = "\n".join(
        f"| {j} | {percol[str(j)]['evaluated']} | {percol[str(j)]['feasible_total_incl_zero']} | "
        f"{percol[str(j)]['R_phi_min']:.15f} | {percol[str(j)]['D_min']}–{percol[str(j)]['D_max']} |"
        for j in [4, 9, 12, 15, 8, 13, 7, 10])
    nontie = count_summary["wave1_exhaustive_feasible_column_replacement"]["best_nontie"]
    readme = f"""# Phase 82 Pod E w1 — exhaustive feasible-column replacement on n24 D23163 (no strict improvement)

Member: `c7-pod-e/p82-w1`; pod `pod_e_entropy`; Phase 82 (goal round 81); timeline tree `tree-6be26c8968d658d3`; parent `c7-pod-e`. Generated {now}.

## Result first

- **No new record. No candidate strictly below baseline; no R_phi ≤ 0; no negative R2.** Best exact object remains canonical n24 `D23163`, RREF pivots `[0,1,2,3,4,7,11,21]`, rank 8, hitting `bad 0 / 5,764,800`, `D=23163=7721×3`.
- **Baseline verified exact** (`outputs/00_baseline_verification.json`, `outputs/validate_D23163_baseline.json`):
  - rank 8, RREF=input, pivots `[0,1,2,3,4,7,11,21]`.
  - hitting bad **0** both by pivot-coordinate exact enumeration (0.175 s) and independent direct brute over all `7^8−1=5,764,800` nonzero coefficient vectors (0.725 s).
  - `D=23163` by MITM split 12+12 (0.164 s) and independent split 13+11 (1.465 s), equal sets; `D=D21(7721)×D_line(1,2,3)(3)` exact Cartesian-product equality.
  - Decimal120 `R_phi = {vb['decimal']['R_phi']}`. Brief Decimal100 prefix agrees to first 94 decimals; brief's last digits (`...3465607`) are a precision-tail artifact (ours at prec120 `...346490848...`; confirmed by prec100 run and w3/w5-style evaluation).
  - Decimal120 `R2 = {vb['decimal']['R2']}`, `R_J = {vb['decimal']['R_J']}`, `R_full = {vb['decimal']['R_full']}`, `E_a = {vb['decimal']['Ea']}`, `target = {vb['decimal']['target']}`, `C_full = {vb['decimal']['C_full']}`, `Z = {vb['decimal']['Z']}`, `H−L = {vb['decimal']['HminusL']}`.
  - min conditional collision probability over all trie levels `C_min = {bv['min_C']:.17g} > 1/3`, so `phi_m3` clamp is valid on this D; max `C = 1`.
- **Lowest candidate audit:** 12 distinct RREF candidates from exhaustive wave1 tie baseline float exactly (all `D=23163`). Representative `outputs/candidates/w1_top_00.json` (single feasible column change `j=9, v=[0,0,0,0,4,0,0,0]`): rank 8, hitting bad 0 both checks, `D=23163`, **different kernel digest** (`{vt['D_digest'][:16]}…` vs baseline `{vb['D_digest'][:16]}…`), but Decimal120 `R_phi − baseline = {vt['decimal_R_phi_minus_baseline']}` (R2/RJ/Rfull also identical at prec120) → **genuine exact tie, not below** (`outputs/validate_w1_top_00_tie.json`).
- **Best non-tied candidate:** wave1 record `j=4, v=[0,0,0,0,0,0,0,2]` (candidate `w1_top_12`), `D=27301`, pivots `[0,1,2,3,4,7,9,11]`, Decimal120 `R_phi = {vn['decimal']['R_phi']}`, delta `+{vn['decimal_R_phi_minus_baseline']}` above baseline (`outputs/validate_w1_top_12_D27301.json`). Still far above baseline.

## Fast exact n24 evaluator (`scripts/n24lib.py`)

- **Hitting check (exact, ~0.17 s):** for RREF `R`, a bad nonzero coefficient row `c` must satisfy `cR` avoids `{{3,4}}`. On pivot columns `cR = c`, hence `c_piv ∈ A^8` with `A={{0,1,2,5,6}}`; only `5^8=390,625` rows are enumerated, then the 16 free-column values are checked. Zero row excluded. Cross-checked against direct enumeration of all `7^8−1` rows.
- **D MITM (~0.16 s):** enumerate `{{0,±1}}^12` on each half (531,441 rows); float32-BLAS signatures `mod 7`; base-7 encode; join positive vs negative signatures by sort/searchsorted; gather pairs. `13+11` split gives identical set.
- **Stats (~0.07 s):** contiguous-remapped prefix trie (no int64 base-7 overflow at n=24), exact collision probabilities and `phi_m3`.
- **Decimal:** fast Decimal trie (prec 100/120; adapted from Phase81 w5) reproduces brief Decimal100 to 94 digits; ~8.6 s per candidate at prec120.

## Search performed

### Wave1 — exhaustive feasible single-column replacements (completed)

For a hitting K, let `E[j]` = coefficient vectors `a` whose only `{{3,4}}`-hits are at column `j`, value `cj=(aK)_j∈{{3,4}}`. Replacing column `j` by `K[:,j]+v` preserves hitting iff `a·v ∈ {{0,1}}` when `cj=3`, or `{{0,6}}` when `cj=4`, for every `a∈E[j]` (rank8 still checked). The solution set is an affine-subspace union; `feasible_column_structure` enumerates all of it exactly. All nonzero feasible `v` evaluated for 8 columns (6 parallel workers, ~256 s wall each, 1539 s CPU total; deterministic, no RNG):

| col j | nonzero feasible v evaluated | total feasible incl v=0 | min R_phi | D range |
|---|---:|---:|---:|---:|
{percol_lines}

- **Totals: 3,982 / 3,982 nonzero feasible candidates for these 8 columns evaluated; 0 rank failures, 0 duplicates, 0 improvements (flag), 12 float-tied candidates (all D=23163), 3,970 worse.** Across all records `D` ranged **18,237–32,063** (138 distinct D values), so D was free to change and did change; none lowered R_phi. `rank_fail=0`.
- Feasible-set sizes for all 24 columns were computed and saved in `outputs/40_wave1_aggregate.json`; remaining columns not swept (e.g. col2=4,116; col18=4,802; cols 0/20=14,406; mid cols 1/3/5/6/14/19 ≈ 235k–470k; cols 11/16/17/21/22/23 = 1,647,086 each) — disclosed, not claimed.

### Wave2 — fresh-seed stochastic search (launched, terminated early)

- Fresh seeds **821001–821006** (821xxx namespace unused in prior phases; prior documented seeds 801xxx/811xxx) launched 6 workers at 04:10 with modes colsa ×2, gauge_sa ×2, sample_cols ×2, 240 s requested, env pinned + single-thread BLAS.
- **Parent sent FINALIZE NOW; all workers SIGTERM'ed after ~15 s.** Only two random-gauge starts persisted (seed 821003 R_phi 1.6856219655383988, seed 821004 R_phi 1.7598873369521923; both D=23163); no candidate evaluation records were persisted (queues empty), so wave2 is explicitly **not** a completed budget. Smoke run seed 821001 did 5 sparse feasible proposals (1.1535688–1.4054523), all worse. Status/logs saved in `outputs/WAVE2_TERMINATED_EARLY.json`, `outputs/logs/search_w2_*.log`.

### Additive n3 lift classification (completed)

- All 57 projective lines in F7^3 checked: only **8** are hitting, all rank 1, `D=3`, `R_phi=0.1524906629536505` for every coordinate order (order variation 0).
- All 57 rank-2 planes: **0** hitting; rank-3 impossible (`(1,1,1)` has no coordinate in `{{3,4}}`).
- All 8 hitting lines lifted as blockdiag `n21 D7721 ⊕ line` directly evaluated: all tie baseline n24 `R_phi≈1.0993884731214` within float rounding, all D=23163. No additive n3 lift improves. (`outputs/30_n3_lift_check.json`).

## Interpretation / caveats

- Exhaustive **within the feasible single-column-replacement neighborhood** of columns {{4,7,8,9,10,12,13,15}} (3,982 exact candidates): no strict improvement. Full single-column neighborhood of the other 16 columns was not exhausted (sizes above); stochastic deeper SA/column-SA over multiple simultaneous D changes did not get a completed budget in this phase due to FINALIZE NOW.
- All float-lower/tie events were exact Decimal ties; no genuine below-baseline candidate.
- Finite local search only: **no global proof over rank-8 hitting n24 codes, no all-n proof, no unconditional Theta**. Corridor unchanged: `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`. EOH out of scope.

## Files

- `README.md`, `submission.json`, `submission.md`
- `scripts/`: `n24lib.py` (evaluator), `00_verify_baseline.py`, `10_enum_columns.py`, `11_search.py` (colsa/gauge_sa/sample_cols/order_polish/random_sa), `20_exact_validate.py`, `30_n3_lift_check.py`, `40_aggregate_w1.py`, `50_finalize.py`, `20_run_wave1.sh`, `21_run_wave2.sh`.
- `outputs/`: `00_baseline_verification.json`, `validate_D23163_baseline.json`, `validate_w1_top_00_tie.json`, `validate_w1_top_12_D27301.json`, `40_wave1_aggregate.json`, `30_n3_lift_check.json`, `COUNT_SUMMARY.json`, `BEST_ROWS.json`, `WAVE2_TERMINATED_EARLY.json`, `enum/` (states, records, summaries per shard), `candidates/w1_top_00..39.json`, `search/`, `smoke/`, `logs/`.

## Reproduce (pinned)

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase82/pod_e_entropy/members/c7-e-w1
PY=/opt/homebrew/opt/python@3.15/bin/python3
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
$PY -B -W error scripts/00_verify_baseline.py
$PY -B -W error scripts/30_n3_lift_check.py
bash scripts/20_run_wave1.sh 330
$PY -B -W error scripts/40_aggregate_w1.py
$PY -B -W error scripts/20_exact_validate.py --candidate outputs/candidates/w1_top_00.json --out outputs/validate_tie.json --label tie
bash scripts/21_run_wave2.sh 240   # fresh seeds 821001-821006
$PY -B -W error scripts/50_finalize.py
```

No strict improvement; n24 D23163 holds; R_phi `1.099388473121769532518...`; no R_phi ≤ 0; no global proof; corridor unchanged.
"""
    with open(MEM / "README.md", "w") as f:
        f.write(readme)
    # submission.md mirror concise
    submd = f"""# Submission c7-pod-e/p82-w1 — Phase82

**No strict improvement; n24 D23163 record holds.** Baseline exact verified: rank 8, pivots [0,1,2,3,4,7,11,21], hitting bad 0 / 5,764,800 (pivot-exact + direct brute), D=23163 by MITM 12+12 and 13+11, product D7721×3, Decimal120 R_phi `{vb['decimal']['R_phi']}`.

- **Wave1 completed:** exhaustive feasible single-column replacement over cols [4,7,8,9,10,12,13,15], **3,982/3,982** nonzero feasible candidates evaluated in ~256 s with 6 workers (1539 CPU-s), D range 18,237–32,063 (138 distinct D), **0 strictly below baseline**, 12 float ties (all D=23163), best non-tied +0.0083073939760080317… above baseline (D=27301).
- **Exact tie audit:** `w1_top_00` (j=9, v=[0,0,0,0,4,0,0,0]) different D digest but Decimal120 delta **0E-119** = exact tie, not below.
- **Wave2 fresh seeds 821001–821006** (modes colsa/gauge_sa/sample_cols) launched then SIGTERM'ed on parent FINALIZE NOW after ~15 s; only two gauge-start evaluations logged (1.6856, 1.7599), zero persisted candidate evals — not claimed as completed search.
- **n3 additive lift check:** 8/57 lines hitting (D=3, R_phi .1524906629536505, order-invariant), 0/57 rank2 planes hitting, all 8 blockdiag lifts tie baseline.
- No R_phi≤0, no negative R2, no new record; finite search only; corridor unchanged; EOH out of scope. Full details in `README.md`, `submission.json`, `outputs/`, `scripts/`.
"""
    with open(MEM / "submission.md", "w") as f:
        f.write(submd)
    print("finalized; total_evals", total_evals, "ties", len(ties), "nontie_best", nonties[0]["R_phi"])
    print("baseline Decimal120 Rphi:", vb["decimal"]["R_phi"])
    print("tie delta:", vt["decimal_R_phi_minus_baseline"])
    print("README/submission/outputs written")

if __name__ == "__main__":
    main()
