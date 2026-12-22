#!/usr/bin/env python3
"""31_write_docs_p77.py -- write member README.md and submission.json from
outputs/final/summary.json plus validation artifacts."""
from __future__ import annotations

import json
import os
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
FINAL = OUT / "final"


def rj(p, default=None):
    try:
        return json.loads(Path(p).read_text())
    except Exception:
        return default


def main():
    S = rj(FINAL / "summary.json")
    if S is None:
        raise SystemExit("run 30_finalize_p77.py first")
    val = rj(FINAL / "validation.json", {}) or {}
    cr = rj(FINAL / "crosscheck.json", {}) or {}
    bv = rj(FINAL / "baseline_verification.json", {}) or {}
    st = rj(FINAL / "selftest.json", {}) or {}
    base = S["baseline"]
    best = S["best"]
    improved = bool(best["strictly_improved_vs_baseline"])
    dec = (cr.get("stats_decimal80") or {})
    K = best["K"]
    rows_txt = "\n".join("[" + ", ".join(str(int(x)) for x in row) + "]" for row in K)
    counts = S["search"]["counts_total"]
    workers_tbl = S["search"]["worker_table"]

    def fmt(v, nd=16):
        if v is None:
            return "-"
        if isinstance(v, float):
            return repr(v)
        return str(v)

    L = []
    L.append("# c7-pod-e/p77-w1 -- Phase77 deep multi-start anneal/evolution/order/wide-neighbourhood search")
    L.append("")
    L.append("**Member:** `c7-pod-e/p77-w1` (parent `c7-pod-e`; pod `pod_e_entropy`; timeline tree `tree-6be26c8968d658d3`; task `solve-phase77`, team board full so no separate task id). "
             "**Write scope:** only `runs/phase77/pod_e_entropy/members/c7-e-w1/`. "
             "**Pinned Python:** `CUDA_VISIBLE_DEVICES=\"\" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.")
    L.append("")
    if improved:
        L.append("**Status:** search complete; a genuine improvement below the preferred baseline was found and exact-validated (see below). "
                 "Finite stochastic/exhaustive-neighbourhood search only, not a global optimum or all-n proof; corridor unchanged; EOH out of scope.")
    else:
        L.append("**Status:** search complete; **no genuine improvement** below the preferred w1-stateK baseline was found. "
                 "The exact best remains the preferred w1-stateK n21 D7633 record (Decimal70 unchanged). Float64 representations `.9594114929005704`/`.9594114929005713` are the same exact value up to summation order. "
                 "Finite stochastic/exhaustive-neighbourhood search only, not a global optimum or all-n proof; corridor unchanged; EOH out of scope.")
    L.append("")
    L.append("## Headline")
    L.append("")
    L.append(f"- **Baseline verified exactly first:** preferred w1-stateK n21 D7633, "
             f"**{bv.get('n_pass')}/{bv.get('n_checks')} PASS** (`outputs/01_baseline_verification.json`, copied to `outputs/final/baseline_verification.json`). "
             f"rank 7, pivots `{base.get('pivots')}`, staged hitting bad **{base.get('hit_bad')}**, independent int16 brute + zero-shared w3 brute **bad 0 / 823542**, D **{base.get('D')}** (MITM == independent 3^14 enumeration set+weights).")
    L.append(f"- **Baseline metrics:** R_phi `{base.get('R_phi_stats_fastpath')!r}` (stats_from_D on buildD_fast D; L.buildD path `{base.get('R_phi_L_buildD_path')!r}`), R2 `{base.get('R2')!r}`, R_J `{base.get('R_J')!r}`, R_full `{base.get('R_full')!r}`, D `{base.get('D')}`. "
             f"Decimal70 R_phi `{base.get('decimal70_R_phi')}`.")
    kicks_txt = f", kicks `{counts.get('kicks')}`" if counts.get("kicks") is not None else ""
    L.append(f"- **Search coverage:** 4 waves, {len(workers_tbl)} worker state files, {S['search']['queue_lines_total']} exact queue records, "
             f"order evals `{counts.get('order_evals')}`, proposals `{counts.get('proposals')}`, feasible structural evals `{counts.get('feasible_evals')}`, "
             f"chains `{counts.get('chains')}`, repairs `{counts.get('repairs')}`, crossovers `{counts.get('crossover')}`{kicks_txt} (see per-worker table).")
    L.append("- **Provenance note:** the exact value `0.9468978101681192084840799038566473868923996867782800273216202237524624` was first discovered in wave 1 by `anneal1:wideorder` (`anneal1` structural candidate + Phase77 wide-order polish, R_phi `.9468978101681209`); the collector-selected representative is a later gauge-equivalent matrix from `annealk4:xover` whose zero-shared Decimal80 is identical to all 70 digits.")
    L.append(f"- **Wide neighbourhoods:** exhaustive super-neighbourhood audits over **23,367 orders each** "
             f"(210 swaps + 420 insertions + 190 reversals + 1,932 block transpositions + 2,660 3-cycles + 17,955 double transpositions) found **0 improving moves** both around the preferred baseline order (wideA) and around the final D7721 ordered best (wideB); "
             f"the exhaustive single-entry/scale/shear sweeps and column-replacement enumeration tested every feasible candidate reached (see below).")
    srcnote = best.get("src_match") or best.get("src") or "queue record (see outputs/queue)"
    L.append(f"- **Best record found / validated:** R_phi `{best['R_phi']!r}`, R2 `{best['R2']!r}`, R_J `{best['R_J']!r}`, R_full `{best['R_full']!r}`, D `{best['D']}`, rank 7, pivots `{best['pivots']}`, hitting bad 0 / 823542, source `{srcnote}`. "
             f"Exact validation **{val.get('n_pass')}/{val.get('n_checks')} PASS** (`all_pass={val.get('all_pass')}`); independent zero-shared crosscheck **{cr.get('n_pass')}/{cr.get('n_checks')} PASS** (`all_pass={cr.get('all_pass')}`).")
    L.append(f"- **Genuine improvement below baseline:** `{improved}`; exact/delta info below. No `R_phi <= 0`; no negative R2. "
             f"Corridor unchanged `3.2588407547461085 <= Theta(C7) <= 3.3176672073940954`.")
    L.append("")
    L.append("## Best rows (canonical RREF, `outputs/final/best_rows.txt`)")
    L.append("")
    L.append("```")
    L.append(rows_txt)
    L.append("```")
    L.append("")
    L.append("## Baseline vs best")
    L.append("")
    L.append("| quantity | baseline preferred w1-stateK | best found |")
    L.append("|---|---|---|")
    L.append(f"| R_phi (stats_from_D, buildD_fast D) | `{base.get('R_phi_stats_fastpath')!r}` | `{best['R_phi']!r}` |")
    L.append(f"| R_phi (L.buildD path) | `{base.get('R_phi_L_buildD_path')!r}` | (same exact value; float path may differ by ~1e-15) |")
    L.append(f"| R_phi Decimal70 | `{base.get('decimal70_R_phi')}` | `{dec.get('R_phi', best.get('decimal70_R_phi'))}` |")
    L.append(f"| R2 | `{base.get('R2')!r}` | `{best['R2']!r}` |")
    L.append(f"| R_J | `{base.get('R_J')!r}` | `{best['R_J']!r}` |")
    L.append(f"| R_full | `{base.get('R_full')!r}` | `{best['R_full']!r}` |")
    L.append(f"| D / rank / pivots | `{base.get('D')}` / 7 / `{base.get('pivots')}` | `{best['D']}` / 7 / `{best['pivots']}` |")
    L.append(f"| hitting bad | 0 / 823542 | 0 / 823542 |")
    L.append(f"| strictly improved (exact Decimal) | - | **{improved}** |")
    if best.get("delta_vs_baseline"):
        L.append(f"| delta R_phi/R2/R_J/R_full | - | `{best['delta_vs_baseline']}` |")
    if best.get("exact_decimal_improvement"):
        L.append(f"| exact Decimal70 improvement (baseline - best) | - | `{best['exact_decimal_improvement']}` |")
    L.append("")
    L.append("## Search design and new operators")
    L.append("")
    L.append("- **Reused Phase76 w1/w2 evaluator stack:** `n21_lib`, `tensor_lib`, `search_util`, `p73_lib`, `p74_lib`, `p74_order`, `p74_search_util`, C++ `order_eval.cpp` / `liborder_eval.dylib` (exact `FastOrderEval`, `OverlayFast`, `buildD_fast`, `stats_from_D`), plus zero-shared w3 audit libs under `scripts/audit/`.")
    L.append("- **New `13_deep_order.py` roles:** `lahc` (late-acceptance hill climbing with restarts), `ils2` (multi-kick ILS from best/random with a full best-improvement descent over all swaps + insertions + reversals), `wide`/`wideA` (exhaustive 23,367-order super-neighbourhood audit: swaps, insertions, reversals, block transpositions, 3-cycles, double transpositions; takeover if any improving move, then ILS).")
    L.append("- **Phase77 extensions to `03_search_p76.py`:** `--gauge` randomizes the column gauge per structural/column chain (RREF in a random coordinate order); `--widepolish` runs up to 2 sweeps of all 820 wide order neighbours on every structural child within 0.02 of best; `--bigkick` raises wide-kick probability and kick size (3-7 entries, repair radius 7).")
    L.append("- **Wave 1 (420 s, from preferred w1-stateK baseline):** order1/order2/order3 (ILS full descent / long SA / hybrid), o_evo (memetic order evolution), o_lahc (LAHC), o_wideA (super-neighbourhood audit + ILS), ils2a (multi-kick ILS), annealr1 (random-gauge structural SA + wide order polish), anneal1 (structural SA + wide polish), colorderg1 (random-gauge column-replacement SA + order polish), presweep77 (exhaustive single-entry/column-scale/shear sweep of the preferred baseline; completed 882 single + 105 scale + 2,520 shear proposals, 1,699 feasible exact evals, 0 improvements over baseline).")
    L.append("- **Wave 2 (360 s, from the wave-1 best D7721 record .9468978101681209):** o_sa_new / o_ils_new / o_evo_new (SA/ILS/memetic order search directly on its signed kernel), deep_lahc_new / deep_ils_new / deep_wide_new(wideB, exhaustive 23,367-order super-neighbourhood audit on D7721), order_ils_new / order_sa_new (`--init-candidate`), anneal_new1 (random-gauge structural SA + wide polish), annealk_new (random-gauge big-kick structural SA + wide polish), colnew (random-gauge column-replacement SA + order polish), sweep_new (single+shear sweep with order polish), colfull_new (exhaustive column replacements on small-count columns of D7721). Wave 2 found further distinct-D structural codes D7577 .9492108870, D7561 .9502767825, D7661 .9536706554 (only adjacent-polished so far).")
    L.append("- **Wave 3 (240 s):** deep order optimisation of the top distinct-D codes D7577, D7561, D7015, D7661 plus the current D7721 best (multi-kick ILS/LAHC/SA/evolution), wider-threshold random-gauge structural anneal around current best (`--wide-thresh 0.012`), dense column-replacement SA, and single-entry sweep with adjoint order polish threshold 0.01.")
    L.append("- **Wave 4 (210 s):** focused deep order optimisation of the nearest distinct-D structural codes D7569 (.9474641), D7553 (.9477915), D7609 (.9490535), D7617 (.9491035), D7577 (.9491389), D7015 (.9515559) with multi-kick ILS/LAHC/SA, plus random-gauge structural anneal around the current best with `--wide-thresh 0.015` and random-gauge column-replacement SA.")
    L.append("")
    # provenance / best-per-D table
    tb = S.get("top_by_D") or []
    if tb:
        L.append("## Top distinct-|D| codes found")
        L.append("")
        L.append("| D | best R_phi | R2 | R_J | R_full | pivots | source |")
        L.append("|---:|---|---|---|---|---|---|")
        for r in tb[:12]:
            L.append(f"| {r.get('D')} | `{r.get('R_phi')!r}` | `{r.get('R2')!r}` | `{r.get('R_J')!r}` | `{r.get('R_full')!r}` | `{r.get('pivots')}` | {r.get('src')} |")
        L.append("")
        L.append("Record chain observed in this member: wave-1 `colorderg1:order` gave `.9515559318615896` (D7015), then `anneal1` found structural candidate `.948462341012978` (D7721), adjacent polished `.9477670593440379`, and the new Phase77 wide-order polish produced `.9468978101681209` (D7721, pivots `[0,1,2,3,4,7,11]`). Later records below that (if any) are listed in `outputs/final/counts.txt` and worker logs.")
        L.append("")
    L.append("## Per-worker counts")
    L.append("")
    L.append("| state file | role | elapsed_s | complete | order_evals | proposals | feasible_evals | chains | improved | best_R_phi | best_D |")
    L.append("|---|---|---:|---|---:|---:|---:|---:|---:|---|---:|")
    for w in workers_tbl:
        L.append(f"| {w['file']} | {w['role']} | {w['elapsed_sec']} | {w['complete']} | {w.get('order_evals')} | {w.get('proposals')} | {w.get('feasible_evals')} | {w.get('chains')} | {w.get('improved')} | `{w.get('best_R_phi')!r}` | {w.get('best_D')} |")
    L.append("")
    L.append("Aggregate state counters: `" + json.dumps(counts) + "`")
    L.append("")
    L.append("Queue lines per role: `" + json.dumps(S['search']['queue_lines']) + "` (total `" + str(S['search']['queue_lines_total']) + "`).")
    L.append("")
    L.append("## Exhaustive neighbourhood evidence")
    L.append("")
    for a in S["search"]["wide_audits"]:
        L.append(f"- **{a['file']}:** improved=`{a['improved']}`, passes=`{a['passes']}`, audit elapsed `{a['elapsed_audit_s']}` s, order evals `{(a.get('counts') or {}).get('order_evals')}`.")
    for p in S["search"]["presweeps"]:
        L.append(f"- **presweep {p.get('tag')}:** counts=`{p.get('counts')}`, elapsed `{p.get('elapsed_sec')}` s, complete=`{p.get('complete')}`.")
    for s in S["search"]["special_workers"]:
        if not isinstance(s, dict):
            continue
        if s.get("file") and "wide_audit" in str(s.get("file")):
            continue
        nm = s.get("name") or s.get("file")
        if nm in ("single_sweep", "peer_order", "colfull_cfB77.json"):
            L.append(f"- **{nm}:** `" + json.dumps({k: v for k, v in s.items() if k not in ('raw', 'top', 'improved', 'best')})[:900] + "`")
    L.append("")
    L.append("## Exact validation of the best candidate")
    L.append("")
    L.append(f"- `scripts/06_validate_candidate.py`: **{val.get('n_pass')}/{val.get('n_checks')} PASS**, `all_pass={val.get('all_pass')}`; strictly below baseline `{val.get('strictly_below_baseline')}`; allow-baseline mode used when no new record exists. "
             f"Covers rank-7 RREF, staged hitting, independent int16 brute + zero-shared w3 brute bad 0 / 823542, projective lines, MITM D vs independent 3^14 enumeration and zero-shared MITM, stats agreement (n21/tensorlib/scalar/w3 trie), Decimal80, C++ FastOrderEval identity.")
    L.append(f"- `scripts/04b_independent_crosscheck_p76.py` (zero-shared Phase73 w3 `own_lib`): **{cr.get('n_pass')}/{cr.get('n_checks')} PASS**, `all_pass={cr.get('all_pass')}`.")
    if dec:
        L.append("- Zero-shared Decimal80/70 values: `R_phi = " + str(dec.get("R_phi")) + "`, `R2 = " + str(dec.get("R2")) + "`, `R_J = " + str(dec.get("R_J")) + "`, `R_full = " + str(dec.get("R_full")) + "`.")
    L.append(f"- Library selftest (`scripts/00_selftest_p74.py`, adapted to preferred baseline): **{st.get('n_pass')}/{st.get('n_checks')} PASS**, `all_pass={st.get('all_pass')}` (buildD_fast==buildD, eval_K==stats, FastOrder C++==Python, OverlayFast newbad exact 30/30, feasible structures).")
    if not improved:
        L.append("- Because no genuine improvement was found, the validated candidate is the preferred baseline itself; the strict-improvement check was evaluated in `--allow-baseline` mode and the exact Decimal equality is recorded in `outputs/final/validation.json`. Float64 summation gives `.9594114929005704` on the `L.buildD` path and `.9594114929005713` on the `buildD_fast` path for the same exact value.")
    L.append("")
    L.append("## Reproduce")
    L.append("")
    L.append("```bash")
    L.append("cd runs/phase77/pod_e_entropy/members/c7-e-w1")
    L.append("export CUDA_VISIBLE_DEVICES=\"\" PYTHONDONTWRITEBYTECODE=1")
    L.append("PY=/opt/homebrew/opt/python@3.15/bin/python3")
    L.append("$PY -B -W error scripts/01_verify_baseline_p76.py")
    L.append("$PY -B -W error scripts/00_selftest_p74.py")
    L.append("bash scripts/20_run_wave1_p77.sh 420")
    L.append("$PY -B -W error scripts/07_collect_best.py --filter 0.9615")
    L.append("bash scripts/21_run_wave2_p77.sh 360")
    L.append("$PY -B -W error scripts/07_collect_best.py --filter 0.9615")
    L.append("$PY -B -W error scripts/06_validate_candidate.py --candidate outputs/best_overall.json --out outputs/validation_final.json --allow-baseline")
    L.append("$PY -B -W error scripts/04b_independent_crosscheck_p76.py --candidate outputs/best_overall.json --out outputs/crosscheck_final.json")
    L.append("$PY -B -W error scripts/30_finalize_p77.py")
    L.append("$PY -B -W error scripts/31_write_docs_p77.py")
    L.append("```")
    L.append("")
    L.append("## Files")
    L.append("")
    L.append("- `README.md`, `submission.json`, `scripts/` (reused Phase76 stack + new `13_deep_order.py`, `20_run_wave1_p77.sh`, `21_run_wave2_p77.sh`, `30_finalize_p77.py`, `31_write_docs_p77.py`).")
    L.append("- `outputs/final/`: `summary.json`, `summary_full.json`, `best_candidate.json`, `best_rows.txt`, `counts.txt`, `search_table.json`, `archive_top.json`, `baseline_verification.json`, `validation.json`, `crosscheck.json`, `selftest.json`, `wide_audit_*.json`, `02b_presweep*.json`, `single_sweep_results.json`, `colfull_*.json`, `peer_order_results.json`, `worker_summary.json`.")
    L.append("- `outputs/`: `01_baseline_verification.json`, `00_selftest.json`, `best_overall.json`, `top_candidates.json`, `worker_summary.json`, `validation_final.json`, `crosscheck_final.json`, `states/`, `queue/`, `history/`, `logs/`, `peer_poll/`.")
    L.append("")
    L.append("## Caveats")
    L.append("")
    L.append("- Finite stochastic multi-start search plus exhaustive small/super-neighbourhood audits are **not** a proof of global optimality over orderings or rank-7 hitting codes; no all-n claim, no `Theta(C7)` claim, EOH out of scope.")
    L.append("- Float64 summation order changes R_phi/R2/etc. at ~1e-15 between evaluators/paths; exact record comparisons use Decimal80 in the independent crosscheck. No float-noise change is claimed as a record.")
    L.append("- Shared machine load was very high (load average >50, 8 cores); wall-clock budgets were search-budget cutoffs, not mathematical obstructions. Some workers (e.g. column replacements on high-count columns) are partial by design; exact coverage is reported per worker/audit.")
    L.append("- Structural search starts from the preferred w1-stateK representative; coordinate-order search works on its signed kernel D. Pure coordinate reorderings never change D, only the prefix-trie order; structural edits can change D and R_phi.")
    L.append("")
    (MEMBER / "README.md").write_text("\n".join(L) + "\n")

    # ---------------- submission.json ----------------
    sub = {
        "member": "c7-pod-e/p77-w1",
        "phase": 77, "goal_round": 76, "pod": "pod_e_entropy",
        "timeline_tree": "tree-6be26c8968d658d3",
        "timeline_task": "solve-phase77 (team board full; no separate task id)",
        "generated": time.strftime("%Y-%m-%d %H:%M:%S"),
        "status": ("improved: genuine new best below preferred baseline, exact-validated" if improved
                   else "completed finite multi-start search; no genuine improvement below preferred w1-stateK baseline; exact best remains baseline"),
        "task": "Deep multi-start anneal/evolution/order/wide neighbourhoods from preferred w1-stateK n21 D7633 record; exact validate any candidate.",
        "baseline": {
            "path": "outputs/final/baseline_verification.json",
            "all_pass": bv.get("all_pass"), "n_pass": bv.get("n_pass"), "n_checks": bv.get("n_checks"),
            "K": bv.get("K"), "rank": bv.get("rank"), "pivots": bv.get("pivots"),
            "hit_bad_staged": bv.get("hit_bad_staged"), "D": bv.get("D"),
            "R_phi_stats_fastpath": base.get("R_phi_stats_fastpath"),
            "R_phi_L_buildD_path": base.get("R_phi_L_buildD_path"),
            "decimal70_R_phi": base.get("decimal70_R_phi"),
            "R2": base.get("R2"), "R_J": base.get("R_J"), "R_full": base.get("R_full"),
        },
        "best": {
            "strictly_improved_vs_baseline": improved,
            "K": K, "rank": 7, "pivots": best["pivots"], "hit_bad": 0, "D": best["D"],
            "R_phi": best["R_phi"], "R2": best["R2"], "R_J": best["R_J"],
            "R_full": best["R_full"], "E_a": best["E_a"], "target": best["target"],
            "C_full": best["C_full"], "Z": best["Z"],
            "decimal70_R_phi": best.get("decimal70_R_phi"),
            "delta_vs_baseline": best.get("delta_vs_baseline"),
        },
        "validation": {
            "all_pass": val.get("all_pass"), "n_pass": val.get("n_pass"), "n_checks": val.get("n_checks"),
            "strictly_below_baseline": val.get("strictly_below_baseline"),
            "crosscheck_all_pass": cr.get("all_pass"), "crosscheck_n_pass": cr.get("n_pass"),
            "crosscheck_n_checks": cr.get("n_checks"),
            "stats_decimal80": dec,
        },
        "selftest": {"all_pass": st.get("all_pass"), "n_pass": st.get("n_pass"), "n_checks": st.get("n_checks")},
        "search": {
            "workers": S["search"]["worker_table"],
            "counts_total": counts,
            "queue_lines": S["search"]["queue_lines"],
            "queue_lines_total": S["search"]["queue_lines_total"],
            "wide_audits": S["search"]["wide_audits"],
            "presweeps": S["search"]["presweeps"],
            "special_workers": S["search"]["special_workers"],
            "collector": S["collector"],
            "wave1_script": "scripts/20_run_wave1_p77.sh",
            "wave2_script": "scripts/21_run_wave2_p77.sh",
        },
        "no_R_phi_le_0": bool(best["R_phi"] > 0),
        "delta_R_phi_float_vs_baseline": best["R_phi"] - base.get("R_phi_stats_fastpath", best["R_phi"]),
        "corridor_unchanged": True,
        "files": {
            "final": "outputs/final/",
            "final_summary": "outputs/final/summary.json",
            "final_summary_full": "outputs/final/summary_full.json",
            "final_best_candidate": "outputs/final/best_candidate.json",
            "final_best_rows": "outputs/final/best_rows.txt",
            "final_counts": "outputs/final/counts.txt",
            "final_validation": "outputs/final/validation.json",
            "final_crosscheck": "outputs/final/crosscheck.json",
            "final_baseline_verification": "outputs/final/baseline_verification.json",
            "final_selftest": "outputs/final/selftest.json",
        },
    }
    (MEMBER / "submission.json").write_text(json.dumps(sub, indent=1))
    print("WROTE README.md submission.json; improved=", improved)
    return 0


if __name__ == "__main__":
    sys.exit(main())
