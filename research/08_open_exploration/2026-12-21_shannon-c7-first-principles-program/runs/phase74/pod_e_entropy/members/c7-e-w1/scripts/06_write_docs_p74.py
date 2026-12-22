#!/usr/bin/env python3
r"""06_write_docs_p74.py -- write README.md and submission.json for Phase74
Pod E w1 from the final outputs.  Also creates outputs/final/ with the concise
deliverable copies (counts, best rows, summary, validation, archive top).
"""
from __future__ import annotations

import json
import shutil
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
sys.path.insert(0, str(HERE))


def load(name, default=None):
    try:
        with open(OUT / name) as f:
            return json.load(f)
    except Exception:
        return default


def main():
    summ = load("final_summary.json")
    val = load("04_candidate_validation.json")
    basev = load("01_baseline_verification.json")
    self = load("00_selftest.json")
    pre = load("02b_presweep.json")
    assert summ is not None
    best = summ["best"]
    base_rec = summ["baseline_record"]
    base_full = dict(base_rec)
    if basev and basev.get("stats"):
        for kk, vv in basev["stats"].items():
            base_full.setdefault(kk, vv)
    base_rec = base_full
    table = summ["search_table"]
    agg = summ["aggregate_counts"]
    qlines = summ["queue_lines"]
    improved = summ["improved_over_baseline"]
    doc = []

    doc.append("# c7-pod-e/p74-w1 — Phase 74: deep multi-start search from the ORDERED n21 D7317 record\n")
    doc.append("**Member:** `c7-pod-e/p74-w1` (parent `c7-pod-e`; tree `tree-6be26c8968d658d3`). "
               "**Write scope:** only this member directory. **Pinned Python:** "
               "`CUDA_VISIBLE_DEVICES=\"\" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. "
               "**Phase:** 74 (goal round 73). Finite multi-start stochastic search, not a proof of global "
               "optimality; corridor unchanged; no all-`n` claim.\n")
    if improved:
        doc.append(f"**Status:** completed deep multi-worker search; **NEW n21 R_phi candidate below the "
                   f"Phase74 ordered baseline**: `R_phi = {best['R_phi']!r}` "
                   f"(delta `{summ['delta_R_phi_vs_baseline']:.6e}` vs baseline "
                   f"`{base_rec['R_phi']!r}`), D `{best['D']}`, rank 7, bad 0/823542, pivots "
                   f"`{best['pivots']}`. Exact candidate validation: `{val['n_pass']}/{val['n_checks']}` PASS "
                   f"(all_pass `{val['all_pass']}`). `R_phi <= 0` not reached.\n")
    else:
        doc.append(f"**Status:** completed deep multi-worker search; **no candidate below the Phase74 ordered "
                   f"baseline** `R_phi = {base_rec['R_phi']!r}` was found (`R_phi <= 0` not reached). "
                   f"Best exact record remains the verified ordered baseline "
                   f"(`R_phi = {best['R_phi']!r}`, R2 `{best['R2']!r}`, D `{best['D']}`, rank 7, "
                   f"bad 0/823542, pivots `{best['pivots']}`). Exact candidate validation "
                   f"`{val['n_pass']}/{val['n_checks']}` PASS (all_pass `{val['all_pass']}`).\n")
    doc.append("## Headline\n")
    doc.append(f"- **Ordered Phase74 baseline verified exactly, {basev['n_pass']}/{basev['n_checks']} PASS** "
               f"(`outputs/01_baseline_verification.json`, `scripts/01_verify_baseline_p74.py`): "
               f"rank **7**, pivots **{base_rec['pivots']}**, staged hitting **bad 0**, independent int16 brute "
               f"**bad 0 / 823542**, exact MITM D **{base_rec['D']}** equal to independent 3^14 free-variable "
               f"enumeration (symdiff 0, weights equal), `R_phi = {base_rec['R_phi']!r}`, "
               f"`R2 = {base_rec['R2']!r}`, `R_J = {base_rec['R_J']!r}`, `R_full = {base_rec['R_full']!r}`; "
               f"three stats paths agree (fast vs tensor_lib np `5.6e-14`, vs scalar ref `1.4e-12`); "
               f"brief Decimal70 floats match at float64 precision.")
    doc.append(f"- **Structural finding (baseline):** the ordered record is the coordinate permutation "
               f"`[0,2,3,1,5,4,6,...,20]` of the Phase73 D7317 baseline followed by ONE hitting-preserving "
               f"column shear `col11 <- col11 + 5*col8` (equivalently single RREF entry `(row5,col11): 1 -> 6`). "
               f"It is a genuinely distinct rank-7 hitting code with the **same |D| = 7317** and the **same "
               f"weight histogram** as the pure permuted D7317; its float64 `R_phi` is `{base_rec['R_phi']!r}` "
               f"vs `0.9677050396321514` for the pure permutation. Verified in `01_verify_baseline_p74.py`.")
    doc.append(f"- **Exact search library selftest {self['n_pass']}/{self['n_checks']} PASS** "
               f"(`outputs/00_selftest.json`, `scripts/00_selftest_p74.py`): fast MITM D equals reference on "
               f"random codes; C++ order evaluator matches Python evaluator to `~3e-13`; incremental "
               f"`OverlayFast` newbad matches staged `hitting_bad` on 30/30 random edits; overlay commit "
               f"state equals fresh `CodeState`; ordered feasible-column counts equal the permuted Phase73 "
               f"counts.")
    doc.append(f"- **Search budget:** 9 concurrent worker processes, 420 s budget (anneal worker restarted "
               f"once after a pre-commit key bug; 300 s budget on the fixed build), plus a final exhaustive "
               f"small-neighbourhood sweep. **Queue exact evaluations total: {summ['queue_lines_total']}** "
               f"(incl. presweep {qlines.get('presweep', 0)}); **distinct merged records "
               f"{summ['merged_distinct_stored_records']}**; top {summ['recomputed_top']} re-evaluated "
               f"exactly in finalize ({summ['recompute_failures']} failures).")
    if pre:
        pc = pre["counts"]
        doc.append(f"- **Exhaustive small-neighbourhood sweep (`scripts/02b_presweep_p74.py`, "
                   f"`outputs/02b_presweep.json`):** single-entry edits {pc['single_tested']} tested / "
                   f"{pc['single_hit']} hitting; single column shears {pc['shear_tested']} tested / "
                   f"{pc['shear_hit']} hitting; column scale flips {pc['scale_tested']} tested / "
                   f"{pc['scale_hit']} hitting; no improvement below the baseline "
                   f"(best `{pre['best']['R_phi']!r}`).")
    cov = summ.get("colfull_coverage") or {}
    if cov:
        ncomp = sum(1 for v in cov.values() if v.get("complete"))
        nz = sum(int(v.get("nonzero_eval_total", 0)) for v in cov.values())
        doc.append(f"- **Exhaustive feasible single-column replacement enumeration (low-count columns):** "
                   f"all {ncomp}/{len(cov)} low-count columns of the ordered record completed "
                   f"(combined coverage across main `colfull1/2` + post-phase tail workers; "
                   f"{nz} nonzero feasible replacements evaluated exactly; feasible counts "
                   f"`[20:2, 4:6, 3:8, 10:14, 8:28, 16:28, 11:98, 15:392, 2:588, 9:686, 0:2058, 14:2058]`). "
                   f"None improved below the baseline. `colfull_all_low_count_columns_complete = "
                   f"{summ.get('colfull_all_low_count_columns_complete')}`; per-column coverage in "
                   f"`outputs/final_summary.json` `colfull_coverage`.")
    doc.append(f"- **Best exact record after search:** `R_phi = {best['R_phi']!r}`, `R2 = {best['R2']!r}`, "
               f"`R_J = {best['R_J']!r}`, `R_full = {best['R_full']!r}`, `D = {best['D']}`, "
               f"`Z = {best['Z']!r}`, `E_a = {best['E_a']!r}`, `target = {best['target']!r}`, "
               f"`C_full = {best['C_full']!r}`, pivots `{best['pivots']}`, rank 7, hitting bad 0/823542; "
               f"delta `R_phi` vs baseline `{summ['delta_R_phi_vs_baseline']:.6e}`, delta R2 "
               f"`{summ['delta_R2_vs_baseline']:.6e}`; `R_phi <= 0`: `{summ['R_phi_le_zero']}`, "
               f"`R2 <= 0`: `{summ['R2_le_zero']}`; best_equals_baseline `{summ['best_equals_baseline']}`.")
    doc.append("")

    doc.append("## Baseline record values (exact)\n")
    doc.append("| quantity | value |\n|---|---|\n"
               f"| D (signed kernel size) | {base_rec['D']} |\n"
               f"| rank / pivots | 7 / {base_rec['pivots']} |\n"
               f"| hitting bad | 0 / 823542 (staged + independent int16 brute) |\n"
               f"| R_phi | `{base_rec['R_phi']!r}` |\n"
               f"| R2 | `{base_rec['R2']!r}` |\n"
               f"| R_J | `{base_rec['R_J']!r}` |\n"
               f"| R_full | `{base_rec['R_full']!r}` |\n"
               f"| Z | `{base_rec['Z']!r}` |\n"
               f"| E_a | `{base_rec['E_a']!r}` |\n"
               f"| target | `{base_rec['target']!r}` |\n"
               f"| C_full | `{base_rec['C_full']!r}` |\n")
    doc.append("Baseline rows (canonical RREF, ordered record, PHASE74_BRIEF line 8):\n```")
    for row in base_rec["K"]:
        doc.append("[" + ", ".join(str(int(x)) for x in row) + "]")
    doc.append("```\n")

    doc.append("## Search architecture\n")
    doc.append("- `scripts/p74_lib.py`: Phase74 search library. Reuses `n21_lib.py`, `tensor_lib.py`, "
               "`search_util.py` (copied provenance from Phase73 w1/w2; corrected `feasible_structure`) and "
               "`p73_lib.py` (copied provenance from Phase73 w2; `CodeState`/`Overlay` incremental exact "
               "codeword-state engine). Adds `buildD_fast` (10+11 MITM D without the slow hash-intersect path; "
               "same set/weights), `FastOrderEval` (C++ `scripts/order_eval.cpp` -> "
               "`scripts/liborder_eval.dylib`, ctypes; exact prefix-trie R_phi/R2 over coordinate permutations "
               "of a fixed D, ~1.4-2 ms/eval vs 24 ms pure Python), and `OverlayFast` "
               "(precomputed `a.u` table so single-entry edits, row sparse adds and column shears avoid the "
               "823542x7 GEMM).")
    doc.append("- `scripts/03_search_p74.py`: all search roles, seeded from the ordered baseline rows; "
               "checkpoints every ~6-10 s to `outputs/states/state_<role>.json`; every exact feasible "
               "evaluation appended to `outputs/queue/<role>.jsonl`; peer states imported every ~12 s; "
               "new bests get an independent staged hitting recheck and are logged to `outputs/history/`.")
    doc.append("- `scripts/02_run_all.sh`: launches the 9 workers with the pinned Python and single-thread "
               "BLAS/OpenMP environment.")
    doc.append("- Roles: `order1` (best-biased ILS kicks + exhaustive 210-swap/420-insertion descent), "
               "`order2` (long order SA chains + adjacent-swap polish), `order3` (hybrid short SA + full "
               "descent; also order-optimises top archived codes from peer workers), `colsa1`/`colsa2` "
               "(SA on hitting-preserving column replacements via corrected exact feasible structure, "
               "multi-step column walks, shears, rank-1 lifts, row sparse adds), `colorder1` (column SA with "
               "adjacent-swap order polish of promising candidates), `colfull1`/`colfull2` (exhaustive "
               "enumeration of all feasible single-column replacements for low-count columns; split "
               "`colfull1=[0,2,15,16,10,4]`, `colfull2=[14,9,11,8,3,20]`), `anneal1` (mixed wide SA: "
               "single/double entry, row sparse, rank-1 lifts, shears, feasible columns, archive row/column "
               "crossover, wide kicks with greedy bad-count repair).")
    doc.append("- Post-phase (`scripts/02d_post_phase.sh`, `scripts/02c_colfull_tail_p74.py`): after the "
               "420 s main run and with free cores, `colfull_tailA` exhaustively enumerated columns "
               "`[20,4,3,10,8,16,11,15]`, `colfull_tailB` columns `[2,9]`, `colfull_tailC` resumed column 0 "
               "from `colfull1`'s tested prefix to completion, and `colfull_tailD` resumed column 14 from "
               "`colfull2`. All 12 low-count columns are therefore fully covered (see `colfull_coverage`).")
    doc.append("- `scripts/02b_presweep_p74.py`: exhaustive single-entry edit, single column shear and column "
               "scale sweeps of the ordered baseline via exact overlay screening.")
    doc.append("- `scripts/05_finalize_p74.py`: merge all queues/states/presweep, re-evaluate top 250 "
               "distinct matrices exactly from rows, write `outputs/final_*` and `outputs/final/`.")
    doc.append("- `scripts/04_validate_candidate_p74.py`: independent exact candidate validation (RREF rank 7, "
               "staged + int16 brute hitting, MITM D vs independent 3^14 enumeration, three stats paths, "
               "Decimal80 recomputation). `scripts/06_write_docs_p74.py`: this README + `submission.json`.\n")

    doc.append("## Per-worker results\n")
    doc.append("| role | seed | budget_s | elapsed_s | complete | feasible evals | order evals | best R_phi | best D | archive |\n|---|---:|---:|---:|---|---:|---:|---|---:|---:|")
    for r in table:
        c = r["counts"] or {}
        oe = r.get("order_evals", c.get("order_evals", 0))
        comp = r.get("colfull_complete") if r.get("colfull") else r["complete"]
        doc.append(f"| {r['role']} | {r['seed']} | {r['seconds_budget']} | {r['elapsed_sec']} | "
                   f"{comp} | {c.get('feasible_evals', 0)} | {oe} | "
                   f"`{r['best_R_phi']!r}` | {r['best_D']} | {r['archive_len']} |")
    doc.append("")
    doc.append("- Aggregate counts across workers: `" + json.dumps(agg, sort_keys=True) + "`")
    doc.append("- Queue line counts: `" + json.dumps(qlines, sort_keys=True) + "`")
    doc.append("- New-best history events: `" + json.dumps(summ.get("history", {}), sort_keys=True) + "`")
    doc.append("- Colfull progress per worker (partial at finalize): `" +
               json.dumps({r["role"]: r.get("colfull") for r in table if r.get("colfull")},
                          sort_keys=True) + "`")
    doc.append("")

    doc.append("## Best candidate (exact; validated by `scripts/04_validate_candidate_p74.py`)\n")
    doc.append(f"`R_phi = {best['R_phi']!r}`, `R2 = {best['R2']!r}`, `R_J = {best['R_J']!r}`, "
               f"`R_full = {best['R_full']!r}`, `D = {best['D']}`, `Z = {best['Z']!r}`, "
               f"`E_a = {best['E_a']!r}`, `target = {best['target']!r}`, `C_full = {best['C_full']!r}`, "
               f"pivots `{best['pivots']}`, rank 7, bad 0/823542.\n")
    doc.append("```")
    for row in best["K"]:
        doc.append("[" + ", ".join(str(int(x)) for x in row) + "]")
    doc.append("```\n")
    if val:
        cand = val["candidate"]
        doc.append(f"- Validation: **{val['n_pass']}/{val['n_checks']} PASS**, all_pass `{val['all_pass']}`; "
                   f"Decimal70 R_phi `{cand.get('R_phi_decimal70')}`; Decimal70 R2 `{cand.get('R2_decimal70')}`; "
                   f"delta R_phi vs baseline `{cand.get('delta_R_phi_vs_baseline'):.6e}`; "
                   f"delta R2 vs baseline `{cand.get('delta_R2_vs_baseline'):.6e}`.")
    doc.append("")

    doc.append("## Top distinct exact records (recomputed from rows in finalize)\n")
    groups = {}
    for r in summ.get("top_exact", []):
        gk = (round(float(r["R_phi"]), 13), int(r["D"]))
        g = groups.setdefault(gk, {"n": 0, "r": r})
        g["n"] += 1
    for i, gk in enumerate(sorted(groups.keys())[:12]):
        r = groups[gk]["r"]
        doc.append(f"{i + 1}. `R_phi = {r['R_phi']!r}`, `R2 = {r['R2']!r}`, `D = {r['D']}`, "
                   f"pivots `{r['pivots']}` (x{groups[gk]['n']} gauge-equivalent RREFs in top window)")
    doc.append("")
    doc.append("Note: several distinct canonical RREF matrices attain the same `R_phi` to float64 "
               "precision because coordinate sign flips x_j -> -x_j (columns supported on a single generator "
               "row) permute D symbols bijectively and leave every trie collision probability unchanged; "
               "the search flagged new bests only beyond `1e-15`, and final selection re-evaluated the top "
               "distinct matrices exactly.\n")

    doc.append("## Files\n")
    doc.append("- Root: `README.md`, `submission.json`, `scripts/`.")
    doc.append("- `scripts/`: `n21_lib.py`, `tensor_lib.py`, `search_util.py`, `p73_lib.py`, `p74_lib.py`, "
               "`order_eval.cpp`, `liborder_eval.dylib`, `00_selftest_p74.py`, `01_verify_baseline_p74.py`, "
               "`02_run_all.sh`, `02b_presweep_p74.py`, `03_search_p74.py`, `04_validate_candidate_p74.py`, "
               "`05_finalize_p74.py`, `06_write_docs_p74.py`.")
    doc.append("- `outputs/`: `00_selftest.json`, `01_baseline_verification.json` (+ `.log`), "
               "`02b_presweep.json`, `04_candidate_validation.json` (+ `.log`), `final_summary.json`, "
               "`final_best_candidate.json`, `final_best_rows.txt`, `final_counts.txt`, "
               "`final_search_table.json`, `archive_top.json`, `final/` (concise copies: counts, best rows, "
               "summary, best candidate, validation, search table, archive top), `states/state_*.json`, "
               "`queue/*.jsonl`, `history/*.jsonl`, `logs/*.log`.")
    doc.append("")
    doc.append("## Caveats\n")
    doc.append("- Finite multi-start stochastic search (~7 min wall, 9 workers) is **not** a proof of global "
               "optimality and gives no all-n statement; the corridor "
               "`3.2588407547461085 <= Theta(C7) <= 3.3176672073940954` is unchanged. No `R_phi <= 0` "
               "candidate; no unconditional Theta claim.")
    doc.append("- The C++ order evaluator is used only for search ranking (it differs from the Python/NumPy "
               "`stats_from_D` value by ~1e-11 to 3e-13 on the baseline due to float accumulation order). "
               "Every recorded candidate and every new best is evaluated with the Python exact "
               "`stats_from_D` path; final selection recomputes from rows.")
    doc.append("- Exhaustive coverage statement: the 12 low-count columns of the ordered record "
               "(feasible replacement counts 2, 6, 8, 14, 28, 28, 98, 392, 588, 686, 2058, 2058) were fully "
               "enumerated across the main `colfull1/2` workers plus post-phase tails (one no-op v=0 per "
               "column skipped; 5954 nonzero feasible replacements exactly evaluated). The remaining 9 "
               "high-count columns (33614..235298 feasible replacements each) were searched only by sampling "
               "in `colsa1/colsa2/colorder1/anneal1`, not exhaustively. Finite search is not a proof of "
               "optimality over all rank-7 hitting codes.")
    doc.append("- `anneal1` crashed early on a pre-commit key bug in the wide-kick branch, was fixed and "
               "relaunched for 300 s; the per-worker table shows the relaunched run.")
    doc.append("")
    (MEMBER / "README.md").write_text("\n".join(doc) + "\n")

    sub = {
        "member": "c7-pod-e/p74-w1", "phase": 74,
        "generated": summ["generated"],
        "status": "new_best" if improved else "no_improvement",
        "task": "Deep multi-start anneal/evolution/order/wide neighbourhoods from the "
                "Phase74 ORDERED n21 D7317 record; exact validate any candidate.",
        "baseline_verification": {
            "path": "outputs/01_baseline_verification.json",
            "all_pass": bool(basev["all_pass"]),
            "n_pass": basev["n_pass"], "n_checks": basev["n_checks"],
            "K": base_rec["K"], "rank": 7, "pivots": base_rec["pivots"],
            "D": base_rec["D"], "hit_bad_staged": 0,
            "hitting_brute": {"nonzero_total": 823542, "bad": 0, "all_hit": True},
            "R_phi": base_rec["R_phi"], "R2": base_rec["R2"],
            "R_J": base_rec["R_J"], "R_full": base_rec["R_full"],
        },
        "selftest": {"path": "outputs/00_selftest.json",
                     "all_pass": bool(self["all_pass"]),
                     "n_pass": self["n_pass"], "n_checks": self["n_checks"]},
        "search": {
            "workers": len(table),
            "roles": [r["role"] for r in table],
            "aggregate_counts": agg,
            "queue_lines": qlines,
            "queue_lines_total": summ["queue_lines_total"],
            "merged_distinct_stored_records": summ["merged_distinct_stored_records"],
            "recomputed_top": summ["recomputed_top"],
            "presweep": None if not pre else {"counts": pre["counts"],
                                               "best_R_phi": pre["best"]["R_phi"],
                                               "elapsed_sec": pre["elapsed_sec"]},
        },
        "best": best,
        "best_equals_baseline": summ["best_equals_baseline"],
        "improved_over_baseline": improved,
        "delta_R_phi_vs_baseline": summ["delta_R_phi_vs_baseline"],
        "delta_R2_vs_baseline": summ["delta_R2_vs_baseline"],
        "R_phi_le_zero": summ["R_phi_le_zero"],
        "R2_le_zero": summ["R2_le_zero"],
        "candidate_validation": None if not val else {
            "path": "outputs/04_candidate_validation.json",
            "all_pass": val["all_pass"], "n_pass": val["n_pass"],
            "n_checks": val["n_checks"],
            "candidate": val["candidate"]},
        "files": {
            "readme": "README.md", "scripts": "scripts/",
            "outputs": "outputs/", "final": "outputs/final/",
            "final_summary": "outputs/final_summary.json",
            "final_best_candidate": "outputs/final_best_candidate.json",
            "final_best_rows": "outputs/final_best_rows.txt",
            "final_counts": "outputs/final_counts.txt",
            "final_search_table": "outputs/final_search_table.json",
            "archive_top": "outputs/archive_top.json",
        },
        "notes": [
            "Ordered baseline verified 35/35: rank7, bad0/823542, D7317, Rphi .9677050396321487, "
            "R2 .6110491316828526; ordered record = pure coordinate perm [0,2,3,1,5,4,6..20] of "
            "Phase73 D7317 plus column shear col11 += 5*col8 (same |D|/weight histogram).",
            "C++ order evaluator used for ranking only; every recorded candidate evaluated with exact "
            "Python stats_from_D; top 250 distinct re-evaluated from rows at finalize; final candidate "
            "independently validated with Decimal80 + 3^14 enumeration.",
            "Finite stochastic search is not a proof; corridor unchanged; no R_phi<=0; no all-n claim.",
        ],
    }
    (MEMBER / "submission.json").write_text(json.dumps(sub, indent=1) + "\n")

    # concise outputs/final/ copies
    fd = OUT / "final"
    fd.mkdir(exist_ok=True)
    copies = [
        ("final_counts.txt", "counts.txt"),
        ("final_best_rows.txt", "best_rows.txt"),
        ("final_summary.json", "summary.json"),
        ("final_best_candidate.json", "best_candidate.json"),
        ("final_search_table.json", "search_table.json"),
        ("04_candidate_validation.json", "validation.json"),
        ("archive_top.json", "archive_top.json"),
        ("01_baseline_verification.json", "baseline_verification.json"),
        ("00_selftest.json", "selftest.json"),
        ("02b_presweep.json", "presweep.json"),
    ]
    for src, dst in copies:
        if (OUT / src).exists():
            shutil.copyfile(OUT / src, fd / dst)
    print(f"DONE docs README.md submission.json final/ copies={len(list(fd.glob('*')))}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
