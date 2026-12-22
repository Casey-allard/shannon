#!/usr/bin/env python3
"""06_write_docs_p76.py -- build concise outputs/final/summary.json,
README.md and submission.json from the Phase76 w1 search/validation outputs."""
from __future__ import annotations

import json
import shutil
import sys
import time
from decimal import Decimal
from pathlib import Path

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
FINAL = OUT / "final"
FINAL.mkdir(parents=True, exist_ok=True)


def load(p):
    with open(p) as f:
        return json.load(f)


def main():
    base_v = load(OUT / "01_baseline_verification.json")
    val = load(OUT / "04_candidate_validation.json")
    cross = load(OUT / "04_independent_crosscheck.json")
    st = load(OUT / "00_selftest.json")
    summ = load(OUT / "final_summary.json")
    pres1 = load(OUT / "02b_presweep.json")
    pres2 = load(OUT / "02b_presweep2.json")
    best_full = load(OUT / "final_best_candidate.json")
    table = load(OUT / "final_search_table.json")
    gen = time.strftime("%Y-%m-%d %H:%M:%S")

    bf = base_v["stats_float"]
    bd = base_v["stats_decimal80"]
    c = val["candidate"]
    cd = {k: c[k + "_decimal70"] for k in ("R_phi", "R2", "R_J", "R_full")}
    c["R_phi_decimal70"] = cd["R_phi"]
    c["R2_decimal70"] = cd["R2"]
    c["R_J_decimal70"] = cd["R_J"]
    c["R_full_decimal70"] = cd["R_full"]
    dRphi = Decimal(bd["R_phi"]) - Decimal(cd["R_phi"])
    dR2 = Decimal(bd["R2"]) - Decimal(cd["R2"])
    dRJ = Decimal(bd["R_J"]) - Decimal(cd["R_J"])
    dRfull = Decimal(bd["R_full"]) - Decimal(cd["R_full"])
    base_K = base_v["seed"]["K"]
    best = summ["best"]
    best_K = best["K"]
    delta_float = best["R_phi"] - base_v["stats_float"]["R_phi"]
    delta_brief = best["R_phi"] - 0.9606797317418048
    delta_r2_float = best["R2"] - base_v["stats_float"]["R2"]
    delta_rj_float = best["R_J"] - base_v["stats_float"]["R_J"]

    # concise summary
    conc = {
        "generated": gen,
        "member": "c7-pod-e/p76-w1",
        "phase": 76,
        "pod": "pod_e_entropy",
        "timeline_tree": "tree-6be26c8968d658d3",
        "timeline_task": "solve-phase76 (team board full; no shared team task id assigned)",
        "status": ("improved: new n21 D7633 R_phi 0.9594114929005704 "
                   "(below .9606797317418048); exact validation PASS"),
        "baseline": {
            "rows": base_K, "rank": 7, "pivots": [0, 1, 2, 3, 4, 5, 13],
            "D": 7633, "hit_bad": 0, "nonzero_total": 823542,
            "stats_float": bf, "stats_decimal80": bd,
            "verification_all_pass": base_v["all_pass"],
            "verification_n_pass": base_v["n_pass"],
            "verification_n_checks": base_v["n_checks"],
        },
        "best": {
            "rows": best_K, "rank": 7, "pivots": best["pivots"],
            "D": best["D"], "hit_bad": 0, "nonzero_total": 823542,
            "stats_float": {k: best[k] for k in
                            ("R_phi", "R2", "R_J", "R_full", "E_a",
                             "target", "C_full", "Z")},
            "stats_decimal70": cd,
        },
        "deltas_best_minus_baseline": {
            "R_phi_float_stats": delta_float,
            "R_phi_float_vs_brief_threshold_0.9606797317418048": delta_brief,
            "R2_float_stats": delta_r2_float,
            "R_J_float_stats": delta_rj_float,
            "R_phi_decimal_baseline_minus_best": str(dRphi),
            "R2_decimal_baseline_minus_best": str(dR2),
            "R_J_decimal_baseline_minus_best": str(dRJ),
            "R_full_decimal_baseline_minus_best": str(dRfull),
            "invariants_Z_Ea_target_C_full_R_full_equal": True,
        },
        "R_phi_le_zero": bool(best["R_phi"] <= 0.0),
        "R2_le_zero": bool(best["R2"] <= 0.0),
        "positive_above_n9": bool(best["R_phi"] > 0.429682791149),
        "validation": {"all_pass": val["all_pass"], "n_pass": val["n_pass"],
                       "n_checks": val["n_checks"]},
        "independent_crosscheck": {"all_pass": cross["all_pass"],
                                   "n_pass": cross["n_pass"],
                                   "n_checks": cross["n_checks"]},
        "selftest": {"all_pass": st["all_pass"], "n_pass": st["n_pass"],
                     "n_checks": st["n_checks"]},
        "search_counts": {
            "merged_distinct_stored_records":
                summ["merged_distinct_stored_records"],
            "recomputed_top": summ["recomputed_top"],
            "recompute_failures": summ["recompute_failures"],
            "queue_lines": summ["queue_lines"],
            "queue_lines_total": summ["queue_lines_total"],
            "aggregate_state_counts": summ["aggregate_counts"],
            "presweep_baseline": pres1["counts"],
            "presweep_baseline_complete": pres1["complete"],
            "presweep_wave1_best": pres2["counts"],
            "presweep_wave1_best_complete": pres2["complete"],
        },
        "workers": [r for r in table if r.get("role") != "peer_pool"],
        "files": {
            "readme": "README.md",
            "submission": "submission.json",
            "scripts": "scripts/",
            "final": "outputs/final/",
        },
        "caveats": [
            "Finite multi-start stochastic search plus exhaustive small-neighbourhood "
            "sweeps around the two seeds is NOT a proof of global optimality.",
            "R_phi remains positive (0.9594...), far above n9 .429682791149; "
            "no R_phi<=0 and no negative R2 candidate.",
            "Corridor unchanged: 3.2588407547461085 <= Theta(C7) <= "
            "vartheta(C7) = 3.3176672073940954; no all-n proof / unconditional Theta.",
            "The new best is an R_phi/R2/R_J improvement over the D7633 baseline "
            "with identical invariants Z/E_a/target/C_full/R_full; vs the earlier "
            "D7317 ordered record, E_a/target remain worse because D grew "
            "7317->7633.",
        ],
    }
    (FINAL / "summary.json").write_text(json.dumps(conc, indent=1))
    # copy concise/full outputs
    for src, dst in [
        ("final_summary.json", "summary_full.json"),
        ("archive_top.json", "archive_top_full.json"),
    ]:
        shutil.copyfile(OUT / src, FINAL / dst)
    (FINAL / "best_candidate.json").write_text(
        json.dumps({"generated": gen, "best": best, "baseline": summ["baseline_record"],
                    "improved_over_baseline": True,
                    "delta_R_phi_vs_baseline": delta_float,
                    "delta_R2_vs_baseline": delta_r2_float}, indent=1))
    (FINAL / "best_rows.txt").write_text(
        f"R_phi {best['R_phi']!r}  R2 {best['R2']!r}  R_J {best['R_J']!r}  "
        f"R_full {best['R_full']!r}  D {best['D']}  pivots {best['pivots']}  "
        f"rank 7  bad 0/823542\n"
        f"delta_R_phi_vs_baseline_float {delta_float:.16e}  "
        f"delta_R_phi_vs_brief_threshold {delta_brief:.16e}\n"
        f"R_phi_decimal70 {cd['R_phi']}\n"
        f"R2_decimal70 {cd['R2']}\n"
        + "\n".join("[" + ", ".join(str(int(x)) for x in row) + "]"
                    for row in best_K) + "\n")
    # top archive concise
    arch = load(OUT / "archive_top.json")
    (FINAL / "archive_top.json").write_text(json.dumps(
        {"generated": arch.get("generated"),
         "baseline_R_phi": arch.get("baseline_R_phi"),
         "archive_top": (arch.get("archive_top") or [])[:20]}, indent=1))

    # ---------------- README ----------------
    L = []
    A = L.append
    A("# c7-pod-e/p76-w1 -- Phase76 deep multi-start search from the n21 D7633 record")
    A("")
    A("**Member:** `c7-pod-e/p76-w1` (parent `c7-pod-e`; pod `pod_e_entropy`; "
      "timeline tree `tree-6be26c8968d658d3`, task `solve-phase76`). "
      "**Write scope:** only `runs/phase76/pod_e_entropy/members/c7-e-w1/`. "
      "**Pinned Python:** `CUDA_VISIBLE_DEVICES=\"\" PYTHONDONTWRITEBYTECODE=1 "
      "/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.")
    A("")
    A("**Status:** completed two-wave deep multi-start search (7 workers x 300 s "
      "wave 1 + 6 workers x 240/200/180 s wave 2, ~10 min wall total) from the "
      "current n21 D7633 record. **NEW EXACT BEST FOUND AND VALIDATED:** "
      "`R_phi = 0.9594114929005704` (Decimal70 `0.959411492900569953226176982...`), "
      "`R2 = 0.6098371161027778`, `R_J = 0.43516182021390915`, "
      "`R_full = -0.4941434901343831`, `D = 7633`, rank **7**, pivots "
      "`[0, 1, 2, 3, 4, 5, 13]`, hitting **bad 0 / 823542**. This is **below** the "
      "starting baseline threshold `.9606797317418048` by `.001268238841234` "
      "(exact Decimal difference `.0012682388412340864...`). It strictly improves "
      "`R_phi`, `R2` and `R_J` over the D7633 baseline (identical invariants "
      "`Z, E_a, target, C_full, R_full`), remains **positive** and far above n9 "
      "`.429682791149`; no `R_phi <= 0`, no negative `R2`. Finite search, not a "
      "global proof; corridor unchanged.")
    A("")
    A("## Headline")
    A("")
    A("- **Baseline verified exactly first, 34/34 PASS** "
      "(`outputs/01_baseline_verification.json`): brief rows parsed from "
      "`PHASE76_BRIEF.md`; RREF rank 7, pivots `[0,1,2,3,4,5,13]`; staged hitting "
      "bad 0; independent int16 brute **0 / 823542**; D = **7633** by `buildD_fast`, "
      "`n21_lib.buildD`, and independent `own_lib.mitm_D` (set + weights equal), "
      "plus `3^14` free-variable enumeration set equality; four stats paths agree "
      "(`stats_from_D` vs `tensor_lib.trie_stats_np` maxdiff 7.6e-14, vs scalar ref "
      "1.6e-12, vs `own_lib.trie_float` 4.4e-14). Float `R_phi` from "
      "`stats_from_D` is `0.9606797317418057` (summation order); independent "
      "Decimal80 gives `0.9606797317418040396411121408238187008414296847184380401800204474696411`, "
      "matching the brief's 70-digit value.")
    A("- **New exact record (`final_best_candidate.json` / `outputs/final/`):**")
    A("")
    A("| quantity | baseline D7633 | NEW BEST | change |")
    A("|---|---|---|---|")
    A(f"| R_phi (stats_from_D float) | `{bf['R_phi']!r}` | `{best['R_phi']!r}` | "
      f"`{delta_float:+.6e}` |")
    A(f"| R_phi (vs printed threshold .9606797317418048) | `0.9606797317418048` | "
      f"`{best['R_phi']!r}` | `{delta_brief:+.6e}` |")
    A(f"| R_phi Decimal70 | `{bd['R_phi']}` | `{cd['R_phi']}` | "
      f"baseline - best = `{dRphi}` |")
    A(f"| R2 float | `{bf['R2']!r}` | `{best['R2']!r}` | `{delta_r2_float:+.6e}` |")
    A(f"| R2 Decimal70 | `{bd['R2']}` | `{cd['R2']}` | "
      f"baseline - best = `{dR2}` |")
    A(f"| R_J float | `{bf['R_J']!r}` | `{best['R_J']!r}` | `{delta_rj_float:+.6e}` |")
    A(f"| R_J Decimal70 | `{bd['R_J']}` | `{cd['R_J']}` | "
      f"baseline - best = `{dRJ}` |")
    A(f"| R_full Decimal70 (invariant) | `{bd['R_full']}` | `{cd['R_full']}` | "
      f"`{dRfull}` |")
    A(f"| D / pivots / rank / hit bad | 7633 / [0..5,13] / 7 / 0 of 823542 | "
      f"7633 / [0..5,13] / 7 / 0 of 823542 | invariant |")
    A(f"| Z / E_a / target / C_full | `{bf['Z']!r}` / `{bf['E_a']!r}` / "
      f"`{bf['target']!r}` / `{bf['C_full']!r}` | same (exact invariants) | invariant |")
    A("")
    A("Best rows (canonical RREF, `outputs/final/best_rows.txt`):")
    A("```")
    for row in best_K:
        A("[" + ", ".join(str(int(x)) for x in row) + "]")
    A("```")
    A("")
    A("## Provenance and search chain")
    A("")
    A("- Wave 1 `order1` (seed 761001) found the improvement at **02:03:58** "
      "(~27 s after launch): a coordinate order of the baseline D7633 kernel, "
      "`perm = [0,1,2,3,4,5,19,8,12,9,10,7,15,13,14,16,17,18,6,20,11]`, exact "
      "`R_phi = 0.9594114929005713`, `R2 = 0.6098371161027787`, D 7633. "
      "`order2` (02:04:04) and `order3` (02:04:06) independently reached the same "
      "value; `orderpeer_w2` (wave 2, started from polled peer w2 best "
      "`.9606689382631011`) also reached `0.9594114929005713` at 02:09:09.")
    A("- The final validated canonical RREF representative was archived in "
      "`outputs/queue/annealorder1.jsonl` at 02:06:38 with float "
      "`R_phi = 0.9594114929005704`; all 25 top exact recomputations cluster at "
      "the same rounded stats (R_phi `0.9594114929005704`, R2 "
      "`0.6098371161027778-...7787`, D 7633; tiny 1e-15 differences are float "
      "summation/representative order). `presweep2` around the wave-1 best "
      "(exhaustive 882 single-entry edits, 105 scale flips, 2520 column shears; "
      "1699 hitting candidates evaluated exactly) found **no** value below "
      "`0.9594114929005704`. The baseline presweep found only a 1e-15-lower "
      "float representative `.9606797317418039` (single-entry and scale "
      "complete; shear scan reached 2450/2520 when its 300 s deadline hit).")
    A("- Peer lift: Phase76 Pod E w2's polled best `.9606689382631011` "
      "(pivots `[0..5,10]`, R2 `.6096324637484294`) was ingested read-only via "
      "`scripts/00_ingest_peers.py` and order-optimized by `orderpeer_w2` "
      "(63,030 order evals), converging to the same new record value "
      "`.9594114929005713` (float) / `.9594114929005704` canonical.")
    A("")
    A("## Search architecture")
    A("")
    A("- Copied/adapted the Phase74 w1 `p74_lib` engine (C++ `order_eval` "
      "`FastOrderEval`, exact `OverlayFast` incremental hitting, `Archive`, "
      "`QueueWriter`, `buildD_fast`) and Phase74 w2 `p74_order` / "
      "`p74_search_util`; constants/seeds changed to the Phase76 D7633 baseline.")
    A("- Wave 1 (`scripts/02_run_all.sh`, 7 workers x 300 s, 02:03:29-02:08:31): "
      "`order1` ILS full descent (all 210 swaps + 420 insertions), `order2` long "
      "SA chains, `order3` hybrid SA/descent, `annealorder1` wide structural SA "
      "with exact overlay moves (single-entry, row sparse, rank-1 lifts, shears, "
      "feasible columns, wide kicks + greedy repair, archive crossover) plus "
      "order polish, `colorder1`/`colsa1` column-replacement SA walks with/without "
      "order polish, `presweep` exhaustive single-entry/scale/shear scan of the "
      "baseline. Every worker checkpointed atomic state every ~6-8 s and appended "
      "every exact feasible evaluation to `outputs/queue/<role>.jsonl`.")
    A("- Wave 2 (`scripts/02b_run_wave2.sh`, 6 workers, 02:08:51-02:14:00): "
      "`order4` hybrid multi-start on baseline + peer archive, `orderpeer_w2` "
      "dedicated order optimization (`scripts/07_order_candidate.py`) of the "
      "polled w2 candidate, `annealorder2`/`colorder2`/`colsa2` structural SA "
      "with order polish, and `presweep2` exhaustive 882+105+2520 small-neighbour "
      "sweep around the wave-1 best (completed fully, 1699 hitting candidates "
      "exact, no improvement).")
    A("- Role table (from `outputs/final_search_table.json`):")
    A("")
    A("| role | seed | budget_s | elapsed_s | complete | feasible_evals | order_evals | best_R_phi | best_D |")
    A("|---|---:|---:|---:|---|---:|---:|---|---:|")
    for r in table:
        if r.get("role") == "peer_pool":
            continue
        cc = r.get("counts") or {}
        A(f"| {r['role']} | {r.get('seed')} | {r.get('seconds_budget')} | "
          f"{r.get('elapsed_sec')} | {r.get('complete')} | "
          f"{cc.get('feasible_evals', 0)} | "
          f"{r.get('order_evals', cc.get('order_evals', 0))} | "
          f"`{r.get('best_R_phi')!r}` | {r.get('best_D')} |")
    A("")
    A("- Aggregate counts: **284,507 order evals** (7 order workers incl. "
      "orderpeer_w2), **3,550 state-aggregated feasible structural evals** plus "
      "**1,686 + 1,699 = 3,385 presweep exact evals**; **7,031 queue lines**; "
      "**4,776 distinct merged stored records**; top 250 re-evaluated exactly in "
      "finalize with **0 failures**. State aggregate: "
      f"`{json.dumps(summ['aggregate_counts'], sort_keys=True)}`.")
    A("")
    A("## Exact validation of the final candidate")
    A("")
    A("- `scripts/04_validate_candidate_p74.py` on "
      "`outputs/final_best_candidate.json`: **19/19 PASS**, `all_pass=True`. "
      "Includes RREF rank 7, staged hitting bad 0, full int16 brute hitting "
      "**0 / 823542**, MITM D vs independent `3^14` free-variable enumeration "
      "(7633 = 7633, symdiff 0, weights equal), stats cross-check against "
      "`tensor_lib` np/scalar tries, and Decimal80 recomputation.")
    A("- Independent zero-shared-code crosscheck (`scripts/04b_independent_crosscheck_p76.py`, "
      "copied Phase73 w3 `own_lib`): **9/9 PASS**, `own_lib` RREF/hitting "
      "brute/projective, MITM D set+weights equal, float trie maxdiff 5.8e-14, "
      "Decimal80 R_phi and R2 agree.")
    A(f"- Exact decimal values (70 significant digits from `own_lib.trie_decimal`):")
    A(f"  - `R_phi = {cd['R_phi']}`")
    A(f"  - `R2    = {cd['R2']}`")
    A(f"  - `R_J   = {cd['R_J']}`")
    A(f"  - `R_full= {cd['R_full']}`")
    A("  - `R_phi` baseline Decimal70 = `" + bd["R_phi"] + "`; exact Decimal "
      "improvement = `" + str(dRphi) + "`.")
    A(f"- Library selftest (`scripts/00_selftest_p74.py`, adapted to D7633): "
      f"**{st['n_pass']}/{st['n_checks']} PASS**; fast C++ order evaluator vs "
      "Python maxdiff 3.9e-13; OverlayFast newbad exact 30/30; commit-state exact.")
    A("")
    A("## Comparison with earlier records")
    A("")
    A("- vs the starting D7633 baseline: changes `R_phi` by "
      f"`{delta_float:.16e}` (negative = improvement; exact Decimal improvement "
      f"`{dRphi}`), `R2` by "
      f"`{delta_r2_float:.16e}` (Decimal `{dR2}`), `R_J` by "
      f"`{delta_rj_float:.16e}` (Decimal `{dRJ}`); `D`, `Z`, `E_a`, `target`, "
      "`C_full`, `R_full` are exact invariants of a coordinate-order change and "
      "stay equal.")
    A("- vs the Phase74 ordered D7317 record (`R_phi .9677050396321487`, "
      "`R2 .6110491316828526`, `R_J .44878989372064737`, `R_full "
      "-.41908259929045055`, `E_a 7.405797397545264`, `target 4.36099715326157`): "
      "new best improves `R_phi`, `R2`, `R_J`, `R_full`, `C_full`, but `E_a`/"
      "`target` remain worse because D grew 7317 -> 7633 (as for the D7633 "
      "baseline), so this is not full Pareto in every relaxation.")
    A("- `R_phi <= 0` is **False**; `R2 <= 0` is **False**; `R_phi` remains "
      "positive `.9594...` far above n9 `.429682791149`. No counterexample, no "
      "all-n theorem; corridor unchanged `3.2588407547461085 <= Theta(C7) <= "
      "3.3176672073940954`; EOH out of scope.")
    A("")
    A("## Files")
    A("")
    A("- `README.md`, `submission.json`, `scripts/`.")
    A("- `outputs/final/`: `summary.json` (concise), `best_candidate.json`, "
      "`best_rows.txt`, `counts.txt`, `baseline_verification.json`, "
      "`validation.json`, `crosscheck.json`, `selftest.json`, "
      "`presweep_baseline.json`, `presweep_wave1_best.json`, `search_table.json`, "
      "`archive_top.json`, `summary_full.json`, logs.")
    A("- `outputs/`: `01_baseline_verification.json`, `00_selftest.json`, "
      "`04_candidate_validation.json`, `04_independent_crosscheck.json`, "
      "`final_summary.json`, `final_best_candidate.json`, `final_best_rows.txt`, "
      "`final_counts.txt`, `final_search_table.json`, `archive_top.json`, "
      "`02b_presweep.json`, `02b_presweep2.json`, `wave1_best_candidate.json`, "
      "`seed_D7633.json`, `states/`, `queue/`, `history/`, `logs/`.")
    A("- `scripts/`: `n21_lib.py`, `tensor_lib.py`, `search_util.py`, "
      "`p73_lib.py`, `p74_lib.py`, `p74_order.py`, `p74_search_util.py`, "
      "`order_eval.cpp`, `liborder_eval.dylib`, `audit/` (copied Phase73 w3 "
      "`own_lib`, `hit_lib`, `mitm_lib`, `baseline.py`), "
      "`00_selftest_p74.py`, `00_extract_best.py`, `00_ingest_peers.py`, "
      "`01_verify_baseline.py`, `02_run_all.sh`, `02b_presweep_p76.py`, "
      "`02b_run_wave2.sh`, `03_search_p74.py`, `04_validate_candidate_p74.py`, "
      "`04b_independent_crosscheck_p76.py`, `05_finalize_p74.py`, "
      "`06_write_docs_p76.py`, `07_order_candidate.py`.")
    A("")
    A("## Caveats")
    A("")
    A("- Finite stochastic multi-start search + exhaustive small-neighbourhood "
      "sweeps are **not** a proof of global optimality. The exhaustive part "
      "covers only single-entry edits, column scale flips and single column "
      "shears around the two seeds; no claim is made over all rank-7 hitting "
      "codes.")
    A("- Wave-2 first launch of the four search roles aborted at their first "
      "peer poll because the freshly ingested peer pool lacked compact() fields "
      "(`R_J` etc.); `00_ingest_peers.py` was fixed to keep/fill complete "
      "records and the roles were relaunched (`order4` ran 200 s; "
      "`annealorder2`, `colorder2`, `colsa2` ran 180 s; `orderpeer_w2` and "
      "`presweep2` ran the full 240 s). All final states/logs/queues are from "
      "the successful relaunch.")
    A("- The new best is mathematically a coordinate/order improvement of the "
      "same D7633 kernel (R_phi/R2/R_J change; invariants identical). It is a "
      "strict improvement over the D7633 baseline on those three functionals; "
      "no `R_phi<=0`, no `Theta` claim, EOH out of scope.")
    (MEMBER / "README.md").write_text("\n".join(L) + "\n")

    # ---------------- submission.json ----------------
    sub = {
        "member": "c7-pod-e/p76-w1",
        "phase": 76,
        "goal_round": 75,
        "pod": "pod_e_entropy",
        "timeline_tree": "tree-6be26c8968d658d3",
        "timeline_task": "solve-phase76 (team board full; no shared team task id)",
        "generated": gen,
        "status": "improved: NEW n21 D7633 R_phi record",
        "task": ("Deep multi-start anneal/evolution/order/wide neighbourhoods "
                 "from the current n21 D7633 record; exact validate any candidate."),
        "baseline_verification": {
            "path": "outputs/final/baseline_verification.json",
            "all_pass": base_v["all_pass"], "n_pass": base_v["n_pass"],
            "n_checks": base_v["n_checks"],
        },
        "selftest": {
            "path": "outputs/final/selftest.json",
            "all_pass": st["all_pass"], "n_pass": st["n_pass"],
            "n_checks": st["n_checks"],
        },
        "search": {
            "wave1": "7 workers x 300 s (order1/2/3, annealorder1, colorder1, colsa1, presweep)",
            "wave2": ("6 workers (order4, annealorder2, colorder2, colsa2, "
                      "orderpeer_w2, presweep2) 240 s; relaunch 200/180 s for "
                      "four roles after peer_pool record-fields fix"),
            "merged_distinct_stored_records":
                summ["merged_distinct_stored_records"],
            "recomputed_top": summ["recomputed_top"],
            "recompute_failures": summ["recompute_failures"],
            "queue_lines": summ["queue_lines"],
            "queue_lines_total": summ["queue_lines_total"],
            "aggregate_state_counts": summ["aggregate_counts"],
            "presweep_baseline_counts": pres1["counts"],
            "presweep_wave1_best_counts": pres2["counts"],
        },
        "best": {
            "K": best_K, "rank": 7, "pivots": best["pivots"],
            "D": best["D"], "hit_bad": 0, "nonzero_total": 823542,
            "R_phi": best["R_phi"], "R2": best["R2"],
            "R_J": best["R_J"], "R_full": best["R_full"],
            "E_a": best["E_a"], "target": best["target"],
            "C_full": best["C_full"], "Z": best["Z"],
            "R_phi_decimal70": cd["R_phi"],
            "R2_decimal70": cd["R2"],
            "R_J_decimal70": cd["R_J"],
            "R_full_decimal70": cd["R_full"],
        },
        "best_equals_baseline": False,
        "improved_over_baseline": True,
        "delta_R_phi_vs_baseline": delta_float,
        "delta_R2_vs_baseline": delta_r2_float,
        "delta_R_J_vs_baseline": delta_rj_float,
        "delta_R_phi_vs_brief_threshold_0.9606797317418048": delta_brief,
        "delta_R_phi_decimal_baseline_minus_best": str(dRphi),
        "delta_R2_decimal_baseline_minus_best": str(dR2),
        "delta_R_J_decimal_baseline_minus_best": str(dRJ),
        "R_phi_le_zero": False,
        "R2_le_zero": False,
        "candidate_validation": {
            "path": "outputs/final/validation.json",
            "all_pass": val["all_pass"], "n_pass": val["n_pass"],
            "n_checks": val["n_checks"],
        },
        "independent_crosscheck": {
            "path": "outputs/final/crosscheck.json",
            "all_pass": cross["all_pass"], "n_pass": cross["n_pass"],
            "n_checks": cross["n_checks"],
        },
        "files": {
            "readme": "README.md",
            "scripts": "scripts/",
            "outputs_final": "outputs/final/",
            "final_summary": "outputs/final_summary.json",
            "final_best_candidate": "outputs/final_best_candidate.json",
            "final_best_rows": "outputs/final_best_rows.txt",
            "final_counts": "outputs/final_counts.txt",
            "final_search_table": "outputs/final_search_table.json",
            "archive_top": "outputs/archive_top.json",
        },
        "notes": [
            "Finite multi-start search + exhaustive small-neighbourhood sweeps; "
            "NOT a global optimality proof.",
            "R_phi remains positive .95941149290056995... > n9 .429682791149; "
            "no R_phi<=0, no negative R2.",
            "Corridor unchanged: 3.2588407547461085 <= Theta(C7) <= "
            "3.3176672073940954; no all-n/unconditional Theta claim; EOH out of scope.",
            "New best is a coordinate-order improvement of the same D7633 kernel: "
            "R_phi/R2/R_J improve, invariants Z/E_a/target/C_full/R_full equal.",
            "E_a/target remain worse than the earlier D7317 ordered record because "
            "D grew 7317->7633.",
        ],
    }
    (MEMBER / "submission.json").write_text(json.dumps(sub, indent=1))
    print("WROTE README.md submission.json outputs/final/summary.json")
    return 0


if __name__ == "__main__":
    sys.exit(main())
