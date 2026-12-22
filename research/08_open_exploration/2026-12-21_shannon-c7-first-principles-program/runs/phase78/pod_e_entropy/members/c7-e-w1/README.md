# Phase 78 Pod E w1 — D7721 deep search (no strict improvement)

Member: `c7-pod-e/p78-w1`; pod `pod_e_entropy`; timeline tree `tree-6be26c8968d658d3`. Phase78 goal round77. Generated 2026-12-22 03:08:03.

## Result first

- **Baseline verified exact: 31/31 PASS.** Canonical D7721 RREF rank 7, pivots `[0,1,2,3,4,7,11]`, hitting `bad 0 / 823542`, `D=7721`.
  - float `R_phi = 0.9468978101681209`, `R2 = 0.6035790071966929`, `R_J = 0.4161688672918826`, `R_full = -0.46817531913866617`.
  - Decimal80 `R_phi = 0.9468978101681192084840799038566473868923996867782800273216202237524624`; `R2 = 0.6035790071966915026059550303387601813681540874876171683895709524225976`.
  - K = `[[1, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 5, 0, 1, 0, 4, 3, 2], [0, 1, 0, 0, 0, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 6, 3, 0, 2, 0], [0, 0, 1, 0, 0, 0, 0, 0, 2, 0, 5, 0, 0, 4, 0, 1, 0, 0, 0, 0, 5], [0, 0, 0, 1, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 3, 0, 0, 2, 0, 0, 0], [0, 0, 0, 0, 1, 0, 0, 0, 0, 5, 0, 0, 4, 0, 0, 5, 6, 1, 0, 0, 0], [0, 0, 0, 0, 0, 0, 0, 1, 4, 0, 0, 0, 0, 1, 0, 2, 0, 0, 0, 0, 0], [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 5, 3, 0, 0, 0]]` (also in `outputs/00_baseline_candidate.json` / `outputs/final/BEST_ROWS.json`).
- **No strict improvement was found; no R_phi ≤ 0; no negative R2.** Corridor unchanged; no global proof claimed.
- **26 distinct K** reached float-noise level (`≤ 1e-14` above/below baseline). All 26 were exact-checked at Decimal precision 100: all equal baseline `R_phi` and `R2` to `<1e-80` (max delta `2e-99`; 0 lower). The float spread `.9468978101681191–.9468978101681209` is summation noise.
- **Exact statistical-twin validation:** a representative **non-sign-gauge** twin (differs from baseline in two K entries, 0-indexed `(2,10)` and `(4,15)`; `D` set differs, symdiff 14536, same D=7721 and same weight histogram) has full trie `R_phi`/`R2` exactly equal in Decimal80. It validates **31/31 PASS** (`outputs/final/twin_validation.json`) and zero-shared independent crosscheck **9/9 PASS** (`outputs/final/twin_independent_crosscheck.json`). This explains why float "new best" records at `.9468978101681191` are ties, not improvements.
- **Next best distinct objective:** `R_phi = 0.9500975489620229` (`D=7577`, +0.0031997388), then `D7609`, `D7015`, etc. Top rows are in `outputs/final/BEST_ROWS.json`.

## Search performed (two waves, 480 s wall, 19 worker launches)

Wave1 `scripts/40_run_wave1_p78.sh 300` (11 workers, 300 s): mixed structural SA/evolution with random gauge + wide order polish (`anneal1`, `annealr1`), column-replacement SA with gauge/order polish (`colorderg1`, `colorderg2`), order evolution / SA / wide-super-neighbourhood+ILS (`o_evo`, `o_sa`, `o_wide`), exhaustive single-entry + shear sweep (`sweep`), and split exhaustive single-column replacement (`cf_A`, `cf_B`, `cf_C`).

Wave2 `scripts/44_run_wave2_p78.sh 180` (8 workers, 180 s): resumed low-count single-column exhaustive offsets with no wasted tie polishing (`cfo_0a/0b/20a/20b/2_18/10`), fresh order LAHC (`o_lahc`) and ILS (`o_ils`) seeded from D7721.

Counts (aggregated from worker JSON and logs; see `outputs/final/COUNT_SUMMARY.json`):

| Category | Counts |
| :--- | :--- |
| Total exact order evaluations | **264,000** |
| Pure order workers | 234,082 (evo 49,385; SA 46,855; LAHC 43,879; ILS 45,896; wide audit+ILS 48,067) |
| Structural order polish | 29,918 |
| Structural proposals total | **10,754** |
| Structural feasible exact evaluations | **8,131** (all in queue JSONL) |
| Mixed structural SA proposals | 4,136 (2,036 feasible, 2,077 rejected over 20 chains) |
| Exhaustive single-column replacements | 5,631 tested, all feasible/rank7 |
| Single-entry + shear sweep | 987 proposals, 464 feasible, 523 infeasible |
| Wide order super-neighbourhood audit | **23,367 neighbours, 0 improving** (210 swap, 420 insertion, 190 reversal, 1,932 block, 2,660 3-cycle, 17,955 double transposition) |
| Archive | 8,131 queue records; 7,762 unique K across states/queues/histories; checkpoints in `outputs/states/` |

Exhaustive single-column coverage: complete columns `[0, 20, 12, 4, 9, 15, 8, 13, 7, 10, 2]` = **5,263/5,263** feasible candidates tested, plus partial column 18 (**368/685**); total 5,631 tested, **0 strict improving**. Single-entry sweep complete **882/882** proposals (406 feasible); shear partial **105/2520**.

Every improvement-like float event was resolved by Decimal100 check; none was strictly below D7721. All workers exited 0 and checkpointed/archived; see `outputs/logs/`, `outputs/states/`, `outputs/queue/`, `outputs/history/`.

## Interpretation / caveats

- D7721 is extraordinarily stable under this 480 s multi-start campaign: 264k order evaluations (including the full 23,367 wide super-neighbourhood and separate SA/evolution/LAHC/ILS basins) found no improving coordinate order; 5,631 feasible single-column replacements (11 columns exhausted) and the full single-entry sweep found no strict structural improvement.
- The exact tie class is a nontrivial structural phenomenon: multiple distinct generator matrices / different D sets yield identical trie objectives to Decimal80 precision (some column sign-gauge copies; at least one non-sign-gauge statistical twin). Float-only ranking below ~`1e-15` is not meaningful here; exact arithmetic is required before claiming a record.
- This is finite stochastic/local search evidence only. It does not prove D7721 globally optimal for n21 nor anything about Theta(C7); EOH is out of scope; corridor unchanged.

## Files

- `README.md`, `submission.json`
- `scripts/`: reused Phase77 evaluator stack (copied `n21_lib`, `p73_lib`, `p74_lib`, `p76_lib` updated to D7721 constants, `p74_order`, `p74_search_util`, `search_util`, `tensor_lib`, `order_eval.cpp` + compiled `liborder_eval.dylib`, `audit/` zero-shared w3 libs) plus `06_validate_candidate.py`, `04b_independent_crosscheck_p76.py`, `03_search_p76.py`, `02_order_mix.py`, `13_deep_order.py`, `08_single_sweep.py`, `09_colfull.py`, `43_colfull_offset.py`, `40_run_wave1_p78.sh`, `44_run_wave2_p78.sh`, `41_collect_p78.py`, `46_finalize_p78.py`.
- `outputs/final/`: `SUMMARY.md`, `COUNT_SUMMARY.json`, `BEST_ROWS.json`, `FINAL_REPORT.json`, `baseline_validation.json`, `twin_validation.json`, `twin_independent_crosscheck.json`, `exact_top_final.json`, `twin_candidate.json`.
- `outputs/`: `archive_summary_wave1.json`, `archive_summary_final.json`, `exact_top_wave1.json`, `signgauge_twin_check.json`, `colfeasible_counts_D7721.json`, `single_sweep_results.json`, `colfull_w*.json`, `states/`, `queue/`, `history/`, `logs/`.

## Reproduce (pinned environment)

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase78/pod_e_entropy/members/c7-e-w1
PY=/opt/homebrew/opt/python@3.15/bin/python3
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 $PY -B -W error scripts/06_validate_candidate.py \
  --candidate outputs/00_baseline_candidate.json --out outputs/final/baseline_validation.json \
  --label D7721_baseline --allow-baseline --expected-D 7721
bash scripts/40_run_wave1_p78.sh 300
bash scripts/44_run_wave2_p78.sh 180
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 $PY -B -W error scripts/41_collect_p78.py --tag final
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 $PY -B -W error scripts/46_finalize_p78.py
```

No strict improvement; best exact n21 candidate remains D7721 baseline. No R_phi ≤ 0. No global proof. Corridor unchanged.
