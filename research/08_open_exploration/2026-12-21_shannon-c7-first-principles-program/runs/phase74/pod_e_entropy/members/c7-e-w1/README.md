# c7-pod-e/p74-w1 — Phase 74: deep multi-start search from the ORDERED n21 D7317 record

**Member:** `c7-pod-e/p74-w1` (parent `c7-pod-e`; tree `tree-6be26c8968d658d3`). **Write scope:** only this member directory. **Pinned Python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. **Phase:** 74 (goal round 73). Finite multi-start stochastic search, not a proof of global optimality; corridor unchanged; no all-`n` claim.

**Status:** completed deep multi-worker search; **no candidate below the Phase74 ordered baseline** `R_phi = 0.9677050396321487` was found (`R_phi <= 0` not reached). Best exact record remains the verified ordered baseline (`R_phi = 0.9677050396321487`, R2 `0.6110491316828526`, D `7317`, rank 7, bad 0/823542, pivots `[0, 1, 2, 3, 5, 8, 12]`). Exact candidate validation `19/19` PASS (all_pass `True`).

## Headline

- **Ordered Phase74 baseline verified exactly, 35/35 PASS** (`outputs/01_baseline_verification.json`, `scripts/01_verify_baseline_p74.py`): rank **7**, pivots **[0, 1, 2, 3, 5, 8, 12]**, staged hitting **bad 0**, independent int16 brute **bad 0 / 823542**, exact MITM D **7317** equal to independent 3^14 free-variable enumeration (symdiff 0, weights equal), `R_phi = 0.9677050396321487`, `R2 = 0.6110491316828526`, `R_J = 0.44878989372064737`, `R_full = -0.41908259929045055`; three stats paths agree (fast vs tensor_lib np `5.6e-14`, vs scalar ref `1.4e-12`); brief Decimal70 floats match at float64 precision.
- **Structural finding (baseline):** the ordered record is the coordinate permutation `[0,2,3,1,5,4,6,...,20]` of the Phase73 D7317 baseline followed by ONE hitting-preserving column shear `col11 <- col11 + 5*col8` (equivalently single RREF entry `(row5,col11): 1 -> 6`). It is a genuinely distinct rank-7 hitting code with the **same |D| = 7317** and the **same weight histogram** as the pure permuted D7317; its float64 `R_phi` is `0.9677050396321487` vs `0.9677050396321514` for the pure permutation. Verified in `01_verify_baseline_p74.py`.
- **Exact search library selftest 17/17 PASS** (`outputs/00_selftest.json`, `scripts/00_selftest_p74.py`): fast MITM D equals reference on random codes; C++ order evaluator matches Python evaluator to `~3e-13`; incremental `OverlayFast` newbad matches staged `hitting_bad` on 30/30 random edits; overlay commit state equals fresh `CodeState`; ordered feasible-column counts equal the permuted Phase73 counts.
- **Search budget:** 9 concurrent worker processes, 420 s budget (anneal worker restarted once after a pre-commit key bug; 300 s budget on the fixed build), plus a final exhaustive small-neighbourhood sweep. **Queue exact evaluations total: 10325** (incl. presweep 1699); **distinct merged records 8661**; top 250 re-evaluated exactly in finalize (0 failures).
- **Exhaustive small-neighbourhood sweep (`scripts/02b_presweep_p74.py`, `outputs/02b_presweep.json`):** single-entry edits 882 tested / 425 hitting; single column shears 2520 tested / 1253 hitting; column scale flips 105 tested / 21 hitting; no improvement below the baseline (best `0.9677050396321487`).
- **Exhaustive feasible single-column replacement enumeration (low-count columns):** all 12/12 low-count columns of the ordered record completed (combined coverage across main `colfull1/2` + post-phase tail workers; 5954 nonzero feasible replacements evaluated exactly; feasible counts `[20:2, 4:6, 3:8, 10:14, 8:28, 16:28, 11:98, 15:392, 2:588, 9:686, 0:2058, 14:2058]`). None improved below the baseline. `colfull_all_low_count_columns_complete = True`; per-column coverage in `outputs/final_summary.json` `colfull_coverage`.
- **Best exact record after search:** `R_phi = 0.9677050396321487`, `R2 = 0.6110491316828526`, `R_J = 0.44878989372064737`, `R_full = -0.41908259929045055`, `D = 7317`, `Z = 7.832192218161072`, `E_a = 7.405797397545264`, `target = 4.36099715326157`, `C_full = 0.01941101570975693`, pivots `[0, 1, 2, 3, 5, 8, 12]`, rank 7, hitting bad 0/823542; delta `R_phi` vs baseline `0.000000e+00`, delta R2 `0.000000e+00`; `R_phi <= 0`: `False`, `R2 <= 0`: `False`; best_equals_baseline `True`.

## Baseline record values (exact)

| quantity | value |
|---|---|
| D (signed kernel size) | 7317 |
| rank / pivots | 7 / [0, 1, 2, 3, 5, 8, 12] |
| hitting bad | 0 / 823542 (staged + independent int16 brute) |
| R_phi | `0.9677050396321487` |
| R2 | `0.6110491316828526` |
| R_J | `0.44878989372064737` |
| R_full | `-0.41908259929045055` |
| Z | `7.832192218161072` |
| E_a | `7.405797397545264` |
| target | `4.36099715326157` |
| C_full | `0.01941101570975693` |

Baseline rows (canonical RREF, ordered record, PHASE74_BRIEF line 8):
```
[1, 0, 0, 0, 0, 0, 0, 1, 0, 4, 0, 0, 0, 1, 2, 0, 0, 5, 3, 0, 0]
[0, 1, 0, 0, 0, 0, 0, 3, 0, 0, 0, 0, 0, 6, 0, 0, 0, 0, 2, 3, 0]
[0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 3, 0, 0, 5, 5, 0, 0, 0, 0, 0]
[0, 0, 0, 1, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 0, 0, 0, 3]
[0, 0, 0, 0, 0, 1, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 3, 0, 2, 0]
[0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 2, 6, 0, 0, 0, 0, 4, 0, 0, 0, 0]
[0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 5, 0, 0, 0, 0, 0, 3, 0]
```

## Search architecture

- `scripts/p74_lib.py`: Phase74 search library. Reuses `n21_lib.py`, `tensor_lib.py`, `search_util.py` (copied provenance from Phase73 w1/w2; corrected `feasible_structure`) and `p73_lib.py` (copied provenance from Phase73 w2; `CodeState`/`Overlay` incremental exact codeword-state engine). Adds `buildD_fast` (10+11 MITM D without the slow hash-intersect path; same set/weights), `FastOrderEval` (C++ `scripts/order_eval.cpp` -> `scripts/liborder_eval.dylib`, ctypes; exact prefix-trie R_phi/R2 over coordinate permutations of a fixed D, ~1.4-2 ms/eval vs 24 ms pure Python), and `OverlayFast` (precomputed `a.u` table so single-entry edits, row sparse adds and column shears avoid the 823542x7 GEMM).
- `scripts/03_search_p74.py`: all search roles, seeded from the ordered baseline rows; checkpoints every ~6-10 s to `outputs/states/state_<role>.json`; every exact feasible evaluation appended to `outputs/queue/<role>.jsonl`; peer states imported every ~12 s; new bests get an independent staged hitting recheck and are logged to `outputs/history/`.
- `scripts/02_run_all.sh`: launches the 9 workers with the pinned Python and single-thread BLAS/OpenMP environment.
- Roles: `order1` (best-biased ILS kicks + exhaustive 210-swap/420-insertion descent), `order2` (long order SA chains + adjacent-swap polish), `order3` (hybrid short SA + full descent; also order-optimises top archived codes from peer workers), `colsa1`/`colsa2` (SA on hitting-preserving column replacements via corrected exact feasible structure, multi-step column walks, shears, rank-1 lifts, row sparse adds), `colorder1` (column SA with adjacent-swap order polish of promising candidates), `colfull1`/`colfull2` (exhaustive enumeration of all feasible single-column replacements for low-count columns; split `colfull1=[0,2,15,16,10,4]`, `colfull2=[14,9,11,8,3,20]`), `anneal1` (mixed wide SA: single/double entry, row sparse, rank-1 lifts, shears, feasible columns, archive row/column crossover, wide kicks with greedy bad-count repair).
- Post-phase (`scripts/02d_post_phase.sh`, `scripts/02c_colfull_tail_p74.py`): after the 420 s main run and with free cores, `colfull_tailA` exhaustively enumerated columns `[20,4,3,10,8,16,11,15]`, `colfull_tailB` columns `[2,9]`, `colfull_tailC` resumed column 0 from `colfull1`'s tested prefix to completion, and `colfull_tailD` resumed column 14 from `colfull2`. All 12 low-count columns are therefore fully covered (see `colfull_coverage`).
- `scripts/02b_presweep_p74.py`: exhaustive single-entry edit, single column shear and column scale sweeps of the ordered baseline via exact overlay screening.
- `scripts/05_finalize_p74.py`: merge all queues/states/presweep, re-evaluate top 250 distinct matrices exactly from rows, write `outputs/final_*` and `outputs/final/`.
- `scripts/04_validate_candidate_p74.py`: independent exact candidate validation (RREF rank 7, staged + int16 brute hitting, MITM D vs independent 3^14 enumeration, three stats paths, Decimal80 recomputation). `scripts/06_write_docs_p74.py`: this README + `submission.json`.

## Per-worker results

| role | seed | budget_s | elapsed_s | complete | feasible evals | order evals | best R_phi | best D | archive |
|---|---:|---:|---:|---|---:|---:|---|---:|---:|
| anneal1 | 749009 | 300.0 | 300.25 | True | 298 | 0 | `0.9677050396321487` | 7317 | 140 |
| colfull1 | 747007 | 420.0 | 420.07 | False | 1103 | 0 | `0.9677050396321487` | 7317 | 140 |
| colfull2 | 748008 | 420.0 | 420.04 | False | 1084 | 0 | `0.9677050396321487` | 7317 | 140 |
| colfull_tailA | None | 240.0 | 114.7 | True | 568 | 0 | `0.9677050396321487` | 7317 | 140 |
| colfull_tailB | None | 240.0 | 183.79 | True | 1272 | 0 | `0.9677050396321487` | 7317 | 140 |
| colfull_tailC | None | 240.0 | 157.71 | True | 954 | 0 | `0.9677050396321487` | 7317 | 140 |
| colfull_tailD | None | 240.0 | 159.16 | True | 973 | 0 | `0.9677050396321487` | 7317 | 140 |
| colorder1 | 746006 | 420.0 | 420.02 | True | 745 | 840 | `0.9677050396321487` | 7317 | 140 |
| colsa1 | 744004 | 420.0 | 420.33 | True | 794 | 0 | `0.9677050396321487` | 7317 | 140 |
| colsa2 | 745005 | 420.0 | 420.02 | True | 783 | 0 | `0.9677050396321487` | 7317 | 140 |
| order1 | 741001 | 420.0 | 420.33 | True | 0 | 49379 | `0.9677050396321487` | 7317 | 39 |
| order2 | 742002 | 420.0 | 420.28 | True | 0 | 47582 | `0.9677050396321487` | 7317 | 36 |
| order3 | 743003 | 420.0 | 420.36 | True | 3 | 48962 | `0.9677050396321487` | 7317 | 58 |

- Aggregate counts across workers: `{"accepted": 138, "chains": 17, "crossover": 3, "feasible_evals": 8577, "order_evals": 146763, "order_restarts": 43, "peer_imports": 420, "proposals": 9950, "rankfail": 0, "rejected": 1376, "repair_failed": 163, "repairs": 163}`
- Queue line counts: `{"anneal1": 347, "colfull1": 1103, "colfull2": 1084, "colfull_tailA": 568, "colfull_tailB": 1272, "colfull_tailC": 954, "colfull_tailD": 973, "colorder1": 745, "colsa1": 794, "colsa2": 783, "order1": 0, "order2": 0, "order3": 3, "presweep": 1699}`
- New-best history events: `{}`
- Colfull progress per worker (partial at finalize): `{"colfull1": {"0": {"best_R_phi": 0.9677050396321505, "feasible": 2058, "nonzero_eval": 1103, "tested": 1104}}, "colfull2": {"14": {"best_R_phi": 0.9677050396321514, "feasible": 2058, "nonzero_eval": 1084, "tested": 1085}}, "colfull_tailA": {"10": {"best_R_phi": 0.9677050396321487, "feasible": 14, "nonzero_eval": 13, "skip_from_previous": 0, "tested": 14}, "11": {"best_R_phi": 0.9677050396321487, "feasible": 98, "nonzero_eval": 97, "skip_from_previous": 0, "tested": 98}, "15": {"best_R_phi": 0.9677050396321487, "feasible": 392, "nonzero_eval": 391, "skip_from_previous": 0, "tested": 392}, "16": {"best_R_phi": 0.9677050396321487, "feasible": 28, "nonzero_eval": 27, "skip_from_previous": 0, "tested": 28}, "20": {"best_R_phi": 0.9677050396321487, "feasible": 2, "nonzero_eval": 1, "skip_from_previous": 0, "tested": 2}, "3": {"best_R_phi": 0.9677050396321496, "feasible": 8, "nonzero_eval": 7, "skip_from_previous": 0, "tested": 8}, "4": {"best_R_phi": 0.9677050396321487, "feasible": 6, "nonzero_eval": 5, "skip_from_previous": 0, "tested": 6}, "8": {"best_R_phi": 0.9677050396321505, "feasible": 28, "nonzero_eval": 27, "skip_from_previous": 0, "tested": 28}}, "colfull_tailB": {"2": {"best_R_phi": 0.9677050396321514, "feasible": 588, "nonzero_eval": 587, "skip_from_previous": 0, "tested": 588}, "9": {"best_R_phi": 0.9677050396321496, "feasible": 686, "nonzero_eval": 685, "skip_from_previous": 0, "tested": 686}}, "colfull_tailC": {"0": {"best_R_phi": 0.9931677907913512, "feasible": 2058, "nonzero_eval": 954, "skip_from_previous": 1104, "tested": 2058}}, "colfull_tailD": {"14": {"best_R_phi": 0.9677050396321487, "feasible": 2058, "nonzero_eval": 973, "skip_from_previous": 1085, "tested": 2058}}}`

## Best candidate (exact; validated by `scripts/04_validate_candidate_p74.py`)

`R_phi = 0.9677050396321487`, `R2 = 0.6110491316828526`, `R_J = 0.44878989372064737`, `R_full = -0.41908259929045055`, `D = 7317`, `Z = 7.832192218161072`, `E_a = 7.405797397545264`, `target = 4.36099715326157`, `C_full = 0.01941101570975693`, pivots `[0, 1, 2, 3, 5, 8, 12]`, rank 7, bad 0/823542.

```
[1, 0, 0, 0, 0, 0, 0, 1, 0, 4, 0, 0, 0, 1, 2, 0, 0, 5, 3, 0, 0]
[0, 1, 0, 0, 0, 0, 0, 3, 0, 0, 0, 0, 0, 6, 0, 0, 0, 0, 2, 3, 0]
[0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 3, 0, 0, 5, 5, 0, 0, 0, 0, 0]
[0, 0, 0, 1, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 0, 0, 0, 3]
[0, 0, 0, 0, 0, 1, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 3, 0, 2, 0]
[0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 2, 6, 0, 0, 0, 0, 4, 0, 0, 0, 0]
[0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 5, 0, 0, 0, 0, 0, 3, 0]
```

- Validation: **19/19 PASS**, all_pass `True`; Decimal70 R_phi `0.9677050396321498135101093863902315231253010962773451908963812690806520`; Decimal70 R2 `0.6110491316828530150437952579627502008988507311949126899037663714449001`; delta R_phi vs baseline `0.000000e+00`; delta R2 vs baseline `0.000000e+00`.

## Top distinct exact records (recomputed from rows in finalize)

1. `R_phi = 0.9677050396321487`, `R2 = 0.6110491316828526`, `D = 7317`, pivots `[0, 1, 2, 3, 5, 8, 12]` (x25 gauge-equivalent RREFs in top window)

Note: several distinct canonical RREF matrices attain the same `R_phi` to float64 precision because coordinate sign flips x_j -> -x_j (columns supported on a single generator row) permute D symbols bijectively and leave every trie collision probability unchanged; the search flagged new bests only beyond `1e-15`, and final selection re-evaluated the top distinct matrices exactly.

## Files

- Root: `README.md`, `submission.json`, `scripts/`.
- `scripts/`: `n21_lib.py`, `tensor_lib.py`, `search_util.py`, `p73_lib.py`, `p74_lib.py`, `order_eval.cpp`, `liborder_eval.dylib`, `00_selftest_p74.py`, `01_verify_baseline_p74.py`, `02_run_all.sh`, `02b_presweep_p74.py`, `03_search_p74.py`, `04_validate_candidate_p74.py`, `05_finalize_p74.py`, `06_write_docs_p74.py`.
- `outputs/`: `00_selftest.json`, `01_baseline_verification.json` (+ `.log`), `02b_presweep.json`, `04_candidate_validation.json` (+ `.log`), `final_summary.json`, `final_best_candidate.json`, `final_best_rows.txt`, `final_counts.txt`, `final_search_table.json`, `archive_top.json`, `final/` (concise copies: counts, best rows, summary, best candidate, validation, search table, archive top), `states/state_*.json`, `queue/*.jsonl`, `history/*.jsonl`, `logs/*.log`.

## Caveats

- Finite multi-start stochastic search (~7 min wall, 9 workers) is **not** a proof of global optimality and gives no all-n statement; the corridor `3.2588407547461085 <= Theta(C7) <= 3.3176672073940954` is unchanged. No `R_phi <= 0` candidate; no unconditional Theta claim.
- The C++ order evaluator is used only for search ranking (it differs from the Python/NumPy `stats_from_D` value by ~1e-11 to 3e-13 on the baseline due to float accumulation order). Every recorded candidate and every new best is evaluated with the Python exact `stats_from_D` path; final selection recomputes from rows.
- Exhaustive coverage statement: the 12 low-count columns of the ordered record (feasible replacement counts 2, 6, 8, 14, 28, 28, 98, 392, 588, 686, 2058, 2058) were fully enumerated across the main `colfull1/2` workers plus post-phase tails (one no-op v=0 per column skipped; 5954 nonzero feasible replacements exactly evaluated). The remaining 9 high-count columns (33614..235298 feasible replacements each) were searched only by sampling in `colsa1/colsa2/colorder1/anneal1`, not exhaustively. Finite search is not a proof of optimality over all rank-7 hitting codes.
- `anneal1` crashed early on a pre-commit key bug in the wide-kick branch, was fixed and relaunched for 300 s; the per-worker table shows the relaunched run.

