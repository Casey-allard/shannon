# c7-pod-e/p76-w1 -- Phase76 deep multi-start search from the n21 D7633 record

**Member:** `c7-pod-e/p76-w1` (parent `c7-pod-e`; pod `pod_e_entropy`; timeline tree `tree-6be26c8968d658d3`, task `solve-phase76`). **Write scope:** only `runs/phase76/pod_e_entropy/members/c7-e-w1/`. **Pinned Python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

**Status:** completed two-wave deep multi-start search (7 workers x 300 s wave 1 + 6 workers x 240/200/180 s wave 2, ~10 min wall total) from the current n21 D7633 record. **NEW EXACT BEST FOUND AND VALIDATED:** `R_phi = 0.9594114929005704` (Decimal70 `0.959411492900569953226176982...`), `R2 = 0.6098371161027778`, `R_J = 0.43516182021390915`, `R_full = -0.4941434901343831`, `D = 7633`, rank **7**, pivots `[0, 1, 2, 3, 4, 5, 13]`, hitting **bad 0 / 823542**. This is **below** the starting baseline threshold `.9606797317418048` by `.001268238841234` (exact Decimal difference `.0012682388412340864...`). It strictly improves `R_phi`, `R2` and `R_J` over the D7633 baseline (identical invariants `Z, E_a, target, C_full, R_full`), remains **positive** and far above n9 `.429682791149`; no `R_phi <= 0`, no negative `R2`. Finite search, not a global proof; corridor unchanged.

## Headline

- **Baseline verified exactly first, 34/34 PASS** (`outputs/01_baseline_verification.json`): brief rows parsed from `PHASE76_BRIEF.md`; RREF rank 7, pivots `[0,1,2,3,4,5,13]`; staged hitting bad 0; independent int16 brute **0 / 823542**; D = **7633** by `buildD_fast`, `n21_lib.buildD`, and independent `own_lib.mitm_D` (set + weights equal), plus `3^14` free-variable enumeration set equality; four stats paths agree (`stats_from_D` vs `tensor_lib.trie_stats_np` maxdiff 7.6e-14, vs scalar ref 1.6e-12, vs `own_lib.trie_float` 4.4e-14). Float `R_phi` from `stats_from_D` is `0.9606797317418057` (summation order); independent Decimal80 gives `0.9606797317418040396411121408238187008414296847184380401800204474696411`, matching the brief's 70-digit value.
- **New exact record (`final_best_candidate.json` / `outputs/final/`):**

| quantity | baseline D7633 | NEW BEST | change |
|---|---|---|---|
| R_phi (stats_from_D float) | `0.9606797317418057` | `0.9594114929005704` | `-1.268239e-03` |
| R_phi (vs printed threshold .9606797317418048) | `0.9606797317418048` | `0.9594114929005704` | `-1.268239e-03` |
| R_phi Decimal70 | `0.9606797317418040396411121408238187008414296847184380401800204474696411` | `0.9594114929005699532261769820302845518244489518622456092255690806293326` | baseline - best = `0.001268238841234086414935158794` |
| R2 float | `0.6198393001165323` | `0.6098371161027778` | `-1.000218e-02` |
| R2 Decimal70 | `0.6198393001165309146252258950263103994918347046065920806508915757226134` | `0.6098371161027770613033066887729689113298733734142456776913279612406560` | baseline - best = `0.01000218401375385332191920625` |
| R_J float | `0.43623425454101294` | `0.43516182021390915` | `-1.072434e-03` |
| R_J Decimal70 | `0.4362342545410102873146360035487770057942977436776540639812907670977472` | `0.4351618202139078870858568232845341741568965509444297694683846198634947` | baseline - best = `0.001072434327102400228779180264` |
| R_full Decimal70 (invariant) | `-0.4941434901343840355913279908785786112092986367853595220338324160978515` | `-0.4941434901343840355913279908785786112092986367853595220338324160978515` | `0E-70` |
| D / pivots / rank / hit bad | 7633 / [0..5,13] / 7 / 0 of 823542 | 7633 / [0..5,13] / 7 / 0 of 823542 | invariant |
| Z / E_a / target / C_full | `7.832192218161073` / `7.539485984017253` / `4.43972136265206` / `0.01934003706397179` | same (exact invariants) | invariant |

Best rows (canonical RREF, `outputs/final/best_rows.txt`):
```
[1, 0, 0, 0, 0, 0, 3, 0, 2, 0, 4, 1, 5, 0, 1, 0, 0, 0, 0, 0, 0]
[0, 1, 0, 0, 0, 0, 2, 0, 0, 0, 0, 3, 0, 0, 6, 0, 0, 3, 0, 0, 0]
[0, 0, 1, 0, 0, 0, 0, 0, 2, 0, 0, 0, 0, 0, 0, 0, 2, 0, 0, 0, 4]
[0, 0, 0, 1, 0, 0, 0, 4, 0, 3, 0, 0, 0, 0, 2, 5, 0, 3, 0, 1, 4]
[0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 3, 0, 0, 0, 0, 2, 2, 0, 0]
[0, 0, 0, 0, 0, 1, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 4, 2]
[0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 5, 0, 0, 3, 0, 0, 0]
```

## Provenance and search chain

- Wave 1 `order1` (seed 761001) found the improvement at **02:03:58** (~27 s after launch): a coordinate order of the baseline D7633 kernel, `perm = [0,1,2,3,4,5,19,8,12,9,10,7,15,13,14,16,17,18,6,20,11]`, exact `R_phi = 0.9594114929005713`, `R2 = 0.6098371161027787`, D 7633. `order2` (02:04:04) and `order3` (02:04:06) independently reached the same value; `orderpeer_w2` (wave 2, started from polled peer w2 best `.9606689382631011`) also reached `0.9594114929005713` at 02:09:09.
- The final validated canonical RREF representative was archived in `outputs/queue/annealorder1.jsonl` at 02:06:38 with float `R_phi = 0.9594114929005704`; all 25 top exact recomputations cluster at the same rounded stats (R_phi `0.9594114929005704`, R2 `0.6098371161027778-...7787`, D 7633; tiny 1e-15 differences are float summation/representative order). `presweep2` around the wave-1 best (exhaustive 882 single-entry edits, 105 scale flips, 2520 column shears; 1699 hitting candidates evaluated exactly) found **no** value below `0.9594114929005704`. The baseline presweep found only a 1e-15-lower float representative `.9606797317418039` (single-entry and scale complete; shear scan reached 2450/2520 when its 300 s deadline hit).
- Peer lift: Phase76 Pod E w2's polled best `.9606689382631011` (pivots `[0..5,10]`, R2 `.6096324637484294`) was ingested read-only via `scripts/00_ingest_peers.py` and order-optimized by `orderpeer_w2` (63,030 order evals), converging to the same new record value `.9594114929005713` (float) / `.9594114929005704` canonical.

## Search architecture

- Copied/adapted the Phase74 w1 `p74_lib` engine (C++ `order_eval` `FastOrderEval`, exact `OverlayFast` incremental hitting, `Archive`, `QueueWriter`, `buildD_fast`) and Phase74 w2 `p74_order` / `p74_search_util`; constants/seeds changed to the Phase76 D7633 baseline.
- Wave 1 (`scripts/02_run_all.sh`, 7 workers x 300 s, 02:03:29-02:08:31): `order1` ILS full descent (all 210 swaps + 420 insertions), `order2` long SA chains, `order3` hybrid SA/descent, `annealorder1` wide structural SA with exact overlay moves (single-entry, row sparse, rank-1 lifts, shears, feasible columns, wide kicks + greedy repair, archive crossover) plus order polish, `colorder1`/`colsa1` column-replacement SA walks with/without order polish, `presweep` exhaustive single-entry/scale/shear scan of the baseline. Every worker checkpointed atomic state every ~6-8 s and appended every exact feasible evaluation to `outputs/queue/<role>.jsonl`.
- Wave 2 (`scripts/02b_run_wave2.sh`, 6 workers, 02:08:51-02:14:00): `order4` hybrid multi-start on baseline + peer archive, `orderpeer_w2` dedicated order optimization (`scripts/07_order_candidate.py`) of the polled w2 candidate, `annealorder2`/`colorder2`/`colsa2` structural SA with order polish, and `presweep2` exhaustive 882+105+2520 small-neighbour sweep around the wave-1 best (completed fully, 1699 hitting candidates exact, no improvement).
- Role table (from `outputs/final_search_table.json`):

| role | seed | budget_s | elapsed_s | complete | feasible_evals | order_evals | best_R_phi | best_D |
|---|---:|---:|---:|---|---:|---:|---|---:|
| annealorder1 | 764004 | 300.0 | 300.53 | True | 518 | 1054 | `0.9594114929005713` | 7633 |
| annealorder2 | 772005 | 180.0 | 180.32 | True | 289 | 229 | `0.9594114929005713` | 7633 |
| colorder1 | 765005 | 300.0 | 300.15 | True | 880 | 1490 | `0.9594114929005713` | 7633 |
| colorder2 | 773006 | 180.0 | 180.24 | True | 480 | 0 | `0.9594114929005713` | 7633 |
| colsa1 | 766006 | 300.0 | 300.41 | True | 914 | 0 | `0.9594114929005713` | 7633 |
| colsa2 | 774007 | 180.0 | 180.3 | True | 460 | 0 | `0.9594114929005713` | 7633 |
| order1 | 761001 | 300.0 | 300.33 | True | 2 | 56096 | `0.9594114929005713` | 7633 |
| order2 | 762002 | 300.0 | 300.3 | True | 1 | 53772 | `0.9594114929005713` | 7633 |
| order3 | 763003 | 300.0 | 301.02 | True | 2 | 55133 | `0.9594114929005713` | 7633 |
| order4 | 771004 | 200.0 | 200.57 | True | 4 | 53703 | `0.9594114929005713` | 7633 |
| orderpeer_w2 | 775008 | 240.0 | 240.47 | True | 0 | 63030 | `0.9594114929005713` | 7633 |

- Aggregate counts: **284,507 order evals** (7 order workers incl. orderpeer_w2), **3,550 state-aggregated feasible structural evals** plus **1,686 + 1,699 = 3,385 presweep exact evals**; **7,031 queue lines**; **4,776 distinct merged stored records**; top 250 re-evaluated exactly in finalize with **0 failures**. State aggregate: `{"accepted": 172, "best_hitting_checks": 6, "chains": 26, "crossover": 9, "feasible_evals": 3550, "improved": 15, "improvements": 74, "order_evals": 284507, "order_restarts": 49, "peer_imports": 471, "proposals": 5655, "rejected": 2132, "repair_failed": 424, "repair_ok": 7, "repairs": 431}`.

## Exact validation of the final candidate

- `scripts/04_validate_candidate_p74.py` on `outputs/final_best_candidate.json`: **19/19 PASS**, `all_pass=True`. Includes RREF rank 7, staged hitting bad 0, full int16 brute hitting **0 / 823542**, MITM D vs independent `3^14` free-variable enumeration (7633 = 7633, symdiff 0, weights equal), stats cross-check against `tensor_lib` np/scalar tries, and Decimal80 recomputation.
- Independent zero-shared-code crosscheck (`scripts/04b_independent_crosscheck_p76.py`, copied Phase73 w3 `own_lib`): **9/9 PASS**, `own_lib` RREF/hitting brute/projective, MITM D set+weights equal, float trie maxdiff 5.8e-14, Decimal80 R_phi and R2 agree.
- Exact decimal values (70 significant digits from `own_lib.trie_decimal`):
  - `R_phi = 0.9594114929005699532261769820302845518244489518622456092255690806293326`
  - `R2    = 0.6098371161027770613033066887729689113298733734142456776913279612406560`
  - `R_J   = 0.4351618202139078870858568232845341741568965509444297694683846198634947`
  - `R_full= -0.4941434901343840355913279908785786112092986367853595220338324160978515`
  - `R_phi` baseline Decimal70 = `0.9606797317418040396411121408238187008414296847184380401800204474696411`; exact Decimal improvement = `0.001268238841234086414935158794`.
- Library selftest (`scripts/00_selftest_p74.py`, adapted to D7633): **17/17 PASS**; fast C++ order evaluator vs Python maxdiff 3.9e-13; OverlayFast newbad exact 30/30; commit-state exact.

## Comparison with earlier records

- vs the starting D7633 baseline: changes `R_phi` by `-1.2682388412352807e-03` (negative = improvement; exact Decimal improvement `0.001268238841234086414935158794`), `R2` by `-1.0002184013754523e-02` (Decimal `0.01000218401375385332191920625`), `R_J` by `-1.0724343271037995e-03` (Decimal `0.001072434327102400228779180264`); `D`, `Z`, `E_a`, `target`, `C_full`, `R_full` are exact invariants of a coordinate-order change and stay equal.
- vs the Phase74 ordered D7317 record (`R_phi .9677050396321487`, `R2 .6110491316828526`, `R_J .44878989372064737`, `R_full -.41908259929045055`, `E_a 7.405797397545264`, `target 4.36099715326157`): new best improves `R_phi`, `R2`, `R_J`, `R_full`, `C_full`, but `E_a`/`target` remain worse because D grew 7317 -> 7633 (as for the D7633 baseline), so this is not full Pareto in every relaxation.
- `R_phi <= 0` is **False**; `R2 <= 0` is **False**; `R_phi` remains positive `.9594...` far above n9 `.429682791149`. No counterexample, no all-n theorem; corridor unchanged `3.2588407547461085 <= Theta(C7) <= 3.3176672073940954`; EOH out of scope.

## Files

- `README.md`, `submission.json`, `scripts/`.
- `outputs/final/`: `summary.json` (concise), `best_candidate.json`, `best_rows.txt`, `counts.txt`, `baseline_verification.json`, `validation.json`, `crosscheck.json`, `selftest.json`, `presweep_baseline.json`, `presweep_wave1_best.json`, `search_table.json`, `archive_top.json`, `summary_full.json`, logs.
- `outputs/`: `01_baseline_verification.json`, `00_selftest.json`, `04_candidate_validation.json`, `04_independent_crosscheck.json`, `final_summary.json`, `final_best_candidate.json`, `final_best_rows.txt`, `final_counts.txt`, `final_search_table.json`, `archive_top.json`, `02b_presweep.json`, `02b_presweep2.json`, `wave1_best_candidate.json`, `seed_D7633.json`, `states/`, `queue/`, `history/`, `logs/`.
- `scripts/`: `n21_lib.py`, `tensor_lib.py`, `search_util.py`, `p73_lib.py`, `p74_lib.py`, `p74_order.py`, `p74_search_util.py`, `order_eval.cpp`, `liborder_eval.dylib`, `audit/` (copied Phase73 w3 `own_lib`, `hit_lib`, `mitm_lib`, `baseline.py`), `00_selftest_p74.py`, `00_extract_best.py`, `00_ingest_peers.py`, `01_verify_baseline.py`, `02_run_all.sh`, `02b_presweep_p76.py`, `02b_run_wave2.sh`, `03_search_p74.py`, `04_validate_candidate_p74.py`, `04b_independent_crosscheck_p76.py`, `05_finalize_p74.py`, `06_write_docs_p76.py`, `07_order_candidate.py`.

## Caveats

- Finite stochastic multi-start search + exhaustive small-neighbourhood sweeps are **not** a proof of global optimality. The exhaustive part covers only single-entry edits, column scale flips and single column shears around the two seeds; no claim is made over all rank-7 hitting codes.
- Wave-2 first launch of the four search roles aborted at their first peer poll because the freshly ingested peer pool lacked compact() fields (`R_J` etc.); `00_ingest_peers.py` was fixed to keep/fill complete records and the roles were relaunched (`order4` ran 200 s; `annealorder2`, `colorder2`, `colsa2` ran 180 s; `orderpeer_w2` and `presweep2` ran the full 240 s). All final states/logs/queues are from the successful relaunch.
- The new best is mathematically a coordinate/order improvement of the same D7633 kernel (R_phi/R2/R_J change; invariants identical). It is a strict improvement over the D7633 baseline on those three functionals; no `R_phi<=0`, no `Theta` claim, EOH out of scope.
