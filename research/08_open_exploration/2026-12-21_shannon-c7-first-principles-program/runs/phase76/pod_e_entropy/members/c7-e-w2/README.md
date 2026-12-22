# c7-pod-e/p76-w2 -- Phase 76 independent baseline verification + deep multi-start order/structural search on n21 D7633

**Member:** `c7-pod-e/p76-w2` (parent `c7-pod-e`; pod `pod_e_entropy`; timeline tree `tree-6be26c8968d658d3`; task `solve-phase76`, team board full so no separate task id).
**Write scope:** only `runs/phase76/pod_e_entropy/members/c7-e-w2/`.
**Pinned Python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
**Status:** completed finite multi-start search + exact independent validations. NOT a global-optimality or all-n proof; corridor unchanged; no `R_phi <= 0`; EOH out of scope.

## Headline

- **Starting record (PHASE76_BRIEF) independently verified exactly, 38/38 PASS:** n21 D7633, rank **7**, pivots **[0,1,2,3,4,5,13]**, staged + independent int16 brute + zero-shared w3 brute hitting **bad 0 / 823542**, MITM D **7633** equal to independent 3^14 free-variable enumeration and zero-shared w3 MITM, `R_phi = 0.9606797317418057`, `R2 = 0.6198393001165323`, `R_J = 0.43623425454101294`, `R_full = -0.4941434901343822`, `Z = 7.832192218161073`, `E_a = 7.539485984017253`, `C_full = 0.01934003706397179`.
- **NEW VERIFIED BEST found by this member (pure coordinate-order chain on the same D7633 code):**
  `R_phi = 0.9594114929005704` (delta **-0.0012682388412353** vs brief; -0.001268238841 from Decimal70 brief value), `R2 = 0.6098371161027778` (also improves vs brief by **-0.0100021840137545**), `R_J = 0.43527607750535324`, `R_full = -0.4941434901343831`, `D = 7633`, rank **7**, pivots **[0,1,2,3,4,5,10]**, hitting **bad 0 / 823542**.
  Decimal80: `R_phi = 0.9594114929005699532261769820302845518244489518622456092255690806293326`, `R2 = 0.6098371161027770613033066887729689113298733734142456776913279612406560`.
- **Independent exact validation of the new best: 31/31 PASS** (`outputs/validation_newbest_0.9594114929005704.json`), including zero-shared Phase73 w3 `own_lib` checks (RREF, projective/brute hitting, independent MITM D set+weights, trie float and Decimal80), tensor_lib numpy/scalar paths, and C++ `FastOrderEval` identity.
- **Record chain:** brief ordered record `.9606797317418057` -> own order1 5 s full-descent smoke `.9606689382631011` -> wave1 deep order/anneal/evolution search **`.9594114929005704`**. Wave2 (380 s, 12 workers seeded from the new best) found no further improvement. Peer `c7-e-w1` states independently reached the same `.9594114929005704` (its `.9594114929005713` is the same value up to float summation order); my peer poller exact-evaluated it to `.9594114929005704` as well.
- **Strict local optimality of the best order:** all 820 wide order neighbours (210 swaps + 420 insertions + 190 reversals) of the best ordered code are non-improving; no widening/ILS/SA/evolution/beam worker escaped the basin.
- No `R_phi <= 0`; no negative R2; finite search only.

## Baseline verification (`scripts/01_verify_baseline_p76.py` -> `outputs/01_baseline_verification.json`)

**38/38 PASS, `all_pass=True`.** Input = PHASE76_BRIEF rows:

```
[1, 0, 0, 0, 0, 0, 0, 1, 0, 0, 4, 0, 2, 0, 1, 5, 0, 0, 0, 3, 0]
[0, 1, 0, 0, 0, 0, 0, 3, 0, 0, 0, 0, 0, 0, 6, 0, 0, 0, 3, 2, 0]
[0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 3, 5, 0, 0, 0, 0, 5, 0, 0, 0]
[0, 0, 0, 1, 0, 0, 0, 0, 4, 3, 0, 4, 0, 0, 6, 0, 2, 0, 6, 0, 1]
[0, 0, 0, 0, 1, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 3, 0, 0, 2, 0, 0]
[0, 0, 0, 0, 0, 1, 0, 0, 2, 0, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 4]
[0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 5, 0, 0, 0, 3, 0, 0]
```

| quantity | verified value |
|---|---|
| rank / pivots | 7 / `[0,1,2,3,4,5,13]`, canonical RREF, pivot identity block |
| staged hitting | bad 0 |
| int16 brute hitting | **bad 0 / 823542** (nonzero codewords) |
| zero-shared w3 brute hitting | **bad 0 / 823542**; projective all 137257 lines covered |
| D (10+11 MITM) | **7633**, kernel membership, symbols {0,1,6}, weights = count_nonzero, distinct |
| D vs 3^14 free-variable enum | identical sets (symdiff 0) and identical weight map |
| D vs zero-shared w3 MITM | identical sets and weights |
| `R_phi` | `0.9606797317418057` (brief 0.9606797317418048 Decimal70 matches) |
| `R2` | `0.6198393001165323` |
| `R_J` / `R_full` | `0.43623425454101294` / `-0.4941434901343822` |
| `Z` / `E_a` / `target` / `C_full` | `7.832192218161073` / `7.539485984017253` / `4.43972136265206` / `0.01934003706397179` |
| independent stats paths | n21 fast vs tensor_lib numpy maxdiff 7.7e-14; vs scalar ref 1.6e-12; vs w3 trie 4.4e-14 |
| Decimal80 `R_phi` | `0.9606797317418040396411121408238187008414296847184380401800204474696411` (first ~60 digits match brief; brief Decimal70 tail differs at digit ~61 due to Decimal rounding of the same float64 value) |

## New best record exact validation (`scripts/06_validate_candidate.py`)

**31/31 PASS, `all_pass=True`** (`outputs/validation_newbest_0.9594114929005704.json`; log `outputs/logs/06_validate_wave1_best.log`).

```
[1, 0, 0, 0, 0, 0, 3, 0, 5, 0, 0, 5, 0, 0, 5, 0, 0, 4, 4, 1, 0]
[0, 1, 0, 0, 0, 0, 2, 0, 0, 0, 0, 0, 0, 0, 5, 0, 0, 0, 3, 3, 0]
[0, 0, 1, 0, 0, 0, 0, 0, 5, 0, 0, 0, 0, 5, 0, 0, 0, 0, 0, 0, 3]
[0, 0, 0, 1, 0, 0, 0, 4, 0, 3, 0, 0, 2, 0, 1, 0, 1, 0, 3, 0, 3]
[0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 3, 0, 0, 2, 2, 0, 0, 0, 0, 0]
[0, 0, 0, 0, 0, 1, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 4, 0, 0, 0, 5]
[0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 2, 0, 0, 0, 3, 0, 0]
```

| quantity | value |
|---|---|
| rank / pivots | **7** / `[0, 1, 2, 3, 4, 5, 10]` (canonical RREF, pivot identity) |
| hitting | staged 0; int16 brute **bad 0 / 823542**; zero-shared w3 brute bad 0 / 823542; projective lines all covered |
| D | **7633**; MITM == 3^14 enum (set + weights); == zero-shared w3 MITM |
| `R_phi` | **`0.9594114929005704`** |
| `R2` | **`0.6098371161027778`** |
| `R_J` | `0.43527607750535324` |
| `R_full` | `-0.4941434901343831` |
| `Z` / `E_a` / `target` / `C_full` | `7.832192218161072` / `7.5394859840172535` / `4.439721362652061` / `0.019340037063971794` |
| Decimal80 `R_phi` | `0.9594114929005699532261769820302845518244489518622456092255690806293326` |
| stats agreement | n21 vs tensor_lib numpy 3.4e-14; vs scalar ref 1.0e-12; vs w3 trie 5.6e-14 |
| C++ FastOrderEval identity | `0.9594114929007409` vs stats `0.9594114929005704` (diff 1.7e-13 = float summation order) |
| vs brief | delta `R_phi = -0.0012682388412353`, delta `R2 = -0.0100021840137545`; no `R_phi <= 0` |

## Record chain (all K files in `outputs/`)

| step | label | R_phi | R2 | D / pivots | evidence |
|---|---|---:|---:|---|---|
| 0 | brief ordered n21 D7633 | `0.9606797317418057` | `0.6198393001165323` | 7633 / `[0..5,13]` | `outputs/01_baseline_verification.json` 38/38 |
| 1 | own order1 full descent (5 s smoke, perm `[0,1,3,2,4,5,19,8,9,12,14,15,16,17,18,6,20,10,13,7,11]`) | `0.9606689382631011` | `0.6096324637484294` | 7633 / `[0..5,10]` | `outputs/validation_newbest_0.9606689382631011.json` 31/31; `00_record_step1_order_0.9606689382631011.json` |
| 2 | wave1 deep multi-start order/anneal/evolution (also reached independently by peer w1 and by my anneal order-polish) | **`0.9594114929005704`** | `0.6098371161027778` | 7633 / `[0..5,10]` | `outputs/validation_newbest_0.9594114929005704.json` 31/31; `00_newbest_candidate_0.9594114929005704.json` |
| 3 | wave2 (380 s, 12 workers) from step 2 | unchanged `0.9594114929005704` | — | — | `outputs/best_overall.json`; no new best in logs |

Step 1 had the lowest R2 observed (`.6096324637484294`) but higher R_phi than step 2; the final best is an **R_phi + R2 + R_J improvement vs the brief**, but a trade-off vs step 1 (R2 worse by 2.05e-4). Step 2 is a pure coordinate-order image of the same D7633 code (D/weight histogram invariant: Z, E_a, target, C_full unchanged). Decimal80 step 1: `0.9606689382631003213025944755726517756298363166501753385187403509228340`.

## Search design (reused phase74 w2/w1 evaluator stack)

- **Fast exact order evaluator:** compiled `scripts/order_eval.cpp` -> `scripts/liborder_eval.dylib` (C++, ctypes via copied `p74_lib.FastOrderEval`, ~2.2 ms/eval per process), cross-checked to the Python `p74_order.FastOrder` on 5 permutations (maxdiff 3.0e-13) and exact stats (1.7e-13). Exact order->record conversion via RREF + `buildD_fast` + `stats_from_D`.
- **Order workers (`scripts/03_search_p76.py` adapted from phase74 w1; `scripts/02_order_mix.py` adapted from phase74 w2):**
  `order1` ILS with full descent (210 swaps + 420 insertions per sweep), `order2` long SA chains (swap/insertion/reversal/block moves, temperature 1e-3..3e-2), `o_anneal`/`o_ils`/`o_evo`/`o_beam` from phase74 w2 (SA with reheat, adjacent->wide ILS, population memetic crossover, beam over subset chains widths 120/260/480/800 with noise).
- **Structural workers (`scripts/03_search_p76.py`):** `anneal1/2`, `annealorder1`, `colsa1`, `colorder1`: hitting-safe single/multi-entry edits, row sparse adds, rank-1 sparse lifts `K <- K + u w^T`, column shears, feasible single-column replacements (`OverlayFast` incremental exact 823542-codeword hit counts, corrected feasible structure where needed), greedy bad-count repairs, archive crossover + re-RREF, and C++ adjacent/wide order polish of near-best structural candidates.
- **Exhaustive sweeps on the new best (`scripts/08_single_sweep.py`, `scripts/09_colfull.py`):** exact `near_bad_sets` / `column_replace_bad` screening; evaluated every hitting candidate exactly; promising ones order-polished.
- **Peer order optimiser (`scripts/05_peer_order.py`):** wide descent + 4 s ILS per polled candidate (40 candidates processed, 0 improvements; candidates were already at the local order optimum).
- **Peer poller (`scripts/04_peer_poll.py`, two runs):** read-only scan of `c7-e-w1`, `c7-e-w3`, `c7-e-w5`, `c7-pod-e`, `pod_s_spectral`, `pod_v_verify` outputs; exact-evaluated new matrices; saw **1174** distinct peer matrices (775 in run1, 337 new in run2); best peer = **`0.9594114929005704`** (same as own best; peer w1 `.9594114929005713` float-summation variant), no peer candidate below it.
- **Checkpointing:** all workers atomic-checkpoint states every 3-8 s to `outputs/states/`; queues/history appended per exact record.

## Counts (both waves + exhaustive sweeps; worker counters summed)

- **Workers:** wave1 = 8 concurrent 360 s (order ILS/SA/anneal/evolution/beam + structural anneal/column-order); wave2 = 12 concurrent 380 s (order ILS/SA + structural anneal/column SA + exhaustive single/shear sweep + peer order + 4 exhaustive colfull workers).
- **Order-space evaluations:** **587,921** total (`519,432` in surviving states/sweeps + `68,489` from overwritten wave1 order1 state recorded in `outputs/wave1_counts_recorded.json`).
- **Structural proposals:** **16,189** (including 2,847 single/shear sweep proposals and 3,952 exhaustive feasible column replacements).
- **Exact feasible structural evals:** **4,642** from anneal/colsa/colorder states + **5,321** sweep/colfull feasible candidates (sweep 1,369 + colfull 3,952).
- **Chains:** 47; **crossover:** 27; **repairs attempted:** 1193 (ok 14); **accepted structural SA moves:** 114; **order restarts:** 80.
- **Beam expansions:** **1,310,192** over 252 levels (beam produced no order below the best; its raw terminal best at wide width stayed worse than identity due to partial-cost pruning).
- **Peer imports (own queues):** 165; internal order improvements counted: 8,840.
- **Archive/collector:** `outputs/best_overall.json`: 11,571 records collected, 9,416 unique RREF codes, top 112 re-evaluated exactly (0 failures), best exact = `0.9594114929005704`.

### Per-worker states (`outputs/worker_summary.json` + recorded wave1 order1)

| worker/state | role | elapsed_s | best R_phi | order evals | proposals | feasible evals | beam exp |
|---|---|---:|---:|---:|---:|---:|---:|
| state_order1.json (wave1, overwritten later) | order1 (wave1) | 360.73 | `0.9594114929005704` | 68489 | 0 | 1 | 0 |
| order_o_anneal.json | anneal | 360.94 | `0.9594114929007445` | 66594 | 0 | 0 | 0 |
| order_o_beam.json | beam | 360.5 | `0.9606689382631011` | 7 | 0 | 0 | 563928 |
| order_o_beam2.json | beam | 380.31 | `0.9594114929005704` | 8 | 0 | 0 | 746264 |
| order_o_evo.json | evo | 360.27 | `0.9594114929007445` | 67565 | 0 | 0 | 0 |
| order_o_ils.json | ils | 360.04 | `0.9594114929007445` | 69844 | 0 | 0 | 0 |
| order_o_ils2.json | ils | 380.1 | `0.95941149290074` | 90214 | 0 | 0 | 0 |
| state_anneal1.json | anneal1 | 360.05 | `0.9594114929005704` | 448 | 1650 | 633 | 0 |
| state_anneal2.json | anneal2 | 360.08 | `0.9594114929005704` | 389 | 1643 | 620 | 0 |
| state_annealorder1.json | annealorder1 | 380.03 | `0.9594114929005704` | 434 | 2128 | 840 | 0 |
| state_colorder1.json | colorder1 | 360.01 | `0.9594114929005704` | 1810 | 1673 | 1085 | 0 |
| state_colsa1.json | colsa1 | 380.06 | `0.9594114929005704` | 0 | 2296 | 1460 | 0 |
| state_order1.json | order1 | 380.88 | `0.9594114929005704` | 88876 | 0 | 1 | 0 |
| state_order2.json | order2 | 380.05 | `0.9594114929005704` | 85144 | 0 | 2 | 0 |

### Exhaustive sweeps / special workers

| sweep | elapsed_s | proposals | feasible/exact-eval | order evals | improved | coverage |
|---|---:|---:|---:|---:|---:|---|
| single+shear sweep (08) | 380.91 | 2847 | 1369 | 40416 | 0 | single complete 882/882; shear partial 1965/2520 |
| peer-order optimiser over 40 polled candidates (05) | 237.82 | 40 cands | - | - | 0 | all top candidates already at best local order |
| colfull cf0 | 380.12 | 1269 | 1269 | 0 | 0 | 0:1269/2057(partial) |
| colfull cf8 | 380.13 | 1282 | 1282 | 21 | 0 | 8:1282/2057(partial) |
| colfull cfB | 380.08 | 1224 | 1224 | 1684 | 0 | 2:587/587(done), 17:637/685(partial) |
| colfull cfSmall | 144.96 | 177 | 177 | 5978 | 0 | 20:97/97(done), 7:27/27(done), 5:27/27(done), 16:13/13(done), 3:7/7(done), 12:5/5(done), 9:1/1(done) |

Exhaustive coverage reached: single-entry edit sweep **complete (882/882 proposals)**; column-shear sweep **1,965/2,520** (remaining 555 not reached before deadline); colfull **8/21 columns complete** (9,12,3,16,5,7,20 + col2 = 587/587): tested 3,952/5,954 feasible column replacements (66.4%), partial on col0 1269/2057, col8 1282/2057, col17 637/685. No improvement found in any sweep.

## Exact conclusions

- The brief's current ordered n21 D7633 record is verified exactly: `.9606797317418057`, rank7, piv `[0,1,2,3,4,5,13]`, bad 0/823542, D 7633.
- The new exact best is **`R_phi = 0.9594114929005704`** with `R2 = 0.6098371161027778`, `D = 7633`, rank 7, piv `[0,1,2,3,4,5,10]`, hitting bad 0/823542 — strictly below the brief baseline by `-0.001268238841`.
- Pure coordinate reordering of the same D7633 code (steps 1-2) accounts for the entire improvement; structural edits/lifts explored in waves 1-2 and the exhaustive sweeps produced no improvement. This is a finite stochastic search result, not a global optimum or all-n statement.
- No `R_phi <= 0`; no negative R2; the corridor `3.2588407547461085 <= Theta(C7) <= 3.3176672073940954` is unchanged.

## Reproduce

```bash
cd runs/phase76/pod_e_entropy/members/c7-e-w2
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
$PY -B -W error scripts/01_verify_baseline_p76.py                       # 38/38 PASS
$PY -B -W error scripts/06_validate_candidate.py    --candidate outputs/00_newbest_candidate_0.9594114929005704.json    --out outputs/validation_newbest_0.9594114929005704.json              # 31/31 PASS
$PY -B -W error scripts/07_collect_best.py --filter 0.9605              # best_overall.json
bash scripts/02_run_wave1.sh 360   # deep multi-start wave1 from brief record
bash scripts/02_run_wave2.sh 380   # wave2 from new best .9594114929005704
```

## Files

- `scripts/`: copied Phase74 w2/w1 stack (`n21_lib.py`, `tensor_lib.py`, `p73_lib.py`, `p74_lib.py`, `p74_order.py`, `p74_search_util.py`, `search_util.py`, `p76_lib.py` with current record constants, `order_eval.cpp` + compiled `liborder_eval.dylib`, `audit/{own_lib,hit_lib,mitm_lib,baseline}.py` zero-shared w3 library) and Phase76 scripts `01_verify_baseline_p76.py`, `02_order_mix.py`, `02_run_wave1.sh`, `02_run_wave2.sh`, `03_search_p76.py`, `04_peer_poll.py`, `05_peer_order.py`, `06_validate_candidate.py`, `07_collect_best.py`, `08_single_sweep.py`, `09_colfull.py`, `10_write_docs.py`.
- `outputs/`: `01_baseline_verification.json`, `validation_newbest_0.9594114929005704.json`, `validation_newbest_0.9606689382631011.json`, `best_overall.json`, `top_candidates.json`, `worker_summary.json`, `wave1_counts_recorded.json`, `single_sweep_results.json`, `peer_order_results.json`, `colfull_cf0.json`, `colfull_cf8.json`, `colfull_cfB.json`, `colfull_cfSmall.json`, `peer_poll/` (candidates.jsonl, top_candidates.json, best_peer_candidate.json, poll_status.json), `queue/` (all exact candidate records), `history/`, `states/`, `logs/`, `smoke_pre/` (smoke run provenance), candidate K JSONs `00_*.json`.
- `submission.json`: machine-readable summary.

## Caveats

- Finite stochastic search under heavy shared-machine load (load average > 80 during runs); no global optimality claim, no all-n claim.
- Worker counts are summed from atomic state counters; the wave1 `order1` state file was overwritten by the wave2 worker of the same role, so its counts (68,489 order evals, 1 feasible exact record) are taken from the post-wave1 collector snapshot (`outputs/wave1_counts_recorded.json`).
- Float64 summation order causes ~1e-13 differences between the C++ fast order evaluator, `stats_from_D`, tensor_lib and w3 trie; all record comparisons use exact `stats_from_D` values and the independent validation.
- `R_full` is order-invariant (same value within 1e-15) as expected for a pure coordinate permutation; R2 is not monotone with R_phi (step 1 has lower R2 but higher R_phi).
- The exhaustive single-entry sweep is complete; shear and colfull sweeps are partially incomplete (exact coverage listed above). Deadlines were search-budget cutoffs, not mathematical obstructions.
