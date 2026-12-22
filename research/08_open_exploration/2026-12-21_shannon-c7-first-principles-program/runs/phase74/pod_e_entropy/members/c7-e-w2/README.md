# c7-pod-e/p74-w2 — Phase 74 independent verification + deep multi-start order/structural search

**Member:** `c7-pod-e/p74-w2` (parent `c7-pod-e`; pod `pod_e_entropy`; timeline tree `tree-6be26c8968d658d3`). 
**Write scope:** only `runs/phase74/pod_e_entropy/members/c7-e-w2/`. **Pinned Python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. 
**Status:** finite multi-worker search + exact validations; NOT a global-optimality proof; corridor unchanged; no R_phi <= 0; no all-n / unconditional Theta claim.

## Headline

- **NEW VERIFIED BEST found by this member (`struct_improved_D7633`):** `R_phi = 0.9606797317418057`, `R2 = 0.6198393001165323`, `R_J = 0.43623425454101294`, `R_full = -0.4941434901343822`, `D = 7633`, rank **7**, **hit_bad 0 / 823542**, pivots `[0, 1, 2, 3, 4, 5, 13]`. Provenance: own single-entry edit of order-improved D7633 candidate -> new best.
- **vs starting ordered record `.9677050396321487`:** delta `R_phi = -0.007025307890343` (improved = True). **vs polled peer D7633 natural `.9644766238689861`:** delta `-0.003796892127180`.
- **Starting baseline independently verified exactly (16/16 checks):** brief ordered n21 D7317 rows, rank 7, pivots `[0,1,2,3,5,8,12]`, RREF, staged hitting bad 0, independent int16 brute hitting **bad 0 / 823542**, MITM `D = 7317`, independent 3^14 free-variable enumeration gives the identical D set and weight map, `R_phi = 0.9677050396321487` (float stats), `R2 = 0.6110491316828526`, Decimal80 `R_phi = 0.9677050396321498135101093863902315231253010962773451908963812690806520`. See `outputs/01_baseline_verification.json`.
- **Relation to Phase73 peer record:** the brief matrix is RREF and differs from `RREF(PEER_K)` (Phase73 order `[0,2,3,1,5,4,6..20]` of original D7317) only at entry `(5,11)`: peer `1` vs brief `6`; both are rank-7 hitting D=7317 codes. The brief matrix equals Phase73 w2 `final_best_candidate.json` (single-entry edit (5,11): 1->6).
- **Peers polled:** Pod S w1 (phase74) found a D7633 code at `R_phi = 0.9644766238689924` (natural order); this member independently validated it (`outputs/02_peer_D7633_validation.json`, 11/11 with `--skip-enum`; stats `R_phi=0.9644766238689861`, `R2=0.6224871091423445`, `D=7633`). Starting from that code, **our own FastOrder wide order descent** found the new best `.9609930033974079`; then **our own exhaustive single-entry scan** on that code found the current best `.9606797317418057` (entry `(3,5) += 3`).
- **Own order-only search from the starting ordered baseline and Phase73 peer ordered code:** 8 workers in wave 1 (`ils/sa/evo/beam`; see counts below) found **no order improving the starting ordered record** (baseline is a strict swap/insertion/reversal local optimum, consistent with peer w5 audit). Order optimization only paid off after polled peer D7633 seed (wide descent .9644766 -> .9609930).
- **Own structural searches** (exhaustive single-entry edits; corrected feasible column replacements; sparse rank-1 lifts) from baseline and from intermediate codes: aggregate counts below; from the new best code the single-entry scan found `.9606797317418057`; no R_phi <= 0 found.

## Baseline verification (`scripts/01_verify_baseline.py` -> `outputs/01_baseline_verification.json`)

- checks: **16/16 PASS** (`all_pass=True`).
- staged hitting bad 0; independent int16 brute bad **0 / 823542**; D MITM 7317 == independent free-variable enumeration 7317 (symdiff 0, weights identical); `stats_from_D` vs `tensor_lib.trie_stats_np` maxdiff <= 5.6e-14; vs scalar trie <= 1.4e-12; all brief floats matched exactly (maxdiff 0.0).
- Decimal80: `R_phi = 0.9606797317418040396411121408238187008414296847184380401800204474696411` for the best; baseline Decimal80 in `01_baseline_verification.json`.

## Best record (`outputs/final_summary.json` -> `best_overall`)

```
[1, 0, 0, 0, 0, 0, 0, 1, 0, 0, 4, 0, 2, 0, 1, 5, 0, 0, 0, 3, 0]
[0, 1, 0, 0, 0, 0, 0, 3, 0, 0, 0, 0, 0, 0, 6, 0, 0, 0, 3, 2, 0]
[0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 3, 5, 0, 0, 0, 0, 5, 0, 0, 0]
[0, 0, 0, 1, 0, 0, 0, 0, 4, 3, 0, 4, 0, 0, 6, 0, 2, 0, 6, 0, 1]
[0, 0, 0, 0, 1, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 3, 0, 0, 2, 0, 0]
[0, 0, 0, 0, 0, 1, 0, 0, 2, 0, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 4]
[0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 5, 0, 0, 0, 3, 0, 0]
```

- `R_phi = 0.9606797317418057`, `R2 = 0.6198393001165323`, `R_J = 0.43623425454101294`, `R_full = -0.4941434901343822`, `D = 7633`, `E_a = 7.539485984017253`, `target = 4.43972136265206`, `C_full = 0.01934003706397179`, `Z = 7.832192218161073`, pivots `[0, 1, 2, 3, 4, 5, 13]`, `hit_bad = 0`.
- Decimal80 (independent w3-style `own_lib.trie_decimal`): `R_phi = 0.9606797317418040396411121408238187008414296847184380401800204474696411`, `R2 = 0.6198393001165309146252258950263103994918347046065920806508915757226134`.
- Validation: `outputs/05_struct_improved_validation.json` (current best, full **13/13 PASS** incl. independent 3^14 D enumeration, int16 brute hitting, tensor_lib numpy/scalar trie cross-checks), `outputs/03_newbest_validation.json` (order-improved D7633, 13/13 PASS), `outputs/04_independent_crosscheck.json` (w3 independent RREF/hitting/MITM/trie/Decimal: 8/8 PASS), `outputs/01_baseline_verification.json` (16/16 PASS).

## Search design

- **Fast exact order evaluator** (`scripts/p74_order.py`): uses the fact that the depth-d trie partition depends only on the SET of the first d coordinates (path cost on the Boolean lattice); bottom-up node-mass aggregation with `np.add.reduceat`; skips levels with no merges (C=1 -> phi=0). ~14x faster than scalar `OrderEvaluator` (2.7 ms vs 39 ms per 21-column evaluation). Cross-checked against `n21_lib.stats_from_D` on 13 permutations: maxdiff 1.8e-15; adjacent-swap delta formula exact to 8.4e-15; chain/subset `expand` evaluator exact to 2.9e-14 (`outputs/00_selftest.json`, 8/8 PASS).
- **`scripts/02_order_search.py`** roles: `sa` (mixed adjacent/swap/insertion/reversal/block/double-bridge moves, reheats, archive), `ils` (adjacent descent -> wide descent -> random kicks), `evo` (population order-crossover + mutation + adjacent polish), `beam` (beam search over subset chains, widths 120/260/480/800, with/without noise). Writes atomic state every ~3 s to `outputs/states/order_<tag>.json`.
- **`scripts/03_struct_scan.py`** roles: `single` (exhaustive 7x21x6 single-entry edits screened exactly via unique-hit sets `E[j]` / `column_replace_bad`), `col`/`colsample` (feasible column replacements enumerated/sampled from the **corrected** feasible structure: allowed nonzero basis value is `1` for `cj==3` and `6` for `cj==4`, fixing the Phase72/73 `bval=3-cj` coverage bug), `lifts` (random sparse rank-1 `K <- K + u w^T` screened by incremental `CodeState`/`Overlay` exact hit-counts). Each candidate: RREF rank7 -> staged hitting check -> MITM D -> exact stats -> optional order descent. Atomic archive outputs `outputs/struct/struct_<tag>.json`.
- **`scripts/04_collect_pool.py`** collects distinct rank-7 RREF candidates from Phase73/74 peer archives (608 unique codes seen at run time; `outputs/pool/codes.json`) for cross-pollination; `scripts/04_validate_candidate.py` is the independent exact validator; `scripts/04b_independent_crosscheck.py` re-checks the best candidate with the copied Phase73 w3 `own_lib` implementation (zero shared code with n21_lib).

## Counts

- **Order search aggregate:** 16 workers, `order_evals = 75006`, beam expansions `130610`, beam levels `49`, internal improvements `2006`.
- **Structural search aggregate:** 15 workers, `proposals = 4466`, `feasible = 1958`, rank_fail `0`, infeasible `2508`; best own natural-order structural record `0.9606797317418048`.

### Order workers

| tag | role | code | elapsed_s | complete | order_evals | improvements | best R_phi (FastOrder) |
|---|---|---|---:|---|---:|---:|---|
| w1_beam_a | beam | brief | 94.22 | True | 3 | 0 | 0.9677050396321505 |
| w1_evo_a | evo | brief | 94.48 | True | 6469 | 200 | 0.9677050396321505 |
| w1_evo_p | evo | peer | 93.27 | True | 6469 | 212 | 0.9677050396321505 |
| w1_ils_a | ils | brief | 91.44 | True | 6454 | 260 | 0.9677050396321505 |
| w1_ils_b | ils | brief | 92.15 | True | 6524 | 269 | 0.9677050396321505 |
| w1_ils_p | ils | peer | 91.41 | True | 6198 | 256 | 0.9677050396321505 |
| w1_sa_a | sa | brief | 101.3 | True | 6894 | 0 | 0.9677050396321505 |
| w1_sa_p | sa | peer | 103.79 | True | 7007 | 0 | 0.9677050396321505 |
| w2_evo_a | evo | cand | 75.06 | True | 3465 | 123 | 0.9609930033974079 |
| w2_ils_a | ils | cand | 75.32 | True | 3374 | 139 | 0.9609930033974079 |
| w2_ils_b | ils | cand | 76.6 | True | 3550 | 150 | 0.9609930033974079 |
| w2_sa_a | sa | cand | 80.92 | True | 3896 | 0 | 0.9609930033974079 |
| w3_evo_a | evo | cand2 | 61.76 | True | 3601 | 109 | 0.9606797317418048 |
| w3_ils_a | ils | cand2 | 60.87 | True | 3584 | 144 | 0.9606797317418048 |
| w3_ils_b | ils | cand2 | 60.73 | True | 3452 | 144 | 0.9606797317418048 |
| w3_sa_a | sa | cand2 | 66.0 | True | 4066 | 0 | 0.9606797317418048 |

### Structural workers

| tag | elapsed_s | proposals | feasible | rank_fail | infeasible |
|---|---:|---:|---:|---:|---:|
| s1_colA | 150.24 | 198 | 198 | 0 | 0 |
| s1_colB | 150.41 | 194 | 194 | 0 | 0 |
| s1_colC | 150.58 | 189 | 189 | 0 | 0 |
| s1_colD | 150.66 | 197 | 197 | 0 | 0 |
| s1_colE | 150.3 | 190 | 190 | 0 | 0 |
| s1_colF | 150.37 | 199 | 199 | 0 | 0 |
| s1_lifts | 150.06 | 1009 | 34 | 0 | 975 |
| s1_single | 150.56 | 439 | 191 | 0 | 248 |
| s2_colA | 75.44 | 99 | 99 | 0 | 0 |
| s2_lifts | 75.04 | 502 | 24 | 0 | 478 |
| s2_single | 75.58 | 231 | 104 | 0 | 127 |
| s3_colA | 60.13 | 104 | 104 | 0 | 0 |
| s3_colB | 60.19 | 108 | 108 | 0 | 0 |
| s3_lifts | 60.09 | 562 | 19 | 0 | 543 |
| s3_single | 60.3 | 245 | 108 | 0 | 137 |

## Exact conclusions

- Own multi-role order-only search raised no order below the starting ordered record `.9677050396321487` (fast-evaluator baseline `.9677050396321505`; differences at 1e-15 are float summation order). The polled peer D7633 seed was the productive entry point.
- Chain of verified records: baseline ordered D7317 `.9677050396321487` -> polled peer D7633 natural `.9644766238689861` -> own wide order descent `.9609930033974079` -> own single-entry edit `(3,5)+=3` **`.9606797317418057`** (current best, D=7633, rank7, bad0/823542).
- No `R_phi <= 0` candidate, no counterexample, no all-n statement; the corridor `3.2588407547461085 <= Theta(C7) <= 3.3176672073940954` is unchanged; EOH out of scope.

## Files

- `scripts/n21_lib.py`, `tensor_lib.py`, `search_util.py`, `p73_lib.py`, `04_validate_candidate.py` — copied provenance from Phase73 w2 (reused n21 evaluator/engine/validator).
- `scripts/audit/{own_lib,baseline,mitm_lib,hit_lib}.py` — copied Phase73 w3 independent library for zero-shared-code crosscheck.
- `scripts/p74_order.py`, `p74_search_util.py` — new fast order evaluator / search helpers.
- `scripts/00_selftest_lib.py`, `01_verify_baseline.py`, `02_order_search.py`, `03_struct_scan.py`, `04_collect_pool.py`, `04b_independent_crosscheck.py`, `05_finalize.py`, `06_write_docs.py`.
- `outputs/01_baseline_verification.json`, `01_baseline_verify.log`, `00_selftest.json`, `00_selftest.log`, `02_peer_D7633_validation.json`, `03_newbest_validation.json`, `05_struct_improved_validation.json`, `04_independent_crosscheck.json`, `final_summary.json`, `peer_best_D7633_candidate.json`, `02_order_improved_D7633_candidate.json`, `03_struct_improved_D7633_candidate.json`, `states/order_*.json`, `struct/struct_*.json`, `logs/*.log`, `pool/codes.json`.

## Caveats

- Finite stochastic search under heavy shared-machine load (load average > 150-200 during runs) is not a global optimality proof; no all-n statement.
- The new best is a coordinate-order improvement of the polled peer D7633 code followed by one single-entry edit; R2 (`0.6198393001165323`) is worse than the baseline D7317 R2 (`0.6110491316828526`), so this is an **R_phi-only** record (R2 direction not improved).
- Baseline verification and final validations are exact; the structural move screens are exact integer/rank formulas but intermediate non-top candidates were not all re-validated with full brute hitting; top/final records are validated via `04_validate_candidate.py` and w3-lib crosscheck.

