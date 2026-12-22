# c7-pod-e/p77-w1 -- Phase77 deep multi-start anneal/evolution/order/wide-neighbourhood search

**Member:** `c7-pod-e/p77-w1` (parent `c7-pod-e`; pod `pod_e_entropy`; timeline tree `tree-6be26c8968d658d3`; task `solve-phase77`, team board full so no separate task id). **Write scope:** only `runs/phase77/pod_e_entropy/members/c7-e-w1/`. **Pinned Python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

**Status:** search complete; a genuine improvement below the preferred baseline was found and exact-validated (see below). Finite stochastic/exhaustive-neighbourhood search only, not a global optimum or all-n proof; corridor unchanged; EOH out of scope.

## Headline

- **Baseline verified exactly first:** preferred w1-stateK n21 D7633, **38/38 PASS** (`outputs/01_baseline_verification.json`, copied to `outputs/final/baseline_verification.json`). rank 7, pivots `[0, 1, 2, 3, 4, 5, 13]`, staged hitting bad **0**, independent int16 brute + zero-shared w3 brute **bad 0 / 823542**, D **7633** (MITM == independent 3^14 enumeration set+weights).
- **Baseline metrics:** R_phi `0.9594114929005713` (stats_from_D on buildD_fast D; L.buildD path `0.9594114929005704`), R2 `0.6098371161027787`, R_J `0.43516182021390915`, R_full `-0.49414349013438263`, D `7633`. Decimal70 R_phi `0.9594114929005699532261769820302845518244489518622456092255690806293326`.
- **Search coverage:** 4 waves, 26 worker state files, 14363 exact queue records, order evals `1387540`, proposals `21488`, feasible structural evals `8737`, chains `97`, repairs `2904`, crossovers `65` (see per-worker table).
- **Provenance note:** the exact value `0.9468978101681192084840799038566473868923996867782800273216202237524624` was first discovered in wave 1 by `anneal1:wideorder` (`anneal1` structural candidate + Phase77 wide-order polish, R_phi `.9468978101681209`); the collector-selected representative is a later gauge-equivalent matrix from `annealk4:xover` whose zero-shared Decimal80 is identical to all 70 digits.
- **Wide neighbourhoods:** exhaustive super-neighbourhood audits over **23,367 orders each** (210 swaps + 420 insertions + 190 reversals + 1,932 block transpositions + 2,660 3-cycles + 17,955 double transpositions) found **0 improving moves** both around the preferred baseline order (wideA) and around the final D7721 ordered best (wideB); the exhaustive single-entry/scale/shear sweeps and column-replacement enumeration tested every feasible candidate reached (see below).
- **Best record found / validated:** R_phi `0.9468978101681191`, R2 `0.6035790071966929`, R_J `0.4161688672918826`, R_full `-0.46817531913866617`, D `7721`, rank 7, pivots `[0, 1, 2, 3, 4, 7, 11]`, hitting bad 0 / 823542, source `annealk4.jsonl:annealk4:xover`. Exact validation **31/31 PASS** (`all_pass=True`); independent zero-shared crosscheck **9/9 PASS** (`all_pass=True`).
- **Genuine improvement below baseline:** `True`; exact/delta info below. No `R_phi <= 0`; no negative R2. Corridor unchanged `3.2588407547461085 <= Theta(C7) <= 3.3176672073940954`.

## Best rows (canonical RREF, `outputs/final/best_rows.txt`)

```
[1, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 5, 0, 1, 0, 4, 3, 5]
[0, 1, 0, 0, 0, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 6, 3, 0, 2, 0]
[0, 0, 1, 0, 0, 0, 0, 0, 2, 0, 5, 0, 0, 4, 0, 6, 0, 0, 0, 0, 2]
[0, 0, 0, 1, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 3, 0, 0, 2, 0, 0, 0]
[0, 0, 0, 0, 1, 0, 0, 0, 0, 2, 0, 0, 4, 0, 0, 2, 6, 1, 0, 0, 0]
[0, 0, 0, 0, 0, 0, 0, 1, 4, 0, 0, 0, 0, 1, 0, 5, 0, 0, 0, 0, 0]
[0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 5, 3, 0, 0, 0]
```

## Baseline vs best

| quantity | baseline preferred w1-stateK | best found |
|---|---|---|
| R_phi (stats_from_D, buildD_fast D) | `0.9594114929005713` | `0.9468978101681191` |
| R_phi (L.buildD path) | `0.9594114929005704` | (same exact value; float path may differ by ~1e-15) |
| R_phi Decimal70 | `0.9594114929005699532261769820302845518244489518622456092255690806293326` | `0.9468978101681192084840799038566473868923996867782800273216202237524624` |
| R2 | `0.6098371161027787` | `0.6035790071966929` |
| R_J | `0.43516182021390915` | `0.4161688672918826` |
| R_full | `-0.49414349013438263` | `-0.46817531913866617` |
| D / rank / pivots | `7633` / 7 / `[0, 1, 2, 3, 4, 5, 13]` | `7721` / 7 / `[0, 1, 2, 3, 4, 7, 11]` |
| hitting bad | 0 / 823542 | 0 / 823542 |
| strictly improved (exact Decimal) | - | **True** |
| delta R_phi/R2/R_J/R_full | - | `{'R_phi': -0.012513682732451237, 'R2': -0.006258108906084914, 'R_J': -0.01899295292202563, 'R_full': 0.025968170995717355, 'E_a': -0.04423547716613996, 'target': -0.026048618351164343, 'C_full': 1.5559174199285264e-06, 'Z': 8.881784197001252e-16}` |
| exact Decimal70 improvement (baseline - best) | - | `0.01251368273245074474209707817` |

## Search design and new operators

- **Reused Phase76 w1/w2 evaluator stack:** `n21_lib`, `tensor_lib`, `search_util`, `p73_lib`, `p74_lib`, `p74_order`, `p74_search_util`, C++ `order_eval.cpp` / `liborder_eval.dylib` (exact `FastOrderEval`, `OverlayFast`, `buildD_fast`, `stats_from_D`), plus zero-shared w3 audit libs under `scripts/audit/`.
- **New `13_deep_order.py` roles:** `lahc` (late-acceptance hill climbing with restarts), `ils2` (multi-kick ILS from best/random with a full best-improvement descent over all swaps + insertions + reversals), `wide`/`wideA` (exhaustive 23,367-order super-neighbourhood audit: swaps, insertions, reversals, block transpositions, 3-cycles, double transpositions; takeover if any improving move, then ILS).
- **Phase77 extensions to `03_search_p76.py`:** `--gauge` randomizes the column gauge per structural/column chain (RREF in a random coordinate order); `--widepolish` runs up to 2 sweeps of all 820 wide order neighbours on every structural child within 0.02 of best; `--bigkick` raises wide-kick probability and kick size (3-7 entries, repair radius 7).
- **Wave 1 (420 s, from preferred w1-stateK baseline):** order1/order2/order3 (ILS full descent / long SA / hybrid), o_evo (memetic order evolution), o_lahc (LAHC), o_wideA (super-neighbourhood audit + ILS), ils2a (multi-kick ILS), annealr1 (random-gauge structural SA + wide order polish), anneal1 (structural SA + wide polish), colorderg1 (random-gauge column-replacement SA + order polish), presweep77 (exhaustive single-entry/column-scale/shear sweep of the preferred baseline; completed 882 single + 105 scale + 2,520 shear proposals, 1,699 feasible exact evals, 0 improvements over baseline).
- **Wave 2 (360 s, from the wave-1 best D7721 record .9468978101681209):** o_sa_new / o_ils_new / o_evo_new (SA/ILS/memetic order search directly on its signed kernel), deep_lahc_new / deep_ils_new / deep_wide_new(wideB, exhaustive 23,367-order super-neighbourhood audit on D7721), order_ils_new / order_sa_new (`--init-candidate`), anneal_new1 (random-gauge structural SA + wide polish), annealk_new (random-gauge big-kick structural SA + wide polish), colnew (random-gauge column-replacement SA + order polish), sweep_new (single+shear sweep with order polish), colfull_new (exhaustive column replacements on small-count columns of D7721). Wave 2 found further distinct-D structural codes D7577 .9492108870, D7561 .9502767825, D7661 .9536706554 (only adjacent-polished so far).
- **Wave 3 (240 s):** deep order optimisation of the top distinct-D codes D7577, D7561, D7015, D7661 plus the current D7721 best (multi-kick ILS/LAHC/SA/evolution), wider-threshold random-gauge structural anneal around current best (`--wide-thresh 0.012`), dense column-replacement SA, and single-entry sweep with adjoint order polish threshold 0.01.
- **Wave 4 (210 s):** focused deep order optimisation of the nearest distinct-D structural codes D7569 (.9474641), D7553 (.9477915), D7609 (.9490535), D7617 (.9491035), D7577 (.9491389), D7015 (.9515559) with multi-kick ILS/LAHC/SA, plus random-gauge structural anneal around the current best with `--wide-thresh 0.015` and random-gauge column-replacement SA.

## Top distinct-|D| codes found

| D | best R_phi | R2 | R_J | R_full | pivots | source |
|---:|---|---|---|---|---|---|
| 7721 | `0.9468978101681191` | `0.6035790071966929` | `0.4161688672918826` | `-0.46817531913866617` | `[0, 1, 2, 3, 4, 7, 11]` | None |
| 7569 | `0.947044059059202` | `0.6093671229022055` | `0.41930943748962335` | `-0.5383306453995274` | `[0, 1, 2, 3, 6, 7, 11]` | None |
| 7553 | `0.9471952395935244` | `0.6095785603914976` | `0.41937430308839563` | `-0.5382884228560103` | `[0, 1, 2, 3, 5, 7, 15]` | None |

Record chain observed in this member: wave-1 `colorderg1:order` gave `.9515559318615896` (D7015), then `anneal1` found structural candidate `.948462341012978` (D7721), adjacent polished `.9477670593440379`, and the new Phase77 wide-order polish produced `.9468978101681209` (D7721, pivots `[0,1,2,3,4,7,11]`). Later records below that (if any) are listed in `outputs/final/counts.txt` and worker logs.

## Per-worker counts

| state file | role | elapsed_s | complete | order_evals | proposals | feasible_evals | chains | improved | best_R_phi | best_D |
|---|---|---:|---|---:|---:|---:|---:|---:|---|---:|
| order_o_evo.json | evo | 422.61 | True | 84473 | None | None | None | None | `0.9594114929007453` | None |
| order_o_evo_new.json | evo | 360.19 | True | 91101 | None | None | None | None | `0.9468978101682843` | None |
| order_o_ils_new.json | ils | 360.08 | True | 89266 | None | None | None | None | `0.9468978101682843` | None |
| order_o_sa_new.json | sa | 360.35 | True | 87704 | None | None | None | None | `0.9468978101682843` | None |
| order_w3_evo_7661.json | evo | 240.21 | True | 82272 | None | None | None | None | `0.9506961412791801` | None |
| order_w3_sa_7577.json | sa | 240.0 | True | 87120 | None | None | None | None | `0.9491389150634921` | None |
| order_w3_sa_cur.json | sa | 240.68 | True | 88678 | None | None | None | None | `0.9468978101682843` | None |
| order_w4_sa_7569.json | sa | 210.01 | True | 73319 | None | None | None | None | `0.9470440590592721` | None |
| order_w4_sa_7577.json | sa | 210.12 | True | 72653 | None | None | None | None | `0.9491389150634921` | None |
| state_anneal1.json | anneal1 | 420.58 | True | 5973 | 2015 | 769 | 12 | 4 | `0.9468978101681209` | 7721 |
| state_annealk1.json | annealk1 | 360.1 | True | 10532 | 1830 | 680 | 9 | 1 | `0.9468978101681191` | 7721 |
| state_annealk3.json | annealk3 | 240.03 | True | 4517 | 2112 | 764 | 10 | 1 | `0.9468978101681191` | 7721 |
| state_annealk4.json | annealk4 | 210.03 | True | 4329 | 1614 | 582 | 10 | 1 | `0.9468978101681191` | 7721 |
| state_annealr1.json | annealr1 | 360.11 | True | 903 | 2099 | 755 | 9 | 1 | `0.9468978101681191` | 7721 |
| state_annealw3.json | annealw3 | 240.05 | True | 0 | 2177 | 790 | 12 | 1 | `0.9468978101681191` | 7721 |
| state_annealw4.json | annealw4 | 210.1 | True | 0 | 1801 | 633 | 10 | 1 | `0.9468978101681191` | 7721 |
| state_colorderg1.json | colorderg1 | 420.55 | True | 222 | 2038 | 1303 | 10 | 2 | `0.9468978101681209` | 7721 |
| state_colorderg2.json | colorderg2 | 360.1 | True | 492 | 2108 | 1331 | 8 | 1 | `0.9468978101681191` | 7721 |
| state_colorderg3.json | colorderg3 | 210.06 | True | 226 | 1736 | 1123 | 7 | 1 | `0.9468978101681191` | 7721 |
| state_ils2.json | ils2 | 210.42 | True | 73006 | None | None | None | None | `0.949103529511758` | 7617 |
| state_lahc.json | lahc | 210.0 | True | 71139 | None | None | None | 2 | `0.9471952395935244` | 7553 |
| state_order1.json | order1 | 360.28 | True | 88026 | 0 | 2 | 0 | 1 | `0.9468978101681191` | 7721 |
| state_order2.json | order2 | 360.06 | True | 86576 | 0 | 0 | 0 | 1 | `0.9468978101681191` | 7721 |
| state_order3.json | order3 | 421.02 | True | 84264 | 0 | 5 | 0 | 2 | `0.9468978101681209` | 7721 |
| state_wideA.json | wideA | 424.45 | True | 87109 | None | None | None | None | `0.9594114929005713` | 7633 |
| state_wideB.json | wideB | 360.4 | True | 90023 | None | None | None | None | `0.9468978101681209` | 7721 |

Aggregate state counters: `{"proposals": 21488, "feasible_evals": 8737, "rejected": 10573, "order_evals": 1387540, "chains": 97, "crossover": 65, "repairs": 2904, "repair_ok": 39, "repair_failed": 2865, "order_restarts": 53, "improvements": 11826, "beam_expansions": 0, "beam_levels": 0, "restarts": 0, "accepted": 1093, "peer_imports": 507, "improved": 20, "best_hitting_checks": 5, "infeasible": 476, "rank_fail": 0, "feasible": 1482}`

Queue lines per role: `{"anneal1": 769, "annealk1": 680, "annealk3": 764, "annealk4": 582, "annealr1": 1540, "annealw3": 790, "annealw4": 633, "colfull_cfNew": 1076, "colorderg1": 1303, "colorderg2": 1331, "colorderg3": 1123, "ils2": 3, "lahc": 3, "order1": 4, "order2": 5, "order3": 5, "presweep77": 1699, "recovered_orders": 65, "single_sweep": 1988}` (total `14363`).

## Exhaustive neighbourhood evidence

- **wide_audit_wideA.json:** improved=`False`, passes=`[{'pass': 0, 'n_eval': 23367, 'improved': False, 'completed': True}]`, audit elapsed `119.55` s, order evals `23370`.
- **wide_audit_wideB.json:** improved=`False`, passes=`[{'pass': 0, 'n_eval': 23367, 'improved': False, 'completed': True}]`, audit elapsed `131.8` s, order evals `23370`.
- **presweep presweep77:** counts=`{'single_tested': 882, 'single_feasible': 0, 'single_hit': 425, 'shear_tested': 2520, 'shear_feasible': 0, 'shear_hit': 1253, 'scale_tested': 105, 'scale_feasible': 0, 'scale_hit': 21, 'feasible_evals': 1699, 'single_elapsed': 114.58, 'scale_elapsed': 10.61, 'shear_elapsed': 106.95}`, elapsed `233.61` s, complete=`{'single': True, 'scale': True, 'shear': True}`.
- **single_sweep:** `{"name": "single_sweep", "elapsed_sec": 123.62, "counts": {"proposals": 882, "infeasible": 476, "rank_fail": 0, "feasible": 406, "order_evals": 13513, "improvements": 2}, "modes": ["single"], "base_R_phi": 0.9468978101681209, "complete": true, "n_improved": 1}`

## Exact validation of the best candidate

- `scripts/06_validate_candidate.py`: **31/31 PASS**, `all_pass=True`; strictly below baseline `True`; allow-baseline mode used when no new record exists. Covers rank-7 RREF, staged hitting, independent int16 brute + zero-shared w3 brute bad 0 / 823542, projective lines, MITM D vs independent 3^14 enumeration and zero-shared MITM, stats agreement (n21/tensorlib/scalar/w3 trie), Decimal80, C++ FastOrderEval identity.
- `scripts/04b_independent_crosscheck_p76.py` (zero-shared Phase73 w3 `own_lib`): **9/9 PASS**, `all_pass=True`.
- Zero-shared Decimal80/70 values: `R_phi = 0.9468978101681192084840799038566473868923996867782800273216202237524624`, `R2 = 0.6035790071966915026059550303387601813681540874876171683895709524225976`, `R_J = 0.4161688672918792786209726800968356986267467011147059835250123607050600`, `R_full = -0.4681753191386679509832385859483783818750661664517902055553542441043780`.
- Library selftest (`scripts/00_selftest_p74.py`, adapted to preferred baseline): **17/17 PASS**, `all_pass=True` (buildD_fast==buildD, eval_K==stats, FastOrder C++==Python, OverlayFast newbad exact 30/30, feasible structures).

## Reproduce

```bash
cd runs/phase77/pod_e_entropy/members/c7-e-w1
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
$PY -B -W error scripts/01_verify_baseline_p76.py
$PY -B -W error scripts/00_selftest_p74.py
bash scripts/20_run_wave1_p77.sh 420
$PY -B -W error scripts/07_collect_best.py --filter 0.9615
bash scripts/21_run_wave2_p77.sh 360
$PY -B -W error scripts/07_collect_best.py --filter 0.9615
$PY -B -W error scripts/06_validate_candidate.py --candidate outputs/best_overall.json --out outputs/validation_final.json --allow-baseline
$PY -B -W error scripts/04b_independent_crosscheck_p76.py --candidate outputs/best_overall.json --out outputs/crosscheck_final.json
$PY -B -W error scripts/30_finalize_p77.py
$PY -B -W error scripts/31_write_docs_p77.py
```

## Files

- `README.md`, `submission.json`, `scripts/` (reused Phase76 stack + new `13_deep_order.py`, `20_run_wave1_p77.sh`, `21_run_wave2_p77.sh`, `30_finalize_p77.py`, `31_write_docs_p77.py`).
- `outputs/final/`: `summary.json`, `summary_full.json`, `best_candidate.json`, `best_rows.txt`, `counts.txt`, `search_table.json`, `archive_top.json`, `baseline_verification.json`, `validation.json`, `crosscheck.json`, `selftest.json`, `wide_audit_*.json`, `02b_presweep*.json`, `single_sweep_results.json`, `colfull_*.json`, `peer_order_results.json`, `worker_summary.json`.
- `outputs/`: `01_baseline_verification.json`, `00_selftest.json`, `best_overall.json`, `top_candidates.json`, `worker_summary.json`, `validation_final.json`, `crosscheck_final.json`, `states/`, `queue/`, `history/`, `logs/`, `peer_poll/`.

## Caveats

- Finite stochastic multi-start search plus exhaustive small/super-neighbourhood audits are **not** a proof of global optimality over orderings or rank-7 hitting codes; no all-n claim, no `Theta(C7)` claim, EOH out of scope.
- Float64 summation order changes R_phi/R2/etc. at ~1e-15 between evaluators/paths; exact record comparisons use Decimal80 in the independent crosscheck. No float-noise change is claimed as a record.
- Shared machine load was very high (load average >50, 8 cores); wall-clock budgets were search-budget cutoffs, not mathematical obstructions. Some workers (e.g. column replacements on high-count columns) are partial by design; exact coverage is reported per worker/audit.
- Structural search starts from the preferred w1-stateK representative; coordinate-order search works on its signed kernel D. Pure coordinate reorderings never change D, only the prefix-trie order; structural edits can change D and R_phi.

