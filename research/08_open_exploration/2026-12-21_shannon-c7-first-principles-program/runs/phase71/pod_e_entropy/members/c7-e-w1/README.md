# c7-pod-e/p71-w1 — Phase 71: deep multi-start search on n18 D2069

**Status:** STOPPED/FINALIZED on parent order (wave 1 running; wave-2 script prepared but not run).
**Write scope:** only this member directory. **Pinned Python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Headline

- **Baseline re-verified exactly:** canonical RREF n18, rank **6**, pivots **[0,1,2,3,5,9]**, hitting **bad 0 / 117648**, **D = 2069**, `R_phi = 0.8201487036600299`, `R2 = 0.5210083565049737`, `R_J = 0.3715502260715797`, `R_full = -0.3661345472349429`.
- **No new best below `.8201487036600299` by more than `1e-10` was found; no `R_phi <= 0` candidate was found.** The pinned D2069 record remains the best record.
- Closest distinct valid candidate found (in worker archives): `R_phi = 0.8201487036600281`, Δ = `-1.776e-15` vs baseline, same D=2069 — a **floating-point tie**, not claimed as an improvement (below the 1e-10 tolerance).
- **Secondary finding (not the primary target):** among valid n18 rank-6 hitting subspaces in the archive, the best `R2`/`R_J` candidate is a D2069 subspace with `R2 = 0.4826573306572155`, `R_J = 0.342945820921742`, `R_phi = 0.8313728647252483`, `R_full = -0.3661345472349442` (independent lib66 verified: rank 6, bad 0/117648, D 2069). Its `R2` beats the baseline `.5210083565049737` and old D1689 `.5062866591520687`, at the cost of a worse `R_phi`; not a Pareto-all-metrics or `R_phi` record. See `outputs/secondary_r2_candidate.json`.

## Baseline confirmation (`outputs/01_baseline.json`, `outputs/01_baseline.log`)

| check | fast `n18_lib` | independent `lib66` |
|---|---:|---:|
| rank | 6 | 6 |
| pivots | `[0,1,2,3,5,9]` | `[0,1,2,3,5,9]` |
| hitting | bad 0 / 117648 | bad 0 / 117648 |
| D | 2069 | 2069 (sets and weights exactly equal) |
| `R_phi` | `0.8201487036600299` | `0.8201487036600299` (diff `0.0`) |
| `R2` | `0.5210083565049737` | matches within 1e-15 |

70-digit Decimal `R_phi`: `0.820148703660028165857767889573380878146407734779547047446448609530295`.

Canonical RREF rows (also in `outputs/final_best.json`):

```
[1,0,0,0,0,0,1,0,4,0,0,0,3,5,2,1,0,0]
[0,1,0,0,0,0,3,0,0,0,0,3,2,0,0,6,0,0]
[0,0,1,0,2,0,0,0,0,0,0,2,0,3,0,0,0,0]
[0,0,0,1,0,0,0,5,0,0,3,0,0,0,0,0,0,5]
[0,0,0,0,0,1,0,0,0,0,0,0,0,0,5,0,5,3]
[0,0,0,0,0,0,0,0,0,1,0,3,0,0,0,5,0,0]
```

## Search design (wave 1, launched 00:37:16, stopped 00:41:58 local)

All direct workers warm-start from the **current D2069 K rows** (`outputs/baseline_best_known.json`), with old D1689 and older product subspaces only as diversity seeds.

- **Direct multi-start SA/evolution (`03_search_n18.py`, roles 0–3):** 4 workers, budget 390 s each. Moves: single/double/triple/multi free-column entry edits (multi up to 12), single/multi column shears, swaps/permutations, hitting-safe column sign flips, hitting-checked column scalings, row sparse additions, sparse/dense/archive row replacement, multi-row replacement, crossover + re-RREF; repair is greedy/annealed hitting repair on free columns; archive diversity cap 3 per (D, rounded R_phi), max 90; peer-state import every other chain. New in Phase 71: entry edits restricted to non-pivot columns (pivot-column edits on RREF are pure row operations), new column sign/scale moves and sparse/multi-row moves.
- **Wide-kick / random-restart worker (`03_search_n18.py` role 6):** completed its 240 s budget (239.02 s). 62% wide kicks from best/archive (2–10 edits/shears/sign flips) followed by bad-count penalty annealing + post SA; 38% random full-rank subspace restarts.
- **Order SA (`04_order_sa.py`, w8 publisher + w10 non-publisher):** 2 concurrent workers; exact `R_phi` on permuted D; swaps, double/triple swaps, k-shuffles, insertions, reversals, block moves, k-cycles, 6–14 scrambles, full permutations; wide start orders (54% identity / 20% small scramble / 26% full shuffle); T0 grid `.0025–.10`, L 500–1600; imports all peer archives.
- **Peer-factor lifter (`05_lift_peers.py`, w9):** read-only monitor of Phase71 pod-E sibling outputs and the archived Phase69 w1 n15 outputs; lifts every unique n15 rank-5 candidate as `block_diag(K15[:,order], (1,2,3))`, exact full n18 evaluation.
- **Exhaustive deterministic polish (`08_polish.py`, w11):** completed 1 round in 98.08 s. All 153 order swaps, 306 insertions, 153 reversals; all 432 free-column single-entry RREF edits; all 1836 single column shears. No improving neighbor.
- **Exhaustive sign/scale scan (`10_sign_scan.py`, w18):** completed 36.04 s. All 18 single sign flips, 153 sign-flip pairs, 72 single column scalings (hitting-checked), 200 random 3–10-column sign flips.
- **Prepared but not run (parent STOP order):** `10_pair_edits.py` (exhaustive same-row double free-entry edits), wave-2 script `run_wave2.sh`.

## Wave-1 counts (persisted atomic checkpoints at stop)

| worker | role | state | wall s | key counts | improvements |
|---|---:|---|---:|---|---:|
| w0 direct | 0 | stopped (`complete=false`) | 281.37 | proposals 4811, valid 1524, repairs 225/7 ok, chains 10 | 0 |
| w1 direct | 1 | stopped | 269.83 | proposals 4088, valid 1285, repairs 298/14 ok, chains 10 | 0 |
| w2 direct | 2 | stopped | 269.12 | proposals 4526, valid 1441, repairs 230/12 ok, chains 10 | 0 |
| w3 direct | 3 | stopped | 280.89 | proposals 4894, valid 1529, repairs 266/17 ok, chains 12 | 0 |
| w6 wide-kick | 6 | complete | 239.02 | kick trials 23, random trials 15, random hits 7, penalty evals 7256, proposals 640, valid 173 | 0 |
| w8 order SA | 8 | stopped | 281.74 | order evals 12025, chains 13, accepted 3029 | 0 |
| w10 order SA | 8 | stopped | 281.84 | order evals 12001, chains 11, accepted 2961 | 0 |
| w9 lifter | 9 | stopped | 278.60 | polls 251, candidates seen 313, lifts attempted 313, valid lifts 313 | 0 |
| w11 polish | 11 | complete | 98.08 | 1 round: 612 order + 432 single-entry + 1836 shear trials; feasible 612/205/324 | 0 |
| w18 sign scan | 18 | complete | 36.04 | tried 443, valid evals 371, hitfail 72 | 0 |

- **Direct aggregate:** proposals **18319**, exact valid evaluations **5779**, repairs attempted **1019**, repairs succeeded **50** (repair steps 10227), rank failures 36, hitting failures 12437, chains 42, accepted moves 1529; feasible move counts include single 1267, double 556, triple 171, multi 158, shear 1135, multi-shear 176, col-sign 911, col-scale 2, row-sparse-add 305, row-replace 27, crossover 302. **0 improvements.**
- **Order aggregate:** exact order/trie evaluations **24026**, chains 24, accepted moves 5990; fast order evaluator self-test max abs diff `1.776e-15`; **0 improvements**.
- **Totals:** across all states/logs, **211 distinct candidate subspaces** observed; **0 recorded improvement milestones**; best remains pinned D2069 `.8201487036600299`.

## Exact validation of final best (`outputs/06_validation.json`, `outputs/06_validation.log`)

`VALIDATION OK` — all checks true:

- rank 6 in fast and independent `lib66`, RREF canonical and equal to lib66 RREF;
- hitting bad **0 / 117648** in independent vectorized `lib66.hitting_bad_brute` and third pure-Python scalar enumeration;
- D set and weights exactly equal, `D = 2069 = 2069`;
- fast vs independent scalar trie `R_phi`, `R2`, `R_J`, `R_full` agree (R_phi diff 0.0; R2 diff ~9e-16);
- 70-digit Decimal `R_phi = 0.820148703660028165857767889573380878146407734779547047446448609530295`; `R2 = 0.5210083565049718908…`, `R_J = 0.3715502260715762586…`, `R_full = -0.3661345472349447708…`; decimal minus fast R_phi `< 1e-12`.

## Artifacts

- `submission.json` — concise machine-readable final submission.
- `README.md` — this report.
- `outputs/final_summary.json` — aggregated final summary (workers, counts, best, nearest candidate, secondary extremes, milestones).
- `outputs/final_best.json` — final best record (K rows + exact metrics).
- `outputs/final_archive_top.json` — top-60 distinct candidates by R_phi with sources.
- `outputs/final.md` — concise final counts/best rows.
- `outputs/01_baseline.json`, `outputs/01_baseline.log` — pinned baseline confirmation.
- `outputs/06_validation.json`, `outputs/06_validation.log` — independent final validation.
- `outputs/secondary_r2_candidate.json` — independently checked best-R2 secondary candidate (not an R_phi record).
- `outputs/w0_state.json` … `w3_state.json`, `w6_state.json`, `w8_state.json`, `w9_state.json`, `w10_state.json`, `w11_state.json`, `w18_state.json` and logs — checkpoints/archives/activity.
- `outputs/08_polish.json`, `outputs/08_polish.log` — exhaustive polish report.
- `outputs/best_known.json` — final best (same as baseline/best).
- `outputs/baseline_best_known.json`, `outputs/old_D1689_best_known.json` — pinned and old diversity seeds.
- `scripts/n18_lib.py`, `scripts/n15_fast.py` — reused verified evaluators.
- `scripts/01_verify_baseline.py`, `03_search_n18.py`, `04_order_sa.py`, `05_lift_peers.py`, `06_validate_candidate.py`, `08_polish.py`, `09_finalize.py`, `10_sign_scan.py`, `10_pair_edits.py`, `run_wave1.sh`, `run_wave2.sh` (prepared/not run), plus copied provenance `02_deterministic_polish.py`.

## Reproduce

From this member directory with the pinned Python:

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_verify_baseline.py
./scripts/run_wave1.sh 390 240      # stopped on parent order in this run
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/08_polish.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/10_sign_scan.py --seconds 300 --name w18 --random 200
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/09_finalize.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/06_validate_candidate.py
```

## Honest limits

Wave 1 was stopped by the parent's STOP/FINALIZE order after roughly 4.6 min of the planned 6.5-min budget; direct, order-SA and lifter workers were terminated with `complete=false` but their last atomic checkpoints/logs are persisted and counted above. The kick, polish and sign-scan workers completed normally. `R_phi` remains positive; no `R_phi <= 0` or sub-baseline improvement beyond 1e-10 was found. The secondary `R2` candidate is a finite n18 candidate, not an asymptotic or `R_phi` record. This is a stochastic finite-n18 search plus deterministic local checks; there is no global optimality proof, no all-n claim, and the corridor is unchanged. No files were written outside this member directory.
