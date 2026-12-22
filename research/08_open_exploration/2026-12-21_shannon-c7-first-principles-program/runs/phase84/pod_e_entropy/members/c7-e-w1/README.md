# c7-e-w1 — Phase 84 final (FINALIZED on parent order)

**Member:** `c7-pod-e/p84-w1` (Pod E). **Write scope:** only this member directory.
**Pinned Python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Headline

- **No new best.** Baseline remains the best exact n18 code: rank 6, pivots `[0,1,2,3,5,9]`, hitting **bad 0 / 117648**, **D = 2069**, **R_phi = 0.8201487036600299**, R2 = 0.5210083565049737, R_J = 0.3715502260715797, R_full = -0.3661345472349429.
- Exact Decimal80 baseline `R_phi` (from brief): `0.8201487036600281658577678895733808781464077347795470474464486095301803406474230`.
- **No R_phi <= 0**, no exact drop below baseline, no D-changing improvement found.
- Corridor unchanged: `3.2588407547461085 <= Theta(C7) <= vartheta(C7) = 3.3176672073940954`; no global proof, finite search.

## Verified baseline (`outputs/01_baseline_verification.json`, `outputs/best_known.json`)

Exact evaluation with `scripts/n18_lib.py` (reused Phase71 w1 evaluator; 19.7 ms cold, 13.7 ms warm) reproduced:
`rank 6, pivots [0,1,2,3,5,9], hitting_bad 0/117648, D 2069, Z 5.836946568352741, E_a 6.359843424194515, target 3.7450739710074648, C_full 0.03408358381113028, R_phi 0.8201487036600299, R2 0.5210083565049737, R_J 0.3715502260715797, R_full -0.3661345472349429`.
Best rows (unchanged baseline):
```
[[1,0,0,0,0,0,1,0,4,0,0,0,3,5,2,1,0,0],
 [0,1,0,0,0,0,3,0,0,0,0,3,2,0,0,6,0,0],
 [0,0,1,0,2,0,0,0,0,0,0,2,0,3,0,0,0,0],
 [0,0,0,1,0,0,0,5,0,0,3,0,0,0,0,0,0,5],
 [0,0,0,0,0,1,0,0,0,0,0,0,0,0,5,0,5,3],
 [0,0,0,0,0,0,0,0,0,1,0,3,0,0,0,5,0,0]]
```

## Exact structural work completed

### 1. Full admissible single-column-replacement characterization at baseline (`scripts/03_colrepl_enum.py`)

For each column j, let `A_j = {a != 0 : a.K is safe (0,+-1,+-2) on all columns except j}`. Replacing column j by any `v in F_7^6` preserves hitting **iff** `a.v in {3,4}` for all `a in A_j` (exact integer arithmetic). Baseline `A_j` sizes:
`[22,6,4,48,4,24,4,92,48,2,94,2,6,6,22,2,44,46]`; coverage multiplicities: 0 words with 0 hits, 476 with exactly 1 hit, 3962 with 2, ... max 12.
Admissible `v` counts: `[294,4802,9604,4,9604,84,9604,4,98,33614,2,33614,4802,4802,294,33614,56,14]` (total 144,910; sign-gauge dedupe v~-v gives ~72k distinct column replacements).

### 2. Deep column-replacement sweep (`scripts/10_colrepl_sweep.py`, `outputs/colrepl_sweep/baseline_partial.log`)

Exhaustively enumerated all sign-canonical admissible `v` for completed columns, skipped ±c_j gauge echo, canonicalized RREF, and exact-evaluated D + full stats.
- **22,013 exact feasible column-replacement evaluations** completed over columns `0,1,2,3,4,5,6,7,8,10,12,13,14,16` (per-column counts `[146,2400,4801,1,4801,41,4801,1,48,0,2400,2400,146,27]`).
- **No candidate with R_phi < 0.8201 streamed**; completed-column minimum is not below baseline and no new best exists. (Top neighbor records were in worker memory and were lost when workers were stopped; all completed columns are evidenced by the per-worker log.)
- **Incomplete / interrupted by FINALIZE:** columns `9, 11, 15` (each had 16,806 new canonical replacements; 33,614 admissible v pre-sign) and `17` (7 candidates). A faster cached-MITM shard runner `scripts/12_colrepl_shard.py` was written but failed self-test setup at finalize time and produced no results; treat as unvalidated work-in-progress.
- `scripts/score` note: columns completed in run 1 were evaluated before the sweep was restarted; the restart only targeted 9,11,15 and was itself stopped immediately.

### 3. Prior-seed archive extracted (`scripts/11_extract_seeds.py`, `outputs/seeds/prior_valid_seeds.json`)

**377 unique valid n18 rank-6 hitting subspaces** collected read-only from Phase69-72 outputs (D values include 2069, 1689, 2101, 2091, 2053, 2099, 2061, 2093, and higher-D seeds), available as fresh base pool for column-SA/order-SA.

### 4. Fresh-gauge column-walk framework (`scripts/20_colwalk.py`)

Implemented exact incremental evaluator: maintains `V = CO @ G` and coverage counts; a column replacement `c_j -> v` is admissible iff it forbids all `A_j`; new hitting code accepted only if rank 6 and hitting preserved by construction (exact). Roles:
- `sa1/sa2/sa3`: annealed random walk over full admissible column replacements with reheat cycles, fresh seeds.
- `kick`: ILS greedy + random admissible kicks.
- `beam`: beam over best subspaces.
- `order`: coordinate-order SA with prior-seed + polled-archive base pool; self-tested exact vs baseline (order eval reproduced baseline .8201487036600299).

Only smoke tests completed before FINALIZE: `sa1` seed **840010** 8 s → 82 proposals/82 exact evals, best baseline .8201487036600299; `kick` seed **840011** 8 s → 87 proposals/evals, 1 kick, best baseline; `order` seed **840000** 6 s → 506 order evals, 2 chains, 60 bases, 0 improvements. **No substantial multi-minute colwalk budget ran** (interrupted by FINALIZE). Fresh seed block reserved/used: 840000, 840010, 840011.

## Counts / provenance

- Baseline verification: `outputs/01_baseline_verification.json`.
- Summary/counts: `outputs/03_summary.json`; `outputs/best_known.json`.
- Exact column-replacement sweep logs: `outputs/colrepl_sweep/baseline_partial.log` (completed columns 0-8,10,12-14,16 = 22,013 evals).
- Prior seeds: `outputs/seeds/prior_valid_seeds.json` (377).
- Smoke outputs: `outputs/colwalk_test/` (seeds 840000/840010/840011).
- All compute run under the pinned Python; no writes outside this member directory.

## Honest status

Baseline-only; **no improvement**, **no R_phi<=0**, **no new rows**. Column-replacement sweep coverage is partial: 14 of 18 columns fully enumerated (22,013 exact feasible evals) and 4 columns (9,11,15,17; ~50.4k feasible evals) interrupted. Finite incomplete search is not a proof about any other n18 code or about Theta(C7). Corridor unchanged.
