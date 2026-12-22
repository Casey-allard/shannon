# c7-pod-e/p72-w1 — Phase 72: deep multi-start search on n21 rank-7 hitting baseline K21 = K18(D2069) ⊕ line(1,2,3)

**Status:** completed multi-worker search snapshot, finalized on parent order; finite stochastic search, not a proof of optimality. **Write scope:** only this member directory. **Pinned Python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Headline

- **Baseline re-verified exactly (30/30 checks, `outputs/01_baseline_verification.json`):** rank **7**, pivots **[0,1,2,3,5,9,18]**, hitting **bad 0 / 823542**, **D = 6207**, `R_phi = 0.972639366613679` (brief `.9726393666136968`, Δ = -1.776e-14), `R2 = 0.6022595675936264`, `R_J = 0.4528014371602307`, `R_full = -0.2848833361462906`, `E_a = 7.124091387305716`, `target = 4.195111018013183`, `C_full = 0.020035938722389512`, `Z = 7.832192218161072`.
- **NEW BEST FOUND: `R_phi = 0.9694505041325705`** (`D = 7317`), improving on baseline by -3.189e-03 and on the brief value by -3.189e-03. Exact validation: `outputs/04_candidate_validation.json`.
- **Search volume:** 7288 proposals, 4255 exact feasible evaluations, 2753 infeasible rejections, 2615 full hitting checks, 7761 order evaluations, 976 SA acceptances, 170 distinct records merged; workers complete = True.

## Baseline confirmation (`scripts/01_verify_baseline.py`, `outputs/01_baseline_verification.json`)

| check | result |
|---|---|
| RREF rank / pivots | 7 / [0,1,2,3,5,9,18] |
| staged hitting / full int16 brute | bad 0 / 823542 (all 823542 nonzero codewords hit) |
| staged vs brute on random matrices | 688==688, 672==672, 698==698 |
| D MITM 10+11 vs exact RREF free-variable enumeration (3^14) | both 6207, set symmetric difference 0, weights equal |
| D21 == D18(2069) × D3(line) | exact Cartesian product equality |
| stats n21_lib vs tensor_lib.trie_stats_np / scalar trie_stats_ref | max diff 3.908e-14 / 3.277e-13 |
| factor additivity R_phi/R2/R_J/R_full/E_a/target | diffs ≤1.11e-15 |

Canonical K21 RREF rows:

```
[1,0,0,0,0,0,1,0,4,0,0,0,3,5,2,1,0,0,0,0,0]
[0,1,0,0,0,0,3,0,0,0,0,3,2,0,0,6,0,0,0,0,0]
[0,0,1,0,2,0,0,0,0,0,0,2,0,3,0,0,0,0,0,0,0]
[0,0,0,1,0,0,0,5,0,0,3,0,0,0,0,0,0,5,0,0,0]
[0,0,0,0,0,1,0,0,0,0,0,0,0,0,5,0,5,3,0,0,0]
[0,0,0,0,0,0,0,0,0,1,0,3,0,0,0,5,0,0,0,0,0]
[0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,2,3]
```

## Search design

- **`n21_lib.py`**: rank/RREF over F7; exact staged hitting check (float32 GEMM, survivors only) cross-validated against independent int16 brute over all 823542 nonzero codewords; exact D via 10+11 signed meet-in-the-middle; sorted-key prefix-trie stats; exact phi on reachable [1/3,1] (support m≤3, validated max diff 0.0 against tensor_lib.phi_vec on 300k points); near-bad sets E_j and exact arbitrary single-column replacement hitting formula (validated against brute).
- **Roles (150 s wall each, 6 parallel workers, checkpoint every ~10 s, peer state import every ~15–20 s):**

| role | seed | elapsed_s | complete | proposals | feasible_evals | infeasible | order_evals | archive | best R_phi | best D |
|---|---:|---:|---|---:|---:|---:|---:|---:|---|---:|
| anneal1 | 101 | 150.25 | True | 1220 | 568 | 647 | 0 | 80 | 0.9694505041325705 | 7317 |
| anneal2 | 202 | 150.1 | True | 1417 | 481 | 922 | 0 | 80 | 0.9694505041325705 | 7317 |
| colfull | 606 | 150.07 | True | 1444 | 1444 | 0 | 0 | 80 | 0.972639366613679 | 6207 |
| colsa1 | 303 | 150.26 | True | 1960 | 910 | 908 | 0 | 80 | 0.9694505041325705 | 7317 |
| colsa2 | 404 | 150.14 | True | 1247 | 852 | 276 | 0 | 80 | 0.9694505041325705 | 7317 |
| order | 505 | 150.1 | True | 0 | 0 | 0 | 7761 | 31 | 0.9694505041325705 | 7317 |

- **anneal1/anneal2**: mixed SA on RREF generators — single/double/triple/multi entry edits, column shears, multi-shears, swaps/permutations, row sparse adds, row replacement, archive crossover, random column replacements; annealing with limited single-entry repair; restarts from baseline/archive/peer states.
- **colsa1/colsa2**: chains of hitting-preserving single-column replacements (shears + arbitrary feasible column replacements sampled from the exact solution structure of the near-bad constraints), with SA acceptance and recomputed near-bad sets after each accepted state.
- **order**: order/permutation SA (swap/insertion/reversal/block moves) on baseline and archived codes; pure order moves preserve rank, hitting, and D.
- **colfull**: complete enumeration and exact evaluation of all feasible single-column replacements for baseline columns 17,10,3,7,8,16 (and 198/588 of column 5 before the deadline). None of the direct single-column replacements beat baseline; an archived column-replacement candidate with `R_phi = 0.9810031042120668`, D = 7317, pivots [0,1,2,3,5,7,9] was then order-optimized by the order worker to the new best `R_phi = 0.9694505041325705` (pivots [0,1,2,3,4,8,12]).

| column j | |E_j| | feasible v count | tested | best R_phi |
|---|---:|---:|---:|---:|
| 17 | 46 | 98 | 98 | 0.972639366613679 |
| 10 | 94 | 14 | 14 | 0.972639366613679 |
| 3 | 48 | 28 | 28 | 0.972639366613679 |
| 7 | 92 | 28 | 28 | 0.972639366613679 |
| 8 | 48 | 686 | 686 | 0.972639366613679 |
| 16 | 44 | 392 | 392 | 0.972639366613679 |
| 5 | 24 | 588 | 198 | 0.972639366613679 |

(Feasible counts include the trivial v=0; columns 17,10,3,7,8,16 enumerated completely; column 5 reached 198/588 before the deadline. Other columns' feasible counts: j 0/14: 2058, 1/12/13: 33614, 2/4/6: 67228, 9/11/15/18/19/20: 235298; these were sampled via colsa/anneal instead.)

## Best record

`R_phi = 0.9694505041325705`, `R2 = 0.6109684990837678`, `D = 7317`, `pivots = [0, 1, 2, 3, 4, 8, 12]`, rank 7, hitting bad 0/823542 (NEW best).

```
[1,0,0,0,0,0,0,1,0,4,0,0,0,1,2,0,0,5,3,0,0]
[0,1,0,0,0,2,0,0,0,0,0,0,0,0,0,0,2,0,0,0,3]
[0,0,1,0,0,0,0,3,0,0,0,0,0,6,0,0,0,0,2,3,0]
[0,0,0,1,0,0,0,0,0,0,0,3,0,0,5,5,0,0,0,0,0]
[0,0,0,0,1,0,2,0,0,0,0,0,0,0,0,0,0,3,0,2,0]
[0,0,0,0,0,0,0,0,1,0,2,1,0,0,0,0,4,0,0,0,0]
[0,0,0,0,0,0,0,0,0,0,0,0,1,5,0,0,0,0,0,3,0]
```

## Exact candidate validation

`scripts/04_validate_candidate.py` was run on `outputs/final_best_candidate.json`: **12/12 checks pass** (`all_pass=True`), independent int16 brute hitting bad 0/823542, D = 7317 (MITM set == independent 3^14 RREF enumeration), stats match tensor_lib numpy/scalar tries to ≤1.4e-12 (R_J scalar-ref summation order; tolerance 1e-10). `is_baseline_record=False`, `improved_over_brief_value` check = True. See `outputs/04_candidate_validation.json`.

## Files

- `scripts/n21_lib.py`, `scripts/tensor_lib.py` (copied provenance from Phase70 w1), `scripts/search_util.py`, `scripts/03_search_n21.py`, `scripts/04_validate_candidate.py`, `scripts/05_finalize.py`, `scripts/01_verify_baseline.py`.
- `outputs/01_baseline_verification.json`, `outputs/04_candidate_validation.json`, `outputs/final_summary.json`, `outputs/final_best_candidate.json`, `outputs/archive_top.json`, `outputs/final_search_table.json`; per-worker `outputs/states/state_*.json`, `outputs/logs/*.log`.

## Caveats

- Finite stochastic search (150 s × 6 workers under heavy shared-machine load ~69) is not a proof of global optimality and gives no all-n statement; the corridor is unchanged. No `R_phi <= 0` was found. The brief value `.9726393666136968` and our `.972639366613679` differ by 1.78e-14 (summation order); we treat comparisons with a 1e-11 tolerance. R_phi remains the sole live positive entropy relaxation.
