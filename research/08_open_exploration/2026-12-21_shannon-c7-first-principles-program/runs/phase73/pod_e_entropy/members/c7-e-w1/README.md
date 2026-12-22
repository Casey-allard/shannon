# c7-pod-e/p73-w1 — Phase 73: D7317 baseline verification, corrected feasible-column machinery, and partial multi-start search

**Status:** PARTIAL search snapshot, finalized on parent order (`c7-pod-e` **FINALIZE NOW**, 2026-12-22 01:11:41 EST). Workers were launched 01:11:27 and SIGTERM'd 01:11:43 (exit 143): each ran only ~13–16 s of its planned 300 s budget. All search counts below are partial; **no worker completed**; **no new best was found**; `R_phi <= 0` was not found. The best record remains the exact D7317 baseline. **Write scope:** only this member directory. **Pinned Python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Headline

- **Baseline re-verified exactly, 31/31 checks PASS** (`outputs/01_baseline_verification.json`, `scripts/01_verify_baseline_p73.py`): rank **7**, pivots **[0,1,2,3,4,8,12]**, staged+independent int16 brute hitting **bad 0 / 823542**, **D = 7317** (10+11 MITM == independent 3^14 RREF free-variable enumeration, symdiff 0, weights equal), `R_phi = 0.9694505041325705` (brief lo exact, diff 0.0), `R2 = 0.6109684990837678`, `R_J = 0.44879245656571154`, `R_full = −0.41908259929044833`, `E_a = 7.405797397545261`, `target = 4.360997153261568`, `C_full = 0.01941101570975692`, `Z = 7.832192218161074`. Three stats paths (`stats_from_D`, `tensor_lib.trie_stats_np`, scalar `trie_stats_ref`) agree within 1.4e-12; `phi_fast == tensor_lib.phi_vec` on 5000 reachable points (maxdiff 0).
- **No new best from this member's own search.** Own partial search best = baseline `0.9694505041325705`, D 7317, bad 0/823542. Peer context reported by parent: w3/w5 order-swap new best `0.9689125033620027` D7317 (order `[0,1,2,3,5,4,6,...,20]`, swap columns 4,5; audited in `members/c7-e-w5/outputs/ptc_phase73_order_probe_audit.json`) — not produced or validated by this member. (Separately, `members/c7-e-w3/outputs/03_order_search.log`, still running at finalize, had already printed `adj-> 0.9677050396321745 wide-> 0.9677050396321745`; parent should check that value.)
- **Methodology finding (Phase73 fix):** Phase72 w1's `feasible_structure` had a coverage bug: it used `bval = 3−cj` for every near-bad row, which for `cj==3` rows allowed only `a·v = 0` instead of `a·v ∈ {0,1}` (hitting-preserving condition is `cj + a·v ∈ {3,4}`: `{0,1}` for `cj=3`, `{0,6}` for `cj=4`). Phase72 `colsa` therefore sampled only a restricted subset of feasible column replacements. Validity was never affected (every sampled candidate was re-checked with exact `column_replace_bad`/`hitting_bad`), only coverage. Phase73 fixes `bval = where(cj==3, 1, 6)` and adds `enumerate_feasible_columns`. True feasible single-column replacement counts around D7317 are `[2058, 8, 33614, 588, 67228, 6, 67228, 67228, 28, 686, 14, 98, 235298, 235298, 2058, 392, 28, 33614, 33614, 235298, 2]` (vs old restricted `[343, 1, 16807, 49, 16807, 1, ...]`), verified against exhaustive `bool_ok_column` for counts ≤ 2500 and enumeration lengths for all 21 columns.
- **Partial own search volume** (9 workers, ~13–16 s each; sum of state snapshots): **197 proposals**, **111 feasible exact evaluations**, 79 infeasible, 120 hit checks, 120 order evals, 7 SA acceptances, 24 feasible-structure builds, 4 rank failures; **107 distinct subspaces** in the union archive. No record below baseline; archive top is the baseline D7317 itself.

## Partial worker table (`outputs/final_search_table.json`, `outputs/states/state_*.json`)

| role | seed | elapsed_s | complete | proposals | feasible evals | infeasible | order evals | archive | best R_phi | best D |
|---|---:|---:|---|---:|---:|---:|---:|---:|---|---:|
| anneal1 (local mixed SA) | 730101 | 12.86 | False | 20 | 10 | 10 | 0 | 17 | 0.9694505041325705 | 7317 |
| anneal2 (wide mixed SA) | 730202 | 13.16 | False | 30 | 14 | 16 | 0 | 20 | 0.9694505041325705 | 7317 |
| colsa1 (feasible col-replace SA) | 730303 | 13.05 | False | 20 | 18 | 1 | 0 | 25 | 0.9694505041325705 | 7317 |
| colsa2 (feasible col-replace SA) | 730404 | 13.16 | False | 21 | 18 | 1 | 0 | 25 | 0.9694505041325705 | 7317 |
| colorder (col + short order SA) | 730505 | 13.09 | False | 2 | 2 | 0 | 120 | 11 | 0.9694505041325705 | 7317 |
| order (order SA, best-biased) | 730606 | 2.82 | False | 0 | 0 | 0 | 0 | 7 | 0.9694505041325705 | 7317 |
| evolve (population crossover/kick) | 730707 | 15.83 | False | 53 | 6 | 43 | 0 | 11 | 0.9694505041325705 | 7317 |
| colfull (exact col enumeration) | 730808 | 16.28 | False | 30 | 30 | 0 | 0 | 31 | 0.9694505041325705 | 7317 |
| sweep1 (single-entry edits) | 730909 | 13.03 | False | 21 | 13 | 8 | 0 | 20 | 0.9694505041325705 | 7317 |

- `colfull` completed exact enumeration for columns **20** (2/2), **5** (6/6), **1** (8/8), **10** (14/14); columns 8,16 (28/28), 11 (98), 15 (392), 3 (588), 9 (686), 0 (2058), 14 (2058) not reached before termination. None improved.
- `sweep1` tested 21 of 882 single-entry edits (0 rankfail, 8 infeasible, 13 feasible); best feasible neighbour `R_phi 0.9912075961761708` (edit row 0, col 13, +2), D 7317.
- `evolve` had 19 row-crossovers, 9 column-crossovers, 9 archive row replacements, 5 wide kicks, 5 shear mixes, 6 sparse multi-edits; 5 repairs all failed.
- Other structural signals: true feasible structure has `|Y| > 1` on every column (old code had `|Y|=1` everywhere); e.g. column 20 has 2 feasible vectors (one nonzero), col 5 has 6, col 1 has 8, col 10 has 14.

## Best rows (unchanged exact D7317 baseline, canonical RREF)

```
[1,0,0,0,0,0,0,1,0,4,0,0,0,1,2,0,0,5,3,0,0]
[0,1,0,0,0,2,0,0,0,0,0,0,0,0,0,0,2,0,0,0,3]
[0,0,1,0,0,0,0,3,0,0,0,0,0,6,0,0,0,0,2,3,0]
[0,0,0,1,0,0,0,0,0,0,0,3,0,0,5,5,0,0,0,0,0]
[0,0,0,0,1,0,2,0,0,0,0,0,0,0,0,0,0,3,0,2,0]
[0,0,0,0,0,0,0,0,1,0,2,1,0,0,0,0,4,0,0,0,0]
[0,0,0,0,0,0,0,0,0,0,0,0,1,5,0,0,0,0,0,3,0]
```

Exact candidate validation of this record via `scripts/04_validate_candidate_p73.py` (`outputs/04_candidate_validation.json`): all structural checks PASS (rank 7, pivots [0,1,2,3,4,8,12], staged bad 0, brute bad 0/823542, D MITM == enum D=7317 with weights, 3 stats paths agree, not worse than baseline); improvement checks are informational (`INFO`, soft) since it is the baseline itself: `delta R_phi = 0`, `delta R2 = 0`, `R_phi_le_zero = False`.

## Search machinery (`scripts/`)

- `n21_lib.py`, `tensor_lib.py`: copied provenance from Phase72 w1 (exact RREF F7, staged hitting, 10+11 MITM D, prefix-trie stats, near-bad sets, exact column-replacement formula).
- `search_util.py`: Phase73 copy; `baseline_matrix()` now returns CURRENT D7317 rows; `old_baseline_matrix()` keeps D6207; **fixed `feasible_structure` bval** and added `enumerate_feasible_columns`.
- `03_search_p73.py`: 9 roles (anneal local/wide, colsa, colorder, order, evolve, colfull, sweep1), checkpoint every ~10 s, peer-state import every ~20 s, exact staged hitting + exact stats.
- `02_run_all.sh`: launches the 9 workers (`bash scripts/02_run_all.sh <seconds>`, default 300).
- `01_verify_baseline_p73.py`: independent baseline verification (31 checks).
- `04_validate_candidate_p73.py`: exact independent candidate validation (int16 brute hitting, D MITM vs 3^14 enumeration, `tensor_lib` np/scalar tries, baseline comparison).
- `05_finalize_p73.py`: aggregates states/archives, writes `outputs/final_*`, `outputs/final_summary.json`, root `submission.json`.

## Files

- Root: `README.md`, `submission.json`, `scripts/`.
- `outputs/01_baseline_verification.json` (+ `.log`), `outputs/04_candidate_validation.json` (+ `.log`), `outputs/final_summary.json`, `outputs/final_best_candidate.json`, `outputs/final_best_rows.txt`, `outputs/final_counts.txt`, `outputs/final_search_table.json`, `outputs/archive_top.json`, `outputs/partial_snapshot_011144.json`.
- `outputs/states/state_<role>.json` (9 partial states), `outputs/logs/<role>.log`, `outputs/logs/_exits.txt` (all exit 143 from parent-ordered termination).

## Caveats

- **Own search is incomplete**: workers were terminated ~14 s into a planned 300 s budget by the parent's FINALIZE NOW order. Counts are partial snapshots, not completed budgets; no optimality conclusion may be drawn from them.
- No `R_phi <= 0`; no improvement below `.9694505041325705` found by this member. Peer-reported/audited `.9689125033620027` is context only; `.9677050396321745` appeared in w3's still-running log and should be verified by the parent.
- Finite stochastic search is not a proof; corridor unchanged; no all-`n` claim, no unconditional Theta claim.
