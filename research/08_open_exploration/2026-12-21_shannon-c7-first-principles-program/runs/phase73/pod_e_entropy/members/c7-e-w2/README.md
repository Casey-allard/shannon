# c7-pod-e/p73-w2 — Phase 73: independent exact D7317 verification + incremental codeword-state deep search

**Member:** `c7-pod-e/p73-w2` (parent `c7-pod-e`; tree `tree-6be26c8968d658d3`).
**Write scope:** only this member directory. **Pinned Python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
**Status:** completed multi-worker search under an urgent parent finalize request; finite stochastic search, not a global-optimality proof; corridor unchanged.

## Headline

- **Baseline independently verified exactly (`outputs/01_baseline_verification.json`, 26/26 checks):** n21 D7317, rank **7**, pivots **[0,1,2,3,4,8,12]**, staged hitting **bad 0**, independent int16 brute **bad 0 / 823542**, exact MITM D **= 7317**, independent free-variable enumeration over all 3^14 = 4,782,969 tuples gives the *identical* D set and weight map (symdiff 0), `R_phi = 0.9694505041325705`, `R2 = 0.6109684990837678`, `R_J = 0.44879245656571154`, `R_full = -0.41908259929044833`, `E_a = 7.405797397545261`, `target = 4.360997153261568`, `C_full = 0.01941101570975692`, `Z = 7.832192218161074`. All brief floats match within 1e-9 (R_phi exact at the lower brief endpoint).
- **Peer ordered record independently re-verified:** Phase73 Pod S w1's `K_peer = K_base[:, [0,2,3,1,5,4,6,...,20]]` gives rank 7, hitting bad 0, D = 7317, `R_phi = 0.9677050396321514` (their reported `.967705039632162` differs by float summation order), `R2 = 0.6110491316828552`; used as the main `peer best` seed (polled alongside Phase73 Pod E w1 states).
- **Deep search executed:** 6 worker roles, 75 s budget each, wall ~90 s total. Five workers completed at the deadline; the `order` worker overran its deadline inside an exhaustive order-descent loop and was terminated at 01:14:10 (last checkpoint 61 s, 1892 order evals). Aggregate: **1683 proposals, 1203 feasible exact evaluations, 1892 order evaluations, 550 colfull candidates tested, 54 repair attempts (0 succeeded), 44 peer records imported**. **Best record after search = `0.9677050396321487`** (`D = 7317`, rank 7, hitting bad 0/823542, pivots `[0, 1, 2, 3, 5, 8, 12]`), which is the peer-ordered D7317 coordinate permutation (tie with Pod S w1 `.967705039632162` within 1.3e-14). **Our own structural moves found no code below the peer ordered record and no `R_phi <= 0`.**
  - vs brief baseline `.9694505041325705`: delta `-1.745464500422e-03` (improved over baseline = True, achieved by using the peer's coordinate order as seed).
  - vs Pod S w1 ordered peer `.967705039632162`: delta `-1.332267629550e-14` (strictly improved beyond peer = False, i.e. float tie).
  - **No `R_phi <= 0` candidate, no negative R2, no counterexample.**
- **Final exact validation:** `scripts/04_validate_candidate.py` on `outputs/final_best_candidate.json`: **13/13 checks pass, all_pass=True** (independent int16 brute hitting, 10+11 MITM D vs independent 3^14 free-variable enumeration, tensor_lib numpy/scalar trie cross-checks; see `outputs/04_candidate_validation.json`).

## Baseline verification (`scripts/01_verify_baseline.py` -> `outputs/01_baseline_verification.json`)

| check | result |
|---|---|
| input shape / RREF rank / pivots / canonical RREF | 7x21, rank 7, [0,1,2,3,4,8,12], input canonical RREF (diff 0), pivot identity block |
| staged hitting bad | 0 |
| independent int16 brute hitting | bad **0** / nonzero total **823542** |
| D via 10+11 MITM | **7317** (contains zero weight-0 vector) |
| D via independent 3^14 free-variable enumeration | **7317**, set symdiff **0**, weight map identical |
| stats: n21_lib.stats_from_D vs tensor_lib.trie_stats_np | max diff 5.684e-14 (tol 1e-10) |
| stats vs tensor_lib.trie_stats_ref (scalar trie) | max diff <= 1.4e-12 (tol 1e-10) |
| brief float range checks (R_phi,R2,RJ,Rfull,Ea,target,Cfull,Z) | all PASS |

## Search design (`scripts/02_search.py`, `scripts/p73_lib.py`, unit tests `scripts/00_selftest_lib.py` 32/32)

- **Incremental exact codeword-state engine** (independent of Phase72 w1's `near_bad_sets` recomputation): `CodeState` maintains `V[a,j] = (aK)_j mod 7` for all **823542** nonzero `a in F7^7` plus per-codeword hit counts `total[a] = #{j: V[a,j] in {3,4}}`. Hitting iff no `total[a]==0`. Updates:
  - column replacement `col_j <- col_j + v`: only column j changes, `V[:,j] += CO@v mod 7`;
  - general **rank-1 lift** `K <- K + u w^T` (sparse `w`): only columns in supp(w) change via `(CO@u) w_c`;
  - this covers single-entry edits, row sparse adds, column shears, arbitrary column replacements and sparse rank-1 lifts.
  - `Overlay` screens multi-step column walks and wide rank-1/lift moves lazily (~`5-40 ms` each) and pays full `buildD`+prefix-trie stats only when a candidate is hitting. Unit tests compare every overlay against a fresh `CodeState` recomputation and against `n21_lib.near_bad_sets` / `stats_from_D` (all 32 PASS).
- **Roles (all 75 s budget, checkpoint every ~5 s to `outputs/states/state_<role>.json`; every feasible evaluation appended to `outputs/queue/<role>.jsonl`; each role polls peer/own states):**

| role | seed | budget_s | elapsed_s | complete | proposals/order_evals | feasible_evals | order_evals | archive | best R_phi | best D |
|---|---:|---:|---:|---|---:|---:|---:|---:|---|---:|
| anneal | 1303 | 75.0 | 75.2 | True | 455 | 180 | 0 | 90 | 0.9677050396321514 | 7317 |
| colfull_a | 1505 | 75.0 | 75.25 | True | 271 | 277 | 0 | 90 | 0.9677050396321514 | 7317 |
| colfull_b | 1606 | 75.0 | 75.1 | True | 279 | 285 | 0 | 90 | 0.9677050396321514 | 7317 |
| colsa_a | 1101 | 75.0 | 75.21 | True | 338 | 230 | 0 | 90 | 0.9677050396321514 | 7317 |
| colsa_b | 1202 | 75.0 | 75.08 | True | 340 | 229 | 0 | 90 | 0.9677050396321514 | 7317 |
| order | 1404 | 75.0 | 61.0 | False | 0 | 2 | 1892 | 2 | 0.9677050396321514 | 7317 |

- **colsa_a / colsa_b**: simulated-annealing chains of hitting-preserving single-column replacements sampled from the exact feasible structure `{v : a.v in {0,3-cj(a)} for all a in E_j}`, plus 2-3-step multi-column walks, column shears and sparse rank-1 lifts; restarts from peer/base/archive seeds; temperatures 0.002-0.06.
- **anneal**: mixed single/double entry edits, row sparse adds, random rank-1 lifts, feasible column replacements, plus near-feasible greedy repair (`repairs`/`repair_ok`/`repair_failed` counts in the state files).
- **order**: exhaustive all-210-swap greedy descent + all insertion/reversal neighborhoods, iterated local search kicks and SA order chains on peer-ordered D7317, base D7317 and archived codes (full exact `OrderEvaluator` on the signed kernel D; matches `stats_from_D` to 1e-12 on identity and random permutations).
- **colfull_a / colfull_b**: enumeration + exact evaluation of single-column replacements from the inherited `search_util.feasible_structure` solution family on the peer-ordered code (columns requested: colfull_a 0,9,8,10,16; colfull_b 3,11,15,14). Progress in the 75 s budget: colfull_a tested 271/342 nontrivial solutions of column 0 (best R_phi 0.99317); colfull_b tested column 3 (0, `r=7` only v=0), column 11 48/48, column 15 48/48, column 14 183/342 (best 1.02305); remaining columns not reached. No improvement.
- **Inherited coverage bug (found independently by Phase73 peer c7-e-w1):** the Phase72 w1 `search_util.feasible_structure` used `bval = 3-cj` for every near-bad row, which for `cj==3` allowed only `a.v=0` instead of `{0,1}` and for `cj==4` only `a.v=0` instead of `{0,6}`. Therefore `estruct`/`sample_feasible_column` and the colfull enumeration explore only a **restricted subset** of feasible column replacements (e.g. D7317 column 0's true solution count is larger than the 343 reported under the buggy structure). Validity is unaffected: every accepted candidate was exactly screened by the incremental `total==0` hit-count invariant and new bests were re-checked with `L.hitting_bad`; final validation is independent. Counts above are for the restricted family.
- **Peer polling** (`p73_lib.poll_peer_records`): reads Phase73 `c7-e-w1/outputs/states/state_*.json` & outputs, and Pod S w1/w2 outputs; every unseen 7x21 matrix is re-evaluated strictly (RREF rank 7 + staged hitting + MITM D + stats) before import; new-best candidates additionally checked with `L.hitting_bad`.

## Search counts

- Aggregate over roles: `accepted=10`, `best_hitting_checks=12`, `chains=9`, `colfull_tested=550`, `feasible_evals=1203`, `improved=12`, `noop_col=50`, `order_evals=1892`, `peer_candidates=44`, `peer_imported=44`, `proposals=1683`, `rejected=412`, `repair_failed=50`, `repairs=54`
- Merged distinct records (states+queue): **1124**, queue lines read: **1193**; all_workers_complete = **False**.
- Full per-role counts are in `outputs/final_search_table.json` and `outputs/final_counts.txt`.

## Best record (`outputs/final_best_candidate.json`)

`R_phi = 0.9677050396321487`, `R2 = 0.6110491316828526`, `R_J = 0.44878989372064737`, `R_full = -0.41908259929045055`, `D = 7317`, `Z = 7.832192218161072`, `E_a = 7.405797397545264`, `target = 4.36099715326157`, `C_full = 0.01941101570975693`; pivots `[0, 1, 2, 3, 5, 8, 12]`; rank 7; hitting bad 0 / 823542.

```
[1, 0, 0, 0, 0, 0, 0, 1, 0, 4, 0, 0, 0, 1, 2, 0, 0, 5, 3, 0, 0]
[0, 1, 0, 0, 0, 0, 0, 3, 0, 0, 0, 0, 0, 6, 0, 0, 0, 0, 2, 3, 0]
[0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 3, 0, 0, 5, 5, 0, 0, 0, 0, 0]
[0, 0, 0, 1, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 0, 0, 0, 3]
[0, 0, 0, 0, 0, 1, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 3, 0, 2, 0]
[0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 2, 6, 0, 0, 0, 0, 4, 0, 0, 0, 0]
[0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 5, 0, 0, 0, 0, 0, 3, 0]
```

## Exact candidate validation (`scripts/04_validate_candidate.py` -> `outputs/04_candidate_validation.json`)

13/13 checks pass (`all_pass=True`), including: shape 7x21, RREF rank 7, pivots, staged hitting bad 0, independent int16 brute hitting bad 0 of 823542, MITM D == independent 3^14 free-variable enumeration sets and weights, stats fast == tensor_lib numpy == scalar trie (<1e-10), improves over baseline, not worse than peer ordered record. Timings: `{"D_mitm": 0.09900593757629395, "stats_fast": 0.010702133178710938, "trie_np": 0.11766910552978516, "trie_ref": 0.4759080410003662, "D_enum": 1.6096618175506592}`.

## Files

- `scripts/n21_lib.py`, `scripts/tensor_lib.py`, `scripts/search_util.py` — copied provenance from Phase72 w1 (reused n21 evaluator/stats/feasible-column structures).
- `scripts/p73_lib.py` — incremental CodeState/Overlay engine, OrderEvaluator, peer polling, state/archive helpers.
- `scripts/00_selftest_lib.py` — 32/32 cross-checks of incremental engine vs fresh recomputation and n21_lib.
- `scripts/01_verify_baseline.py` — exact D7317 baseline verification (26/26 PASS).
- `scripts/02_search.py` — multi-role search (colsa/anneal/order/colfull).
- `scripts/03_finalize.py` — merge states/queues, exact recompute top candidates, write final outputs.
- `scripts/04_validate_candidate.py` — independent exact candidate validation.
- `scripts/05_write_docs.py` — generates this README and `submission.json`.
- `outputs/01_baseline_verification.json`, `outputs/01_baseline_verify.log`, `outputs/04_candidate_validation.json`, `outputs/final_summary.json`, `outputs/final_best_candidate.json`, `outputs/archive_top.json`, `outputs/final_search_table.json`, `outputs/final_counts.txt`, `outputs/states/state_*.json`, `outputs/logs/*.log`, `outputs/queue/*.jsonl`.

## Caveats

- Finite stochastic search (75 s per worker under heavy shared-machine load) is **not** a proof of global optimality and gives no all-n statement; the corridor `3.2588407547461085 <= Theta(C7) <= 3.3176672073940954` is unchanged. No `R_phi <= 0`, no negative R2.
- `R_phi` remains the sole live positive entropy relaxation. Peer ordered record `.96770503963215` is a pure coordinate permutation of the same D7317 code and is independently re-verified here; the task's starting baseline `.9694505041325705` is verified exact.
- Our own search's `colsa`/`anneal`/`colfull` move families inherit the Phase72 w1 `feasible_structure` coverage bug (subset of feasible column replacements); this run is a valid but restricted exploration. No own structural record below the peer ordered D7317 was found in these budgets.
- `order` worker: exhaustive all-210-swap + insertion greedy descent on PEER ordered D7317 found **no improving swap/insertion** (confirms Pod S w1's local optimum at `.9677050396321505`); descent from BASE natural order reproduced the peer order `[0,2,3,1,5,4,6,...]` at `.9677050396321505`. ILS/SA escapes after that did not complete before termination.
