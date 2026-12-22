# Phase85 Pod E w2 — independent fresh n15 K15 D563 structural/order search

**Status: `FINAL` — `BASELINE_ONLY_NO_STRICT_IMPROVEMENT`.**
No strict new n15 best; no `R_phi <= 0`; baseline rank5 + hitting bad0/16806 + D563 maintained. Corridor unchanged; no global proof; EOH out of scope.

## 1. Pinned n15 K15 D563 baseline (independent verification PASS)

- `K15` is canonical RREF over F7: rank 5, pivots `[0,1,2,5,9]`.
- Hitting: bad 0 / 16806 nonzero words (all three: chunked-vectorized, scalar all-16806 loop, projective-line 2801 lines all hit, bad0). Hit-count min 1 / max 10 / mean 4.285969.
- `D(K15)` built by signed MITM splits 7,6,8,5,9 all equal size **563**, sorted base-7 key sets identical, every `d` satisfies `d K^T=0 mod 7`, unique, weight histogram `{0:1,3:2,4:4,5:10,6:12,7:28,8:44,9:70,10:98,11:100,12:106,13:66,14:20,15:2}`.
- Float `R_phi = 0.6874849560509877` (brief `.6874849560509868` differs by 9e-16 due to summation order; both are float roundings of the same exact value). `R2 = 0.42503544806341553`, `R_J = 0.3079638415747925`, `R_full = -0.27497497505775037`; independent scalar dict-trie agrees to 4.0e-14.
- Exact Decimal (own Decimal pi/cos + trie, gradient 80/160):
  `R_phi = 0.6874849560509863193913739811488734606957940985318197437128869930262447344346346` (prec 80; matches brief exact prefix `.68748495605098631939137398114887346069579409853181974371288699302638...` to all 80 printed digits; prec 160 confirms).

## 2. Completed exhaustive work

- **Exhaustive single-column replacement** (`02_sweep_n15.py`, 4 workers, 22.8 s, complete):
  all 15 columns; exact feasible sets over all 16807 vectors per column derived from `B_j = bad set ignoring column j`; `B_j` sizes `[12,6,20,6,14,10,36,4,16,2,8,18,2,38,2]`; feasible full counts `[196,686,4,686,98,56,4,1372,42,4802,196,14,4802,2,4802]`; sign-quotient reps **8881**; exact evals **8881**, rankfail **0**, hitfail **0**; **0 improve, 20 exact ties (sign/gauge), 8861 worse**; best = baseline D563 `R_phi 0.6874849560509877` (exact tie), **no strict improvement**.
- **Structural tools** (`06_tools_n15.py`, 6.7 s, complete):
  - GL(5,7) random row-mixing 100/100 canonical K equal and metrics equal; row swaps 10/10; row scalings 30/30 pure gauge; column sign flips 15/15 exact invariant (D563).
  - Exhaustive single-entry edits: 450 candidates, 199 feasible evals, 251 hitfail, 0 rankfail, **0 improve**, 13 ties, best D563 (tie).
  - Exhaustive single-column shears `v=K_j+a K_k`: 1260 candidates, 679 infeasible by B, 581 feasible evals, 0 rankfail/hitfail, **0 improve**, 21 ties, best D563 (tie).
  - Row replacements `K_i -> a e_j`: 450 candidates, 450 hitfail, 0 feasible.
  - Sparse row additions `K_i += a e_j`: 450 candidates, 199 feasible, **0 improve**, 13 ties.
  - Order probes: identity `0.6874849560509877`; adjacent swaps best = identity tie (`0.6874849560509877`, zero better); all 105 swaps / all 210 insertions: **0 better than identity**; random 100 min `0.7813205576824167`, max `1.2360729565695654`, mean `1.0110618226180779`; identity is an order local optimum with ties. (Exact values in `outputs/06_tools.json`.)

## 3. Fresh-seed multi-method wave (fresh 85xxxx block, distinct from prior phases)

Due to parent `FINALIZE NOW` at ~04:56, the wave was launched with a **25 s wall budget per worker** (instead of the planned several-minute waves); all 8 workers exited 0 and completed their 25 s budget. This is a short fresh wave, not a multi-minute deep wave — recorded honestly. Seeds and exact counts:

| worker | seed | wall s | exact evals/props | best R_phi | D | new best |
|---|---:|---:|---|---:|---:|---:|
| struct SA `saA` | 850201 | 25.0 | 1565 metric evals / 2275 props | 0.6874849560509877 | 563 | 0 |
| struct SA `saB` | 850202 | 25.0 | 1263 / 1982 | 0.6874849560509877 | 563 | 0 |
| struct SA `saC` | 850203 | 25.0 | 1777 / 2463 | 0.6874849560509877 | 563 | 0 |
| order SA `orderA` | 850101 | 25.8 | 5429 order evals / 5 chains | 0.6874849560509877 | 563 | 0 |
| order SA `orderB` | 850102 | 26.7 | 5757 / 5 chains | 0.6874849560509877 | 563 | 0 |
| beam/evolution | 850311 | 25.0 | 2511 evals (mut_col 437, mut_edit 289, shear 104, row 99, gauge 83, cross_col 140, cross_row 11, order 69) | 0.6874849560509877 | 563 | 0 |
| ILS | 850312 | 26.1 | 5080 evals (2 epochs, 2 kicks, 40 struct samples, 5040 full-order-descent evals) | 0.6874849560509877 | 563 | 0 |
| colwalk basin-hop | 850401 | 41.9 | 3549/8881 baseline single-column neighbours in first scan (partial; time budget) | 0.6874849560509877 | 563 | 0 |

Methods exercised in SA/beam/ILS: random-gauge `GL(5,7)` edits (`M=G K` then single/multi entry perturbation, re-RREF), exact-feasible column replacement, column shears, single/multi-entry edits, sparse row additions/replacements, column-wise and row-subset crossover + re-RREF, wide multi-column feasible kicks, random order restarts, full greedy order descent (all swaps+insertions), peer w1 polling (no better peer candidate found). SA/beam/ILS all ran with D free to change (D moved in intermediate states, e.g. D 619/601/509 at early checkpoints) and only accepted rank5 hitting bad0/16806; no state beat baseline.

**Note on colwalk:** the first full scan was cut by the time budget after 3549/8881 neighbours (0 improving found); `07_colwalk_state.json` is annotated `scan_partial=true`. The complete 8881/8881 baseline single-column coverage is delivered by `02_sweep_n15.json`, which found 0 strict improvements.

## 4. Pool validation (own + peer w1/w3/w5/pod outputs)

`08_validate_candidates.py`: scanned 37 JSON/JSONL files, collected **385 unique canonical 5x15 candidates**, all **385 valid rank5 hitting bad0/16806** (0 invalid-hit). Best `R_phi = 0.6874849560509877`, D=563, source = baseline `02_sweep_best.json` (exact baseline tie); `delta_vs_baseline_float = 0.0`; `strictly_below_baseline_float = false`; `new_best_found = false`. No candidate with `R_phi <= 0` or negative R2. Propagation n30/n36 **not applicable** (no strict improvement); no record changes.

## 5. Seeds / provenance

Fresh blocks (not used in prior phases): `850101, 850102, 850201, 850202, 850203, 850301` (tools), `850311` (beam), `850312` (ILS), `850401` (colwalk). Peer poll scanned `members/c7-e-w1`, `c7-e-w3`, `c7-e-w5`, pod outputs. Pinned python `/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`, `CUDA_VISIBLE_DEVICES=""`, `PYTHONDONTWRITEBYTECODE=1`, single-thread BLAS.

## Files

`scripts/`: `base_data.py`, `n15_lib.py`, `dec_lib.py`, `search_lib.py`, `01_verify_baseline.py`, `02_sweep_n15.py`, `03_struct_sa.py`, `04_order_sa.py`, `05_beam_ils.py`, `06_tools_n15.py`, `07_colwalk.py`, `08_validate_candidates.py`, `09_finalize.py`.
`outputs/`: `01_baseline_validation.json`, `02_sweep_n15.json`, `03_saA/saB/saC_state.json`, `04_orderA/orderB_state.json`, `05_beam_state.json`, `05_ils_state.json`, `06_tools.json`, `07_colwalk_state.json`, `08_validation.json`, `FINAL_SUMMARY.json`, `submission.json`, logs incl. `wave_logs/*.log`.
`submission.json` (member root).

Finite search + complete single-column/single-entry/shear/sparse-row neighbourhoods only; not a global proof; corridor unchanged (`3.2588407547461085 <= Theta(C7) <= 3.3176672073940954`); no unconditional Theta.
