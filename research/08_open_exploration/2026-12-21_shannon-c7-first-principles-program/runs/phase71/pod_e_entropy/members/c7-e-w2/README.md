# c7-e-w2 — Phase 71: independent D2069 baseline confirmation, deep n18 multi-role search/order SA/peer lifts, exact validation

**Member:** `c7-pod-e/p71-w2` (Pod E). **Timeline tree:** `tree-6be26c8968d658d3`. **Status:** FINAL, persisted on parent STOP/FINALIZE order; no further chains launched. **Write scope:** only this member directory. **Pinned Python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Headline

- **Independent baseline confirmation: exact.** Pinned n18 D2069 K rows give canonical RREF rank **6**, pivots **[0,1,2,3,5,9]**, hitting **bad = 0 / 117648**, signed-kernel **D = 2069**, **R_phi = 0.8201487036600299**, **R2 = 0.5210083565049737**.
- **No new record was found.** The best state across every worker (direct anneal, wide-kick random restarts, two coordinate-order SA workers, peer poller/lifter, deterministic polish) remains the pinned D2069 baseline at `R_phi = 0.8201487036600299` (Decimal70 `0.820148703660028165857767889573380878146407734779547047446448609530295`). **No improvement below baseline and no R_phi <= 0.**
- All exact validation checks passed (`VALIDATION OK`) using the reused fast evaluator plus independent `lib66`, a third scalar-python hitting enumeration, exact D set/weight equality, and 70-digit Decimal trie.
- Corridor unchanged: `3.2588407547461085 <= Theta(C7) <= vartheta(C7) = 3.3176672073940954`. No global optimality, no all-n proof, EOH out of scope.

## Best K rows (final, identical to baseline)

```
[[1,0,0,0,0,0,1,0,4,0,0,0,3,5,2,1,0,0],
 [0,1,0,0,0,0,3,0,0,0,0,3,2,0,0,6,0,0],
 [0,0,1,0,2,0,0,0,0,0,0,2,0,3,0,0,0,0],
 [0,0,0,1,0,0,0,5,0,0,3,0,0,0,0,0,0,5],
 [0,0,0,0,0,1,0,0,0,0,0,0,0,0,5,0,5,3],
 [0,0,0,0,0,0,0,0,0,1,0,3,0,0,0,5,0,0]]
```

Exact metrics (`outputs/final_summary.json`, `outputs/06_validation.json`):
`R_phi=0.8201487036600299`, `R2=0.5210083565049737`, `R_J=0.3715502260715797`,
`R_full=-0.3661345472349429`, `HminusL=1.764207812222712`, `E_a=6.359843424194515`,
`target=3.7450739710074648`, `C_full=0.03408358381113028`, `Z=5.836946568352741`.
Independent `lib66`: `R_phi=0.8201487036600299` (fast-minus-lib66 `0.0`), `R2=0.5210083565049746`
(fast-minus-lib66 `-8.881784197001252e-16`), `D=2069` with sets and weights exactly equal.

## Baseline confirmation (`outputs/01_baseline.json`, `outputs/01_baseline.log`)

| check | fast `n18_lib` | independent `lib66` |
|---|---:|---:|
| rank / pivots | 6 / `[0,1,2,3,5,9]` | 6 / `[0,1,2,3,5,9]` |
| RREF equal | yes | yes |
| hitting bad / nonzero | `0 / 117648` | `0 / 117648` (and scalar-python third check) |
| D | 2069 | 2069 (set + weights exactly equal) |
| R_phi | `0.8201487036600299` | `0.8201487036600299` |
| R2 | `0.5210083565049737` | matches |

## Search design and completed budgets

Ran as an 8-process ensemble for a **420 s** worker budget, plus a deterministic polish pass (66.36 s). Logs and per-worker checkpoints in `outputs/`.

| worker(s) | role | wall s | key counts | best R_phi |
|---|---|---:|---|---:|
| w0 | direct anneal low-T (RREF edits, shears, swaps/perms, row sparse add/replace, crossover, repairs) | 418.52 | 7556 proposals, 2509 valid evals, 18 chains | 0.8201487036600299 |
| w1 | direct anneal mid/high-T wide moves + repairs | 418.50 | 7300 proposals, 2301 valid evals, 20 chains | 0.8201487036600299 |
| w2 | direct anneal mixed-seed | 418.44 | 7728 proposals, 2467 valid evals, 20 chains | 0.8201487036600299 |
| w3 | direct evolution/archive crossover | 418.36 | 8076 proposals, 2260 valid evals, 22 chains | 0.8201487036600299 |
| w6 | wide-kick random restarts + bad-count penalty repair + SA | 418.88 | 67 trials, 14004 penalty evals, 7 random hits, 960 SA proposals, 274 valid evals | 0.8201487036600299 |
| w8 | coordinate-order SA worker 1 | 420.07 | 18969 order evals, 21 chains, 4611 accepted | 0.8201487036600299 |
| w18 | coordinate-order SA worker 2 (depth-order moves) | 420.08 | 19313 order evals, 21 chains, 5098 accepted | 0.8201487036600299 |
| w9 | read-only peer poller + n15-factor lifter | 420.49 | 276 polls, 0 n15 candidates seen, 0 lifts attempted | 0.8201487036600299 |
| 02 polish | deterministic exhaustive neighborhood of baseline | 66.36 | see below | 0.8201487036600299 |

Search ensemble worker-seconds: **3353.34 s**; including polish **3419.70 s**.

### Aggregated counts (all worker states, `outputs/final_summary.json`)

- **Direct/subspace search:** proposals **31620** (w0–w3 30660 + w6 960), exact valid evaluations **9811**, unique valid **9811**. Feasible moves: single **2745**, double **1054**, triple **317**, multi **315**, shear **2336**, multi-shear **317**, row-sparse-add **549**, crossover **411**. Rank failures **94**; hitting failures **21441**; repairs attempted **1549**, succeeded **54**, repair steps **14117**, failed **1495**; cache hits **223**; accepted moves **10795**.
- **Coordinate-order SA:** exact order/trie evaluations **38282**, chains **42** (21 + 21), accepted **9709**; proposals: swap **6090**, double_swap **7686**, kshuffle **6883**, insert **5264**, reverse **4223**, block_move **4319**, scramble **2693**, perm **1082**.
- **Wide-kick random restarts (w6):** random trials **67**, penalty evals **14004**, hits **7** (all valid hitting subspaces with R_phi in [1.2678, 1.5064], none improving), SA proposals **960**, valid evals **274**.
- **Peer polling / lifts:** direct and order workers imported **23006** raw peer/state records across polls (some repeatedly re-read; deduped internally); w9 polled sibling outputs **276** times and found **0** n15 rank-5 factor records to lift. Peer w1 `best_known.json` remained the D2069 baseline `0.8201487036600299`; one w1 state (`w18_state.json`) recorded `0.8201487036600281`, a float-summation-level `1.8e-15` difference at the same D2069/true Decimal value (below the 1e-12 adoption threshold), not a substantive record.
- **Record improvements vs baseline: 0.** Improvement log lines across all workers: **0**. `R_phi <= 0`: **false**.
- `outputs/final_summary.json` totals combine worker counts (chains 122 includes direct + order chains; order evals and proposals are disjoint domains).

### Deterministic polish (`outputs/02_polish.json`, `outputs/02_polish.log`)

Exhaustive round-1 neighborhood of baseline, wall 66.36 s, **improved = false**:
- order swaps **153/153** feasible, best `0.8201487036600299`;
- order insertions **306/306** feasible, best `0.8201487036600299`;
- order reversals **153/153** feasible, best `0.8201487036600299`;
- single RREF entry edits **648** trials, **312** feasible, **336** hitting failures, best `0.8201487036600281` (difference ~1.8e-15, float noise, below the 1e-12 adoption threshold);
- single column shears **1836** trials, **219** feasible, **399** hitting failures, **1218** cached, best `0.8201487036600281` (float noise, not adopted).

## Independent validation (`outputs/06_validation.json`, `outputs/06_validation.log`)

All checks true: `rank6`, `rref_canonical`, `rref_equal_lib66`, `hitting_bad0_lib66`,
`hitting_bad0_python_scalar`, `D_set_equal`, `weights_equal`,
`fast_matches_lib66_Rphi_1e-11`, `fast_matches_lib66_R2_1e-11`,
`decimal_matches_fast_Rphi_1e-12`.

- Hitting independently: `lib66` vectorized **0**, scalar-python third enumeration **0** out of **117648**.
- D: fast vs independent `lib66` signed MITM split 9+9, **2069 = 2069**, sets and weights exactly equal.
- Decimal70: `R_phi = 0.820148703660028165857767889573380878146407734779547047446448609530295`,
  `R2 = 0.521008356504971890817095990912725393473224867392198213195894017414530`.
- Timings: independent pass 0.401 s, Decimal70 4.286 s.

## Structural note discovered during the run

For baseline D2069 the trie conditional collision probabilities at positions i=9..17 are all 1
(`Ephi_i = 0` for i>=9), so the first **9** coordinates already separate all 2069 signed kernel
vectors and R_phi depends only on the ordered first 9 coordinates. This explains why tail-only order
moves are inert and motivates the focused order-local scripts `09_order_deep.py`,
`10_combine_order_deep.py`, `11_order_local.py`, `12_combine_order_local.py` (exhaustive <=2 transposition
and <=3 transposition neighborhoods over the active prefix). These scripts were prepared but **not run**
because the parent issued STOP/FINALIZE immediately after the main 420 s ensemble completed.

## Artifacts

- `submission.json` — concise machine-readable final submission (baseline, search counts, best, validation).
- `README.md` — this report.
- `scripts/` — reused `n18_lib.py`, `n15_fast.py`; adapted `01_verify_baseline.py`, `02_deterministic_polish.py`,
  `03_search_n18.py`, `04_order_sa.py`, `05_lift_peer_n15.py`, `06_validate_candidate.py`,
  `07_finalize.py`, `08_build_submission.py`; new `peer_poll.py`; prepared-not-run `09_order_deep.py`,
  `10_combine_order_deep.py`, `11_order_local.py`, `12_combine_order_local.py`; `run_phase71_search.sh`.
- `outputs/`: `01_baseline.json/.log`, `02_polish.json/.log`, `03_search_summary.json`, `03_run.log`,
  `04_run_8.log`, `04_run_18.log`, `05_run.log`, `run_all.log`, `06_validation.json/.log`,
  `07_finalize.log`, `final_summary.json`, `best_known.json`, `baseline_best_known.json`,
  `w0–w3,w6,w8,w18,w9` state/log checkpoints, `smoke_*` logs.
