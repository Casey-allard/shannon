# c7-e-w1 (p67-w1) — Phase 67: deep multi-start anneal/evolution on n15 rank-5

**Member:** `c7-pod-e/p67-w1` (assigned n15 search; n18 assigned to w2).  
**Verdict:** **NEW n15 R_phi RECORD** — `R_phi = 0.687484956050987` (exact Decimal `0.687484956050986319391373981148873460695794098531819743712886993026...`) versus baseline record `0.701946172904`. Improvement **`0.014461216852697`**. `D=563`, rank 5, hitting `bad=0/16806`. **No candidate with `R_phi <= 0` found.** Stochastic search only; not a global proof.

## 1. Baseline verification (`outputs/verify_baseline.json`, `outputs/verify_baseline.log`)

Baseline = brief n15 record (RREF, identity order, pivots `[0,1,2,4,5]`):
```
[1,0,0,3,0,0,3,6,0,1,0,4,0,2,5]
[0,1,0,0,0,0,0,3,0,0,0,2,0,1,0]
[0,0,1,0,0,0,6,2,2,5,0,6,0,3,0]
[0,0,0,0,1,0,0,0,0,0,5,2,3,0,0]
[0,0,0,0,0,1,2,0,0,3,0,0,0,0,0]
```
Verified with the reused Phase-65 `n15eval.py` evaluator: rank 5, `bad=0/16806` brute, `D=539`, `R_phi=0.7019461729036829`, `R2=0.4291714627587311`, `R_J=0.3182126942523382`, `R_full=-0.1876798872364418`, `HminusL=1.4701731768522617`, `Ea=5.02670794485529`, `target=2.9600403388104235`. High-precision Decimal reproduces the brief exact `.7019461729036831534...` to 1e-18.

Coordinate-order sweep on the baseline (`outputs/01_order_baseline.json`): all 105 swaps give best `.7019461729036833` (no genuine improvement, 0 below by >1e-12); 6 SA restarts x 2500 order iterations (15,006 order evals) return to the same baseline value — identity order is order-optimal at float-noise level for the baseline.

## 2. New n15 record (primary format: canonical RREF rows, identity order)

**K (5x15 RREF over F7), pivots `[0,1,2,5,9]`:**
```
[1,0,0,3,4,0,0,1,0,0,2,0,1,0,0]
[0,1,0,2,0,0,0,3,0,0,0,0,6,0,3]
[0,0,1,0,0,0,2,0,0,0,0,5,0,3,0]
[0,0,0,0,0,1,0,0,5,0,5,3,0,0,0]
[0,0,0,0,0,0,0,0,0,1,0,0,5,0,3]
```

Exact metrics (float64; all methods agree <=1.7e-14):
- rank **5**, hitting **bad 0 / 16806** nonzero codewords, `D = 563`
- **R_phi = 0.687484956050987** (n15eval ref; fast15 0.6874849560509868; independent phase66 lib_eval agrees 1.6e-14)
- **R2 = 0.4250354480634146**, **R_J = 0.3079638415747898**, **R_full = -0.2749749750577499**, **HminusL = 1.4701731768522621**
- `Ea = 5.228641366336081`, `target = 3.0789513795739736`, `C_full = 0.060568737339024195`, `Z = 4.349988393135243`
- **Decimal (60 digits): `R_phi = 0.687484956050986319391373981148873460695794098531819743712886993026237`**
- `D` weight histogram: `{'0': 1, '1': 0, '2': 0, '3': 2, '4': 4, '5': 10, '6': 12, '7': 28, '8': 44, '9': 70, '10': 98, '11': 100, '12': 106, '13': 66, '14': 20, '15': 2}`

The search itself found the same subspace at a non-identity coordinate order `order = [0, 1, 3, 2, 4, 7, 10, 6, 11, 14, 8, 12, 9, 13, 5]` with raw RREF rows:
```
[1,0,3,0,4,0,1,0,2,1,0,0,0,0,0]
[0,1,2,0,0,0,3,0,0,1,0,0,0,0,6]
[0,0,0,1,0,0,0,0,0,0,2,0,5,3,0]
[0,0,0,0,0,1,0,0,0,4,0,0,0,0,5]
[0,0,0,0,0,0,0,1,5,0,0,5,3,0,0]
```
(`R_phi=0.6874849560509868` at that order). Permuting the columns by `order` and re-canonicalizing to RREF gives the primary identity-order record above; the Decimal values of the permuted and normalized representations agree to <1e-45 (last-digit accumulation only).

**Discovery:** deterministic baseline polish found shears improving to `.6978121118654377` (D555) then `.6961319706810656` (D547); chain 12 (restart 12) found a column-shear move to `.6875782742880445` (D563), whose order polish improved to `.6874849560509868`. Best trajectory:
| wall s | tag | D | R_phi |
|---|---|---|---|
| 0.01 | baseline\|single | 539 | 0.701946172903684 |
| 0.59 | baseline\|shear | 555 | 0.697812111865438 |
| 0.60 | baseline\|shear | 547 | 0.696131970681066 |
| 42.81 | col_shear | 563 | 0.687578274288045 |
| 43.01 | chain_best_orderp | 563 | 0.687484956050987 |

## 3. Independent validation (`scripts/03_validate_best.py`, `outputs/03_validate_best.json`)

`all_validation_checks_ok = True`. Checks:
- rank 5, RREF; brute hitting by Phase-65 `n15eval.bad_count` = **0** and independent 16806-bit column mask = **0** (total 16806 nonzero codewords); normalized record also bad 0.
- `D=563` confirmed four ways: MITM split (7,8), split (8,7), RREF free-coordinate MITM, and **direct scan of all 3^15 = 14,348,907 signed vectors** (`D_direct_3^15_size=563`, set-equal to MITM).
- stats agree: fast15 vs phase65 n15eval max abs diff `4.44e-15`; independent phase66 w2 `lib_eval` recursion vs n15eval max abs diff `1.64e-14`.
- high-precision Decimal reproduces the baseline brief exact value and gives candidate `R_phi = 0.687484956050986319391373981148873460695794098531819743712886993026237`; candidate is strictly below baseline and below `.701946172904`; not <=0.

## 4. Search design and exact budget (`scripts/02_deep_search.py`, `outputs/02_deep_search_results.json`)

One single run, seed 67001, wall **332.41 s** (330 s budget + final polish/validation bookkeeping), exact **71453 candidate evaluations** and **162289 proposals/move attempts**, **103 chains/restarts** (resumable checkpoint `outputs/02_checkpoint.json` saved throughout; resume support implemented).

Evaluator `scripts/fast15.py` (exact, validated to ~1e-15 against phase65 `n15eval.py`): closed-form phi envelope; exact signed-kernel MITM over the 10 RREF free columns (5+5) with precomputed digitwise target tables; sorted base-3 trie DP for `R_phi/R2/R_J/R_full/HminusL`; precomputed 16806-bit hitting masks for all 7^5 column functionals (hitting check = 15 big-int ORs, ~30 microseconds).

Move classes (attempts / feasible hitting / accepted / best R_phi seen):
| move | attempts | feasible | accepted | best R_phi |
|---|---:|---:|---:|---:|
| col_shear | 16746 | 8138 | 1298 | 0.687578274288045 |
| col_swap | 5519 | 5519 | 2430 | 0.687578274288045 |
| crossover | 11114 | 2139 | 161 | 0.701946172903683 |
| multi_edit | 30450 | 2338 | 132 | 0.709661057297629 |
| multi_shear | 8148 | 1084 | 73 | 0.700585036588904 |
| order_move | 22266 | 22266 | 9840 | 0.687578274288045 |
| random_repair | 9392 | 2371 | 100 | 0.714349013342804 |
| row_replace | 13831 | 252 | 17 | 0.715036683552973 |
| row_sparse_add | 13780 | 3443 | 465 | 0.696049811650999 |
| single_edit | 27623 | 11048 | 1841 | 0.695918887097583 |

- **Key moves:** single-entry RREF edits; multi-entry edits k=2,3,4,5,6,8; column shears and multi-shears (2-4 sequential); column swaps; sparse row additions k=1,2,3,4,6; row replacements (dense/sparse/from-archive+noise); crossover (3+2 rows, 5-of-10 rows, row-wise crossover, optional mutation) over an 80-key parent pool; random-repair (uniform random start) and kicked-repair (perturbed current best/parent) using greedy bad-count hillclimb over single edits/shears/row adds via exact masks; SA/Metropolis acceptance with per-chain temperature schedules.
- **Order moves:** swap, insertion, segment reversal, block rotation; SA over order on cached D; all-105-swap polish after each chain and in deterministic polish.
- **Deterministic polish (all neighborhoods):** on baseline and final best, all 450 single-entry edits, all 1260 column shears, all 105 column swaps. Initial polish: single feasible 199 (best .7019461729036833, 0 below baseline), shears feasible 688/1260 with **24 below baseline** and best **.6961319706810656** (D547), swaps 105 with 25 below baseline; best after initial polish `.6961319706810656`. Final polish around the record: single feasible 200 (best .6874849560509868, 24 below baseline), shears feasible 581/1260 (best .6874849560509868, 45 below baseline), swaps (best equal) — no single edit/shear/swap improves the final record; `improved=False`.
- Counts: accepted moves 16357, infeasible proposals 93242, same-key 31, polish evals 1878, order-polish evals 10815, repairs attempted 9392 / succeeded 2394 / failed 6998, repair steps 415142, throughput 215.0 full evals/s.

## 5. Conclusions / honesty

- **New n15 rank-5 hitting record:** `R_phi = 0.6874849560509863...` (Decimal), float64 `0.687484956050987`, `D=563`, `bad=0/16806`, `R2=0.4250354480634146`, rank 5, validated independently (including direct 3^15 signed-kernel enumeration). It beats `.701946172904` by **0.014461216852697**.
- **No `R_phi <= 0` candidate** was found; no claim of global optimality of this subspace, rank, or R_phi (stochastic search only).
- Corridor unchanged; no unconditional Theta claim. n15 only per assignment; n18 search is w2's scope.
- Earlier `scripts/01_order_baseline.py` baseline-order sweep and `scripts/02_deep_search.py` both used the pinned interpreter with `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 ... -B -W error`.

## Files
`scripts/verify_baseline.py`, `scripts/n15eval.py`, `scripts/phi_collision.py`, `scripts/fast15.py`, `scripts/01_order_baseline.py`, `scripts/02_deep_search.py`, `scripts/03_validate_best.py`, `scripts/04_order_sa_best.py` (dedicated order SA prepared; not run after parent stop order).  
`outputs/verify_baseline.json`, `outputs/verify_baseline.log`, `outputs/fast15_selftest.log`, `outputs/01_order_baseline.json`, `outputs/01_order_baseline.log`, `outputs/02_deep_search_results.json`, `outputs/02_deep_search.log`, `outputs/02_checkpoint.json`, `outputs/03_validate_best.json`, `outputs/03_validate_best.log`.  
`README.md`, `submission.json`.
