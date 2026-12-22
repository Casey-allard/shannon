# Phase 83 Pod E w1 — fresh-gauge structural / column-replacement / shear search on n27 K27 (baseline remains best)

Member: `c7-pod-e/p83-w1`; pod `pod_e_entropy`; Phase 83 (goal round 82, timeline solve-phase83); parent `c7-pod-e`. Generated 2026-12-22 04:31.

## Result first

- **NO new record. No candidate strictly below baseline; no `R_phi <= 0`; no negative R2.** Baseline n27 `K27` remains best found: rank 9, RREF = input, pivots `[0,1,2,3,4,7,11,21,22]`, exact hitting `bad 0 / 40,353,606`, `D = 84,931`, `Decimal140+` `R_phi = 1.2437452145094772325434042297237070194669462092620277167148984092490606068025168781020069665759172805087583108711795002978598757581328752679639506677166024463461054845520...`.
- **Brief typo handled:** the printed rows 0–6 of K27 had 24 entries (missing trailing zeros). Right-padding them with three zeros recovers `blockdiag(K21 D7721, K6best)`, identical to the canonical RREF in Phase81 `n27_lib.py`; used everywhere here (`00_verify_baseline.py` asserts equality).
- **Baseline independently verified** (`outputs/00_baseline_verification.json`):
  - rank 9, RREF=input, pivots `[0,1,2,3,4,7,11,21,22]`.
  - hitting bad **0** by C++ pivot-restricted enumeration (0.06–0.11 s), Python numpy pivot-restricted enumeration (0.76–0.98 s), analytic block check (`K21 bad 0/823,542`, `K6 bad 0/48`), and **full direct enumeration of all `7^9-1 = 40,353,606` nonzero coefficient rows** (6.6 s).
  - `D = 84,931`; MITM split 13+14 (C++ 0.21–0.36 s) equals Python split 13+14, Python split 14+13 (independent partition), and exact Cartesian product `D21(7721) x D6(11)`; all rows in signed kernel; 84,931 unique rows; sorted-row SHA256 `d8d21fc63e8e6233ca56436817cd1c95cf26ed423b4c6d6212612e85b2fa759c`.
  - C++ float stats match brief pins to ≤5e-15: `R_phi 1.2437452145094792`, `R2 0.7755337971462559`, `R_J 0.5620598867419426`, `R_full -0.42000420806012073`, `E_a 9.265642064456994`, `target 5.456190130131174`, `C_full 0.006498486846214766`, `Z 14.101930717569084`.
  - **Decimal exact** (prec 170, exact product factorization `D27 = D21 x D6` splitting trie levels at 21; 2.5 s):
    `R_phi = 1.2437452145094772325434042297237070194669462092620277167148984092490606068025168781020069665759172805087583108711795002978598757581328752679639506677166024463461054845520...`
    which **matches the brief Decimal string** to all 100 printed characters (the brief continues `…`); `R2 = 0.7755337971462545657809017993362489146993501591113014963158636178287042901606977713311139204600528267…`, `R_J = 0.5620598867419434212207259591342545896439088668100646411057078446006187451055563849622665816901551776…`, `R_full = -0.420004208060121296643377001113907276698270065522888301230499162073273850028119839277275891347756024268…`, `E_a = 9.2656420644569915290966445063905868354367689941743434470910924179754085712723594543790136184349098222…`, `target = 5.456190130131173705210753305680260322508057333095943597249841964902170749704568342929098266709213375445…`, `C_full = 0.0064984868462147659266747291406077511929952490992495141313099026402659773074988600909652948310438544666…`, `Z = 14.1019307175690799678611825283172568966755090783888997721502758402324149149061947324511406023203199120…`.

## Fast exact n27 evaluator (`scripts/n27fast.cpp` + `n27fast.py`, `scripts/n27lib.py`)

- C++ `libn27fast.dylib` (Apple clang `-O3`):
  - `hit_bad`: pivot-restricted exact bad count, `A^9`, `A={0,1,2,5,6}` (1,953,125 rows) with 18 free columns; **0.06–0.11 s** (vs Python numpy 0.76–0.98 s, vs full 7^9 direct 6.6 s).
  - `hit_tables`: exact per-column single-hit tables `E[j]` from restricted enumeration (free columns from the same `A^9` pass; pivot columns from `{3,4} x A^8`); returns `bad` and all `E[j]={A,cj}`; 0.8 s single pass (1.6 s with count pass), Python numpy reference took 4.9 s and produced identical sets.
  - `buildD_stats`: exact signed-kernel D by MITM split 13+14 (3^13=1,594,323 and 3^14=4,782,969 signed vectors), 3-pass radix sort on packed base-7 syndrome keys, cross-product merge, exact trie stats with Kahan-compensated mass accumulation; **0.27 s** per candidate (0.36 s with D output); C++/Python D digests equal on baseline and on validated candidate.
  - `order_eval_signed`: exact order-sensitive trie stats on a fixed D; **~0.03 s** per order evaluation.
- Python `n27lib.py`: RREF mod 7, exact hitting checks (pivot + full direct), restricted `hit_tables_restricted`, column-replacement feasibility structure + enumeration/sampling, signed-kernel MITM (generic n), float stats, Decimal high-precision trie (with `phi`/`ln` caches, Machin pi), JSON helpers.
- C++ and Python evaluators are cross-checked against each other on baseline D (set equality by sorted-row digest) and against Decimal exact values.

## Feasibility theory (rank 9 hitting, column replacement)

For RREF `R` (9×27) that is hitting, replacing column `j` by `R[:,j]+v` (`v in F7^9`) preserves hitting **iff** for every coefficient row `a in E[j]` (the rows whose unique `{3,4}`-hit is at column `j`, with value `cj = (aR)_j in {3,4}`), one has

- `a·v in {0,1}` when `cj=3`,
- `a·v in {0,6}` when `cj=4`,

and rank remains 9 (re-checked by RREF). This is the general rank-r condition; `E[j]` rows are found exactly by `hit_tables`. The solution set is an affine-subspace union; `feasible_column_structure` enumerates all of it exactly as `v = v0(y) + sparse/dense free(dim-r)`, total `|Y| * 7^(dim-r)` with `dim=9`.

**Brute validation** (`05_feasibility_check.py`, `outputs/05_feasibility_check.json`, all PASS):
- column 12: `|E[12]|=202`, feasible total 98 (97 nonzero); all 97 nonzero feasible vectors applied → rank9 and `hit_bad=0` for all (0 rank fails, 0 hit failures).
- all 54 single-entry edits `v = delta*e_i` on column 12: feasible-set membership agrees with `hit_bad==0` on every rank-9 case (0 mismatches; 13 feasible hits).
- 60 random vectors outside the feasible set: all rank9, **0** hitting (`hit_bad>0` for all).

## Search performed

Fresh seed namespace **83xxxx** (documented prior phases used 801xxx/811xxx/821xxx; 83xxxx unused): `830000` smoke, `830001`–`830003` structural SA, `830010`–`830011` order SA, `830500` feasibility test. Domain sweeps are deterministic. All runs pinned `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1`, pinned Python `/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

### A. Exhaustive feasible single-column replacement sweep (deterministic)

Baseline feasible-set sizes (nonzero) computed exactly: col12=97, col4=195, col9=195, col15=685, col8=1371, col13=1371 (most constrained columns). Exact D stats for every candidate (no hitting check needed by theorem, rank9 checked):

| col | planned nonzero | evaluated | status |
|---|---:|---:|---|
| 12 | 97 | 97 | complete |
| 4 | 195 | 195 | complete |
| 9 | 195 | 195 | complete |
| 15 | 685 | 68 | partial (stopped at ~2-core CPU budget) |
| 8 | 1371 | 0 | not run |
| 13 | 1371 | 0 | not run |

- **555 distinct feasible replacements evaluated; 0 rank failures; 0 strict improvements below baseline (threshold 1e-10).**
- min `R_phi = 1.2437452145094783` (delta `-8.88e-16` — float-rounding tie; candidate `j=4, v=[0,0,0,0,5,0,0,0,0]`; exact Decimal audit below); 4 records within 1e-9 of baseline (all exact-tie class, `D=84931`); next distinct values jump to `1.265570327149649` (`+0.021825`), `1.272215081471…`, etc.
- **D changed freely**: 25 distinct `D` values across the sweep, range **68,277–115,211**; every one worse or a tie. Best non-tie: `j=4, v=[0,0,0,0,0,0,0,2,0]`, `R_phi 1.265570327149649`, `D=84931`, pivots `[0,1,2,3,4,7,9,11,22]`.

### B. Fresh-seed structural SA / column-SA / random-gauge / hybrid (`20_search.py`)

| tag | mode | seed | requested | exact evals | accepts (worse) | generic hit/nonhit | best `R_phi` | new best |
|---|---|---:|---:|---:|---:|---:|---|---|
| w1_colsa_830001 | colsa (batched feasible columns, restarts) | 830001 | 170 s | 97 | 5 (0) | – | 1.2437452145094792 | 0 |
| w1_gauge_830002 | gauge_colsa (random column permutation + signs gauge per chain) | 830002 | 170 s | 100 | 4 (0) | – | 1.2437452145094792 | 0 |
| w1_hybrid_830003 | hybrid (feasible batches + shears/entries/row replacement/rank-1, hit-checked) | 830003 | 170 s | 90 | 7 (0) | 4 / 4 | 1.2437452145094792 | 0 |
| w1_order_830010 | order_sa (coordinate-order SA on fixed D) | 830010 | 45 s | 8 feasible + 138 order | 43 | – | 1.2437452145094792 | 0 |
| w1_order_830011 | order_sa | 830011 | 45 s | 22 feasible + 119 order | 39 | – | 1.2437452145094792 | 0 |

- Structural workers: **287 exact candidate evaluations** (283 feasible-column proposals + 4 generic hitting candidates; all rank9/hitting), **0 improvements**; accepted moves were exact ties/worse; generic proposals: 8 tried → 4 non-hitting, 0 rank failures; no `R_phi <= 0`.
- Order SA: **257 order evaluations**, 81 accepted order moves; the two order workers also made 30 feasible-column evaluations. Best stays baseline; all accepted orders are exact ties/worse (expected from Phase81 identity-optimal n6/product structure). Order moves were expensive because each accepted order triggers a full state rebuild (hit tables), so only 257 were completed.
- Combined totals: **872 non-order exact candidate evaluations** (555 sweep + 287 structural SA + 30 order-worker feasible) and **257 order evaluations** (1,129 records total); **no strict improvement**; global best remains baseline. Global non-order `D` took **102 distinct values, 67,155–142,839** — D changed freely.
- **36 records lie within 1e-9 of baseline float** (20 non-order: 4 sweep + 14 feasible + 2 shear; 16 order); all are float-rounding ties (see exact audit below). **Best genuine non-tie candidate:** `R_phi = 1.2449317357122505` (`delta = +0.0011865212027712957`), `D=84931`, pivots `[0,1,2,3,5,6,9,13,19]`, from order-SA worker feasible move `j=25, v=[0,0,5,0,0,3,0,0,0]` (saved in `outputs/search/`); best non-tie from the sweep alone is `1.265570327149649` (`+0.021825`). `outputs/90_aggregate.json` lists all top candidates.

### C. Exact audit of the top float-lower candidate

See `outputs/validate_sweep_top_tie_D84931.json` (run `40_exact_validate.py --prec 140 --direct`):
- candidate `K` = baseline with column 4 += `5e_4` (from sweep; same RREF pivots `[0,1,2,3,4,7,11,21,22]`).
- rank 9; RREF; hitting bad **0** by C++ hit_bad, Python pivot enumeration, and full direct enumeration of all **40,353,606** nonzero coefficient rows.
- `D=84,931` (C++ MITM), `D_python` equal set/digest (`7ddb217b0b4eb78037517f09c4f6aca20c947eaea18b24d494aedce6535a7b7f` — genuinely different D from baseline `d8d21f…`), all rows in signed kernel, unique rows 84,931.
- float C++ `R_phi=1.2437452145094783` (below baseline float by 8.9e-16); Decimal140 exact audit: `delta vs baseline = +1.0533604933228339755366e-139` (positive, at precision tail), tolerance `1e-130`, `exact_tie_within_tol = true`, `strictly_below_baseline_meaningful = false`; **not a genuine improvement** (exact tie within tolerance).
- Best non-tie candidate file `outputs/candidates/w1_sweep_best_nontie_j4_D84931.json` saved for reference (`R_phi 1.265570327149649`, far above baseline).

## Interpretation / caveats

- Exhaustive coverage is complete only for feasible single-column replacements of columns **12, 4, 9** (487/487 nonzero); columns 15/8/13 were partially/not run due to the ~2-core effective CPU quota and prompt-finalize request. All other columns (and pivot columns 0,1,2,3,7,11,21,22 beyond those) were not exhaustively swept.
- Stochastic SA budgets were short (170 s ×3 structural, 45 s ×2 order under heavy CPU contention); they explored D changes (e.g., D sizes 68k–115k in sweep; SA queue records include many distinct D) with no strict improvement. They are not a global proof over rank-9 hitting n27 codes.
- Finite local/stochastic search only: **no global proof over n27, no all-n proof, no unconditional Theta**. Corridor unchanged: `3.2588407547461085 <= Theta(C7) <= 3.3176672073940954`. EOH out of scope.

## Files

- `README.md`, `submission.json`, `submission.md`
- `scripts/`: `n27lib.py` (Python evaluator/Decimal/feasibility), `n27fast.cpp` + `n27fast.py` (C++ fast evaluator), `p83lib.py` (state/candidate helpers), `00_verify_baseline.py`, `05_feasibility_check.py`, `10_sweep_small_cols.py`, `20_search.py`, `40_exact_validate.py`, `90_finalize.py`, `libn27fast.dylib`
- `outputs/`: `00_baseline_verification.json`, `05_feasibility_check.json`, `10_sweep_small_cols` plan `enum/sweep_plan.json`, `enum/queue_sweep.jsonl` (555 records), `search/` (queues, improvements logs, states, summaries w1_*), `candidates/` (validated tie + best non-tie), `validate_sweep_top_tie_D84931.json`, `90_aggregate.json`, `BEST_ROWS.json`, `submission.json`, `logs/`.

## Reproduce (pinned)

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase83/pod_e_entropy/members/c7-e-w1
PY=/opt/homebrew/opt/python@3.15/bin/python3
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
clang++ -O3 -std=c++17 -shared -fPIC -o scripts/libn27fast.dylib scripts/n27fast.cpp
$PY -B -W error scripts/00_verify_baseline.py
$PY -B -W error scripts/05_feasibility_check.py
$PY -B -W error scripts/10_sweep_small_cols.py --cols 12,4,9 --workers 2 --tag sweep
$PY -B -W error scripts/20_search.py --mode colsa --seed 830001 --seconds 170 --tag w1_colsa_830001 --batch 4 --temp 0.012 --tau 20 --max-steps 45
$PY -B -W error scripts/20_search.py --mode gauge_colsa --seed 830002 --seconds 170 --tag w1_gauge_830002 --batch 4 --temp 0.02 --tau 20 --max-steps 40
$PY -B -W error scripts/20_search.py --mode hybrid --seed 830003 --seconds 170 --tag w1_hybrid_830003 --batch 4 --temp 0.012 --tau 20 --max-steps 50 --generic-prob 0.3
$PY -B -W error scripts/20_search.py --mode order_sa --seed 830010 --seconds 45 --tag w1_order_830010 --temp 0.01
$PY -B -W error scripts/40_exact_validate.py --candidate outputs/candidates/w1_sweep_top_j4_D84931.json --label sweep_top_tie_D84931 --prec 140 --direct
$PY -B -W error scripts/90_finalize.py
```
