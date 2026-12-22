# Phase 65 / Pod S / worker `c7-s-w1` — new n15 R_phi record `.701946172904` via anneal from n12new⊕line

**Write scope:** only `runs/phase65/pod_s_spectral/w1_n15_anneal/`. Prior dirs read-only; pinned compute; no git/installs/`__pycache__`/protected/other-pod writes.

## HEADLINE — new n15 R_phi record

**R_phi = 0.7019461729036869**, **D=539**, rank5, hitting all16806 nonzero coefficients **bad0**. Improvement over baseline product n12new⊕L3 `.7115789432432673` by **.009632770339580**. Values (direct validation `03_validate_best_n15.json`):
- R2=.4291714627587324, R_J=.3182126942523338, R_full=−.1876798872364409, E[a]=5.026707944855289, target=2.9600403388104226, C_full=.06251426854509566, Z=4.349988393135243.
- **K15 best rows (RREF, identity order)**:
```
[[1,0,0,3,0,0,3,6,0,1,0,4,0,2,5],
 [0,1,0,0,0,0,0,3,0,0,0,2,0,1,0],
 [0,0,1,0,0,0,6,2,2,5,0,6,0,3,0],
 [0,0,0,0,1,0,0,0,0,0,5,2,3,0,0],
 [0,0,0,0,0,1,2,0,0,3,0,0,0,0,0]]
```
- Provenance: variant **b** of multi-restart SA/repair search, **chain8 step146** (`01_n15_state_b.json`); improved from baseline through candidates `.710319877` (main chain6), `.709217878` (main), `.704173070` (variant c), then `.701946173` (variant b). Validated direct p36.stats on split7+8 D; rank/hitting16806 checked.

## 1. Evaluator / search

- `scripts/n15_lib.py`: RREF 5×15 overF7; hitting check all7^5−1=16806 nonzero coefficients (~0.0023 s); exact D via 7+8 split MITM (`D7=3^7,D8=3^8`, syndrome match inF7^5), baseline D459; vectorized `fast_stats_m3.py` m≤3 stats (~0.002 s baseline); RREF cache.
- `01_anneal_n15.py`: multi-restart SA/repair from n15baseline, old D141⊕L3, D141orig⊕L3, D153old⊕L3, n9best⊕n6min, n9best⊕L3⊕L3, n6min⊕n9best; random penalty-anneal trials; mutations single/two-entry, column swaps/perms, crossover, row replacement; invalid hitting repaired by random wall-climb (bad count); SA T {.004,.008,.015,.025}; diversity archive cap3 per (D, round Rphi).
- Parallel variants b,c (different seeds, shorter chains) launched to increase coverage.
- **Partial coverage (stopped at checkpoints to deliver promptly; states complete=false):**

| run | chain reached / planned | proposals | valid evals | unique valid per-run | best Rphi | best D | seconds |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| main `01_n15_state.json` |16/40 (L650) |23,674 |4,534 |4,453 |.709217878285 |445 |316.36 |
| **b** `01_n15_state_b.json` |14/28 (L520) |13,422 |3,206 |3,152 |**.701946172904** |**539** |244.36 |
| c `01_n15_state_c.json` |15/28 (L520) |13,501 |3,068 |3,018 |.704173070092 |563 |246.85 |
| **total** | — |**50,597** |**10,808** |**10,623 sum** |**.701946172904 validated** |**539** | — |

Planed chains not completed; checkpoints saved; no claim of exhaustive search.

## 2. All2401 n15 shear scan from new n12 record (`02_n15_shears.json`, 12.46 s)

All s∈F7⁴ rank-1 shears `K15 rows=[K12new_i|s_i,0,0]+[0_12|L3]` scanned: D range437–665, **best Rphi=.71157894324327 at s=[0,0,0,0]** = baseline product; no shear improved baseline. (Anneal found non-shear/non-product rank5 subspaces achieving .701946 and .704173.)

## 3. Validation / additivity checks

- `03_validate_best_n15.py` re-evaluates best across states using independent p36.stats and split7+8 D: source b, rank5, hitting_bad0/16806, D539, Z4.349988393135243, metrics above; baseline below flag true.
- Searches also found D445 .709217878285 (main), D563 .704173070092 (c); all valid rank5/hitting0 by evaluator/cached RREF.
- No R_phi≤0; no proof global n15 minimum; stochastic/partial coverage; no finite-only `Theta(C7)` claim; corridor unchanged.

## Files/reproduce

- `scripts/fast_stats_m3.py`, `n15_lib.py`, `01_anneal_n15.py`, `01_anneal_n15_b.py`, `01_anneal_n15_c.py`, `02_n15_shears.py`, `03_validate_best_n15.py`.
- `outputs/01_n15_state.json`, `_b.json`, `_c.json`, `02_n15_shears.json`, `03_validate_best_n15.json`, `summary.json`, logs `anneal_n15.log`, `anneal_n15_b.log`, `anneal_n15_c.log`, `n15_shears.log`.
- `README.md`, `submission.md`, `submission.json`.

No files outside scope; no `__pycache__`.
