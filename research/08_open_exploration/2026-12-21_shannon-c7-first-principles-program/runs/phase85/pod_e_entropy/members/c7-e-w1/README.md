# c7-e-w1 (p85-w1) — Phase 85: fresh random-gauge n15 search

**Status:** baseline-only; **no strict new best** and no `R_phi <= 0`.
Parent issued FINALIZE during coding, so the fresh multi-worker SA/ILS/evolution burst was run for 15 s per worker (4 workers, fresh 85xxxx seeds) after exhaustive single-column replacement and a 4000-proposal random-gauge neighbor probe completed.

## Baseline verification (complete, independent)

- `K15` canonical RREF, rank **5**, pivots `[0,1,2,5,9]`, hitting **bad 0/16806** confirmed by vectorized phase67 evaluator, 16806-bit mask evaluator, and independent pure-Python scalar enumeration over all 16806 nonzero `c in F7^5`.
- `D = 563` confirmed by MITM splits (7,8), (8,7), RREF free-coordinate MITM, and a direct `3^15 = 14,348,907` signed-vector scan; all D sets equal.
- Float `R_phi = 0.6874849560509864` (fast15), `0.6874849560509873` (n15eval); `R2 = 0.4250354480634142`, `R_J = 0.30796384157479384`, `R_full = -0.27497497505775037`.
- Exact Decimal `R_phi = 0.6874849560509863193913739811488734606957940985318197437128869930262447344346429`; agrees with brief `.687484956050986319391373981148873460695794098531819743712886993026237` to `0.0000000000000000000000000000000000000000000000000000000000000000000077344346429`.
- Artifact: `outputs/01_baseline.json`.

## Exhaustive single-column replacement sweep

- All 15 columns x 16806 nonzero replacement vectors tested with exact hitting masks; **17,763 mask-covering candidates**, **17,748 exact rank-5 hitting evaluations** (15 cache duplicates), 30.99 s.
- Best float `R_phi = 0.6874849560509859` (gauge/roundoff tie, not a strict improvement); strict Decimal improvement: **false**.
- Artifacts: `outputs/02_colrepl_base_state.json`, `outputs/02_colrepl.log`.

## Fresh random-gauge structural search

- 4 concurrent workers, seeds distinct prior phases: `gsA` (gauge_sa, seed 850101), `wiA` (wide_ils, seed 850202), `beA` (beam_evo, seed 850303), `gsB` (gauge_sa, seed 850404).
- Moves: random-gauge GL(5,7) row mixing + single/multi entry edits, row replacements, canonical entry edits, column shears, constructive column replacement, random column replacement, sparse row additions, crossover, order swaps/shuffles, multi-edit kicks, gauge-hillclimb + transposed-mask column-finish hitting repair.
- Aggregate: **2203 proposals**, **948 exact rank-5 hitting evaluations**, 1229 hitting rejections, 26 cache hits, 68 accepted moves across 7 chains. Best remains baseline `0.6874849560509864` (D563).
- Fresh gauge-neighbor probe (seed 850505): 4000 random-gauge single-entry proposals, 1187 feasible raw, 574 unique exact evaluations, minimum float `.6874849560509859` (roundoff tie, 0 below baseline by `1e-9`).
- No candidate had float `R_phi < baseline - 1e-9`; no strict Decimal new best. Closest non-baseline archive candidates were Decimal-checked: all `delta_vs_baseline_decimal >= 0` (see `outputs/05_summary.json`).
- **No propagation needed:** n30=n15^2 stays `R_phi=1.3749699121019736`, n36=n21 D7721 (+) n15 stays `1.6343827662191055`; n45 unaffected. Corridor unchanged.

## Files

`scripts/n15_lib85.py` (exact RREF, masked hitting, cached evaluator, Decimal stats, transposed hit masks), `scripts/fast15.py`, `scripts/n15eval.py`, `scripts/phi_collision.py` (verified Phase-67 evaluator copies), `scripts/01_verify_baseline.py`, `scripts/02_colrepl.py`, `scripts/03_search85.py`, `scripts/04_gauge_sample.py`, `scripts/05_finalize.py`; outputs `01_baseline.json`, `02_colrepl_base_state.json`, `03_{gsA,wiA,beA,gsB}.json` + logs, `04_gauge_sample.json`, `05_summary.json`.

**Honest limits:** finite stochastic/local searches only; not a global optimality proof; `R_phi` remains positive.
