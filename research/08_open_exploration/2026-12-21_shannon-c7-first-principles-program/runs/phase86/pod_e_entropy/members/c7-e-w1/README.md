# c7-e-w1 (p86-w1) — Phase 86: fresh random-gauge structural search on n12 D153

**Status:** baseline-only. **No strict new best** below exact `.5590882802896152056630725901889...` and **no `R_phi <= 0`**. Corridor unchanged.
Parent issued FINALIZE at ~35 s wall; the four SA/ILS/beam/column workers were stopped and persisted their last 32 s snapshots; exhaustive single-column sweep, exhaustive small-count two-column replacements and Decimal200 audit completed.

## Baseline verification (complete, independent)

- `K12` canonical RREF, rank **4**, pivots `[0,1,2,3]`, hitting **bad 0 / 2400** by fast vectorized check, 2400-bit column masks, independent pure-Python scalar scan over all 2400 nonzero `c in F7^4`, and independent pure-Python `own12_eval`.
- `D = 153` confirmed by fast MITM, three independent dict MITMs (free-column splits 4+4, 3+5, 5+3), and a direct `3^12 = 531,441` signed-vector scan; weight histogram `{0:1,3:2,4:4,5:8,6:8,7:20,8:30,9:32,10:32,11:14,12:2}`.
- Float `R_phi = 0.5590882802896155` (fast12), `0.5590882802896151` (own12_eval); `R2 = 0.33406636697896497`, `R_J = 0.25179456745264783`, `R_full = -0.14440468029020392`.
- Converged Decimal130 `R_phi = 0.5590882802896152056630725901889409042927173821518227454162834114461013681824339571279788788947826285130935466148079285712287251582104173001`; starts with brief converged prefix `0.5590882802896152056630725901889` and agrees with Phase81 w3's printed Decimal120 string to the first 100 decimals (w3's tail diverges from the true value at decimal 101).
- Exact Decimal130 `R2 = 0.3340663669789650848280950653460159144095213622749863824858068667641850221758500820560338694707328696263464404161963791249867191743829455390`, `R_J = 0.2517945674526475700416343181038638940108160055247186233696353084538430599849432871880655288424957760402996679103328226590183276571922043275`, `R_full = -0.1444046802902038821852960972220768197006759656286197987877236841665416546574379712037227998229104577716325661527005815406800476486281811222`.
- Artifact: `outputs/01_baseline.json`.

## Exhaustive local neighborhoods (baseline)

- **Single-column replacement:** all 12 columns x 2401 vectors in F7^4 (incl. zero) tested with exact masks; 3,020 mask-covering candidates; **3,009 exact rank-4 hitting evaluations** + 12 cache hits; 0 candidates below baseline by float 1e-12; top 20 distinct candidates are **exact Decimal ties** (delta 0).
- **Single-entry RREF edits:** 288 tested, 123 feasible rank-4 hitting, none lower.
- **Coordinate swaps:** 66 tested, 66 feasible rank-4 hitting, none lower (consistent with Phase81 w3's exact subset-DP result that identity order is a global R_phi optimum for D153).
- Artifacts: `outputs/02_colrepl.json`, `outputs/02_colrepl.log`.

## Exhaustive two-column replacements (small-count pairs)

- 4 workers, all feasible replacement pairs for every one of the 39 column pairs with feasible-pair count <= 10000 (greedy load-balanced): **121,744 feasible hitting pairs scanned, 118,203 exact rank-4 hitting evaluations** (+3,545 cache hits), completed=True.
- Best float remains baseline `0.5590882802896155` (D153); strict Decimal improvement **false**; top Decimal200 audits all non-lower (`any_audit_strictly_lower=False`).
- Artifacts: `outputs/02b_pairrepl_pe{0,1,2,3}.json`, `outputs/logs/02b_pe*.log`.

## Fresh random-gauge structural search

- Four concurrent workers, fresh seeds distinct prior phases: `gsA` (gauge_sa, seed 860101), `wiA` (wide_ils, seed 860202), `beA` (beam_evo, seed 860303), `csA` (col_sa, seed 860404).
- Moves: random-gauge GL(4,7) row mixing + single/multi entry edits, canonical entry edits, column shears, constructive single-column replacement (transposed-mask allowed vectors), **constructive two-column replacement**, random column replacement, sparse row additions, row replacements, crossover + re-RREF, coordinate-order swaps/shuffles, multi-edit kicks, gauge-hillclimb + transposed-mask column-finish hitting repair, n9-lift basin.
- Snapshot ~32–32 s per worker (parent FINALIZE): **110,779 proposals, 51,517 exact feasible rank-4 hitting evaluations**, 58,555 hitting rejections, 707 cache hits, 6,649 accepted moves across 245 chains. Best remains baseline `0.5590882802896155` (D153) in every worker; all strict flags false.
- **D freely changed:** 58 distinct D values evaluated, from **D99 to D229** (41,165 non-D153 hitting-eval slots vs 10,352 D153 slots in the four worker caches).
- Best non-D153 basins found: D139 `R_phi=0.568593375295`; D159 `R_phi=0.569092703161`; D145 `R_phi=0.569108932006`; D151 `R_phi=0.569435526663`; D121 `R_phi=0.569603661851`. All non-D153 basins are strictly worse than baseline.
- Closest non-baseline candidates are all on the D153 exact-tie plateau (fast12 float down to `0.5590882802896147`, 8e-16 below the baseline fast12 float by summation-order roundoff of the same exact number). Decimal200 audit: deltas are 0 or rounding-level ±1-2e-200; **none below baseline** (`strictly_lower_than_baseline=false` for all; see `outputs/04_summary.json`).
- No candidate had float `R_phi < baseline - 1e-12`; no R_phi<=0, no negative R2; baseline remains best.

## Precision caution and propagation

- Decimal130 trie summation has ~1e-130 rounding: one two-column pair candidate appeared `-1e-130` at prec130 but is an **exact tie** at prec200 (delta 0; prec300 delta 1e-300). Likewise float64 R_phi of the same exact tie can vary by ~1e-15 with D row/trie summation order (baseline fast12 `.5590882802896155` vs tied candidate `.5590882802896147`). All strict comparisons in the summary use **Decimal200** with threshold delta < -1e-100; exact ties give delta 0 or ±1e-200.
- **No propagation required:** n33 = n21 D7721 (+) n12 D153 stays rank 11, D=1,181,313, baseline record `R_phi=1.5059860904577344`; n33 unchanged. Corridor unchanged.

## Files

`scripts/fast12.py` (fast exact n12 masks/MITM D/trie), `scripts/n12_lib86.py` (RREF, cached Eval86, Decimal, transposed masks), `scripts/own12_eval.py` (independent pure-Python evaluator, from Phase85 verifier), `scripts/01_verify_baseline.py`, `scripts/02_colrepl.py`, `scripts/02b_pairrepl.py`, `scripts/03_search86.py`, `scripts/04_finalize.py`; outputs `01_baseline.json`, `02_colrepl.json`, `02b_pairrepl_pe*.json`, `03_{gsA,wiA,beA,csA}.json`, `04_summary.json`, `logs/`.

**Honest limits:** finite stochastic/local searches only; parent FINALIZE truncated the multi-worker wave to ~32 s snapshots; not a global optimality proof; `R_phi` remains positive.
