# c7-e-w1 (p87-w1) — Phase 87: n9 D41 strict new record + exhaustive local probes

**Status: STRICT NEW n9 R_phi RECORD FOUND AND VALIDATED.**
Not baseline-only; no `R_phi <= 0`.

New n9 best (canonical RREF, rank 3, pivots `[0,1,2]`, hitting **bad 0 / 342**,
**D = 41**):

```
K_new = [[1, 0, 0, 2, 5, 3, 4, 4, 0],
         [0, 1, 0, 0, 0, 3, 5, 0, 0],
         [0, 0, 1, 0, 3, 6, 3, 0, 2]]
```

- Vectorized/independent float `R_phi = 0.4270261299565179` (fast9)
  / `0.42702612995651856` (own9_eval).
- Converged **Decimal200** `R_phi` =
  `0.42702612995651815651159562035543824959627220119363333280537210421679943030226182713199595116589108872945361492302966589775223118242564673726610787677307142782066162810232358655018181837970556519333026814272661`
- `R2 = 0.24943751747963279123352791723932...`,
  `R_J = 0.19909195389280017798569595582518...`,
  `R_full = -0.02687971302496185319842343999339...` (all Decimal200 in `04_summary.json`).
- Delta vs old record `.429682791149130039462831578363108...`:
  **-0.00265666119261188295123595800767...** (strict, far above precision noise).
- Provenance: `col_sa` worker tag `csA`, fresh seed **870404**, chain 2,
  step 414, move `col_all` (exhaustive single-column replacement of the current
  state), at 10.9 s wall inside the 12 s FINALIZE window.

A **second independent strict lower** exists (beam-evolution worker `beA`, fresh
seed **870303**, chain 2 step 280, move `col_all` at 10.35 s):
`R_phi = 0.42889539500965226488331123481885...`, rank 3, pivots `[0,1,2]`,
hitting bad 0/342, **D = 47** (`K = [[1,0,0,2,1,3,1,1,0],[0,1,0,0,1,0,0,4,5],
[0,0,1,0,4,0,5,3,6]]`). It is below the old record but above `csA`'s new best.
Fresh seeds were distinct from prior phases: `870101` (gsA), `870202` (wiA),
`870303` (beA), `870404` (csA), `870505` (piA).

## Exact validation of the new best

- Canonical RREF rank 3, pivots `[0,1,2]`.
- Hitting **bad 0/342** by exact 342-bit masks and independent pure-Python
  row-space scan (`own9_eval.hitting`); total nonzero words 342.
- `D = 41` by direct RREF free-column enumeration and independently by direct
  `3^9 = 19,683` signed-vector scan; the two D multisets are equal and every
  row satisfies `K d^T = 0 mod 7`.
- Fast9 float metrics agree with standalone `own9_eval` to `<1e-13`; high
  precision Decimal200 above.
- Exact order DP over **all 9! = 362,880** coordinate orders (Boolean-lattice
  DP over 2^9 subsets, Decimal80): identity is a global order optimum,
  `delta = 0`, 756 optimal orders; no order improves the new best.
- Exhaustive local probes around the new best (`05_best_probes.json`):
  374 feasible single-column replacements (all no better, best remains
  `0.4270261299565179`), 162 single-entry edits (65 hitting), 432 column
  shears (186 feasible), 36 coordinate swaps; **0 float-below candidates**,
  Decimal160 audit no strictly better candidate.

## Old baseline verification (independent, all checks PASS)

Old `K9` canonical RREF rank 3 pivots `[0,1,6]`, hitting **bad 0/342**
(342-bit masks, vectorized brute, pure-Python scalar scan, own row-space
scan), `D = 41` (free-column enumeration == direct `3^9` signed scan), weight
histogram `{0:1,3:2,4:2,5:8,6:8,7:8,8:10,9:2}`.
Float `R_phi = 0.4296827911491312`; own9 `0.42968279114913055`.
Converged Decimal200 R_phi prefix `.429682791149130039462831578363108...`
matches brief Decimal `.429682791149131...`; Decimal50/80/120/160/200 agree to
78+ digits. `R2 .2614514876514811...`, `R_J .2026295731376682...`,
`R_full -.0471444425205581...`.

## Exhaustive local neighborhoods of the old baseline (`02_local.json`, `02b_colpair_aggregate.json`)

- **All single-column replacements**: every column x 343 vectors; 360 feasible
  rank-3 hitting candidates across 9 columns (`[4,14,14,2,4,28,98,98,98]`,
  9 cache hits). **0 below old baseline** (float/Decimal160).
- **All two-column replacements**: 36 pairs, **107,936 candidates**, all 107,936
  feasible rank-3 hitting (`rank_fail = 0`), **106,205 distinct exact evals**
  (+1,731 cache hits), D values 27..53. **0 float-below old baseline**;
  Decimal160 audit of top distinct candidates finds no strict lower
  (`any_strict_lower = false`). Complete (4 shards all complete).
- **All single-entry edits** (162 tested, 64 hitting), **all column shears**
  (432 tested, 184 feasible), **all coordinate swaps** (36 feasible): none below.
- **All 54 elementary row operations** (swaps/shears/scalings): canonical RREF
  bit-identical (pure gauge).
- **All 512 column sign flips**: all feasible, `D = 41`, exact metric tie
  (max float delta `6.66e-16`; Decimal tie).
- **Sparse row additions support <=3**: 58,482 tested / 8,825 feasible;
  **sparse row replacements weight <=3**: 58,482 tested / 432 feasible; none
  below old baseline.
- **Exact order DP for old D41** over all 9!: identity is a global optimum,
  min `R_phi = 0.429682791149130039462...`, delta 0, 120 optimal orders.

## Fresh structural search (`03_*.json`, `03_search_aggregate.json`)

Five concurrent workers, fresh seeds above, 12 s each (parent issued FINALIZE
NOW): totals **69,341 proposals**, **54,922 exact feasible rank-3 hitting
evaluations** (+11,543 cache hits), 2,876 hitting rejections, 0 rank failures,
16 chains, 594 accepted moves; **D changed freely across {27,33,35,37,39,41,
43,45,47,49,51,53}**. Moves: random-gauge GL(3,7) + edits, canonical entries,
column shears, constructive single/two-column replacements, exhaustive
single-column `col_all`, sparse row edits/replacements, rank-1 perturbations,
crossover+re-RREF, order swaps/inserts/shuffles, kicks, hitting repair.
Best per worker: gsA/wiA/piA old baseline; beA `.428895395009653` D47; csA
`.4270261299565179` D41. No `R_phi <= 0`, R2 positive.
The exhaustive two-column sweep and old-baseline order DP were run on the old
baseline before the new record was found; rerunning them around the new best
is the main remaining follow-up (new-best single-column/entry/shear/swap/order
probes are already done and clean).

## Propagation to n30

The new n9 `R_phi` is below the brief threshold
`0.4280721019338543915...` (needed to beat current n30), so propagation is
**required and favorable**:
`n30 = n21 D7721 (+) n9_new D41`, rank **10**, `D = 7721 * 41 = 316,561`,
additive `R_phi = n21 + n9 = 1.3739239401246373649956755242...` (Decimal200),
which is below the current n30 record `n15^2 = 1.3749699121019736` by
`0.001045971977336235...`. (Additive block-order formula verified in prior
phases; n21 D7721 Decimal `0.946897810168119208484...`.) No global proof;
corridor unchanged; `R_phi` still positive.

## Files

Scripts: `fast9.py`, `n9_lib87.py`, `own9_eval.py`, `01_verify_baseline.py`,
`02_local.py`, `02b_colpair.py`, `02c_order_dp.py`, `03_search87.py`,
`04_finalize.py`, `05_best_probes.py`.
Outputs: `01_baseline.json`, `02_local.json`, `02b_colpair_aggregate.json` +
shards, `02c_order_dp.json`, `03_{gsA,wiA,beA,csA,piA}.json`/states/logs,
`03_search_aggregate.json`, `04_summary.json`, `05_best_probes.json`,
`06_best_candidate.json`, logs.

Honest limits: finite stochastic search (12 s per worker due FINALIZE), no
global optimality proof for n9, no all-n proof, no unconditional Theta; EOH out
of scope.
