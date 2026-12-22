# Phase 62 / Pod S / c7-s-w2 — exact order DP + local edits around n12 D153 record .5590882802896164

**Write scope:** this directory only (`runs/phase62/pod_s_spectral/w2_order_edits/`).
No git/installs/pycache/other-pod writes.

## Result: independent exact order DP confirms identity optimal; no lower Rphi found

Seed/new record K rows (identity order, 4×12,F7):
```
[[1,0,0,0,2,2,0,0,0,3,0,0],
 [0,1,0,0,0,0,2,5,4,0,0,4],
 [0,0,1,0,0,0,4,0,5,0,0,0],
 [0,0,0,1,0,4,6,5,6,0,2,0]]
```
Our evaluator reproduces **D153, rank4, hitting all2400/0bad,
Rphi=.5590882802865407, R2=.3340663669789756, R_J=.2517945674526496** at
identity/DP; w1 reported Rphi .5590882802896164 (3e−12 float/phi rounding
difference).  EC in `01_dp_edits.json`.

## (a) Independent exact subset DP over all12! orders (3.14s)

Our own DP (different evaluator implementation, direct prefix collision sums,
T.phi cache) over4096 subsets:
- **min ΣEφ: .5590882802896→ours .5590882802865407, order
  [0,1,2,3,4,5,6,7,8,9,10,11]** (identity).  DP also returns
  [0,1,2,3,4,7,5,6,8,9,10,11] with same Rphi within1e−15 (tie; swap5↔6),
  R2 same; identity remains optimal, **no order gives lower**.
- min ΣEneg (R2): order [0,9,3,4,1,11,2,5,6,7,8,10], DP sumEneg value
  2.436285079467488; resulting **R2=.0637359215686839, Rphi=.6807799100733,
  RJ=.0206862736049** (R2-optimal but Rphi higher).
- min RJ order also [0,9,3,4,1,11,2,5,6,7,8,10] (same), Rphi .6807799.

## (b) Swaps/random/hillclimb/annealing/sign

- Exhaustive **66 single swaps** from identity: best Rphi stays identity
  .5590882802865407 (no improving swap); best single-swap R2
  .13442345045716 at perm [0,1,9,3,4,5,6,7,8,2,10,11] (Rphi .6248793);
  best single-swap RJ .0748744101376 at [0,9,2,3,4,5,6,7,8,1,10,11]
  (Rphi .6500221).
- **1200 random permutations:** best Rphi identity .5590882802865407.
- **2500-swap annealing from identity:** no improvement; best identity.
  Total order evals 3766.
- **Sign flip col0:** Rphi diff0.0, R2 diff−4.4e−16 (invariant).

## (c) Local edits / row replacements / multi-edit

- **288 single-entry edits** rank4 checked; **123 hitting** evaluated (0.39s):
  best Rphi edit **[1,11,3]** gives .5590882802865402, a 5e−13 float tie with
  base (not a real improvement); top edits [0,0,6],[0,4,5],[0,5,5],[1,1,6]
  equal base within1e−15.  Full top8/edit kwargs in JSON.
- **Exact order DP on top5 edits:** best-order Rphi stays at those ties
  .5590882802865402/.5590882802865407, no order lowers; no edit+order candidate
  beats .5590882802896164.
- **Greedy multi-edit from best single edit:** no step improved Rphi
  (trajectory empty); best remains .5590882802865402 float-tie base.
- **Row replacements:** 250 random single-row replacements attempted, **11
  hitting** evaluated; best Rphi .6169583029103 (D149,R2 .3846084203493),
  worse.  Row/GL4 row operations leave rowspace unchanged; column permutations
  covered by exact DP; sign flips invariant; general column GL does not
  preserve hitting and was not used as a valid-move generator.
- **No Rphi below .5590882802896164; no Rphi≤0.**

## Timings/coverage
- Exact DP3.14s; total run19.4s; order evals66 swaps+1200 random+2500 anneal=3766;
  edits123 hitting/0.39s; row replacements11 hitting.
- Not exhaustive over all rank4 hitting subspaces; local edits single-entry +
  greedy; row replacements only250 proposals; no broad GL/cross-over here.

## Caveats
All numeric double; exact order DP is exact for this fixed D153 subspace
(modulo float/phi rounding), but no exhaustive subspace search or all-n proof;
no exact rational certificate; no finite-only Theta(C7) claim.

## Files
- `scripts/01_order_edits.py`
- `outputs/01_dp_edits.json`, `02_summary.json`, `run.log`
