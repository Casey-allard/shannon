# Phase 87 / Pod S / c7-s-w2 — exhaustive order DP + structural probes on n9C1 D41

**Write scope:** this directory only (`runs/phase87/pod_s_spectral/w2_n9_exhaustive/`).
Own full MITM split4+5 D rebuild + full hitting342 for every structural candidate;
no D-slicing.

## Result: no genuine lower Rphi; identity is exact order optimum

K9 exact Phase79 w4 factors.n9_C1.K; own full MITM:
**D=41, rank3, hitting all342/0bad, Z=2.4159773526158603,
Rphi=.42968279113892316, R2=.26145148765148085,
R_J=.20262957313766927, Rfull=−.047144442520557606,
Ea=2.9012878582537067, target=1.7084599282760002,
Cfull=.18988901942754208.**
(assignment Rphi .429682791149131; ~1.0e−11 float/phi rounding.)
**No genuine Rphi lower; no Rphi≤0.**

## Exact order DP over ALL9!=362880 orders (0.06s)
Own subset DP on all512 subsets×9 (independent implementation):
- **min ΣEφ / Rphi: `.42968279113892316` at identity order
  `[0,1,2,3,4,5,6,7,8]`** — exact global optimum for this D.
- **min R2:** order `[0,3,1,5,2,4,6,7,8]` gives R2 `.09251592367447481`,
  Rphi `.5105623785027917`, RJ `.061481852246131785`.
- **min RJ:** same order `[0,3,1,5,2,4,6,7,8]`
  (R2 .09251592367447481, RJ .061481852246131785).
- Empirical orders all36 swaps+100 random full9+100 SA: unique/included in
  archive; best order_swap R2/RJ `.11362032469354011`/`.07918552876442697` at
  perm `[0,1,5,3,4,2,6,7,8]`, Rphi `.4917514845191209` (tradeoff; not DP min).

## Exhaustive structural probes (2422 tried;1013 fully evaluated;0.8s total)
Every evaluated candidate: rank3+hitting342+full MITM D+stats. **D range [33,43];
lower_count=0.**
| category | tried | rank3 | hitting/eval |
|---|---:|---:|---:|
|single_entry (all3×9×6=162)|162|162|**47**|
|col_shear (all j≠k,c=1..6=432)|432|432|**184**|
|col_replace_2combo_pm1 (±1 combos,1008)|1008|1008|**22**|
|col_replace_unit(27)|27|27|**3**|
|col_scale(45)|45|45|**9**|
|all512 column signs±1|512|512|**512**|
|order swaps(36)|36|36|36|
|order random(100)|100|100|100|
|order SA(100)|100|100|100|

- **Best Rphi found .42968279113892294 (`col_shear`, D41)** vs baseline
  .42968279113892316: **−2.2e−16 pure float rounding tie — NOT a genuine
  lower**.  All top edits tie baseline within float; no genuine improvement.
- **Best R2 `.11362032469354011` and best RJ `.07918552876442697`** at order
  perm `[0,1,5,3,4,2,6,7,8]` (`order_swap36`), Rphi `.4917514845191209`
  (tradeoff; exact DP gives secondary R2-min .09251592367447481 at a different
  perm).
- **All512 column sign flips** preserve rank/hitting and pass; gauge invariance.
- **Validation:** best tie full MITM D41, rank3, hitting342/0bad,
  Rphi .42968279113892294, R2 .26145148765148063, RJ .20262957313766905; full
  K rows/EC in `01_exhaustive.json` (`best_validated`).

## Additive propagation (no change)
If genuine lower Δ>0, n30=M+C would lower from Rphi1.3765806013172502; to beat
current n30 additive min B²=1.3749699121019736 needs **Δ>.001610689215**.
No genuine lower found, so n30 threshold **unchanged**, current min stays
1.3749699121019736.

## Caveats
Exact DP covers all9! orders.  Structural probes exhaustive over named edit
classes; not all possible 3×9 matrices; no multi-entry greedy; all numeric
double; no exact rational certificate; no global-min/all-n proof; no finite-only
Theta(C7) claim.

## Files
- `scripts/01_exhaustive.py`
- `outputs/01_exhaustive.json`, `02_summary.json`, `run.log`
