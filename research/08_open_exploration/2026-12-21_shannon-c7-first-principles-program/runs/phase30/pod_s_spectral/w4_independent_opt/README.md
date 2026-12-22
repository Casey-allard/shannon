# Phase 30 / W4 — strong independent search around n9 R2 baseline .006290758767

**Worker:** `c7-pod-s/c7-s-w4` (task-159, tree-6be26c8968d658d3)
**Write scope:** `runs/phase30/pod_s_spectral/w4_independent_opt/` only.

## 0. Bottom line

- **Baseline validated exactly** with row-normalized n9 evaluator:
  `K=[[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]]`
  hitting all342 nonzero k; A=39, `E=2.8012439555457`,
  **`R2=.006290758767102833`**, `R_phi=.516431574789006`,
  `R_J=−.020822570099733`, `R_full=+.003175784868794`.
- **No lower R2, no R2≤0 found** in **13,909** evaluated n9 hitting planes:
  best R2 remains baseline `.006290758767` (0 planes lower, 0 negative).
- Best R_phi across this search came from an n6-base shear (same value as
  prior n9 best) `.4296827911491303` (base v1=(6,4,4,4,2,1),
  v2=(6,6,1,4,2,2), φ from Phase28 candidate, A=41; R2=.261451487651,
  R_J=.202629573138, R_full=−.047144442521). Permutations of baseline reached
  R_phi `.464045191372` but not below best. No R_phi≤0.
- Search families: random coordinate permutations of baseline (6000),
  random shears over 60 n6 hitting bases (2400), greedy single-entry
  hillclimb on φ for top R2/R_phi bases, full 3×9 entry/coordinate-swap/row-op
  simulated-annealing mutations around best (4000). Total13,909 evals ~17.2s.
  Not exhaustive over all n9 hitting planes; no arbitrary early stop.
- No counterexample to R2 positivity; no finite-only Θ(C7) claim.

## 1. Results

| candidate | A | R2 | R_phi | R_J | R_full |
|---|---:|---:|---:|---:|---:|
| baseline (best R2) | 39 | **.006290758767** | .516431574789 | −.020822570100 | +.003175784869 |
| best R_phi (shear) | 41 | .261451487651 | **.429682791149** | .202629573138 | −.047144442521 |
| perm baseline best R_phi | — | — | .464045191372 | — | — |
| n6 thresholds | — | .021955432225 | .296847404341 | — | — |

The best R_phi candidate is the same n9 R_phi best reported in Phase28 (not a
new lower than `.429682791149`); its K rows are in `01_strong_search.json`
(`best_R_phi`), φ values and A/E/C in record.

## 2. Search coverage

- Validation baseline hit test all342; metrics match Phase28/29 to machine
  precision.
- 6000 random permutations of coordinates of baseline (preserve hitting);
  best baseline permutation R_phi `.464045191372`, R2 unchanged .006290758767
  (R2 invariant min remains).
- 60 n6 hitting bases (top25 R2, top20 R_phi, 15 random from Phase27 647-plane
  scan, baseline base) ×40 random shears (3×2) =2400.
- Hillclimb: greedy single-entry changes in φ (36 neighbors/step) on top20 R2
  bases and top12 R_phi bases, up to25 steps; final bests unchanged.
- Full 3×9 mutations around best R2 and best R_phi: random single-entry change,
  coordinate swap, or GL3 row operation; 2500 R2 +1500 R_phi steps with SA
  acceptance; only hitting matrices evaluated. No improved R2; best R_phi
  equal prior best `.429682791149`.
- Counts: tested13909, lower-than-baseline-R2 count0, negative R2 count0,
  wall17.2s.

## 3. Assessment

Baseline n9 K appears a strong local minimum for R2 under shear/permutation/
mutation moves; no R2≤0 and no lower value found. R_phi lower candidate is
Phase28's `.42968` > n6 threshold `.29685`. R_J/R_full can be negative
(baseline R_J=−.0208; best R_phi R_full=−.0471) but R2/R_phi remain positive.
Search not exhaustive; remaining directions include non-shear 3D hitting planes
and higher-coordinate n>9 constructions. No finite-only Θ(C7) claim.

## 4. Files

- [scripts/01_strong_search.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase30/pod_s_spectral/w4_independent_opt/scripts/01_strong_search.py>)
- [outputs/01_strong_search.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase30/pod_s_spectral/w4_independent_opt/outputs/01_strong_search.json>)
- [submission.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase30/pod_s_spectral/w4_independent_opt/submission.md>)

All prior dirs read-only; no git/installs/pycache/protected paths.
