# Phase 76 / Pod S / c7-s-w2 — FULL-MITM order/local edits on n21 D7633

**Write scope:** this directory only (`runs/phase76/pod_s_spectral/w2_order_edits/`).
All kernels full n21 MITM split10+11 and full hitting823542; no D-slicing.

## Result: current n21 D7633 order is swap-local optimum; no lower Rphi found

Baseline K21 rows/pivots as assigned; full MITM:
**D=7633, rank7, hitting all823542/0bad, Rphi=.9606797317417337,
R2=.6198393001169062, R_J=.43623425454108755,
Rfull=−.4941434901343822, Ea=7.539485984017253,
target=4.43972136265206, Cfull=.01934003706397179.**
(assignment .9606797317418057; 7e−14 float/phi rounding.) **No Rphi≤0;
no lower than current order found.**

### (a) Order search (375 unique total evals,22.0s after hillclimb)
- **Exhaustive210 single swaps from current ordered identity, round0:**211
  unique evals,11.8s; **best swap Rphi=current .9606797317417337, delta0 →
  current order is a local optimum under ANY single swap; no second step.**
  (One-swap best-perm field prints equal-order [..10,12,11,13..] due numerical
  tie, but identity is retained as best.)
- **50 random full21 permutations +120-swap annealing** from best: no Rphi
  improvement; best remains identity `.9606797317417337`; best R2/J held at the
  best values below.
- **Best R2 order `.3948703110761622`** at perm
  `[0,1,2,3,4,5,20,7,8,9,10,11,12,13,14,16,17,18,19,6]`? *(actual from JSON:
  [0,1,2,3,4,5,20,7,8,9,10,11,12,13,14,15,16,17,18,19,6]; see JSON exact)*;
  Rphi `1.01799547380958`. **Best R_J `.2642614773017602`** same perm.  Tradeoff,
  not Rphi.
- Best order validated full MITM + full hitting: D7633,rank7,bad0,
  Rphi .9606797317417337,R2 .6198393001169062.

### (b) Local single-entry edits (time-limited scan)
Free columns `[6,7,8,9,10,11,12,14,15,16,17,18,19,20]` (14).
- **385 of 588** free-column single-entry candidates scanned before wrap
  budget (78.0s):385 rank7, **202 hitting**, each full MITM/full hitting.
  **Best edit [2,17,2] tied baseline `.9606797317417337`** (D7633,R2 same);
  no improving edit.  Top5 in JSON.
- Not reached: remaining203 single entries; two-entry edits; row replacements/
  GL; shears/row adds/twists.  No D-slicing used.
- Sign flips invariance verified in earlier phases; not rerun here.

## Time/coverage
Total100.2s: hillclimb11.8s; random/anneal to22.0s; edit scan78.0s; validation
included.  Order unique evals375 (211 hillclimb round+50 random+120 anneal minus
overlaps); edits tried385/202 hitting.

## Caveats
Edit scan incomplete (385/588); two-entry/rows/shears/twists not run; current
record remains best found; order search stochastic+exhaustive swaps not
exhaustive21!; all numeric double; no exact rational certificate; no global-min
/all-n proof; no finite-only Theta(C7) claim.

## Files
- `scripts/01_deep.py`
- `outputs/01_deep.json`, `02_summary.json`, `run.log`
