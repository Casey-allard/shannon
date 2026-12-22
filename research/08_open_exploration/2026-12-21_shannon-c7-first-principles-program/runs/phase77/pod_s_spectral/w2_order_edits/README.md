# Phase 77 / Pod S / c7-s-w2 — FULL-MITM order/local edits on ordered n21 D7633

**Write scope:** this directory only (`runs/phase77/pod_s_spectral/w2_order_edits/`).
Full n21 MITM split10+11 and full hitting823542 for every candidate; no D-slicing.

## Result: current ordered record is any-swap local optimum; no lower Rphi found

Baseline ordered K21 rows as assigned, full MITM:
**D=7633, rank7, hitting all823542/0bad, Rphi=.959411492900557,
R2=.6098371161032077, R_J=.4351791882640672,
Rfull=−.4941434901343822, Ea=7.539485984017252,
target=4.43972136265206, Cfull=.01934003706397179.**
(assignment .9594114929005944; 3.7e−14 float/phi rounding.) **No Rphi≤0;
no lower than current order found.**

### (a) Order search (375 unique total evals,18.1s after hillclimb)
- **Exhaustive210 single swaps from current ordered identity, round0:**211
  unique evals,10.9s; **best swap Rphi=current .959411492900557, delta0 →
  current order is a local optimum under ANY single swap; no second step.**
- **50 random full21 permutations +120-swap annealing** from best: no Rphi
  improvement; best remains identity `.959411492900557`; unique total375,18.1s.
- **Best R2 order `.4611258937269245`** and **best R_J `.315556909592722`** at
  perm `[0,1,2,3,9,5,6,7,8,4,10,11,12,13,14,15,16,17,18,19,20]` (swap4↔9),
  Rphi `1.0467293244542972` (tradeoff, not Rphi).
- Best order validated full MITM+full hitting: D7633,rank7,bad0,
  Rphi .959411492900557,R2 .6098371161032077.

### (b) Local single-entry edits (time-limited scan)
Canonical RREF of current ordered rowspace: pivots `[0,1,2,3,4,5,12]`,
free cols `[6,7,8,9,10,11,13,14,15,16,17,18,19,20]` (14).
- **511 of 588** free-column single-entry candidates scanned before wrap budget
  (82.0s):511 rank7, **278 hitting**, each full MITM/hitting.
  **Best edit [3,15,5] tied baseline `.9594114929005562`** (D7633,R2 same); no
  improving edit.  Top5 in JSON.
- Not reached: remaining77 singles; random two-entry; row replacements/GL;
  insertion/reversal/block moves; shears/row adds/twists.  Sign flips invariance
  from prior phases; not rerun here.  No D-slicing used.

## Time/coverage
Total100.2s: hillclimb10.9s; random/anneal to18.1s; edit scan82.0s; validation
included.  Order unique evals375; edits tried511/278 hitting of588.

## Caveats
Edit scan incomplete (511/588); two-entry/rows/GL/shears/twists/insertion/reversal
not run; order search stochastic + exhaustive swaps, not exhaustive21!; all
numeric double; no exact rational certificate; no global-min/all-n proof; no
finite-only Theta(C7) claim.

## Files
- `scripts/01_deep.py`
- `outputs/01_deep.json`, `02_summary.json`, `run.log`
