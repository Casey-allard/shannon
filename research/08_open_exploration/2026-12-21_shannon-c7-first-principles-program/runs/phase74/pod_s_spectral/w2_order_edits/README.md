# Phase 74 / Pod S / c7-s-w2 — deeper order search on current n21 D7317

**Write scope:** this directory only (`runs/phase74/pod_s_spectral/w2_order_edits/`).
All kernels evaluated by full n21 MITM split10+11; no D-slicing.

## Result: current order is a one-swap local optimum; no Rphi improvement in our run

Current ordered K21 rows as assigned; full MITM evaluator:
**D=7317, rank7, hitting True all823542/0bad (record), Rphi=.9677050396350264,
R2=.6110491316832682, R_J=.44878989372073175,
Rfull=−.41908259929044966, Ea=7.405797397545263,
target=4.360997153261569, Cfull=.01941101570975693.**
(assignment Rphi .967705039632162; 2.9e−12 float/phi rounding.)  **No Rphi≤0;
no lower than current order found in our searches.**

### (a) Deeper order search (`01_deep.json`, log)
- **Exhaustive210 single swaps from current ordered identity — steepest-swap
  hillclimb round0:** all210 evaluated (211 unique evals,20.9s); **best swap
  Rphi = current .9677050396350264, delta0.0 → local optimum under ANY single
  swap; no second step exists.**  This is stronger than Phase73 where swaps from
  the previous order found the improvement; current ordered record is now
  swap-local-optimal.
- **30 random full21 permutations +100-swap annealing** from best (unique total
  339,33.4s): no Rphi improvement; best remains identity
  `.9677050396350264`.
- **Best R2 order `.4039017978199624`** at perm
  `[0,1,2,3,4,5,10,7,8,9,6,11,12,13,14,15,16,17,18,19,20]`, Rphi
  `1.0151094898162771` (tradeoff); **best R_J `.27902571886277006`** same perm.
- No exact21! DP.

### (b)/(c) Local edits/shears/twists
**Not run before wrap** (order hillclimb + random/anneal used budget); no
two-entry/row replacements/GL/shears/twists by us in Phase74.  Sign flips:
column sign invariance previously verified; not rerun here.

### External w1 update (not independently verified here)
Lead relayed w1 SA candidate **new best Rphi=.9644766238692446, D=7633** (latest w1 SA value relayed at wrap;
supersedes current ordered `.967705039632162` and earlier w1 `.9650877`).
K rows were not provided before wrap; we did not independently validate it.
It supersedes the current D7317 ordered record; our order hillclimb result
remains valid for D7317.

## Coverage/caveats
Only order search complete (210 swaps +30 random +100 anneal); no edits/shears
by us; w1 candidate pending independent check.  Script crashed at final
validation due bool `.all()` typo after saving base/hillclimb (random/anneal
values in log/02_summary); no data loss to the order conclusion.  All numeric
double; no exact certificate; no global-min/all-n proof; no finite-only Theta(C7)
claim.

## Files
- `scripts/01_hillclimb.py`
- `outputs/01_deep.json`, `02_summary.json`, `run.log`
