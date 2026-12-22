# Phase 78 / Pod S / c7-s-w2 — FULL-MITM order/edits on n21 D7721

**Write scope:** this directory only (`runs/phase78/pod_s_spectral/w2_order_edits/`).
Full n21 MITM split10+11 and full hitting823542; no D-slicing.

## Result: Rphi unchanged within rounding; R2 genuinely lower with new order

Baseline current ordered K21 rows as assigned:
**D=7721, rank7, hitting all823542/0bad, Z=7.832192218161073,
Rphi=.9468978101682346 (assignment .9468978101681191),
R2=.6035790071970384, R_J=.41616886729194835,
Rfull=−.46817531913866617, Ea=7.4952505068511135,
target=4.4136727443008965, Cfull=.019341592981391726.**
**No Rphi<.9468978101681209 and no Rphi≤0 found.**

### (a) Order search — new best order for R2; Rphi tie
- **Best Rphi order perm `[0,1,2,3,4,5,6,7,8,11,10,9,12,13,14,15,16,17,18,19,20]`**
  (block9–11 reversed: swap cols9↔11), validated full MITM+full hitting:
  **D=7721, rank7, hitting True all823542/0bad,
  Rphi=.9468978101681964** (vs record .9468978101681191; diff **+7.7e−14**,
  pure float/phi rounding, NOT a genuine Rphi improvement),
  **R2=.603222558210156** (vs current .6035790071966929; **genuine lower by
  .000356448987**, well above float), R_J in `02_order_record.json`,
  Rfull=−.46817531913866617, Ea/target/Cfull unchanged.  Full rows/EC in
  **`02_order_record.json`**.
- Steepest-swap hillclimb: round0 211 unique evals10.1s found the block9–11 swap
  (delta2.84e−14 rounding); round1 (unique eval420 edge) no further improving
  swap; **local optimum under ANY single swap at perm [0..8,11,10,9,12..20]**.
- **50 random full21 permutations +120-swap annealing:** no Rphi improvement
  (unique total585,29.8s).
- **Best R2 order `.3445814008316779`** and **best R_J `.19162904081852794`**
  at perm `[0,1,2,3,4,12,6,7,8,9,10,11,5,13,14,15,16,17,18,19,20]`
  (swap5↔12), Rphi `1.0415791604013327` (tradeoff, not Rphi).
- Best Rphi order R2 at tie `.6032225582101578`; validated `.603222558210156`.

### (b) Local single-entry edits (time-limited)
Canonical RREF pivots `[0,1,2,3,4,7,11]`, free cols
`[5,6,8,9,10,12,13,14,15,16,17,18,19,20]` (14).
- **347 of 588** free-column single-entry candidates scanned before wrap budget
  (70.6s):347 rank7, **152 hitting**, full MITM/hit each.
  **Best edit [0,18,3] tied baseline `.9468978101682337`** (D7721,R2 .603579);
  no improving edit.  Top5 in JSON.
- Not reached: remaining241 singles; two-entry/row replacements/GL; insertion/
  reversal/block moves; shears/row adds/twists.  Sign flips invariant from prior
  phases; not rerun here.

## Time/coverage
Total101.1s: hillclimb10.1s (round0)+~8s round1; random/anneal to29.8s; edit
scan70.6s; validation included.  Order unique585; edits347/152 hitting.

## Caveats
Rphi improvement not found; only R2 genuine order improvement. Edit scan
incomplete; other move classes not run; order search not exhaustive21!; all
numeric double; no exact rational certificate; no global-min/all-n proof; no
finite-only Theta(C7) claim.

## Files
- `scripts/01_deep.py`
- `outputs/01_deep.json`, **`02_order_record.json`**, `03_summary.json`, `run.log`
