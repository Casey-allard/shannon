# Phase 80 / Pod S / c7-s-w2 — full-kernel order + direct structural edits on n24 D23163

**Write scope:** this directory only (`runs/phase80/pod_s_spectral/w2_n24_structural/`).
**Every kernel rebuilt by full MITM split12+12; every surviving candidate full
hitting5764800; NO D-slicing anywhere.**

## Result: no genuine Rphi lower; no counterexample; R2 secondary order gain

Baseline K24 rows (first7 n21 D7721 padded3 zeros + [0^21|1,2,3]), own full MITM:
**D=23163, rank8, hitting True all5764800/0bad, Z=10.509473441956604,
Rphi=1.0993884731206993, R2=.6848302182848336,
R_J=.4974200783803946, Rfull=−.38692410805001476,
Ea=8.259498469962315, target=4.863709791306615,
Cfull=.011369900944571841.**
(assignment Rphi1.0993884731214152–.121775; ~7e−13 float/phi rounding.)
**No genuine Rphi below; no Rphi≤0.**

### Order search (337 unique evals,41.9s; full hitting for best)
- **276 single swaps** from identity +20 random full24 perms +40-swap annealing.
- **Best Rphi order perm `[0,1,2,3,4,5,6,7,8,11,10,9,12,13,14,15,16,17,18,19,20,21,22,23]`**
  (block9–11 reversed, swap cols9↔11): validated full MITM+full hitting:
  **D=23163, rank8, hitting all5764800/0bad,
  Rphi=1.09938847312067** (vs base1.0993884731206993; diff −2.9e−14 pure
  float tie, NOT a genuine Rphi improvement),
  **R2=.684473769297953** (vs base .6848302182848336; **genuine lower by
  .0003564489869**), R_J=.4990084230143452, Rfull/Ea/target/Cfull same.
  Full rows/EC in `01_deep.json` → `best_order_validated`.
- **Best R2 order `.4258326119194731`** and **best R_J `.2728802519069724`** at
  perm `[0,1,2,3,4,12,6,7,8,9,10,11,5,13,14,15,16,17,18,19,20,21,22,23]`
  (swap5↔12), Rphi `1.1940698233537965` (tradeoff, not Rphi).

### Direct structural edits (all full MITM + full hitting each)
32 candidates generated (no order fix beyond baseline):
- 6 single-entry free-column edits
- 7 upper-right couplings (random Φ∈F7^{7×3} in first7 rows cols21–23; line row
  unchanged)
- 8 lower-left line-row shears (random t∈F7^21 in row8 cols0–20; full MITM
  includes all cross-cancellation, so no Phase72 undercount)
- 6 random row replacements/row mixing
- 5 random two-entry edits
Results: **32 rank8; 20 hitting full5764800** (12 rejected by hitting); every
full MITM D was LARGER than baseline23163 (range23691–38841) and every Rphi
worse. **Best structural candidate: single_free, D=23691,
Rphi=1.151550844049611, R2=.7413677353100532, R_J=.5426871753111415** —
worse than baseline. Top5 kinds/metrics in `01_deep.json`; no genuine lower.
RREF pivots `[0,1,2,3,4,7,11,21]`, free cols
`[5,6,8,9,10,12,13,14,15,16,17,18,19,20,22,23]`.

## Timings/coverage
Total68.5s: full MITM/hit baseline+order 41.9s; structural edits32 in25.7s
(avg0.8s each incl full MITM+full hitting); validation. No multi-step edit
hillclimb, no crossover, no hitting-repair SA, no insertion/reversal moves; only
32 structural candidates sampled.

## Caveats
No genuine Rphi lower; R2 order gain only. Structural edit sample small (32);
all numeric double; no exact rational certificate; no global-min/all-n proof;
no finite-only Theta(C7) claim.

## Files
- `scripts/01_structural.py`
- `outputs/01_deep.json`, `02_summary.json`, `run.log`
