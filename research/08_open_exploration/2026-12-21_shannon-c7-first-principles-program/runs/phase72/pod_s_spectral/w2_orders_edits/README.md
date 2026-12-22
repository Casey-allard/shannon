# Phase 72 RETRACTION / Pod S / c7-s-w2 — lower-left "records" were kernel-slice undercount artifacts

**Write scope:** `runs/phase72/pod_s_spectral/w2_orders_edits/` only.

## CORRECTION: retract .250971925 (n21) and .300947103 (n24)

Our earlier `03_ll_records.json` values **.2509719250035185 (n21 D873,
R2−.3212359)** and **.30094710309497197 (n24 D341, R2.1209209)** are
**INVALID D-undercoverage artifacts**, NOT new records and NOT negative-R2
witnesses.  Reason: `03_ll_search_save.py` constructed "lower-left shears" with
rows first6 `(K18_i|0)`, then line/K6 rows `(t|L3)` / `(t_j|K6_j)`, but computed
D only from `d18∈D18` satisfying `t·d18=0` (n21) or `t5·d18=t6·d18=0` (n24)
and then took a direct product with Dline/D6.  That drops the cross-cancellation
solutions where `t·d18 + L·d3 = 0` with nonzero `L·d3` (n21), or
`t_j·d18 + K6_j·d6 = 0` with nonzero `K6·d6` (n24); d3/d6 are **not** restricted
to kernels.  Hence D was undercounted and Rphi/R2 invalid.

## True full-kernel values (lead/PodV correction)
- Retracted n21 witness family: **D=7985, Rphi=1.053620754892,
  R2=.702756553565 (positive)**; FAR WORSE than current n21 record
  **D6207, Rphi=.9726393666136804**.
- Retracted n24 witness family: **D=30869, Rphi=1.284632506339,
  R2=.874244017331 (positive)**; FAR WORSE than current n24 record
  **D22759, Rphi=1.1169961080013877**.
- **No Rphi≤0 counterexample found. No new n21/n24 record from Phase72.**
- Retained metadata: `03_ll_records.json` now tags both old record blocks
  `INVALID_RETRACTED: true` with true full-kernel values and correction note;
  `02_summary.json` carries `CORRECTION_RETRACTION`.

## Valid Phase72 coverage (orders/edits; baseline records hold)
- **n21 orders:**329 unique evals (210 swaps+40 random+80 anneal); best Rphi
  stays identity **.9726393666160051** (evaluator; record .9726393666136804);
  best R2 `.31641102899704343` at perm
  `[0,1,2,3,10,5,6,7,8,9,4,11,12,13,14,15,16,17,18,19,20]`, Rphi1.0501326637.
- **n24 orders:**335 unique evals (276 swaps+20 random+40 anneal); best Rphi
  stays identity **1.1169961080094595** (evaluator; record1.1169961080013877);
  best R2 `.40711460785699316` at perm
  `[0,1,2,3,10,5,6,7,8,9,4,11,12,13,14,15,16,17,18,19,20,21,22,23]`,
  Rphi1.1944894051.
- Sign flips col0 invariant for both; n21 single edits sample60 (30 hitting) best
  tied baseline .9726393666160043; n24 K18 edit sample8 (4 hitting) best
  1.2067271871 worse. No lower Rphi in valid searches.
- Lower-left shear samples in `03_ll_records.json` are invalid kernel-slice
  values and must NOT be used; true full-kernel evaluation requires all
  cross-cancellation d3/d6 solutions (or direct MITM on full K21/K24 rows).

## Caveats
No Rphi≤0; current n21 D6207 .9726393666136804 and n24 D22759
1.1169961080013877 remain records. n24 full hitting via direct-sum theorem;
valid order searches not exhaustive; all numeric double; no exact rational
certificate; no global-min/all-n proof; no finite-only Theta(C7) claim.

## Files
- `scripts/01_deep.py` (orders/base valid), `02_edits_ll.py`, `03_ll_search_save.py` (invalid D slice)
- `outputs/01_deep.json`, `02_summary.json`, `03_ll_records.json` (now RETRACTED metadata), logs
