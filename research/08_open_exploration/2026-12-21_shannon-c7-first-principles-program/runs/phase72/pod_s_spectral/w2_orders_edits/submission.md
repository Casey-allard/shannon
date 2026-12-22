# Phase 72 CORRECTED submission — RETRACT n21 .250971925 / n24 .300947103 (invalid D undercount)

**Worker:** c7-s-w2 (timeline solve-phase72 correction).

## Retraction
The .2509719250035185 (n21 D873,R2−.3212359) and .30094710309497197 (n24 D341,
R2.1209209) values previously saved were **INVALID kernel-slice undercounts**,
NOT records.  Our lower-left-shear D construction restricted to t·d18=0 and
ignored cross-cancellation with nonzero L·d3/K6·d6 in the shear rows.  Metadata
in `03_ll_records.json` now tags both `INVALID_RETRACTED: true`; summary carries
correction.  Do NOT cite them.

## True full-kernel (lead/PodV)
- n21 retracted family: **D7985,Rphi1.053620754892,R2.702756553565 positive**,
  worse than current n21 D6207 `.9726393666136804`.
- n24 retracted family: **D30869,Rphi1.284632506339,R2.874244017331 positive**,
  worse than current n24 D22759 `1.1169961080013877`.
**No Rphi≤0; no new record from Phase72.**

## Valid coverage
n21 orders329 unique evals (210 swaps+40 random+80 anneal): best Rphi identity
.9726393666160051; bestR2 .316411028997 at perm
[0,1,2,3,10,5,6,7,8,9,4,11,12,13,14,15,16,17,18,19,20] (Rphi1.0501326637).
n24 orders335 unique (276 swaps+20 random+40 anneal): best Rphi identity
1.1169961080094595; bestR2 .40711460785699316 at same24-block swap perm
[0,1,2,3,10,5,6,7,8,9,4,11,12,13,14,15,16,17,18,19,20,21,22,23]
(Rphi1.1944894051). Sign flips invariant. n21 edits sample60(30 hit) tie base;
n24 K18 edits sample8(4 hit) best1.2067271871 worse. No lower Rphi valid.

## Caveats
Current records stand; no Rphi≤0; invalid samples must be ignored; n24 hitting
via direct-sum theorem; all numeric double; no exact certificate; no global-min/
all-n proof; no finite-only Theta(C7) claim.

## Files
- `scripts/01_deep.py`, `02_edits_ll.py`, `03_ll_search_save.py` (invalid D slice)
- `outputs/01_deep.json`, `02_summary.json` (corrected), `03_ll_records.json` (retracted metadata), logs
