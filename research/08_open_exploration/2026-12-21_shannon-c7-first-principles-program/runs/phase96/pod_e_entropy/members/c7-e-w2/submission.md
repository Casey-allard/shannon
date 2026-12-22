# c7-e-w2 FINAL submission

- **Status:** FINALIZED; no Theta claim; corridor unchanged.
- **Independent validation:** rebuilt D tables; full coordinate pnz arrays for all 8 new records match w1 within 2.3e-16; nested predictions match w1 exactly.
- **New best nested records (exact Decimal):**
  - n45 = 2.0458388268806996319480274017409063504029... (B'=n24,A'=n21,j=13,rank15,D172312299)
  - n54 = 2.4507313918908053541860502578877181666387... (B'=n42,A'=n12,j=34,rank18,D8791677369)
  - n57 = 2.5806834795243087768600445007105275292321... (rank19,D32345284499)
  - n60 = 2.7133373236709108705246178883112955021366... (rank20,D118867596917)
  - n63 = 2.8400864301790019131509299025945620108826... (rank21,D443581757513)
  - n66 = 2.9925770931326522371850500835872851727829... (rank22,D1330745272539)
  - n69 = 3.1323026108876218489295918400978475121946... (rank23,D5586777055099)
  - n72 = 3.2588129997531830549848225572856006416519... (rank24,D20466715513399)
  All also have exact R2/Ea/target/C_full/R_full receipts in `outputs/05_nested_validate.json`.
- **Multi-column/rank>=2 negatives:** disjoint-basis hyperplane bounds exclude rank>=2 for every original (A,B); see `outputs/04_bounds.json`, `outputs/04b_bound_n21_full.json`.
- **Propagation:** 84 improved multiples of 3 from 45..300 (except 48,51), DP replay matches Phase95 to 1.78e-15; `outputs/06_propagation.json`.
