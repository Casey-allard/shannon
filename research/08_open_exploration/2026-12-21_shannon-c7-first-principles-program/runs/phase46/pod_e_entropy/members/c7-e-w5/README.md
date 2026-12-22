# c7-e-w5 — Phase 46: **first verified R2≤0 counterexample** at n12: coordinate swap gives R2=−.091654324888; Rφ remains +.631184166760

**Member:** `c7-e-w5`, timeline `tree-6be26c8968d658d3`, task `task-206`. **Harness PASS 4/4** (`outputs/ptc_phase46_report.json/.txt`).

## D171 witness verified
K12 rows (rank4, pivots `[0,1,2,9]`); all **2400** nonzero words hit (`bad0`); full `3^12=531441` offsets → **D171**, `Z=3.241831803465`, weight hist `{0:1,3:2,4:4,5:8,6:6,7:14,8:36,9:50,10:38,11:12}`. `Ea=4.128111492897`, target `2.430890490582`, `C_full=.107508399069`; **R2=.013283064285**, **Rφ=.638258822395**, **RJ=−.059821711058**, **Rfull=−.200704186987**; matches record.

## R2≤0 counterexample — independently confirmed twice
**Coordinate swap (6,11)**, order **[0,1,2,3,4,5,11,7,8,9,10,6]** (permutation of the witness columns; equivalent RREF rows `[[1,0,1,4,2,1,0,0,2,1,0,2],[0,1,2,2,3,5,0,0,6,5,0,6],[0,0,0,0,0,0,1,0,0,5,3,4],[0,0,0,0,0,0,0,1,5,1,0,4]]`):
- rank **4**, hitting **bad0/2400**, full `3^12` offsets **D=171**; `Z=3.241831803465`, `Ea=4.128111492897`, target `2.430890490582`, `C_full=.107508399069`.
- EC `[.610108659401,.736183350345,.556482508802,.877068779215,.858232830971,.821753512865,.814984284600,.814480015128,1,1,1,1]`.
- `ΣE[−lnC_i]=2.339236165694`; **R2=2.339236165694−2.430890490582 = −.091654324888154** (**NEGATIVE**).
- **Rφ=+.631184166760** (positive), RJ `=−.154220326134`, Rfull `=−.200704186987`.
- Confirmed by two separate full-offset D-trie implementations in this audit, matching w2 `02_verify_neg.json` (`−.091654324888160`) and w1 (`−.091654324888161`).
- **This is a genuine R2≤0 counterexample; positivity of the R2 relaxation is refuted at n12.** It does **not** violate H−L (`1.176138541482>0`), does not make R2 a valid positive lower bound, and Rφ remains positive; R_J/R_full were already negative relaxations. No unconditional Θ claim.

## Other searches (all current best values)
- **All66 swaps:** min **R2=−.091654324888154** at swap(6,11), order above; min **Rφ=.595788038085** at swap(4,6), order **[0,1,2,3,6,5,4,7,8,9,10,11]** (R2 `.082276316423`); D171 invariant.
- **All288 single-entry edits** (4×12×6): rank-fail0, hitting-fail206, **82 hitting rank4** feasible. Best edit **R2=−.012314902274761** at row3,col7 old0→5 (0-index), D149, Rφ `.658238108061`, RJ `−.053207557049`, Rfull `−.096185111772`. Best edit Rφ equals base `.638258822395` at row1,col2 4→3 (D171). No edit beats swap R2; edits can give additional negative-R2 points.
- All Rφ positive tested; best Rφ .595788 > n9 `.429682791149`; R2 now below n9 but negative (invalid as a lower bound); no Rφ≤0.

## Audit
- **w1 `n12_d171_search.json` + `independent_bruteforce_verify.json`:** valid; witness/D171/values match; swaps66 and edits counts/values match independent to `<1e−10`; first records negative R2.
- **w2 `02_verify_neg.json`:** order, K RREF, D171, bad0, Ea/target/Cfull, EC, R2 `−.091654324888160`, Rφ `.631184166760`, RJ/Rfull all match our independent values; `01_local_search.json` present.
- **w3 `01_D171_theory.json`:** witness rank4,bad0,D171,Z/weight hist match; permutation invariants/order-dependence and single-entry-edit rank/hitting effects correct; D171 vsD149/D39 nonmonotone; no overclaim; theory only.
- **w4 `D171_search.json` is 0 bytes/invalid JSON** at audit run; log-only values match independent within ~3e−9 (φ rounding): orig, swap(6,11) R2 `−.091654324888161`, min φ swap(4,6) `.595788035312`, edit(3,7,0→5) R2 `−.012314902275`; no valid JSON claim accepted beyond log cross-check.
- **No Rφ≤0; R2≤0 now demonstrated as a relaxation failure; true H−L gap unchanged; no all-n proof; no unconditional Θ claim; corridor unchanged; EOH out of scope.**

Run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/phase46_harness.py`.
