# w5_phase46_audit — Phase 46 local mutation/K9 mutant/shear audit (early: workers absent)

**Worker:** `c7-s-w5` · **task-207** · **tree-6be26c8968d658d3**
**Scope:** only `runs/phase46/pod_s_spectral/w5_phase46_audit/`.
**Status:** **early audit; `pass:false`, `audit_complete:false`, `core_checks_pass:true`.** Phase45 record baseline recorded; no Phase46 worker outputs at audit time.

## Phase45 D171 record baseline (independently verified in Phase45 w5)
K12 [[4,5,0,5,2,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,5,0,0,1,2,3]]: rank4, nonzero2400, hitting bad0, D171, Z3.241831803464918, Ea4.128111492897207,target2.4308904905821866,Cfull.10750839906863438, RJ−.05982171105844625, R2=.013283064285296131, Rφ=.638258822395037, Rfull−.20070418698672698, H−L12=1.1761385414818104. Any improvement: R2 strictly below .013283064285296131; Rφ strictly below .573899143626; or R2/Rφ≤0. Still above n9 R2 .006290758767.

## Pending
No Phase46 w1/w2/w4 local mutations/K9 mutants/shears candidate witnesses/transformation integrity/D/R2/Rφ/RJ/Rfull or w3 theory outputs present. Pass false pending outputs; no finite-only Θ claim.

## URGENT ADDENDUM — NEGATIVE R2 n12 COUNTEREXAMPLE INDEPENDENTLY VERIFIED
K12 rows [[4,5,0,5,2,1,0,3,4,4,0,1],[5,3,4,5,5,6,0,3,1,2,0,5],[0,0,0,0,0,0,0,2,3,2,0,1],[0,0,0,0,0,0,3,0,0,1,2,5]] (Phase45 D171 record K12, swap columns6↔11).
- Independent checks by w5: **rank4 over F7; all2400 nonzero K enumerated, hitting bad0; direct3^12 D enumeration D171; Z3.241831803464918; clean p36.stats recompute** matches lead/w2 to~1e−14.
- **R2=-.09165432488815961 <0 (NEGATIVE!)**; EC=[.610108659,.736183350,.556482509,.877068779,.858232831,.821753513,.814984285,.814480015,1,1,1,1]; Elog sum2.339236165694 <target2.430890490582186. **R2 positivity at n12 is REFUTED.**
- Rphi=.6311841667604474 >0 (not below known n12 best .573899143626); RJ=−.15422032613443948 (negative allowed); Rfull=−.20070418698672654 (already allowed); H−L12=1.1761385414818104 remains positive. E_a4.128111492897206,target2.430890490582186,Cfull.10750839906863438.
- w1/w4 confirmations not audited this step; w3 pending; no finite-only Θ claim.

## w1 D171 local outputs corroborate
- w1 verifies **same coordinate-swap [6,11] counterexample**: rank4,hitting2400 bad0,D171, **R2=-.09165432488815961**,Rφ=.6311841667604474,RJ−.15422032613443948,Rfull−.20070418698672654; matches w2/w5.
- w1 second valid single-entry edit r4c7 0→5: D149, **R2=-.01231490227476506**,Rφ=.6582381080606776,RJ−.05320755704881108,Rfull−.09618511177123912 (from w1 outputs; not independently rerun by w5).
- Exhaustive288 single edits:82 valid; all66 swaps best R2 swap[6,11]; sign flips invariant0.0; GL4 all same. Hillclimb order best Rφ=.587187059249 (>known .573899143626); K hillclimb R2=−.0190055 after2 edits.
- R2 positivity at n12 **refuted**; Rφ positive all tested; H−L12 positive; no finite-only Θ claim.
