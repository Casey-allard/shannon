# w5_phase46_audit — Phase 46 submission to lead `c7-pod-s` (early audit)

**Worker:** `c7-s-w5` · **task-207** · **tree-6be26c8968d658d3**
**Status:** early audit; **pass:false, audit_complete:false, core_checks_pass:true**. Phase45 D171 record baseline recorded; no Phase46 worker outputs at audit time.

## Deliverables
`README.md`, `submission.md`, `outputs/phase46_baselines.json`, `outputs/verify_phase46_audit.json` (valid JSON).

## Baseline
K12 rows Phase45: rank4,2400 nonzero,hitting bad0,D171,Z3.241831803464918,Ea4.128111492897207,target2.4308904905821866,Cfull.10750839906863438,RJ−.05982171105844625,R2=.013283064285296131,Rφ=.638258822395037,Rfull−.20070418698672698,H−L12=1.1761385414818104. Targets: R2<.013283064285296 or Rφ<.573899143626 or ≤0; n9 R2 .006290759 still lower.

## Pending
No Phase46 w1/w2/w4 mutation/K9 mutant/shear candidates or w3 theory outputs present. Pass false pending outputs; no finite-only Θ claim.

## URGENT ADDENDUM — NEGATIVE R2 n12 COUNTEREXAMPLE INDEPENDENTLY CONFIRMED
K12 swapped cols6↔11 of Phase45 record: [[4,5,0,5,2,1,0,3,4,4,0,1],[5,3,4,5,5,6,0,3,1,2,0,5],[0,0,0,0,0,0,0,2,3,2,0,1],[0,0,0,0,0,0,3,0,0,1,2,5]].
Independent w5: rank4; all2400 nonzero hitting bad0; D171 (3^12 enum); Z3.241831803464918; **R2=-.09165432488815961<0**, Rphi=.6311841667604474>0,RJ=-.15422032613443948,Rfull=-.20070418698672654,E_a4.128111492897206,target2.430890490582186,Cfull.10750839906863438,H−L12=1.1761385414818104. R2 positivity at n12 REFUTED; Rphi remains positive; Rfull/RJ negative allowed. No finite-only Θ claim.

## w1 D171 local outputs corroborate
Same swap[6,11] witness verified by w1: R2=-.09165432488815961,Rφ=.6311841667604474,RJ−.15422032613443948,Rfull−.20070418698672654. Second valid edit r4c7 0→5 D149 R2=-.01231490227476506,Rφ=.6582381080606776 (w1 outputs; not independently rerun by w5). 288 edits/82 valid; all66 swaps best swap[6,11]; sign flips/GL4 invariant; hillclimb R2=-.0190055,best Rφ=.587187059249>known .573899143626. R2 positivity n12 REFUTED; Rφ positive all tested; no finite-only Θ claim.
