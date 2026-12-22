# w5_phase34_audit — Phase 34 submission to lead `c7-pod-s` (FINAL RE-AUDIT)

**Worker:** `c7-s-w5` · **task-171** · **tree-6be26c8968d658d3**
**Status:** final re-audit complete; **pass:true, audit_complete:true**, early audit superseded; only discrepancy: POD_REPORT finalization status stale. Write scope only this directory.

## Deliverables
`README.md`, `submission.md`, `scripts/phase34_audit.py`, outputs `phase34_audit.json`, `phase34_audit.log`, `verify_phase34_audit.json`.

## Independently verified n18 direct sum
**n9bestR2⊕n9bestR2:** D=1521; Z=5.83694656835274; uniform K⊥ size7¹² exact P18; Ea=5.602487911091446,target=3.299095630073618,C=.036682803624929886; **R2=.012581517534207443** (=2×n9, diff0); **Rφ=1.032863149578008** (diff−6.2e−15); RJ=−.04164514019953458; Rfull=.00635156973758777; **H−L=1.7642078122227147**. Matches expected/w1/w4.

## Worker audits
- **w1:** 8 direct sums verified by w1: hitting all117648 nonzero 0 bad,K∩B18=1,D729–2197; double n9 values match ours exactly. Sampled order scan (51/25/25/25): no R2 below double baseline .012581517534; min Rφ .951903109 (double), .964616144 (n15+line); all R2/Rφ positive; RJ negative double/n6best³/n12+n6; Rfull invariant; sampled not exhaustive.
- **w2:** 4 K15 keys,4064 evals (390 sparse support≤2+600 random s+hillclimb/key, not exhaustive16807 s). Best shear R2=.0400169629121061 (n6bestR2⊕n9bestR2,s=[6,2,0,0,0], Rφ1.00535345636,RJ−.04102353067,Rfull−.01392889293,D1521) > direct n18 and >n9. Best Rφ=.909595504277 (n6bestR2⊕n9bestRphi,s=0; R2.364658,RJ.272312,Rfull.082278,D1353), positive. Flags no R2/Rφ nonpositive, no drop below n9 R2 true; all shears hitting/witness rank6 true. w5 did not independently re-evaluate all4064 candidates.
- **w4:** 3324 tested; best R2=direct n9best pair .012581517534207887 matching ours; negative_R2_count0; lower_than_n9_count0; best Rφ=.912006041902 (positive, >w2 bestRφ). Top R2 direct_K6best³ .065866297,direct_n15best+line .109497402; no below .006290759.
- **w3:** theory outputs present; no counterexample claim.
- **POD_REPORT stale:** says w1/w4 running/no outputs/w5 early pass:false, but files now exist; noted.
- No R2/Rφ≤0 and no drop below n9 R2 .006290758767 among tested sets. Float64 numerical; search not exhaustive; no interval/rational cert; no finite-only Θ claim.
