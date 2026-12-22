# w5_phase80_audit — Phase 80 submission to lead `c7-pod-s` (early audit)

**Worker:** `c7-s-w5` · **task-300** · **tree-6be26c8968d658d3**
**Status:** early audit; **pass:false, audit_complete:false, core_checks_pass:true**. CURRENT n24 D23163 baseline independently verified via full D rebuild; no Phase80 worker outputs at audit time.

## Deliverables
`README.md`, `submission.md`, `outputs/phase80_baselines.json`, `outputs/phase80_baseline_n24_verification.json`, `outputs/verify_phase80_audit.json` (valid JSON).

## Verified baseline
n24 D23163: rank8,pivots[0,1,2,3,4,7,11,21],hitting all5764800 bad0 direct-sum,D23163,Z10.509473441956604,Rφ1.09938847312179,R2 .6848302182853718,RJ .4974200783795055,Rfull−.386924108050013,Ea8.259498469962313,target4.863709791306613,Cfull.011369900944571845.

## Pending
No Phase80 w1/w2/w4 candidates or w3 outputs present. Pass false pending outputs; no finite-only Θ claim.

## Current SEMI-AUDIT (w4/w3 complete; w2 order verified)
w2 order [0..8,11,10,9,12..23] verified: rank8,D23163,Z10.509473441956604,Rφ tie1.0993884731217918 (not lower),R2 genuine secondary .6844737692984904 vs .6848302182853718 by.000356448986881,RJ worse;Rfull/Ea/target/Cfull invariant. w2 structural Rφ≥1.17;edits pending. w4 complete71 evals no lower,coverage partial;w3 D23163 sign orbit4194304/local60 none lower/swap tie/all276 pending. w1 running. No genuine Rφ<base/no≤0; semi-audit; no finite-only Θ claim.

## FINAL UPDATE — w1/w2 outputs; explicit Rφ verdict
w2 order perm full verified: w5 Rφ1.0993884731217918 vs base1.09938847312179 diff+1.8e−15; w2 internal−6.7e−13 rounding → **ROUNDING TIE, NOT genuine Rφ lower**. R2 .6844737692984904 vs base .6848302182853718 improves .000356448986881 GENUINE secondary improvement; RJ worse .4990084230136409;Rfull/Ea/target/Cfull invariant. w2 structural candidates all worse;bestR2 order .4258326 atRφ1.19407;no lower. w1 swaps276/reversals/insertion no lower. w3 README only/pending outputs; w4 complete. No genuine Rφ<base/no Rφ≤0; semi-audit; no finite-only Θ claim.

## w1 frozen docs saved — final details
Full MITM both D23163,direct hitting all5764801 good5764800 bad_nonzero0;803 raw evals(276 swaps+276 reversals+250 insertions) no meaningful lower;secondary bestR2 .42583261191938515/bestRJ .2728802519069857 at swap(5,12) Rφ1.194069823>baseline;random/SA frozen no saved result;gauge/sign/structural not completed. No Rφ≤0; semi-audit; no finite-only Θ claim.
