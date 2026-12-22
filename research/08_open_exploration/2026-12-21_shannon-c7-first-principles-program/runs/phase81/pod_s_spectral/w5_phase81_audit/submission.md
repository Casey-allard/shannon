# w5_phase81_audit — Phase 81 submission to lead `c7-pod-s` (early audit)

**Worker:** `c7-s-w5` · **task-303** · **tree-6be26c8968d658d3**
**Status:** early audit; **pass:false, audit_complete:false, core_checks_pass:true**. n27 baseline independently verified via full D rebuild; no Phase81 worker outputs at audit time.

## Deliverables
`README.md`, `submission.md`, `outputs/phase81_baselines.json`, `outputs/phase81_baseline_n27_verification.json`, `outputs/verify_phase81_audit.json` (valid JSON).

## Verified baseline
n27 D84931,rank9,hitting product theorem all bad0,Z14.101930717569086,Rφ1.243745214509409,R2 .7755337971460818,RJ .5620598867437261,Rfull−.42000420806011896,Ea9.26564206445699,target5.456190130131172,Cfull.00649848684621476. n33 baseline Rφ1.5059860904577344,D1181313; n36 Rφ1.6343827662191055,D4346923.

## Pending
No Phase81 w1/w2/w4 order candidates or w3 guidance outputs present. Pass false pending outputs; no finite-only Θ claim.

## FINAL SEMI-AUDIT — outputs present; w4 flag artifact
w4 identity perm best_Rφ1.2437452145097874 vs raw baseline1.2437452145074195,genuine_below_baseline true = rounding artifact, NOT genuine lower;626 tested/567 distinct34.4s;interleaving independent factors unchanged. w1 351 swaps best[9,10] rounding tie;secondary bestR2/RJ swap5↔12 .5165361908/.3375200603 atRφ1.3384265647 tradeoff;no lower. w2 block9↔11 n6last rounding Rφ tie,R2 .775177348 lower .000356449 secondary,RJ worse;product-preserving interleavings identical;random worse. w3 n33 ties/secondaryR2,randperm worse,n36 pending. No genuine Rφ<.2437452145094772/no≤0; semi-audit; no finite-only Θ claim.

## FINAL WRAP — w4 corrected; w3 n33 done; n36 partial
w4 corrected genuine_below_baseline false/rounding_artifact_only true,626 perms/567 distinct34.4s,n6 all720 identity,no lower. w2 block9↔11 n6last rounding Rφ tie,R2 .775177348 lower .000356449 secondary,RJ worse;preserving interleavings invariant;random worse. w1 351 swaps best[9,10] tie,secondary bestR2/RJ swap5↔12 .5165361908/.3375200603 atRφ1.338>base;docs saving. w3 n33 done29 evals best base1.5059860904577365;n36 baseline matches but sampling wrapping partial/incomplete. No genuine Rφ<base/no≤0; semi-audit; no finite-only Θ claim.

## FINAL WRAP — w4 corrected; w3 n33 done; n36 partial
w4 corrected genuine_below_baseline false/rounding_artifact_only true,626 perms/567 distinct34.4s,n6 all720 identity,no lower. w2 block9↔11 n6last rounding Rφ tie,R2 .775177348 lower .000356449 secondary,RJ worse;preserving interleavings invariant;random worse. w1 351 swaps best[9,10] tie,secondary bestR2/RJ swap5↔12 .5165361908/.3375200603 atRφ1.338>base;docs saving. w3 n33 done29 evals best base1.5059860904577365;n36 baseline matches but sampling wrapping partial/incomplete. No genuine Rφ<base/no≤0; semi-audit; no finite-only Θ claim.

## w1 deliverables SAVED/frozen — final confirmation
351 swaps56.6s,min rounding tie no lower;SA partial200/400 frozen,distinct547;hillclimb iter0 identity;secondary swap(5,12) R2 .5165361908,RJ .3375200603,Rφ1.3384265647>base;full D/no slicing,hitting theorem nonzero40353606 bad0. No Rφ≤0; no finite-only Θ claim.
