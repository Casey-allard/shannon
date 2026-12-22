# w5_phase84_audit — Phase 84 submission to lead `c7-pod-s` (early audit)

**Worker:** `c7-s-w5` · **task-313** · **tree-6be26c8968d658d3**
**Status:** early audit; **pass:false, audit_complete:false, core_checks_pass:true**. CURRENT n18new baseline independently verified; no Phase84 worker outputs at audit time.

## Deliverables
`README.md`, `submission.md`, `outputs/phase84_baselines.json`, `outputs/phase84_baseline_n18_verification.json`, `outputs/verify_phase84_audit.json` (valid JSON).

## Verified baseline
n18new rank6,hitting117648 bad0,D2069,Z5.83694656835274,Rφ .8201487036600312,R2 .5210083565049715,RJ .3715502260713084,Rfull−.3661345472349442,Ea6.3598434241945165,target3.745073971007466,Cfull.03408358381113028. n39 improves iff new R18<.8201487036600299; no other additive record uses n18.

## Pending
No Phase84 w1/w2/w3/w4 candidates present. Pass false pending outputs; no finite-only Θ claim.

## Current SEMI-AUDIT (w1/w2/w4 partial; w3 output exists)
w1 partial main622/rank6=280,hitpass280,b591/rank6=287,hitpass287,best baseline D2069,no lower. w2 all720 last6 and first6 perms tested,identity best Rφ;secondary bestR2 .515584/RJ .365322 tradeoffs;1562 swaps no lower. w4 partial900 evals baseline;w3 output docs asked. No genuine Rφ<base/no Rφ≤0; semi-audit; no finite-only Θ claim.

## FINAL UPDATE — w2/w3 complete; w1/w4 gaps
w2 complete real docs: unique1806 evals26.5s,identity best Rφ;bestR2 .2351598179/bestRJ .1395190309 at swap4↔10 Rφ.897642>base tradeoff;no lower.No≤0. w3 complete real docs: D2069,signstab2/orbit131072,rowGL/sign ties,153 swaps ties,random higher,replacements/shears worse,R2/RJ tradeoffs higher Rφ;no lower.w1 states all720 present/docs missing;w4 partial2160 evals57.83s baseline best/structural running/docs missing;no lower. Semi-audit; no genuine Rφ<base/no Rφ≤0; no finite-only Θ claim.

## w1 frozen docs SAVED — final details
Seed full hit117648 bad0,D2069,Z5.836946568352741,safeRφ .8201487036600725,R2 .5210083565050341,RJ .37155022607158417;order1140 perms baseline best;SA main1783/rank6hitpass815/D815/62.13s,b1723/821/821/61.78s;totals proposals3506,rank_reject1870,rank6/hitpass1636,Drebuilds1636;no improvements;full hit+full MITM9+9/no D-slicing;partial chains. w4 partial2160 evals baseline best/structural running/docs missing flagged. Semi-audit; no Rφ≤0; no finite-only Θ claim.
