# w5_phase70_audit — Phase 70 n18new D2069 product audit (early: workers absent)

**Worker:** `c7-s-w5` · **task-270** · **tree-6be26c8968d658d3**
**Scope:** only `runs/phase70/pod_s_spectral/w5_phase70_audit/`.
**Status:** **early audit; `pass:false`, `audit_complete:false`, `core_checks_pass:true`.** n18new D2069 baseline independently verified; no Phase70 worker outputs at audit time.

## n18new D2069 baseline — independently verified
K18 RREF rows [[1,0,0,0,0,0,1,0,4,0,0,0,3,5,2,1,0,0],[0,1,0,0,0,0,3,0,0,0,0,3,2,0,0,6,0,0],[0,0,1,0,2,0,0,0,0,0,0,2,0,3,0,0,0,0],[0,0,0,1,0,0,0,5,0,0,3,0,0,0,0,0,0,5],[0,0,0,0,0,1,0,0,0,0,0,0,0,0,5,0,5,3],[0,0,0,0,0,0,0,0,0,1,0,3,0,0,0,5,0,0]].
- **w5 independent MITM:** rank6, pivots[0,1,2,3,5,9], all117648 nonzero hitting bad0, **D2069, Z5.83694656835274**; **Rφ=.8201487036600312 (target .6600299),R2=.5210083565049715 (target .5049737),RJ=.3715502260713084,Rfull=−.3661345472349442**, Ea6.3598434241945165,target3.745073971007466,Cfull.03408358381113028. Matches target to ~1e−13.
- EC saved in phase70_baselines.json.

## Predicted products (to verify)
- **n21=n18new(D2069)⊕L3:** Rφ≈.9726393666136804,R2≈.6022595675936267,Dpred6207,rank7,hitting823542; current n21 .9843323603923446 → **predicted NEW record, improvement .011692993778664**.
- **n24=n18new(D2069)⊕K6min:** Rφ≈1.1169961080065265 (lead1.1169961080013877 difference5.1e−12 rounding/factor), R2≈.6929631464545367,Dpred22759,rank8,hitting5764800; current n24 1.1171677472001178 → **predicted NEW record, improvement ~.000171639194**.
- n9 .429682791149129 still lower.

## Pending
No Phase70 w1/w2/w4 full product witness outputs/K rows/additivity or w3 landscape outputs present. Pass false pending outputs; no finite-only Θ claim.

## Final SEMI-AUDIT — w1 NEW n21/n24 records verified additive
- w1 n18new D2069 agrees w5 independent baseline within1e−13: Rφ=.8201487036600317,R2=.5210083565049737,RJ=.3715502260713266,Rfull=−.36613454723494376.
- **NEW n21=n18newD2069⊕L3:** rank7,hitting823542 bad0,**D6207**,Z7.832192218161072; **Rφ=.9726393666137012,R2=.6022595675936255,RJ=.45280143715970844,Rfull=−.2848833361462906**,Ea7.1240913873057155,target4.195111018013183,Cfull.02003593872238951; additivity diffs≤2.71e−13; **beats prev .9843323603923553 by .011692993778654 — NEW record.**
- **NEW n24=n18newD2069⊕K6min:** rank8,hitting5764800 bad0,**D22759**,Z10.509473441956604; **Rφ=1.1169961080013922,R2=.6929631464545283,RJ=.517441245522277,Rfull=−.317963436156397**,Ea8.130234981800394,target4.7875913568377415,Cfull.011451575952486567; diffs≤8.87e−13; **beats prev1.1171677472001136 by .000171639198721 — NEW record.**
- Other variants worse: n27 n18new+n9C1 1.249831494809 vs current1.246573236341; n30 n18new+n12new1.379236983950 vs current1.374969912102; n30 n18new+2K6min1.413843512343; n24 n18new+2L3 1.125130029567. All8 lines equal .1524906629536505,D3.
- w2/w4/w3 outputs present in dirs; w1 products audited additive; semi-audit; no Rφ≤0; still>n9 .429682791149129; no finite-only Θ claim.

## FINAL WRAP — w1/w2/w3/w4 confirmations
- Full K21 = 6 K18 rows padded3 zeros + line[0¹⁸|1,2,3]; full K24 = K18 rows padded6 zeros + K6min 2 rows padded18 zeros.
- **NEW n21:** w4 direct Rφ .9726393666137092,w1 .9726393666137012,w2 .9726393666160051 rounding, canonical .9726393666136804; R2 .6022595675936267; RJ .452801437160232; Rfull−.2848833361462903; Ea7.124091387305716,target4.195111018013183,Cfull.020035938722389516; D6207,rank7,hitting823542 all bad0; beats current by .011692993778664.
- **NEW n24:** w4 direct Rφ1.1169961080013744,w1 1.1169961080013922,w2 additive1.1169961080096842 rounding, canonical1.1169961080013877; R2 .6929631464545368; RJ .5174412455216435;Rfull−.31796343615639613;Ea8.130234981800394,target4.787591356837741,Cfull.011451575952486567; D22759,rank8,hitting5764800 all bad0; beats current by .0001716391987301. w2 direct int64 overflow; direct-sum theorem; w1/w4 direct full counts.
- Other from n18new: n27 1.249831494809>current1.246573236341; n30 n18new+n12new1.379236983950>current1.374969912102; n30 n18new+2K6min1.413843512343 worse; n24+2L3 1.125130029567>new n24; n36 n18new²1.640297407320; all8 lines equal .1524906629536505; no further improvement. w3 landscape present; semi-audit; no Rφ≤0; no finite-only Θ claim.
