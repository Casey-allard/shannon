# w5_phase47_audit — Phase 47 submission to lead `c7-pod-s` (early audit)

**Worker:** `c7-s-w5` · **task-210** · **tree-6be26c8968d658d3**
**Status:** early audit; **pass:false, audit_complete:false, core_checks_pass:true**. Baselines recorded; no Phase47 worker outputs at audit time.

## Deliverables
`README.md`, `submission.md`, `outputs/phase47_baselines.json`, `outputs/verify_phase47_audit.json` (valid JSON).

## Known baselines
n9 Rφ .429682791149129/R2 .26145148765147974,D41; n12 Rφ .573899143626 (prior, order-dependent); n6 Rφ .2968474043464966/R2 .17195478994956304,D11; n15 product R2 .028246190992525122,D429; n18 product R2 .012581517534207887,Rφ1.0328631495780098,D1521. Phase46: n12 D171 witness R2=−.09165432488815961≤0,Rφ=.6311841667604474>0; R2 positivity already refuted.

## Pending
No Phase47 w1/w2/w4 low-Rφ candidates/tensor product/order or w3 structural bounds/equality outputs present. Pass false pending outputs; no finite-only Θ claim.

## Final SEMI-AUDIT (worker outputs present)
- New n12 Rφ record .5692533082091198,D141,R2 .341589235681 (perm[0,1,8,4,5,3,6,7,2,9,10,11]) >n9 .429682791149 by~.13957; no Rφ<n9/≤0. w4 3500 perms best n9 unchanged; D149/D171 Rφ .620014/.592597; w1 DP below false.
- Products: n6min² .59369480868,n9phi×L3 .5821734541; n15 product .726530195485,D451; n18 n9phi² .859365582278,D1681; n6min³ .890542213039; neg12×n6min .928031571; all positive, none below targets.
- w2 n15 all2401 shears: best R2 −.014817757157 s[0,0,0,2],D523,Rφ .841804709 (R2≤0 at n15 too); best Rφ .770931476738 s[5,2,0,3],D609,R2 .129506658. Rφ positive all.
- w3: φ≥−lnC ⇒ R2≤Rφ; Rφ≤0⇒R2≤0; equality iff uniform conditionals; φ curved/cusps not PWL; Rφ additive products; no universal Rφ bound. Qualitative; no finite-only Θ claim.

## w1 exact DP outputs now audited
New n12 Rφ=.5692533082091198,D141,R2 .341589235681,RJ .017489409077; order final [0,1,8,4,5,2,3,6,7,9,10,11] vs earlier lead order [0,1,8,4,5,3,6,7,2,9,10,11] inconsistency flagged (same values); still >n9 .429682791149. D171 min Rφ .587187059249; min R2 −.091654324888 swap6,11. D149 edit min Rφ .606524859952; **min R2=−.098152577055** new more-negative order[0,1,2,3,10,6,4,5,7,8,9,11] (Rφ positive). Tensor products n6Rphimin² D121 .593694808683; n9Rphimin×L3 D123 .582173454103; others .609−.6547. Raw DP value pre-target quirk flagged. All Rφ positive; no Rφ≤0; no finite-only Θ claim.
