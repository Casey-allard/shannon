# w5_phase47_audit — Phase 47 low-Rphi/structural audit (early: workers absent)

**Worker:** `c7-s-w5` · **task-210** · **tree-6be26c8968d658d3**
**Scope:** only `runs/phase47/pod_s_spectral/w5_phase47_audit/`.
**Status:** **early audit; `pass:false`, `audit_complete:false`, `core_checks_pass:true`.** Known baselines recorded; no Phase47 worker outputs at audit time.

## Known baselines
- n9 Rφ-min .429682791149129,R2 .26145148765147974,D41.
- n12 Rφ-min .573899143626 (prior, order-dependent; not re-verified now).
- n6 Rφ-min .2968474043464966,R2 .17195478994956304,D11.
- n15 product R2=.028246190992525122,D429 (Rφ order-dependent; not specified here).
- n18 product R2=.012581517534207887,Rφ=1.0328631495780098,D1521.
- Phase46 context: valid n12 D171 witness has R2=−.09165432488815961≤0, Rφ=.6311841667604474>0; R2 positivity already refuted; Rφ positivity separate.

## Pending
No Phase47 w1/w2/w4 low-Rφ candidate witnesses (hitting/rank/D/R2/Rφ/RJ/Rfull), tensor product/order integrity checks, or w3 structural bounds/equality claims present. Pass false pending outputs; no finite-only Θ claim.

## Final SEMI-AUDIT (worker outputs present)
- **w1/w4 n12 Rφ record:** .5692533082091198 at D141, seed perm[0,1,8,4,5,3,6,7,2,9,10,11], R2=.341589235681; improves prior .573899143626 but still >n9 .429682791149 by~.13957. w1 order DP below_n9 false/below0 false; w4 3500 perms best n9 .429682791149; D149/D171 Rφ best .620013995/.592597003; edits no better. No Rφ<.429682791149 or≤0.
- **Tensor products:** w1 n6Rphimin² .59369480868, n9phi×L3 .5821734541; w2 n15 product .726530195485,D451; n18 n9phi² .859365582278,D1681 (new lower n18 Rφ vs prior1.03286); n6min³ .890542213039; neg12×n6min .928031571; order searches no improve. All positive, none below n9/new n12 Rφ.
- **w2 n15 shears negative R2:** best R2 −.014817757157 s[0,0,0,2],D523,Rφ=.841804709; best Rφ .770931476738 s[5,2,0,3],D609,R2=.129506658. R2≤0 at n15 too; Rφ positive all tested.
- **w3 structural:** φ≥−lnC ⇒ R2≤Rφ always; Rφ≤0 ⇒ R2≤0; equality iff uniform support conditionals; φ curved pieces/cusps not piecewise linear; Rφ additive for products; no universal Rφ lower bound. Qualitative sound; no all-n claim.
- Semi-audit caveat: new records/products from worker summaries; no full independent D/trie recompute; no finite-only Θ claim.

## w1 exact DP outputs now audited
- New n12 best Rφ=.5692533082091198,D141,R2=.341589235681,RJ=.017489409077. w1 final order [0,1,8,4,5,2,3,6,7,9,10,11] differs from earlier lead-summary order [0,1,8,4,5,3,6,7,2,9,10,11]; same values; order string inconsistency flagged. D141 rank4/hitting2400 bad0. Still >n9 .429682791149.
- D171 min Rφ=.587187059249 order[0,1,3,2,6,5,4,7,8,9,10,11]; min R2=−.091654324888 swap6,11.
- D149 edit min Rφ=.606524859952; **min R2=−.098152577055** new more-negative order[0,1,2,3,10,6,4,5,7,8,9,11]; Rφ remains positive.
- Tensor products exact order: n6Rphimin² D121 Rφ=.593694808683; n9Rphimin×L3 D123 .582173454103; others .609−.6547; none below .573899/n9.
- **Raw DP `value` fields are pre-target totals; use post-target R2/Rφ/RJ fields.** w1 README/submission/summary present. All Rφ positive; no Rφ≤0.
