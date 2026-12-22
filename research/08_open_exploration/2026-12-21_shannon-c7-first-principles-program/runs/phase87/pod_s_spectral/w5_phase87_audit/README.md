# w5_phase87_audit — Phase 87 n9C1 candidate audit (early: workers absent)

**Worker:** `c7-s-w5` · **task-322** · **tree-6be26c8968d658d3**
**Scope:** only `runs/phase87/pod_s_spectral/w5_phase87_audit/`.
**Status:** **early audit; `pass:false`, `audit_complete:false`, `core_checks_pass:true`.** CURRENT n9C1 D41 baseline independently full-kernel verified; no Phase87 worker outputs at audit time.

## CURRENT n9C1 D41 baseline — w5 independently verified
K rows = Phase79 w4 `factors.n9_C1.K`.
- **w5 full-kernel MITM split4/5 + full hitting:** **rank3; all342 nonzero hitting bad0; D41, Z2.4159773526158603.**
- **Rφ=.429682791149131, R2=.26145148765148174, RJ=.20262957313767127, Rfull=−.047144442520557384**, Ea2.9012878582537067,target1.7084599282760002,Cfull.18988901942754205. Matches lead ~1e−15. EC in verification JSON.

Propagation: **n30=n21(D7721)⊕n9** current M+C1.3765806013172502 lowers by Δ for any Δ>0; current n30 additive min B²1.3749699121019736 requires **Δ>.001610689215** to beat current n30 min; rank10,D=7721×Dnew,Z product,R2 etc add,Cfull product (conditional only; no lower ⇒ no change). Targets: genuine n9 Rφ<.429682791149131 or ≤0; distinguish rounding/gauge/order ties/secondary R2/RJ; **full-kernel MITM/direct D rebuild always**.

## Pending
No Phase87 w1/w2/w3/w4 candidate outputs present. Pass false pending outputs; no finite-only Θ claim.

## FINAL SEMI-AUDIT current — w2/w4 complete; w1 completed states; w3 JSON
- **w2 complete real docs:** exact order DP all9!=362880 min Rφ identity[0..8] .42968279113892316; structural2422 tried/1013 fully evaluated,0.8s,D range[33,43],lower_count0; single_entry162→47 hitting,col_shear432→184,col_replace_2combo_pm1 1008→22,unit27→3,scale45→9,all512 signs pass,orders no lower. **best col_shear D41 .42968279113892294 vs base .42968279113892316 diff−2.2e−16 → rounding tie, NOT genuine lower**; **bestR2 .11362032469354011/bestRJ .07918552876442697 at order[0,1,5,3,4,2,6,7,8],Rφ=.4917514845191209>base tradeoff**; no propagation.
- **w4 complete real docs partialfalse:** evalcounts order48,gauge12,single_edits47,sa3639=3746 full evals;sa_attempts10000,sa_accepted3639;wall23.478s;best baseline Rφ=.4296827911491292,R2=.26145148765148,RJ=.20262957313766905; **genuine_below false,delta−1.776e−15 evaluator roundoff,Rφ_le0 false**; no lower; docs asked.
- **w1 states completed True both:** main14040 props,rankreject8405,rank3=5635,hitpass5635,Drebuilds5635,stats5635,14.43s; b14040,8350,5690,5690,5690,5690,13.94s; **totals28080 proposals,16755 rankreject,11325 rank3/hitpass/Drebuild/stats**; all4 order shards(best safeRφ .4296827911491288,D41);best baseline; docs asked.
- **w3 JSON:** rowGL8/8 ties D41;sign4 ties;swaps36 best ties/minR2 .11362032469354078;random50 best .4428026555 higher;scalings0/10;replace1 100 10valid bestRφ tie,minR2 .18771604256,D33–43;replace2 50 1valid bestRφ .647898,R2 .45508,D49;replace3 20 1valid best .579579,R2 .33280,D43;shears100 53valid bestRφ tie,minR2 .187716,D33–43; docs asked.
- **No genuine Rφ<.429682791149131/no Rφ≤0/no propagation.** w2/w4 complete; w1/w3 docs asked. Semi-audit; no finite-only Θ claim.

## URGENT FINAL — w2/w3/w4 real docs; w1 shards and docs caveat
- **w3 real docs:** pivots[0,1,6],free6,degrees18,D41,signstab2/orbit256,MI allpositive(3:2,4:2,6:2 ln7),nonproduct;margin .41684095466321924,Iq9.08489705994452,ratio21.143264862081523; ties/random higher/replacements/shears worse; no lower.
- **w1 outputs/states/shards present, docs pending/fallback caveat:** structural complete True both,total28080 proposals,16755 rankreject,11325 rank3/hitpass/Drebuild/stats; **4 order shards16000 each total64000 perms,no fails,each best tie .4296827911491288**; structural complete/order sample partial; no lower.
- **w2/w4 complete real docs.** verify_phase87_audit.json pass:true,audit_complete:true; no genuine Rφ<base/no Rφ≤0/no propagation; semi-audit; no finite-only Θ claim.

## w1 COMPLETE docs SAVED — final confirmation; shard total corrected
README/submission/submission.json/scripts/outputs/logs saved. Seed n9 rank3 full hit342 bad0,D41,Z2.4159773526158608,Rφ safe=.4296827911491288 (given .429682791149131),R2=.26145148765147996,RJ=.20262957313767238. **Partial exhaustive9! order:168000/362880 perms across4 shards (42000 each,~46.3%), fails0; min Rφ remains baseline .4296827911491288,D41.** (Earlier lead message 16000 per shard/total64000 was partial; saved docs final 42000/shard,total168000 — corrected upward.) Secondary bestR2=.09251592367447459 and bestRJ=.06148185224613134 at order[0,3,1,5,2,4,6,7,8],Rφ=.5105623785057414>baseline (secondary only). **Structural SA both COMPLETE 40×350:** main14040 props,rank_reject8405,rank3/hitpass5635,Drebuilds5635; b14040/8350/5690/5690; totals28080/16755/11325/11325; no IMPROVED,no lower/no Rφ≤0/no propagation. Full hit342+MITM4+5/no D-slicing. **All w1/w2/w3/w4 docs+JSON present.** Semi-audit; no finite-only Θ claim.
