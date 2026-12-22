# w5_phase88_audit — Phase 88 new n9 record audit (early: workers absent)

**Worker:** `c7-s-w5` · **task-325** · **tree-6be26c8968d658d3**
**Scope:** only `runs/phase88/pod_s_spectral/w5_phase88_audit/`.
**Status:** **early audit; `pass:false`, `audit_complete:false`, `core_checks_pass:true`.** NEW n9 K9new baseline independently full-kernel verified; identity adjacent-local order optimum; no Phase88 worker outputs at audit time.

## NEW n9 K9new baseline — w5 independently verified
K9new rows = [[1,0,0,5,5,4,4,0,4],[0,1,0,0,0,2,0,0,3],[0,0,1,0,4,4,0,5,2]].
- **w5 full-kernel MITM split4/5 + full hitting:** **rank3,pivots[0,1,2]; all342 nonzero hitting bad0; D41, Z2.4159773526158603.**
- **Rφ=.4270261299565179 (lead .95651834), R2=.2494375174796326, RJ=.19909195389280177, Rfull=−.026879713024961394**, Ea2.8567641329192766,target1.6822415713573504,Cfull.19102291996228102. Matches lead ~1e−15. EC in verification JSON.
- **Order:** identity Rφ=best among all8 adjacent swaps; swaps[4,5],[5,6],[6,7],[7,8] tie, others worse; identity adjacent-local optimum. Exact all9! independent DP pending w2.

Propagation: **n30=n21(D7721)⊕n9** new M+C record1.3739239401246374; any lower n9 byΔ lowers n30 byΔ; rank10,D=7721×Dnew,Z=7.832192218161073×Znew,R2/RJ/Rfull additive,Ea/target add,Cfull product. Targets: genuine n9 Rφ<.42702612995651834 or ≤0; distinguish rounding/gauge/order ties/secondary R2/RJ; **full-kernel MITM/direct D rebuild always**.

## Pending
No Phase88 w1/w2/w3/w4 candidate outputs present; exact all-perm order audit pending w2. Pass false pending outputs; no finite-only Θ claim.

## FINAL SEMI-AUDIT current — exact order DP identity optimum; w1 partial docs asked
- **w2 complete real docs:** exact order DP all9!=362880 **min Rφ=.42702612996198996 identity exact optimum**; minR2=.030409570809671882 order[0,6,2,3,1,4,5,7,8],Rφ=.4942524831146844; minRJ=.0182442648989507 order[0,6,2,4,1,5,7,8,3],same; structural2422 tried/1037 evaluated,0.8s,D33–51,lower_count0; single_entry162→65,col_shear432→186,combo1008→26,unit27→3,scale45→9,512 signs allpass,orderspass; best tie SA perm[0,1,2,5,3,8,4,6,7] Rφ=.4270261299619895 vs base .996 diff−4.6e−16 rounding; bestR2 .030409570809671882 at[0,6,2,3,4,5,1,7,8],Rφ=.4942524831146844; bestRJ .0182442648989507 at[0,6,2,3,5,1,4,8,7]; validated tie D41 rank3 hit342; **no genuine lower**; n30 M+C new record1.3739239401246374 lowersΔ anyΔ>0. Minor flag: minR2 order listed differently in summary but same values; nonmaterial.
- **w4 complete real docs:** partialfalse,evalcounts order48,gauge12,single_edits65,sa3415=3540 full evals;sa_attempts10000,sa_accepted3415;wall18.144s;best baseline Rφ=.4270261299565197,R2=.24943751747963439,RJ=.19909195389279888,Rfull−.026879713024961838; **genuine_below false,delta+1.332e−15 roundoff,Rφ_le0 false**; no lower.
- **w3 JSON:** rowGL8/sign4 ties;swaps36 tie/minR2 .030409570809672326;random100 besttie .4270261299565188,minR2 .149973;scale45 9valid/36invalid non_signvalid0;replace1 exhaustive3078 valid421/invalid2657 lower0 best tie,minR2 .15732743213647993,D33–51;replace2 sample100 valid5 bestRφ .4750233694163899,minR2 .31245662561424825,D35–43;replace3 20 0valid.
- **w1 partial states docs asked:** main28056 props,rankreject16695,rank3=11361,hitpass11361,Drebuilds11361,stats11361,completefalse,20.2s; b28407,16930,11477,11477,11477,11477,completefalse,20.15s; c28056,16791,11265,11265,11265,11265,completefalse,20.2s; totals84519 props,50416 rankreject,34103 rank3/hitpass/Drebuilds/stats;best baseline D41 Rφ=.4270261299565197;04_order_all exists; docs asked.
- **No genuine Rφ<.42702612995651834/no Rφ≤0.** w2/w4 complete; w3 JSON; w1 partial/docs asked. Semi-audit; no finite-only Θ claim.

## URGENT FINAL — w1 COMPLETE states; w3 real JSON; docs pending caveat
- **w1 states COMPLETE True all three:** main30060 props,rankreject17844,rank3=12216,hitpass12216,Drebuilds12216,stats12216,21.47s; b30060,17941,12119,12119,12119,12119,21.21s; c30060,17958,12102,12102,12102,12102,21.44s; **totals90180 proposals,53743 rankreject,36437 rank3/hitpass/Drebuilds/stats**; best baseline D41,Rφ=.4270261299565197,R2=.24943751747963439,RJ=.19909195389279888. Order36 swaps best Rφ=.4270261299565179 tie rounding; hillclimb0; random3000 best .42702612995651834 tie; SA3000 no improvements; secondary bestR2=.030409570809672548/bestRJ=.018244264898950924 order swap result Rφ=.49425248311383707 tradeoff;04_order_all distinct_evaluated5463. **Docs pending/fallback.**
- **w3 JSON real, docs pending/fallback:** base D41,Z2.4159773526158603,Ea2.8567641329192766,target1.6822415713573504,Cfull.19102291996228102,Rφ=.4270261299565188,R2=.2494375174796335,RJ=.19909195389280088,Rfull=−.026879713024961394; pivots[0,1,2],free[3..8],signstab2/orbit256,MI parts3:3,4:3,6:3 ln7,margin .4185495914249111,Iq9.111115416863171,ratio21.336201177644316; ties/random/replacements worse as recorded.
- **w2/w4 complete real docs.** No genuine Rφ<.42702612995651834/no Rφ≤0. w1/w3 docs pending caveat; semi-audit; no finite-only Θ claim.

## w1 COMPLETE docs SAVED — final confirmation
README/submission/submission.json/scripts/outputs/logs saved. NEW n9 seed rank3 full hit342 bad0,D41,Z2.41597735261586,Rφ safe=.4270261299565197 (given .42702612995651834),R2=.24943751747963439,RJ=.19909195389279888. Order36 swaps min=.4270261299565179 tie−1.8e−15; hillclimb iter0;3000 random perms+3000 perm SA iters no lower. Secondary bestR2=.030409570809672548 at order[0,6,2,3,4,5,1,7,8]; bestRJ=.0182442648989507 at order[0,6,2,3,8,5,1,7,4]; both Rφ=.49425248311383707>baseline (secondary only). **Minor flag:** bestRJ order in w2 earlier summary [0,6,2,4,1,5,7,8,3] vs w1 saved [0,6,2,3,8,5,1,7,4], same Rφ/R2/RJ values — nonmaterial summary-listing discrepancy. **Structural SA 3 workers ALL COMPLETE 60 chains×500 steps:** main30060 props,rank_reject17844,rank3/hitpass12216; b30060/17941/12119; c30060/17958/12102; totals90180 proposals,53743 rank_reject,36437 rank3/hitpass/Drebuilds. No IMPROVED; best baseline; no lower/no Rφ≤0/no propagation; full hit342+MITM4+5/no D-slicing. **w3 docs pending/fallback caveat.** Semi-audit; no finite-only Θ claim.
