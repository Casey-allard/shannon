# w5_phase85_audit — Phase 85 n15 D563 candidate audit (early: workers absent)

**Worker:** `c7-s-w5` · **task-316** · **tree-6be26c8968d658d3**
**Scope:** only `runs/phase85/pod_s_spectral/w5_phase85_audit/`.
**Status:** **early audit; `pass:false`, `audit_complete:false`, `core_checks_pass:true`.** CURRENT n15final D563 baseline independently full-kernel verified; no Phase85 worker outputs at audit time.

## CURRENT n15final D563 baseline — w5 independently verified
K rows = Phase79 factors.n15final/n15_final (same rows).
- **w5 full-kernel MITM split7/8 + full hitting:** **rank5; all16806 nonzero hitting bad0; D563, Z4.349988393135243.**
- **Rφ=.6874849560509886 (lead .0509868), R2=.42503544806341376, RJ=.3079638415747703, Rfull=−.2749749750577499**, Ea5.228641366336081,target3.0789513795739736,Cfull.0605687373390242. Matches lead ~1e−15. EC in verification JSON.

Propagation if lower by Δ: n30=n15² has Rφ+2Δ (increases; additive metrics double,Cfull squared,Z squared,ranks add10,D squared); n36=n21(D7721)⊕n15 has Rφ−Δ,rank12,D=7721×D,additive metrics add,Cfull times. Conditional only; no lower ⇒ no change. Targets: genuine n15 Rφ<.6874849560509868 or ≤0; distinguish rounding/gauge/order ties/secondary R2/RJ; **full-kernel MITM/direct D rebuild always**.

## Pending
No Phase85 w1/w2/w3/w4 candidate outputs present. Pass false pending outputs; no finite-only Θ claim.

## FINAL SEMI-AUDIT current — workers complete/partial; docs gaps flagged
- **w2 complete docs:** all120 perms each blocks[0..4],[5..9],[10..14] identity best Rφ; block0 bestR2 .3039139398105508 at[0,4,2,1,3,5..14],Rφ .743876447356; bestRJ .2215746973337267 at[0,4,1,3,2,5..14],Rφ .743928174645; search105 swaps+100 random full15+150 SA(51 insertions,50 reversals),unique676 evals1.3s,identity bestRφ .687484956042697; **bestR2 .17694674916724873/bestRJ .09821118504815374 at swap3↔13 perm[0,1,2,13,4,5,6,7,8,9,10,11,12,3,14],Rφ .8142786866357441>base tradeoff**; validated D563 rank5 hit16806 bad0; no lower/no propagation.
- **w4:** 01 partial false: eval_order54,gauge_evals10,mutation_attempts260,accepted_hitting92,evalmut92,1.97s,best baseline Rφ .6874849560509926,D563,R2 .4250354480634222,RJ .3079638415747916,Rfull−.27497497505775037,delta_vs_baseline5.77e−15 **rounding artifact**,genuine_below_baseline false,Rφ_le0 false. 02 deep SA partial true: eval_order54,eval_mutations_accepted450,mutation_attempts1315,accepted450,10.56s,best baseline current K,archive higher/tie; no lower; docs being saved.
- **w1 partial states:** main3846 proposals,rank_reject2175,rank5=1671,hit_reject0,hitpass1671,Drebuilds1671,stats1671,20.64s,21.59s; b4016,rank_reject2343,rank5=1673,hitpass1673,Drebuilds1673,stats1673,20.65s,21.51s; best D563,Rφ baseline; docs asked.
- **w3 JSON:** pivots[0,1,2,5,9],free[3,4,6,7,8,10,11,12,13,14],degrees50,MI allpositive(3:3,5:3,6:4,9:4,12:3 ln7),signstab2,orbit16384,rowGL6 tie D563,sign3 tie,swaps105 tie/minR2 .17694674916724207,random50 minRφ .774911,scalings8 0/8 valid,replace1 60 1valid D633 Rφ .939586,R2 .612773 worse; replace2 30 0valid; replace3 15 0valid; shears60 21valid39invalid D453–609,bestRφ .7060442572703081,minR2 .3812647869169621; docs asked.
- No genuine Rφ<.6874849560509868/no Rφ≤0; no propagation change; semi-audit; docs gaps flagged; no finite-only Θ claim.

## w4 COMPLETE both runs; w2/w4 docs saved; w1/w3 docs gaps
- **w4 complete both runs saved docs/JSON:** run1 44 orders+10 gauges+260 structural attempts→92 accepted full MITM,146 total full evals,2.0s,no lower. Run2 deep completed partial:false:54 order/gauge evals+1600 SA attempts→550 accepted full MITM,604 total full evals,12.8s,no lower; identity baseline best Rφ=.6874849560509926,D563,rank5,hitbad0,R2=.4250354480634222,RJ=.3079638415747916,Rfull=−.27497497505775037; genuine_below_baseline false,delta+5.77e−15 roundoff.
- **w3 JSON:** base D563,Z4.349988393135242,Ea5.228641366336081,target3.0789513795739736,Cfull .06056873733902423,Rφ .6874849560509877,R2 .42503544806341553,RJ .3079638415747925,Rfull−.27497497505775037; pivots[0,1,2,5,9],free[3,4,6,7,8,10,11,12,13,14],degrees50,MI allpositive(3:3,5:3,6:4,9:4,12:3 ln7),signstab2,orbit16384,margin .6572844169994583,Iq14.909976934126897,ratio21.6877137497989; rowGL6/sign3 ties; swaps105 tie/minR2 .17694674916724207; random50 minRφ .774911; scalings0/8; replace1 1valid D633 Rφ .939586 worse; replace2/3 0valid; shears60 21valid39invalid D453–609,bestRφ .7060442572703081,minR2 .3812647869169621; docs being saved/fallback.
- **w1 states saved (docs missing/fallback):** main3846 proposals,rank_reject2175,rank5=1671,hitpass1671,Drebuilds1671,stats1671,20.64s,21.59s; b4016,rank_reject2343,rank5=1673,hitpass1673,Drebuilds1673,stats1673,20.65s,21.51s; best D563,Rφ .6874849560509926,R2 .4250354480634222,RJ .3079638415747916,Z4.349988393135242,complete=false.
- **No genuine Rφ<.6874849560509868/no Rφ≤0; no propagation change.** w2/w4 complete; w1/w3 docs gaps flagged. Semi-audit; no finite-only Θ claim.

## w1 COMPLETE docs SAVED — final confirmation
README/submission/submission.json/scripts/outputs/logs saved. Seed rank5 full hit16806 bad0,D563,Z4.349988393135242,safe Rφ=.6874849560509926 (given .6874849560509868),R2=.4250354480634222,RJ=.3079638415747916. Order search105 swaps min .6874849560509921 tie−5e−16; hillclimb iter0;3000 random perms best .7010428835;3000 perm SA iters no lower. Secondary order bestR2=.17694674916724829,RJ=.09821118504815374 at order[0,1,2,13,4,5,6,7,8,9,10,11,12,3,14],Rφ=.814278686>baseline (not lower Rφ). **Structural/gauge SA both COMPLETE 40 chains×250 steps:** main props10040,rank_reject5745,rank5/hitpass4295,Drebuilds4295; b props10040,rank_reject5776,rank5/hitpass4264,Drebuilds4264; **total proposals20080,rank_reject11521,rank5/hitpass8559,Drebuilds8559**. No IMPROVED history; best baseline. Full hit16806+full-kernel MITM7+8 D every rank5 candidate;no D-slicing;NO lower/no Rφ≤0;no additive propagation. **All w1/w2/w3/w4 docs saved.** Semi-audit; no finite-only Θ claim.
