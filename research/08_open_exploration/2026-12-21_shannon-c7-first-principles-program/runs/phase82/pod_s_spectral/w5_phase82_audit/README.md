# w5_phase82_audit — Phase 82 n24 random-gauge/structural audit (early: workers absent)

**Worker:** `c7-s-w5` · **task-306** · **tree-6be26c8968d658d3**
**Scope:** only `runs/phase82/pod_s_spectral/w5_phase82_audit/`.
**Status:** **early audit; `pass:false`, `audit_complete:false`, `core_checks_pass:true`.** CURRENT n24 D23163 baseline recorded from Phase80 full D rebuild verification; no Phase82 worker outputs at audit time.

## CURRENT n24 D23163 baseline (Phase80 w5 full D rebuild verified)
K24 = first7 current n21 rows padded3 zeros + row [0²¹|1,2,3]; pivots[0,1,2,3,4,7,11,21].
- **rank8, D23163, Z10.509473441956604, hitting all5764800 bad0.**
- **Rφ=1.09938847312179 (expected range 1.0993884731214152–.121775), R2=.6848302182853718, RJ=.4974200783795055, Rfull=−.386924108050013**, Ea8.259498469962313,target4.863709791306613,Cfull.011369900944571845. Matches expected ~1e−14. EC in verification/baselines.

Targets: genuine n24 Rφ<1.0993884731214152 or ≤0; distinguish rounding/secondary R2/RJ; **rowGL/reorder-only candidates are exact gauge invariants, not new lower**; **full-kernel MITM/direct D rebuild always** (no D-slicing).

## Pending
No Phase82 w1/w2/w4 random-gauge structural SA/ILS/column-replacement candidates or w3 theory/guidance outputs present. Pass false pending outputs; no finite-only Θ claim.

## Current SEMI-AUDIT (w3 complete; w1/w2/w4 pending)
- **w3 complete:** baseline D23163 rank8, piv[0,1,2,3,4,7,11,21], Rφ1.0993884731217713,R2 .6848302182853461,RJ .4974200783805376,Rfull−.3869241080500121,gap.414558254836425,per.045807853880,b* margin1.047266532893792,Iq ratio21.756254586422. RowGL8 exact gauge3 trials ties; sign flips exact gauge2 ties; random full perms1.61938,1.53747 higher; nonzero scalings0/4 valid; replace line block10 trials2 valid best1.33547/1.50729>base; replace n21 cols10 trials1 valid1.53527; column shears10 trials5 valid **closest Rφ1.107303851049 (+.007915377927,D27171,R2 .6942344275,Rfull−.5339291212)**, others1.1176 etc; trial shear dst21/src17/c1 Rφ1.204331456202,R2 .647358183214,RJ .440550310599,Rfull−.621932876050 tradeoff R2/RJ lower at Rφ cost; **no structural shear lowered Rφ**;27 evals16.8s+order probes.
- **w1 partial:** only baseline; main chain1 step0 38.91s,b chain1 step3 39.63s,c chain1 step6 47.16s,complete=false,best baseline1.0993884731213397,D23163; docs finalizing.
- **w2 partial log:** candidates up to71 rankok71 hitok11; valid structural hits incl col_shear j=17+=5*k=2 Rφ1.11760835 D22983 sec63.3; prior hits1.1657,1.1678,1.1761,1.309,1.368,1.530,1.3077,1.2347; all>base,no lower. **w4 running/save pending.**
- No genuine Rφ<1.0993884731214152/no Rφ≤0; semi-audit; no finite-only Θ claim.

## FINAL UPDATE — w2 complete ILS; w1 frozen baseline only; w4 pending
- **w2 complete (`outputs/01_ils_summary.json` present):** ILS evaluated_full_hitting99,rank8_pass99,hitting_pass15 (col_shear12,col_random2,block_last3 1),88.3s; **best valid structural col_shear j=5+=6*k=22,D28865,Rφ=1.1102741140906307,R2=.6977633777668579,RJ=.4742599106190122 >baseline**; top10 all Rφ1.11027–>1.19 (next j=17+=5*k=2,D22983,Rφ1.1176083482426504,R2=.70618666672); gauge rowGL exact tie,D23163,Rφ1.0993884731206993; col_signs tie; **any_genuine_lower false**; no lower.
- **w1 docs saved frozen:** baseline only (main chain1 step0 38.91s,b step3 39.63s,c step6 47.16s),complete=false,best baseline1.0993884731213397,D23163; no higher archive improvement.
- **w4 pending final outputs.** w3 complete. No genuine Rφ<1.0993884731214152/no Rφ≤0; semi-audit; no finite-only Θ claim.

## FINAL UPDATE — w2 complete ILS; w1 frozen baseline only; w4 pending
- **w2 complete (`outputs/01_ils_summary.json` present):** ILS evaluated_full_hitting99,rank8_pass99,hitting_pass15 (col_shear12,col_random2,block_last3 1),88.3s; **best valid structural col_shear j=5+=6*k=22,D28865,Rφ=1.1102741140906307,R2=.6977633777668579,RJ=.4742599106190122 >baseline**; top10 all Rφ1.11027–>1.19 (next j=17+=5*k=2,D22983,Rφ1.1176083482426504,R2=.70618666672); gauge rowGL exact tie,D23163,Rφ1.0993884731206993; col_signs tie; **any_genuine_lower false**; no lower.
- **w1 docs saved frozen:** baseline only (main chain1 step0 38.91s,b step3 39.63s,c step6 47.16s),complete=false,best baseline1.0993884731213397,D23163; no higher archive improvement.
- **w4 pending final outputs.** w3 complete. No genuine Rφ<1.0993884731214152/no Rφ≤0; semi-audit; no finite-only Θ claim.

## w1 frozen docs SAVED — final partial stats
README/submission/submission.json/scripts/outputs/summary/logs saved. main chain1 step18 props39,rank_reject0,rank8=39,hit_reject18,hit_pass21,Dbuilds21,63.15s; b chain2 step1 props42,rank_reject3,rank8=39,hit_reject19,hit_pass20,Dbuilds20,63.62s; c chain1 step18 props39,rank_reject2,rank8=37,hit_reject16,hit_pass21,Dbuilds21,62.44s. **Totals proposals120,rank_reject5,rank8/full_hitting_checks115,hit_reject53,hit_pass/D_builds/stats62,tuples checked662,952,115.** Best baseline Rφ1.0993884731213397 safe (p36 .1217918),D23163,rank8; every rank8 candidate full direct hitting all5764800 + full MITM12+12 D rebuild;seed hitting bad0;NO lower/no Rφ≤0;states complete=false;no IMPROVED;partial search. w4 pending final outputs. Semi-audit; no finite-only Θ claim.

## FINAL WRAP — w4 complete outputs/docs, no pending gap
- **w4 complete (`w4_independent_gauge/outputs/01_n24_gauge_search.json` real placeholder overwritten):** full-kernel MITM split12+12 D rebuild + full hitting per accepted; baseline D23163,rank8,bad0,Rφ=1.0993884731213397,R2=.6848302182847448,RJ=.4974200783804106,Rfull=−.38692410805001565,E8.259498469962317,target4.863709791306616,Cfull=.011369900944571848. eval_order40(column perms/signs/rowGL gauges),mutation_attempts150(single/two/multi-entry edits,column replacement,coupled row+col edits,row replacement/crossover,lower-left twists),accepted65 hitting candidates all full-MITM evaluated; total105 full-kernel evals,wall145.03s; best_Rφ baseline identity,rank8,bad0,**genuine_below_baseline false,delta0.0**; checkpoint it25 attempts26 accepted11 wall54.89 best baseline. README/submission present.
- **All w1/w2/w3/w4 outputs/docs present; no pending gap.** w1 frozen partial baseline only (complete=false,no IMPROVED); w2 ILS complete; w3 complete; **no genuine Rφ<1.0993884731214152 and no Rφ≤0.** Semi-audit; no finite-only Θ claim.
