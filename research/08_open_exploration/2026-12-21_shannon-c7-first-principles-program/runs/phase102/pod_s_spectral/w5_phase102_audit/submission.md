# w5_phase102_audit — Phase 102 submission to lead `c7-pod-s` (early audit)

**Worker:** `c7-s-w5` · **task-367** · **tree-6be26c8968d658d3**
**Status:** early audit; **pass:false, audit_complete:false, core_checks_pass:true**. Baseline recorded; no Phase102 worker outputs at audit time. Recurrence-only; no Θ overclaim.

## Deliverables
`README.md`, `submission.md`, `outputs/phase102_baselines.json`, `outputs/verify_phase102_audit.json` (valid JSON).

## Baseline
p*=.5260475418008436;target21γ=.946584634992052;n24new Z10.509473441956604,D22755,L24,span14,P1best.49845663482408276,fullcost.9515976820262012;n30new Z18.92239902041133,D355543,L30,span19,P1best.5101904411334426,fullcost.946594075299;both no beat.

## Pending
No Phase102 w1/w2/w3/w4 outputs; factor/BnB proofs/full-gain bounds unaudited. Recurrence-only; no finite-only Θ claim.

## Current SEMI-AUDIT
w4 real: n24 best full-cost coord j13 .9466020152669323>target by1.738e−5,P1 .4968534945908391;P1-best .498456634824088 cost.951597682;n30 best coord j22 .9465940752991431>target by9.44e−6,P1 .510190441133538;no below-target. w1 01 search coord .4968534945908412,weight2 best .49845663482408953[0,13,1],1656,random200+SA6000,first3 patterns;02_forced_enum truncated31 bytes invalid/incomplete. w2 partial log factor mismatch .3297 vs .2995 => formula FAILED/unvalidated,coord .5101904411334253,random250 no higher,no final JSON. w3 no files. No rigorous BnB/factor proof closed;no counterexample;w2 factor invalid as proof; coverage limited; recurrence-only;no finite-only Θ claim.

## FINAL UPDATE
w1 02_forced_rank1_enum COMPLETE valid: vals8_total6561,surv8 3213,surv12 30165,extensions8431,qualified41,bestP1 .4968534945908412,bestcost .9466020152669392>Effstar .9465846349920455 by1.738e−5,rigorous_no_rank1_full_gain_improvement TRUE,5.81s;coverage Pbad_max.003573815,bad>max cost>Effstar,all bad<=max enumerated first8 wt≤5 {0,±1}6561,wt6 at most1 bad513,wt7 prune;03 exact Decimal real;w1 docs pending. RIGOROUS n24new rank1 full-gain no-improvement. w2 docs real partial/factor evaluator INVALID verification failed;w3 no output;w4 real no counterexample. No rigorous n30new bound closed;no counterexample;recurrence-only;no finite-only Θ claim.

## w1 COMPLETE docs SAVED
factor D24new=A n21×B n3 y0 rows7721/Z7.832192218161073,y±7517 each/Z1.338640611897765,totalZ10.509473441956604,probs .74525068/.12737466. Search coords24 best e13 .4968534945908412,weight2 1656 best .49845663482408953(exact .49845663482408279)<p* by.027590907,random200+SA6000 no higher,fullcost coord j13 .9466020152669392,weight2 cost .95159768 worse;global P1max open/no global upper/no counterexample. RIGOROUS rank1 no-go: Pbadmax.003573815;all bad≤max enumerated wt≤5 rows23 forced{0,±1},basis8 6561→3213,wt6 4 bases at most1bad513→30165,wt7 49 prune→8431 tested,41 qualified;bestP1 .4968534945908412,mincost .9466020152669392>Effstar .9465846349920455 by1.738e−5,RIGOROUS true5.81s;exact Decimal j13 P1 .49685349459083358648,cost .946602015266929349,Effstar .946584634992051886,diff.000017380274877463. No rank1 map A=n21,B=n24new beats gamma;no new record; w4 real;w2 factor invalid;w3 no files; no rigorous n30new bound;no counterexample;recurrence-only;no finite-only Θ claim.
