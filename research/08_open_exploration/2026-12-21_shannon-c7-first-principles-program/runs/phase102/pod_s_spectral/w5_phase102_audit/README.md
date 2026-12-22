# w5_phase102_audit — Phase 102 n24new/n30new rank1 P1/full-gain factor/BnB audit (early: workers absent)

**Worker:** `c7-s-w5` · **task-367** · **tree-6be26c8968d658d3**
**Scope:** only `runs/phase102/pod_s_spectral/w5_phase102_audit/`.
**Status:** **early audit; `pass:false`, `audit_complete:false`, `core_checks_pass:true`.** Baseline recorded; no Phase102 worker outputs at audit time (empty worker dirs only). **Recurrence-only; no Θ overclaim.**

## Baseline recorded
- **p*=.5260475418008436; target21γ=.946584634992052.**
- **n24new:** full Z=10.509473441956604,D22755,L24,span14; best known P1=.49845663482408276, full cost=.9515976820262012 (no beat).
- **n30new:** full Z=18.92239902041133,D355543,L30,span19; best known P1=.5101904411334426, full cost=.946594075299 (no beat).

## Audit focus / pending
Any claimed proof P1max≤p*/full-gain bound must be logically valid over all v∈W*, with exact rational certificate or honest partial/BnB gap. Any counterexample must give exact π/fullcost/rank/hitting/Decimal and genuine beat. Check factor decompositions; flag overclaims/caps/invalid Z. No Phase102 w1/w2/w3/w4 outputs present. Pass false; **recurrence-only; no finite-only Θ claim**.

## Current SEMI-AUDIT — no rigorous BnB/factor proof closed; no counterexample
- **w4 docs real:** n24 best full-cost coordinate j13 cost=.9466020152669323>target .946584634992052 by1.738e−5,P1=.4968534945908391; P1-best .498456634824088 cost=.951597682 far above; n30 best full-cost coord j22=.9465940752991431>target by9.44e−6,P1=.510190441133538; **no below-target/no counterexample.**
- **w1 01_search_B24 real:** coord_best j13 P1=.4968534945908412,cost .9466020152669392; weight2 best P1=.49845663482408953 [0,13,1];weight2_count1656;random dense200+SA6000; first3 patterns rows7721/7517/7517,Z7.832/1.3386. **02_forced_enum truncated31 bytes invalid/incomplete; no rigorous BnB proof.**
- **w2 only log partial:** factor check nested vs direct mismatch .3297 vs .2995 etc ⇒ **factor formula FAILED/unvalidated**; coord best .5101904411334253,random250 no higher; no final JSON/docs. **Factor candidate invalid as proof.**
- **w3 no files/output.** **No rigorous BnB/factor proof closed; no counterexample.** Coverage limited; **recurrence-only; no finite-only Θ claim.** Semi-audit caveat.

## FINAL UPDATE — w1 rigorous n24new rank1 bound complete; w2 factor INVALID
- **w1 `02_forced_rank1_enum.json` NOW COMPLETE valid:** log DONE; vals8_total6561,surv8 3213,surv12 30165,extensions tested8431,qualified_bad_le_max41,best_P1 qualified=.4968534945908412,best_cost=.9466020152669392 **> Effstar .9465846349920455 by1.738e−5**, **`rigorous_no_rank1_full_gain_improvement:TRUE`**,sec5.81. Coverage: Pbad_max=.003573815; any functional with bad mass>max has cost>Effstar by penalty_min; all functionals with bad≤max enumerated over basis first8 wt≤5 allowed{0,±1} 6561; wt6 at most1 bad513 patterns; wt7 prune; every qualifying included. `03_exact_decimal` real; w1 docs pending. **This is a rigorous n24new rank1 full-gain no-improvement/no full-cost-below-target bound.**
- **w2 docs now real partial/factor evaluator INVALID verification failed** — factor formula FAILED/unvalidated; not proof. **w3 no files/output. w4 docs real; no counterexample.**
- **No rigorous n30new BnB/factor/full-gain bound closed; sparse search only; no counterexample.** Coverage: n24new rank1 rigorous only; global P1max unproven; w5 did not independently re-enumerate. **Recurrence-only; no finite-only Θ claim.**

## w1 COMPLETE docs SAVED — factor D24new decomposition and rigorous rank1 no-go
README/submission/submission.json/scripts/outputs saved. **Factor verified D24new=A n21×B n3:** first3 patterns y0 rows7721,Zsum7.832192218161073; y=± rows7517 each,Zsum1.338640611897765; total Z10.509473441956604; probs .74525068/.12737466 each. Search coords24 best e13 P1=.4968534945908412; weight2 1656 exhaustive best(e0+e13) P1=.49845663482408953 (exact .49845663482408279) <p* .5260475418008436 by .027590907; random200+SA6000 no higher; best fullcost coord j13 .9466020152669392; weight2 best exact cost .95159768 worse. **Exact global P1max open/no rigorous global P1 upper/no counterexample.**
- **RIGOROUS rank1 full-gain no-go:** Pbad_max=.003573815102277495; any bad>max cost>Effstar by penalty; all bad≤max enumerated: wt≤5 rows23 forced{0,±1}; basis8 wt≤5 values6561→surv8 3213; 4 wt6 bases at most1 bad513 patterns→surv12 30165; all wt7 49 extensions prune→8431 full-tested;41 qualified; bestP1=.4968534945908412; **min cost=.9466020152669392 > Effstar=.9465846349920455 by+1.738027489e−5; RIGOROUS true;5.81s.** Exact Decimal coord j13 P1=.49685349459083358648,cost=.946602015266929349,Effstar=.946584634992051886,diff=.000017380274877463. Final02 valid1483B earlier31B transient fixed.
- **No rank1 map outer A=n21,B=n24new beats gamma; no new record.** w4 docs real no counterexample; **w2 docs real partial/factor evaluator INVALID verification failed; w3 no files. No rigorous n30new bound; no counterexample.** Recurrence-only; no finite-only Θ claim.
