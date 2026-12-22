# w5_phase101_audit — Phase 101 submission to lead `c7-pod-s` (early audit)

**Worker:** `c7-s-w5` · **task-364** · **tree-6be26c8968d658d3**
**Status:** early audit; **pass:false, audit_complete:false, core_checks_pass:true**. Baseline recorded; no Phase101 worker outputs at audit time. Recurrence-only; no Θ overclaim.

## Deliverables
`README.md`, `submission.md`, `outputs/phase101_baselines.json`, `outputs/verify_phase101_audit.json` (valid JSON).

## Baseline
p*=.5260475418008436;gamma exact .045075458809145327895…;n21 Z7.832192218161073,D7721,span13,P1best.4968534945908336;n24new Z10.509473441956604,D22755,span14,P1best.49845663482408276;n30new Z18.92239902041133,D355543,span19,P1best.5101904411334426.

## Pending
No Phase101 w1/w2/w3/w4 outputs; P1max proofs/counterexamples unaudited. Recurrence-only; no finite-only Θ claim.

## Current SEMI-AUDIT
No exact rational/ILP/BnB proof closed; sparse-support exhaustive/search only. w1 n21 best P1 .4968534945908336;w2/w4 n24new .49845663482408276,n30new .5101904411334426;all<p*=.5260475418. w3 n30 SA .49916469578 underperforms known .51019044(RREF seeds issue) not counterexample. w2 initial Z14M wrong diagnostic p[0],corrected fullZ not used/docs corrected. Full gain costs n30.51019044<p*,n24 ±2 mass.0633 cost>R0,n21.946602>target;w4 O<Bmax.00499565,Q>p*+93.87O. No candidate;w1 docs pending; recurrence-only;no finite-only Θ claim.

## w1 COMPLETE docs SAVED — rigorous rank1 no-go A=n21,B=n21
P1 best coordinate e10 .49685349459083358648<p*;global P1max NOT proven. RIGOROUS rank1 full-gain no-go: Pbad_max=.003573815102277495;forced wt≤6 {0,±1},wt6 .0037297>Pbad;first11 basis 177147→16389;803061 extensions weight7-pruned→765 pass;39 bad≤Pbad;maxP1 .4968534945908336,min cost .9466020152669121>Effstar .9465846349920455 by1.738e−5;exact Decimal gap .000017380274877463. No rank1 linear map A=n21,B=n21 beats gamma; combined Phase100 rank≥2 hyperplane no-go⇒NO linear F2 map any rank outer A=n21,B=n21 improves gamma. Coverage only A=n21,B=n21;other A/B not excluded;global P1max unproven;w2/w4 no counterexample;w3 underperforms n30;recurrence-only;no finite-only Θ claim.
