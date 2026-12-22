# w5_phase98_audit — Phase 98 submission to lead `c7-pod-s` (early audit)

**Worker:** `c7-s-w5` · **task-355** · **tree-6be26c8968d658d3**
**Status:** early audit; **pass:false, audit_complete:false, core_checks_pass:true**. Recurrence baseline recorded; no Phase98 worker outputs at audit time. Recurrence-only; no Θ overclaim.

## Deliverables
`README.md`, `submission.md`, `outputs/phase98_baselines.json`, `outputs/verify_phase98_audit.json` (valid JSON).

## Baseline
p*=.5260475418008436;n21 rate .04507545880914537,ideal min .0450610701859;n12 rate .046434984543586. Any rate<.04507545880914533 requires exact Decimal, verified generalized F2 formula/pmax fixed point, explicit K rank/D/hitting/coset receipt.

## Pending
No Phase98 w1/w2/w3/w4 candidates present. Pass false; recurrence-only/no finite-only Θ claim.

## Early arithmetic flag
R21min .9463024739082154/21=.04506202256705788 vs assignment .0450610701859; baseline rate .04507545880914533 confirmed; use computed ideal bound pending clarification.

## Current SEMI-AUDIT
w4 bounds: n21 .04507545880914502,n12 .046434984543479746; alternative A ideals n3..n18 all>target,only n21 ideal .045062022567057526. w2 n42 structured coset min1.892904489177364 rate_min.045069154504222955<target beats_ideal True, but effective at pstar.04507587262524264>target; needs effective p≥.5552415911466334>p*=.52604754;full spectrum proved,bounded other_b min1.893200284;NOT verified improvement,clarify validity. w1 B=n24new+A=n21 rate.04507628644>target;rank1 no lower,pairs1656 bestEff.946746;rank≥2 incomplete. docs pending w1/w2;w3 syntax fix. No verified rate<target; recurrence-only; no finite-only Θ claim.

## FINAL SEMI-AUDIT
w3 exact single_rate .045075458809145327895…;given target .04507545880914533 rounded;baseline exact below rounded target by2e−18 roundoff NOT genuine new rate. w1 B=n24new singlecol .04507628644>target,rank1/dense/pair no lower,random rank≥2 Ef1.43–1.66. w2 n42 ideal rate .0450691545042<target but effective at p* .0450758726252>target needs p≥.5552415911466>p* .52604754 — ideal-only;n63 bound-only ideal .045066777/effective .045073393 unconfirmed. w4 real docs. No verified genuine lower recurrence rate; coverage partial rank≥2; recurrence-only; no finite-only Θ claim.

## FINAL SEMI-AUDIT
w3 exact single_rate .045075458809145327895…;given target .04507545880914533 rounded;baseline exact below rounded target by2e−18 roundoff NOT genuine new rate. w1 B=n24new singlecol .04507628644>target,rank1/dense/pair no lower,random rank≥2 Eff1.43–1.66. w2 n42 ideal rate .0450691545042<target but effective at p* .0450758726252>target needs p≥.5552415911466>p* .52604754 — ideal-only;n63 bound-only ideal .045066777/effective .045073393 unconfirmed. w4 real docs. No verified genuine lower recurrence rate; coverage partial rank≥2; recurrence-only; no finite-only Θ claim.
