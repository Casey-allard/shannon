# c7-v-w3 — Phase-46 independent adversarial audit: VALID FINITE-n12 NEGATIVE R2 witnesses independently reproduced — Kneg (K0 swap cols6↔11) D171,R2 −.09165432488816,Rphi +.63118416676,RJ −.1542203261,Rfull −.200704187; w1 edit D149 R2 −.012314902274765,Rphi +.65823810806; R2≤0/below n9 R2 .006290758767—numerical counterexample to R2≥0/n9 R2 tested minimum; Rphi positive high >n9 .429682791149 & prior n12 .573899143626; no Rphi≤0/no Rphi drop; NOT Θ(C7) counterexample/no Θ proof; w5 early; corridor unchanged

**Role:** direct worker `c7-v-w3` of Pod V (`c7-pod-v`). **Tree:** `tree-6be26c8968d658d3`. **Shared task:** `task-208`.
**Write scope:** `runs/phase46/pod_v_verify/c7-v-w3/` only (phase0–45 read-only). **Env:** pinned Python.

## FINAL STATUS
**NO complete proof/counterexample for Θ(C7) or theta-tightness; corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.** Phase46 dirs pod_e_entropy,pod_s_spectral,pod_v_verify; pod_l_lower ABSENT. Pod S root PHASE46_RESULTS absent audit close. Pod E not audited.

## VALID negative-R2 witnesses — direct enumeration independently confirmed
- Kneg (best, w2/w1/w4) = Phase45 K0 swap coordinate columns6↔11: rows [[4,5,0,5,2,1,0,3,4,4,0,1],[5,3,4,5,5,6,0,3,1,2,0,5],[0,0,0,0,0,0,0,2,3,2,0,1],[0,0,0,0,0,0,3,0,0,1,2,5]]. My independent direct3^12 enumeration: rank4,hitting all2400 nonzero bad0,D171,Z3.241831803464918,Ea4.128111492897206,target2.430890490582186,Cfull.10750839906863438,R2=−.09165432488815961,Rphi=.6311841667604474,RJ−.15422032613443948,Rfull−.20070418698672654; matches w1 swap[6,11] −.09165432488816005,w2 −.09165432488814851,w2 trie check −.0916543248881605.
- Kedit (w1,w3,w4) = K0 row3 col7 0→5: rows [[4,5,0,5,2,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,5,5,0,1,2,3]]. Independent rank4,hit2400 bad0,D149,Z3.241831803464918,Ea3.9315168996917507,target2.315123286148564,Cfull.1087244940081951,R2=−.01231490227476506,Rphi=.6582381080606776,RJ−.05320755704881108,Rfull−.09618511177123912.
- RESTRICTED CLAIM: R2 NEGATIVE, ≤0, below n9 R2 .006290758767—genuine finite-n12 numerical counterexample to R2≥0/nonnegative relaxation and to n9 R2 tested minimum. Rphi .6311841667604/.6582381080607 POSITIVE high, above n9 Rphi .429682791149 & prior n12 Rphi best .573899143626; RJ/Rfull negative allowed. NO Rphi≤0, NO Rphi record drop. NOT Θ(C7) counterexample; no all-n/asymptotic proof.

## w1 exhaustive edits/swaps/hillclimb
288 single-entry edits tested,82 valid hitting rank4; best R2 edit[3,7]0→5 negative −.01231490227476506,D149; bestRphi baseline .638258822395,R2 .0132830642853. All66 swaps best R2 swap[6,11] −.09165432488816005,Rphi .631184166760447,RJ−.1542203261344,Rfull−.200704187; bestRphi swap[4,6] .5957880380849163,R2 .0822763164233. 12 sign flips invariant maxdiff0; GL4 random basis invariance baseline; row4 shifts none,row3 last moves baseline; hillclimb best Rphi .5871870592492545 order[0,1,3,2,6,5,4,7,8,9,10,11],R2 .09635660631—still >prior n12 .573899143626 & n9 .42968; identity-order R2 hill remains −.09165432488816.

## w2 exhaustive swaps/edits
Start D171 R2 .0132830642853;66 swaps best swap[6,11] Kneg R2−.09165432488814851,Rphi.63118416676578,RJ−.15422032613441,Rfull−.20070418698673,D171; direct trie verification −.0916543248881605. Edits on swapped K82 hitting,best R2 edit[3,6,4] −.0916543248881494 (no lower); bestRphi K .5957880380859777,R2 .0822763164232687,D171 >prior .573899 & n9 .42968; no Rphi below threshold. Headline ‘numerical counterexample R2<0 genuine n12’ valid finite-n; no finite-only Θ claim.

## w3/w4 independent
w3 pure shear swapped D149 R2 .019390791170124; D171 base .0132830642853; single scan negative [a5,j4] D179 R2−.0007340235; double top[a5,j6,b5,k7] D149 −.012314902274765; rank K12=4,first9=4,last3=2,MI=2ln7 swapped D171 vs before ln7; 02_counterexample confirms negative witnesses; negative R2 real not bug.
w4 baseline .0132830642853; shears343 bestR2 .0193907911701,bestRphi .61679863125; random3000 perms best R2−.025739337031672083 at K given(D171,rank4,hit0;02_verify independent−.025739337031672527,Rphi .6134937233564,RJ−.09247457572),above w1/w2 −.091654; single edits288 valid82 bestR2−.0123149022747655; bestRphi .5925970028043377,R2 .16954816822085,D171 >prior .573899/n9; wall22.98s. No lower negative/no Rphi≤0/target.

## w5/root/Θ
w5 early pass FALSE,audit_complete FALSE,core true: Phase45 D171 baseline only; no Phase46 w1/w2/w4 local candidates/w3 outputs at audit time; discrepancies no worker outputs; w5 not updated; no final PASS/cert. Our independent enumeration validates negative witnesses. Pod S root absent audit close; PodL absent; PodE not audited; no Θ(C7) proof/counterexample; no all-n/asymptotic; corridor unchanged; α(C7^4)=108 never upper (108≤α≤112,Lean114). Phase45 synthesis error confirmed: .0132830642853 is ABOVE n18 2b .012581517534 by .00070155 (Phase46 brief flags); negative R2 below n9/2b is R2 only.

## Deliverables
- `submission.json` —6 candidates,5 errata.
- `submission.md` — full report.
- `scripts/` — audit_p46_receipts.py, build_submission.py, inherited receipts.
- `outputs/` — audit_p46_receipts.{json,out}, phase46_pods_poll.log.

**Bottom line:** VALID NEGATIVE R2 finite-n12 witnesses! w2/w1 Kneg (K0 swap cols6↔11): D171,rank4,hit0,R2 −.09165432488816,Rphi .6311841667604,RJ−.1542203261344,Rfull−.200704187; w1 Kedit D149 R2−.012314902274765,Rphi .6582381080607. R2≤0 & below n9 R2 .006290758767—valid numerical counterexample to R2≥0/nonneg relaxation & n9 R2 tested minimum. BUT Rphi positive high >n9 .429682791149 & prior n12 .573899143626; no Rphi≤0/no Rphi record drop; finite-n12 only, NOT Θ(C7) counterexample; no complete Θ proof/no all-n/asymptotic bound. w4 independent best negative −.025739337; w1 hill Rphi .587187059249 high; w5 early incomplete; corridor unchanged.
