# c7-v-w3 — Phase-47 independent adversarial audit: NO Rphi≤0 / NO Rphi below n9 .429682791149. VALID NEW n12 Rphi record .5692533082091198 (D141, rank4/hit0/D141 independently verified; beats prior n12 .573899143626 by .0046458354, still above n9 by .139570517). Validated most-negative R2 −.09815257705481484 (D149 order,Rphi .643255619926 high). w2 products/shears high; w4 confirms record/n9 no below; w3 Rphi≥R2 valid/no positivity theorem; w5 early. No Rphi≤0/below-n9/Θ counterexample; no Θ proof; corridor unchanged.

**Role:** direct worker `c7-v-w3` of Pod V (`c7-pod-v`). **Tree:** `tree-6be26c8968d658d3`. **Shared task:** `task-211`.
**Write scope:** `runs/phase47/pod_v_verify/c7-v-w3/` only (phase0–46 read-only). **Env:** pinned Python.

## FINAL STATUS
**NO complete proof/counterexample for Θ(C7) or theta-tightness; corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.** Phase47 dirs pod_e_entropy,pod_s_spectral,pod_v_verify; pod_l_lower ABSENT. Pod S root PHASE47_RESULTS absent audit close. Pod E not audited.

## New n12 Rphi record .5692533082091198 — independently verified; still ABOVE n9
D141_phase29_Rphi_best K [[6,4,0,3,0,0,1,4,4,2,0,6],[6,6,4,0,0,0,2,4,1,2,0,3],[0,0,3,1,0,0,0,0,0,0,0,2],[2,2,4,2,1,2,1,2,4,0,3,6]]; best order[0,1,8,4,5,2,3,6,7,9,10,11]. My independent direct3^12 enumeration: rank4,hitting all2400 bad0,D141,Z3.241831803464918,Ea3.812281431596304,target2.2449099777066657,Cfull.11106850250167995,Rphi=.5692533082091198,R2=.3415892356811647,RJ=.26834323051312214,Rfull=−.047301849339272284. Beats prior n12 Rphi .573899143626 by .004645835417; STILL ABOVE n9 .429682791149 by .139570517; positive; no Rphi≤0/no below n9. D141 minR2 order[4,10,5,1,6,0,2,3,7,8,9,11] R2 .0810627795585,Rphi .664765704239. w1 flags below_n9_Rphi False,below_zero_Rphi False.

## Most-negative R2 −.09815257705481484 (D149 order) — Rphi high positive
D149_edit K0 row3 col7 0→5; order[0,1,2,3,10,6,4,5,7,8,9,11]. Independent direct enumeration rank4,hit0,D149,Z3.241831803464918,Ea3.9315168996917507,target2.315123286148564,Cfull.1087244940081951,R2=−.09815257705481484,Rphi=.643255619926367,RJ=−.14471153585990493,Rfull=−.09618511177123912; beats Phase46 −.0916543. Rphi high positive >n9 .42968/prior n12 .573899; no Rphi≤0/no Rphi drop; finite-n12 only. D149 minRphi .606524859951715,R2 .101048631501. D171_primary minRphi .5871870592492545 order[0,1,3,2,6,5,4,7,8,9,10,11],R2 .096356606308; minR2 −.09165432488816 order[0,1,2,3,4,5,11,6,7,8,9,10],Rphi .631184166760.

## w2 products/shears high Rphi — no drop
n15 n6Rphimin×n9bestphi D451 R2 .433406277601051,Rphi .726530195485421,RJ.348520592588,Rfull.001026668558; n18 n6min³ D1331 .515864369849/.890542213039; n9bestphi² D1681 .522902975303/.859365582278; n12negative+n6min .080300465061/.928031571112. All high >n9 .42968/prior n12 .573899. n15 negative-K12 shears2401 tested: bestRphi .770931476738 at s[5,2,0,3],D609,R2.129506658128; bestR2 −.014817757157 at s[0,0,0,2],Rphi .841804708941; no_Rphi_below_target True,no_Rphi_nonpositive True; best overall tested Rphi .42968279113892316 is n9 seed baseline itself.

## w4 independent search confirms record; no below n9
n12 phase29 seed base .573899143626,best Rphi .5692533082091198,R2 .3415892356811643,D141 (confirms new n12 record); D149 witness best .620013995135,R2 .203270037697; D171 etc. n9 seed3500 perms best Rphi .4296827911491299 (=n9 baseline; above displayed literal .429682791149 by1.3e−13, not below n9); best_global .4296827911491299,R2 .2614514876514815,D41,n9_seed; below_n9_flag False,Rphi_le0 False; wall25.675s. Latest104 hitting single edits around D141 best Rphi .5692533082091198 ties base(edit[3,3,6]); no lower Rphi; bestR2 .327901681629,Rphi .64726619661.

## w3 phi theory valid — Rphi≥R2, no positivity/below-n9 theorem
phi(C)=min H collisionC; phi>=-lnC equality iff uniform on support C=1/m; hence Rphi>=R2 pointwise. Rphi>=0 NOT implied by R2; Rphi<=0 would imply R2<=Rphi<=0, but negative R2 does NOT imply negative Rphi. phi>=1−C weak; phi nonincreasing/piecewise curved numeric(not piecewise linear). No global positivity/lower-bound theorem or Rphi drop to n9 target; Rphi sole live positive entropy relaxation.

## w5/root/Θ
w5 early pass FALSE,audit_complete FALSE,core true: known low-Rphi baselines only; no Phase47 w1/w2/w4 low-Rphi candidates or w3 outputs at audit time; discrepancies no Phase47 low-Rphi witnesses/theory audited; w5 not updated; no final PASS/cert; our direct enumeration validates D141/D149/D171. Pod S root absent audit close; PodL absent; PodE not audited; NO Rphi≤0/NO Rphi below n9 .429682791149/NO Θ counterexample; no asymptotic/all-n/Θ proof; corridor unchanged; α(C7^4)=108 never upper (108≤α≤112,Lean114).

## Deliverables
- `submission.json` —6 candidates,5 errata.
- `submission.md` — full report.
- `scripts/` — audit_p47_receipts.py, build_submission.py, inherited receipts.
- `outputs/` — audit_p47_receipts.{json,out}, phase47_pods_poll.log.

**Bottom line:** NO Rphi≤0 and NO Rphi below n9 .429682791149 verified. NEW n12 Rphi record .5692533082091198 at D141 (independently rank4/hit0/D141,R2 .3415892356811647,RJ .268343230513122,Rfull−.0473018493393) beats prior n12 .573899143626 by .0046458354 but still ABOVE n9 .429682791149 by .139570517. Also valid most-negative R2 −.09815257705481484 at D149 order,Rphi .643255619926 high positive. w2 n15/n18 products .7265–.9280 high, n15 shears bestRphi .770931477/bestR2 −.014817757(Rphi .841805). w4 independently confirms new n12 record/n9 no below; w3 Rphi≥R2 valid/no positivity theorem; w5 early. No Rphi≤0/below-n9/Θ counterexample; no Θ proof; corridor unchanged.
