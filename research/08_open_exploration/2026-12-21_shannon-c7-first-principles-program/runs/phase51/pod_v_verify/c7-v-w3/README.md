# c7-v-w3 — Phase-51 independent adversarial audit: VALID NEW n15 Rphi RECORD .72174397116277 = D141 .5692533082091198 + line .1524906629536505 additive s0 product (independently K15 rank5,hitting16806 bad0,D423,R2 .4228404467698179,RJ .3495944416017687,Rfull .0339493617493809). Beats old n15 record .726389806580 by .004645835417 BUT STILL ABOVE n9 .429682791149 and positive—NO below-n9/no Rphi≤0/no Θ counterexample. Old .72638980658 was old n12 .573899143626+line; D141 product omitted by prior correction/brief mislabels. w1 n15 scan PARTIAL400/2401 at read, scanned minRphi s0 .7217439711627698,minR2 .4088446711 at s[0,3,4,3]; full unfinished. w2 n18 D141⊕K6 twists .866100712543 > current n18 record .859365582298; no lower n18. w3 D625 label bug/correct423,neighbors/random120 higher. w4 absent; w5 semi-audit pass true but partial/pending/no full recompute. No Rphi below n9/≤0/no Θ proof; corridor unchanged.

**Role:** direct worker `c7-v-w3` of Pod V (`c7-pod-v`). **Tree:** `tree-6be26c8968d658d3`. **Shared task:** `task-223`.
**Write scope:** `runs/phase51/pod_v_verify/c7-v-w3/` only (phase0–50 read-only). **Env:** pinned Python.

## FINAL STATUS
**NO complete proof/counterexample for Θ(C7) or theta-tightness; corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`. NO Rphi below n9 .429682791149, NO Rphi≤0, NO new n18 record.** Phase51 dirs pod_e_entropy,pod_s_spectral,pod_v_verify; pod_l_lower ABSENT; Pod S root PHASE51_RESULTS absent audit close; Pod E not audited.

## Independent n15 D141⊕line s0 record
K15=[[6,4,4,0,0,3,1,4,0,2,0,6,0,0,0],[6,6,1,0,0,0,2,4,4,2,0,3,0,0,0],[0,0,0,0,0,1,0,0,3,0,0,2,0,0,0],[2,2,4,1,2,2,1,2,4,0,3,6,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,0,1,2,3]]; rank5,hitting all16806 nonzero bad0; direct D15 product D141×D3=423,Z4.349988393135242,Ea4.576529394707504,target2.694947024712383,Cfull.06529130629111,R2=.4228404467698179,Rphi=.7217439711627716,RJ=.34959444160176867,Rfull=.0339493617493809. Line3 alone Rphi=.1524906629536505,R2=.081251211088653; D141 .5692533082091198+line=.7217439711627702 matches1e−15. NEW n15 Rphi record .72174397116277 < old n15 .726389806580 by .004645835417; STILL ABOVE n9 .429682791149 by .29206118 and positive; no below n9/no Rphi≤0/no Θ counterexample. Old .72638980658=old n12 .573899143626+line .152490662954; D141 product omitted by prior correction; brief mislabels old record as D141⊕line.

## w1 n15 shear scan PARTIAL at audit read
Script intends all2401 s∈F7^4 rank1 shears from D141 ordered n12; output at read rows400/2401 still running,seconds66.87,no final min_Rphi fields. Scanned minRphi s[0,0,0,0] .7217439711627698,D423,R2 .422840446769817,RJ.3495944416017722,Rfull.03394936174938046,Ea4.576529394707505,target2.6949470247123837,Cfull.06529130629110999=new additive record. Scanned minR2 s[0,3,4,3] .40884467110036304,Rphi .8099690518248304,D549; maxRphi scanned s[0,2,2,3]1.063956537312107,R2 .7892115993486053. No scanned shear beats s0 Rphi; other scanned .7718–1.064>.721744. Full2401 NOT completed (only first400 s values,all s0=0 plus part s0=1); no exhaustive claim; no below n9/≤0.

## w2 n18 D141⊕K6 twists no new n18 min
Direct K6min D1551 Rphi .8661007125431222(additive .569253308209+.296847404346=.866100712555),R2 .5135440256307731,RJ.4142342499632097,Rfull.0008692617392740409,Ea5.582672989202183; K6star .8974478866596076,R2 .3723363436561593; K6bestR2 .8966753583821037,R2 .3635446679066301. Twist search K6min evals234(90 random+others)/7.0s; bestRphi direct Phi0 .8661007125431222; bestR2 .42607559575840437 at twisted Phi [[6,0,6,3,5,1],[4,0,4,2,1,3],[2,0,2,1,4,5],[2,0,2,1,4,5]],Rphi .9476429176202599; best K18 rows given,rank6,hitTrue,bad0,hill_steps0. Current n18 record .859365582298(n9C1²) LOWER than .866100712543 by .00673487; w2 baseline/twists DO NOT beat current n18 record; no lower n18/no Rphi≤0. Minor target_Rphi field .569253 is n12 not n18 .859365; expected_additive_Rphi field partial label; numeric Rphi correct.

## w3 n15 probe minor D label bug
split_s0 Rphi .7217439711627707,R2 .422840446769818 matches additive; w3 D reported625 is WRONG stale/wrong metadata; correct D=141×3=423 per direct product/w1; Rphi/R2/RJ/Rfull/Ea/target/Cfull match w1 valid. Neighbors18 ±delta along4 axes minRphi .7748370416785009 to>1.05 all>s0; random120 topRphi .771842871391(s[5,5,0,0]) all>s0. ranks split K15 rank5,rankA12=4,rankB3=1,MI0; shear example rankB3=2,MI ln7. Additive product s0,sheared nonproduct higher in tested samples; no global lower bound/proof/Rphi≤0.

## w4/w5
w4_independent_extensions outputs EMPTY at audit close only script—no w4 candidates. w5 updated pass TRUE,audit_complete TRUE,type semi-audit: w1 partial scan/w2/w3 summaries audited; resolved D discrepancy—w1 D423 correct,w3 D625 erroneous stale label,metrics valid; w1 n15 scan incomplete (w5 saw200/400 rows; our read400 rows of intended2401,still running); w4 pending/no independent extension outputs; no full independent D-trie/shear recomputation by w5. Our receipt independently verifies n15 product/D423/rank5/hit16806; w5 not full independent PASS.

## Root/Θ
PodS root PHASE51_RESULTS absent audit close; PodE not audited; PodL absent; NO Rphi below n9 .429682791149; NO Rphi≤0; new n15 record only above n9; no new n18 min; no Θ counterexample/proof/asymptotic/interval claim; corridor unchanged; α(C7^4)=108 never upper (108≤α≤112,Lean114).

## Deliverables
- `submission.json` —7 candidates,4 errata.
- `submission.md` — full report.
- `scripts/` — audit_p51_receipts.py, build_submission.py, inherited receipts.
- `outputs/` — audit_p51_receipts.{json,out}, phase51_pods_poll.log.

**Bottom line:** Phase51 Pod S: VALID NEW n15 Rphi record .72174397116277 = D141 .5692533082091198 + line .1524906629536505 additive product (independently rank5,hit16806 bad0,D423,R2 .4228404467698179,RJ.3495944416017687,Rfull.0339493617493809); beats old n15 .726389806580 by .004645835417 but still above n9 .429682791149 by .29206118 and positive—no below-n9/no Rphi≤0/no Θ counterexample. w1 n15 scan partial400/2401 at close (scanned minRphi s0 .72174397116277,minR2 .40884467110036304 at s[0,3,4,3]/Rphi .809969); full scan unfinished. w2 n18 D141⊕K6 twists .866100712543 > current n18 record .859365582298; no lower n18. w3 probe D625 label bug/correct423; neighbors/random120 higher. w4 absent; w5 semi-audit pass true but partial/pending/no full recompute. No Rphi below n9/no Rphi≤0/no Θ proof; corridor unchanged.
