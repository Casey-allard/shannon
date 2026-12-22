# c7-v-w3 — Phase-45 independent adversarial audit: VALID new n12 best R2 .0132830642853 (w2 swap3↔4 + edit row3 col6=5; independently rank4/hit0/D171/Rphi .6382588224) — above n9 .006290758767 & n18 2b .012581517534; swap-only .0193907911701; w4 bestRphi .5970109563 > prior n12 .5738991436; w3 initial negative R2 −.004667 was U**2/U**3 weight bug fixed to positive .0404289336; w1 absent; w5 early; no R2/Rphi≤0/no Θ counterexample/no Θ proof

**Role:** direct worker `c7-v-w3` of Pod V (`c7-pod-v`). **Tree:** `tree-6be26c8968d658d3`. **Shared task:** `task-205`.
**Write scope:** `runs/phase45/pod_v_verify/c7-v-w3/` only (phase0–44 read-only). **Env:** pinned Python.

## FINAL STATUS
**NO complete proof/counterexample for Θ(C7) or theta-tightness; corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.** Phase45 dirs pod_e_entropy,pod_s_spectral,pod_v_verify; pod_l_lower ABSENT. Pod S root PHASE45_RESULTS absent last check—worker outputs only. Pod E not audited.

## w2 valid new n12 best R2 .0132830642853 — independent direct verification
Original witness D149,R2 .04042893361482447,Rphi .6619989804046229,RJ−.00323473552371434,Rfull−.0650359522784276. All66 swaps best swap pos3↔4 perm[0,1,2,4,3,5,6,7,8,9,10,11]: Kswap D149,rank4,hit0,Z3.241831803464919,R2=.019390791170124544,Rphi=.6470151951342258,RJ−.0209309321666979,Rfull−.0650359522784267 (independently reproduced; w4 too). Refined edit row3 col6=5 Kedit [[4,5,0,5,2,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,5,0,0,1,2,3]]: my direct3^12 enumeration rank4,hit2400 bad0,D171,Z3.241831803464918,Ea4.128111492897207,target2.4308904905821866,Cfull.10750839906863438,R2=.013283064285296131,Rphi=.638258822395037,RJ−.0598217110584463,Rfull−.200704186986727; matches w2 to1e−14. BUT R2 .0132830642853>n9 b .006290758767 by .0069923055(2.11×), >n18 2b .012581517534 by .0007015468; Rphi .63826>n9 .42968; both positive far above n9; NO R2/Rphi≤0, NO below-n9, NO Θ counterexample. w2 bestRphi .6022507336944805 at D149,R2 .0890074995425; >n9 .42968 and > prior n12 Rphi .5738991436; no Rphi drop. Coverage original66 swaps+99 hitting edits+refine66 swaps+99 edits; other K9 bases/all343 scans not completed; no mixtures/broader GL; no global claim.

## w4 valid independent local search
Baseline .04042893361482491; perms best R2 swap3↔4 .0193907911701241,Rphi .6470151951342253,D149,hitfull true. BestRphi perm[0,1,2,5,6,4,7,9,10,11,3,8] Rphi=.5970109562787651,R2=.16449530878734953,hitfull true — below w2 bestRphi .60225 but still > known n12 Rphi .573899143626 and > n9 .429682791149, no target drop. last3 edits54 bestR2 .162232814684/Rphi .624619401466; 8 row3 line replacements baseline; K9 single edits41 hitting no improvement; hill120 R2 baseline/Rphi .629585777993; lower_R2_baseline True,lower_Phi_baseline True,lower_Phi_global False,wall75.5s; no R2/Rphi≤0. w4 did not find .013283 edit (w2 does).

## w3 initial negative R2 was weight bug; corrected output positive
Initial w3 reported witness R2=−.004666966673,Z3.90411565,Ea4.49242817,target2.645422958,RJ−.07142805,Rfull−.10213075—spurious, NOT R2≤0 counterexample. Root cause D12_for_s used w9*(U**2) for rows(d9,±V), but V=(1,1,6) has Hamming weight3, needs U**3. My reproduction buggy→R2≈−.00466697; U**3→Z3.2418318034649185,Ea3.84309280552469,target2.263053643645233,Cfull.1110230222668,R2+.04042893361482491. w3 corrected during audit (script line65 U**3; output mtime02:16:14/33): current witness R2+.04042893361482447,Z3.2418318034649176; all343 minR2 .0404289336 s[4,2,2]; random500 order minR2 .19301066 worse than base and w2 swap .01939; blockMI first9|last3=ln7 coeff1,rankK12=4,first9rank3,last3rank2; permutation preserves D149/rank/hitting; no optimal-order theorem/lower bound. DO NOT CITE original negative values; corrected valid positive.

## w1/w5
w1_order_opt outputs EMPTY at close only scripts/process; no w1 candidates/results. w5 early pass FALSE,audit_complete FALSE,core true: Phase44 baseline snapshot only; reason no Phase45 w1/w2/w4 local candidates or w3 theory at audit time; discrepancies no Phase45 outputs; w2/w3/w4 later appeared incl corrected w3; w5 not updated; no final PASS/cert.

## Θ/scope
Best verified n12 R2 .0132830642853>n9 .006290758767 and >n18 2b .012581517534; Rphi .63826/.60225/.59701 all high >n9 .429682791149 and >prior n12 .5738991436; both positive; NO R2/Rphi≤0/no below-n9/no Θ counterexample; no global/order lower-bound/all-n proof. Pod S root absent last check; Pod L absent; Pod E not audited; corridor unchanged; α(C7^4)=108 never upper (108≤α≤112,Lean114).

## Deliverables
- `submission.json` —6 candidates,5 errata.
- `submission.md` — full report.
- `scripts/` — audit_p45_receipts.py, build_submission.py, inherited receipts.
- `outputs/` — audit_p45_receipts.{json,out}, phase45_pods_poll.log.

**Bottom line:** VALID new n12 best R2 .0132830642853 (w2 swap3↔4+row3 col6=5, independently rank4/hit0/D171,Z3.241831803464918,Rphi .6382588224,RJ−.0598217111,Rfull−.200704187); beats Phase44 .040428934 & n6 .0219554, but above n9 .006290758767 and n18 2b .012581517534; Rphi .63826>n9; no R2/Rphi≤0/no below-n9/no Θ counterexample. Swap-only .0193907911701; w4 independent bestRphi .5970109563 > prior n12 .5738991436; w3 initial negative R2 U**2/U**3 weight bug fixed positive .0404289336; w1 outputs absent; w5 early incomplete. No complete Θ(C7) proof; corridor unchanged.
