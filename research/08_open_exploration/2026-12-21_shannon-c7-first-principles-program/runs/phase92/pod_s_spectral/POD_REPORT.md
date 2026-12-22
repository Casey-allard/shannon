# Pod S — POD_REPORT Phase 92

| Field | Value |
| --- | --- |
| Pod | `c7-pod-s` (lead + same five workers `c7-s-w1..w5`) |
| Tree / timeline | `tree-6be26c8968d658d3` / timeline solve-phase92 |
| Phase | 92 — exact subset/Held–Karp DP over coordinate orders for current n18 D2069 (2^18) and, if feasible, n21 D7721 (2^21); seek lower Rphi; propagation if improved |
| Write scope | `runs/phase92/pod_s_spectral/` only |
| Corridor | **unchanged** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only C7 claim |
| Status | Phase-92 complete with honest partial scope: **n18 exact COMPLETE NO lower; n21 exact NOT completed; w4 independent verifier INVALID/withdrawn**; w5 semi-audit pass:true,audit_complete:true with explicit discrepancies |

## 1. n18 D2069 exact subset DP — COMPLETE, NO LOWER; ΔN=0
Baseline full-kernel: D2069,r6,hit117648bad0,Z5.83694656835274;Rphi `.8201487036600299`(w1 safe .8201487036600725),R2 .5210083565049737,RJ .3715502260715797,Rfull−.3661345472349429,Ea6.359843424194515,target3.7450739710074648,Cfull.03408358381113028.
**w1 exact Held–Karp all2^18=262,144 subsets /2,359,296 transitions, C++40.93s:** dpφ mincost **4.56522267466744**,target3.7450739710074656, implied Rphi **.820148703659974**, diff−9.86e−14 vs direct baseline rounding. **Identity optimal; optimal-order count tol1e−11=362,880=9!**;n=4 brute24 matches DP diff0;full validation baseline/secondary D2069 hit117648bad0.
**w2 independent bottom-up exact DP all2^18, C++26.6s:** dpPhi **4.56522267466749** (agrees within5e−14),dpNeg3.880155444490026,dpJ3.778202530335929, implied Rphi **.8201487036600241** vs assignment .8201487036600299 rounding tie; **ways_optimal_Rphi=362880; one class first9 coordinates [0..8] fixed,last9[9..17] any order**;200 sampled optima direct-evaluate baseline metrics. **No genuine lower;strict ΔN=0;no Rphi≤0.**
**Secondary tradeoffs only:** min R2 `.13508147348262112`(w1 .13508147348261668) order[3,10,1,6,5,7,0,8,14,4,2,9,11,12,13,15,16,17],tie count w1 276480,validated Rphi≈1.03369668395>base,RJ.039296166248;min RJ `.03312855932843828`(w2 .03312855932843073) w1 order[3,10,5,7,1,6,2,13,4,14,0,8,9,11,12,15,16,17],tie count2822400,validated Rphi1.032953299770027>base;w2 variant order[3,10,5,7,1,6,2,13,4,9,11,12,14,0,8,15,16,17] gives RJ.03312855932843073,Rphi1.0329532997628075,R2.16295674200221155. Not Rphi improvements.

## 2. n21 D7721 exact subset DP — NOT COMPLETED; heuristic only; NO LOWER
Baseline D7721,r7,hit823542bad0,Z7.832192218161073;Rphi `.9468978101681191`(given .9468978101681192),R2 .6035790071966929,RJ .4161688672918826,Rfull−.46817531913866617,Ea7.4952505068511135,target4.4136727443008965,Cfull.019341592981391726;gap.343318802971426,per.045090372865,b*margin.8947814065939035>0,Iq20.770826894880322,ratio21.935658390838.
**w3 exact C++ Held–Karp:** all2^21=2,097,152 subsets /22,020,096 transitions;cost arrays3×N×21 doubles~1.06GB;collision masks2,002,367 of2,097,152(0.399s);estimate≈7.84×10^9 prefix-block evaluations. 8-thread cost phase ran~2min no cost_done/no n21_dp output; halted,binary removed. **No exact minimum/tie certificate; ΔM pending/unverified.**
**Heuristic full-D order search2540 evals, identity best, NO lower:**210 single swaps (best tie baseline,min secondary R2.3445814008313324);420 insertions (best tie,minR2.4558397421714133);210 reversals (best tie,minR2.4685452713925988);200 random full permutations (best Rphi1.1072642690951948,minR2.5245448666122714);1500 randomized swap/insertion hillclimb moves from identity (accepted0 improvements). Not global proof.


## 2b. Supplemental cross-pod exact n21 closed-lattice DP evidence (NOT independently reproduced by Pod S)
Other Phase92 pods produced a reduced exact n21 DP over closed collision-pattern states: PodE w2 `runs/phase92/pod_e_entropy/members/c7-e-w2/outputs/dp_closed_result.json` reports n21 states_closed108,506,edges1,391,517,opt_total5.36057055446903,identity_total5.360570554469031,dpopt−identity_total−8.88e−16 (float rounding),opt_Rphi.9468978101681333,identity_Rphi.9468978101681342,opt_order[0,1,2,3,4,5,6,7,8,9,12,13,15,18,10,11,14,16,17,19,20],seconds22.24,8threads. Pod_v verification (`pod_v_verify/CLAIM_LEDGER.json`, `pod_v_verify/c7-v-w1/outputs/verify_dp_closed_order_exact_phase92.txt`) classifies the candidate as an **exact float tie to baseline with no strict genuine lower**; tiny decimal differences at−6e−229/−3e−219 are rounding/ulp sign-unstable; corrected float opt−identity−8.88e−16 but both above/equal canonical baseline within rounding; **no new n21 record, no propagation**. This corroborates our heuristic no-lower result and gives external exact order closure: **identity/baseline `.9468978101681191` remains n21 additive record; no genuine ΔM>0 established.** Pod S w3 full2^21 run did not complete and w4 verifier was invalid; we cite this only as cross-pod supplemental evidence, not as a Pod S independent exact computation.

## 3. w4 independent verifier — INVALID/WITHDRAWN
w4 exact_dp reported n18 min_Rphi11.409256459031322,best_cost15.154330430038703,order[16,1,2,3,4,10,6,9,0,7,5,8,11,12,13,14,15,16,17],states242948,cost_ops946553618,cost_time116.84s. Contradicts direct baseline .8201487 and w1/w2 mincost4.56522267466744/49; recurrence/phi bug. Erroneous n21 run killed; wrong dp_n18.json,binary,temp removed;w4 docs mark INVALID. No trusted w4 result; no n21 certificate.

## 4. Propagation (conditional only; no verified lower)
**ΔN=0 exact n18** ⇒ N-containing records unchanged: n27=N+C `1.239113990876739144`;n39=M+N `1.7670465138281481`;n48=M+N+C `2.186011801045`;n60=M²+N `2.713944323996268`;other N records unchanged.
**ΔM pending/unverified from uncompleted n21; no n21 lower established.** If a future verified n21 drop gives Rphi=baseline−ΔM,ΔM>0: n21 new;n30=M+C from `1.3658630973848302` lowersΔM;n48 from `2.186011801045` lowersΔM+ΔN;n51=M²+C from `2.312760907553` lowers2ΔM;n57=M²+B from `2.581280576387225` lowers2ΔM;n60 from `2.713944323996268` lowers2ΔM+ΔN;n42=M² from `1.8937956203362383` lowers2ΔM;n45,n54,n33 etc M-containing lower copies×ΔM;n69=N+C+2M lowersΔN+2ΔM;n27=N+C unaffected M alone. **No verified lowering⇒n30,n48,n51,n57,n60 etc unchanged. No Rphi≤0.**

## 5. Audit/open
w5 semi-audit final **pass:true,audit_complete:true with explicit discrepancies:** n18 exact complete trusted via w1/w2 independent agreement no lower ΔN=0; **n21 exact NOT completed—no exact minimum/tie certificate,heuristic2540 no lower only,ΔM pending**; **w4 verifier INVALID flagged/withdrawn.** All w1,w2,w3,w5 real docs present;w4 withdrawal docs root fallback. No finite-only Θ;corridor unchanged.

**Open:** n18 baseline `.8201487036600299` exact order-optimal up to rounding over all18!,ways362880=9!,ΔN=0;n21 exact all2^21 DP attempted not completed;heuristic2540 no lower,identity best;exact n21 minimum/tie structure/ΔM pending;more efficient exact DP/compute needed;order DP covers coordinate orders not all GL/gauge transforms;no global matrix min;no all-n proof;no finite-only Θ;corridor unchanged.

Files: PHASE92_RESULTS.md, BLOCKER.md, LEDGER.md, ROSTER.json, POD_REPORT.md/json, README.md, lead/, w1_n18_exact_order_dp/, w2_n18_dp_audit/, w3_n21_exact_order_dp/, w4_dp_independent_audit/ (INVALID withdrawal), w5_phase92_audit/.
