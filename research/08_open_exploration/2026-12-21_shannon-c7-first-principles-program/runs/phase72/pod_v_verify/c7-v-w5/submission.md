# c7-v-w5 Phase-72 submission — **CRITICAL REFUTATION: PodS w2 claimed n21 `.2509719250035185` D873 / n24 `.300947103094972` D341 are INVALID D-undercoverage artifacts, NOT records and NOT negative-R₂ counterexamples.** True full-kernel: n21 D**7985**,Rφ**1.053620754891881**,R₂**+.7027565535646527 positive**,R_J.4897175391877875,Rfull−.6304466544747749; n24 D**30869**,Rφ**1.2846325063392783**,R₂**+.8742440173323756 positive**,R_J.6040954259614217,Rfull−.9138483667316981 — both **worse** than current n21 `.9726393666136968`/n24 `1.1169961080014525`. Root corrected/retracted00:51:54; lead own and w4 v2 agree. No genuine valid lower at snapshot00:51:58; searches partial/incomplete → evidence only, no negative proof. Current records unchanged; positive above n9. Entry count **8**.

**No complete Θ(C7) proof; no Θ/H−L counterexample; R2 positivity refuted; Rφ positive tested but all-n unproved.** PHASE72 SNAPSHOT00:51:58 — CRITICAL REFUTATION: PodS w2 claimed NEW n21 .2509719250035185 D873 (R2−.321236) / NEW n24 .300947103094972 D341 are INVALID D-undercoverage artifacts, NOT records and NOT negative-R2 counterexamples. Undercoverage computed only separately constrained t-subspace kernel, missing cross-cancellation d18·t+d_line·L=0. My independent full-kernel audit (scripts/audit_p72_lowerleft.py outputs/independent_phase72_lowerleft.json) + lead own + w4 v2: n21 candidate rank7,RREF pivots[0,1,2,3,4,5,9],brute all823542 nonzero hittingbad0 valid, full-kernel D=7985 not873,hist{0:1,3:2,4:2,5:8,6:24,7:44,8:88,9:166,10:262,11:388,12:550,13:802,14:1116,15:1392,16:1430,17:1034,18:480,19:160,20:34,21:2},Z7.832192218161073,Ea7.830479360903055,target4.6110764808244245,Cfull.018673874335061073,Rphi1.053620754891881,R2+.7027565535646527 POSITIVE (not negative),RJ.4897175391877875,Rfull−.6304466544747749,HminusL2.0582424475931655; all WORSE than current n21 .972639/R2.602260/RJ.452801/Rfull−.284883. n24 candidate rank8,RREF pivots[0,1,2,3,4,5,6,9],brute ALL5764800 nonzero hittingbad0 valid, full-kernel D=30869 not341,hist{0:1,3:2,4:2,5:6,6:14,7:52,8:102,9:196,10:402,11:616,12:1022,13:1626,14:2230,15:3136,16:4212,17:5018,18:5064,19:3918,20:2126,21:830,22:250,23:42,24:2},Z10.509473441956604,Ea9.322012163178973,target5.489384373351641,Cfull.010300776413665568,Rphi1.2846325063392783,R2+.8742440173323756 positive,RJ.6040954259614217,Rfull−.9138483667316981,HminusL2.352277082963618; all WORSE than current n24 1.116996/R2.692963/RJ.517441/Rfull−.317963. Z actual equals current Z7.832192218161072/10.509473441956604 vs flawed2.0056/1.8251. Lead own agrees D7985/30869,Rphi1.0536207548921839/1.2846325063386645,R2+.7027565535650808/+.8742440173314128 within~6e−13; w4 interim D30855 off14 superseded. PodS root initially propagated .25097/.300947 at00:50:58 then corrected/retracted00:51:54. CURRENT RECORDS UNCHANGED at snapshot: n21 .9726393666136968 D6207 rank7,piv[0,1,2,3,5,9,18],hit823542bad0;n24 1.1169961080014525 D22759 rank8,piv[0,1,2,3,5,9,18,19],hit5764800bad0;n18 .8201487036600299 D2069;n15 .6874849560509868;n12 .559088;n9 .429682791149 lower absolute;all positive. No genuine valid lower n21/n24 at snapshot: PodS w1 partial props1058 valid473 sumunique479 best baseline .9726393666137119 local210 swaps identity;PodS w4 orders/products new records False wall26.18s;PodS w2 order329/335 baseline;valid edits no lower;PodE w2 baseline1.1169961080013726 diff2.04e−14;PodE w1 baseline scripts/no search outputs;PodE w3 baseline verify in progress;w5 baseline audit;root E absent poll. Active seeds current records; old .984332/1.117167/D1689/D2101/D2099/n15D563 historical only;no active stale. Rounding offsets≤8.1e−12 flagged;int64-safe audits no overflow;true candidate pivots differ baseline. Searches partial/incomplete→evidence only NOT negative proof. NO valid Rphi≤0/no valid negative R2 counterexample/no proof/Θ;Rphi sole live relaxation unproved;R2 positivity refuted Phase46/47 remains but not by false artifact;corridor unchanged;alpha(C7^4)=108 never upper;alpha(Q_H²)=21;theta open;no Pod T;no pycache from me.


## P72-BASELINES-N21-N24-VALID — VALID CURRENT BASELINES: n21 rank7,D6207,piv[0,1,2,3,5,9,18],hit823542bad0; n24 rank8,D22759,piv[0,1,2,3,5,9,18,19],hit5764800bad0; independently audited; positive above n9; no active stale seed.

**Pod:** Pod E w2/w3/w5, Pod S w1/w4, lead + our Phase70 independent full audit  
**Claim:** Current n21 .9726393666136968 D6207 rank7 and n24 1.1169961080014525 D22759 rank8 baselines valid; independent audits D/hitting/metrics.

**Checks:**
- `n21`: Current n21=baseline n18 D2069⊕line, K rows n18 padded3 zeros + [0^18|1,2,3];rank7,piv[0,1,2,3,5,9,18],brute all823542 nonzero hitting_bad0,D6207,hist{0:1,3:4,4:4,5:12,6:20,7:46,8:92,9:132,10:228,11:320,12:474,13:716,14:782,15:810,16:928,17:852,18:526,19:208,20:48,21:4}. Our Phase70 independent full audit outputs/independent_phase70_n21_n24.json direct Rphi.9726393666137003,R2.6022595675936238,RJ.4528014371596827,Rfull−.2848833361462906,Ea7.124091387305716,target4.195111018013183,Cfull.02003593872238951,Z7.832192218161072. Brief current pinned .9726393666136968,R2.6022595675936300,RJ.4528014371602049,Rfull−.2848833361462852; w4 current .9726393666136804; all rounding≤~2e−13.
- `n24`: Current n24=baseline n18 D2069⊕K6min;rank8,piv[0,1,2,3,5,9,18,19],brute all5764800 nonzero hitting_bad0,D22759,hist{0:1,3:4,4:6,5:16,6:22,7:50,8:108,9:176,10:316,11:484,12:794,13:1264,14:1622,15:1986,16:2516,17:3140,18:3550,19:3212,20:2132,21:992,22:308,23:56,24:4}. Our Phase70 independent full audit direct Rphi1.1169961080013806,R2.6929631464545203,RJ.5174412455223178,Rfull−.3179634361563961,Ea8.130234981800394,target4.7875913568377415,Cfull.011451575952486566,Z10.509473441956604. Brief current pinned1.1169961080014525,R2.6929631464546269,RJ.5174412455217761,Rfull−.3179634361563171; w4 current1.1169961080013877; PodE w2 baseline1.1169961080013726/lib66 .0013522 diff2.04e−14; all rounding.
- `scope`: Both baselines positive above n9 .429682791149; no active stale seed.

**Exact checks/outcomes:**
- n21 current rank7,piv[0,1,2,3,5,9,18],hit823542bad0,D6207;our Phase70 direct .9726393666137003/R2.6022595675936238/RJ.4528014371596827/Rfull−.2848833361462906;brief .6136968/w4 .6136804 rounding
- n24 current rank8,piv[0,1,2,3,5,9,18,19],hit5764800bad0,D22759;our Phase70 direct1.1169961080013806/R2.6929631464545203/RJ.5174412455223178/Rfull−.3179634361563961;brief1.1169961080014525/w4 1.1169961080013877/PodEw2 1.1169961080013726 rounding

**Verdict:** VALID CURRENT BASELINES: n21 rank7,D6207,piv[0,1,2,3,5,9,18],hit823542bad0; n24 rank8,D22759,piv[0,1,2,3,5,9,18,19],hit5764800bad0; independently audited; positive above n9; no active stale seed.
**Proof gaps:** finite baselines;no global/all-n proof;noΘ
**Prior art:** Phase70 products;internal Phase72
**Receipts:** /runs/phase70/pod_v_verify/c7-v-w5/outputs/independent_phase70_n21_n24.json; .../runs/phase72/pod_s_spectral/w2_orders_edits/outputs/02_summary.json

## P72-FALSE-LOWERLEFT-REFUTED — REFUTED OVERCLAIM/UNDERCOVERAGE: PodS w2 .250971925 n21 D873 and .300947103 n24 D341 invalid; true full-kernel D7985/30869,Rphi1.053620755/1.284632506,R2 positive+.702756554/+.874244017,RJ.489718/.604095,Rfull−.630447/−.913848; both MUCH WORSE than current n21 .972639/n24 1.116996; NOT records, NOT negative R2, NOT counterexample; PodS root corrected retraction00:51:54.

**Pod:** Pod V c7-v-w5 independent full audit; lead own; Pod V w4 v2; PodS root retracted00:51:54  
**Claim:** REFUTE PodS w2 claimed n21 .2509719250035185 D873 R2−.321236 and n24 .300947103094972 D341 as records/negative-R2 counterexamples: hitting/rank valid but D/metrics undercovered (omitted cross-cancellation). True actual D7985/30869, Rphi1.05362/1.28463, R2 positive, all worse than current records.

**Checks:**
- `source`: PodS w2 outputs/02_summary.json keys n21_new_record (K21_rows,t) and n24_new_record_lower_left (K24_rows,t5,t6); initial PodS w5 verify and root PHASE72_RESULTS at00:50:58 propagated Rphi .25097/D873/R2−.321236 and .300947/D341/R2+.120921; PodS root corrected/retracted00:51:54. Lead own + our independent full enumeration + w4 v2 refute.
- `bug`: w2 computed D as only d18 with t·d=0 separately ×ker(L), missing cross-cancellation d18·t+d_line·L=0 in full kernel of K21/K24. Candidate K rows have last row(s) nonzero both left t and right line/K6; true kernel is NOT product of separately constrained d18 and right factor. Undercoverage by factors ~9.14× (873 vs7985) and ~90.5× (341 vs30869) inflated Z drop/flipped R2 sign and fabricated huge Rphi improvement. w4 interim D30855 off14 superseded; lead/w1/our D30869.
- `n21_true`: My scripts/audit_p72_lowerleft.py outputs/independent_phase72_lowerleft.json: K21 candidate rank_F7=7,RREF pivots[0,1,2,3,4,5,9] (NOT baseline pivots), full brute all823542 nonzero hitting_bad0 valid; true independent full-kernel column-split MITM D=7985 NOT873; hist{0:1,3:2,4:2,5:8,6:24,7:44,8:88,9:166,10:262,11:388,12:550,13:802,14:1116,15:1392,16:1430,17:1034,18:480,19:160,20:34,21:2}; Z7.832192218161073 (actual not reported2.00564),Ea7.830479360903055,target4.6110764808244245,Cfull.018673874335061073,Rphi=1.053620754891881,R2=.7027565535646527 positive (NOT negative−.321236),RJ=.4897175391877875,Rfull−.6304466544747749,HminusL2.0582424475931655. Actual Rphi1.05362 WORSE than current n21 .972639; R2 positive .702757 worse than current .602260; RJ.489718 worse than .452801; Rfull−.630447 worse than−.284883. NOT a record, NOT negative R2, NOT below n9.
- `n24_true`: My independent full audit: K24 candidate rank_F7=8,RREF pivots[0,1,2,3,4,5,6,9] (NOT baseline pivots), full brute ALL5764800 nonzero codewords hitting_bad0 (valid direct enumeration, not only structural); true full-kernel MITM D=30869 NOT341; hist{0:1,3:2,4:2,5:6,6:14,7:52,8:102,9:196,10:402,11:616,12:1022,13:1626,14:2230,15:3136,16:4212,17:5018,18:5064,19:3918,20:2126,21:830,22:250,23:42,24:2}; Z10.509473441956604 (actual not reported1.825087),Ea9.322012163178973,target5.489384373351641,Cfull.010300776413665568,Rphi=1.2846325063392783,R2=.8742440173323756 positive (NOT .120921 reported nor negative),RJ=.6040954259614217,Rfull−.9138483667316981,HminusL2.352277082963618. Actual Rphi1.28463 WORSE than current n24 1.116996; R2 positive .874244 worse current .692963; RJ.604095 worse .517441; Rfull−.913848 worse−.317963. NOT a record.
- `lead_crosscheck`: Lead own full-kernel verify (own_p72_lowerleft_verify.json): n21 D7985,Rphi1.0536207548921839,R2+.7027565535650808,RJ.48971753918824756,Rfull−.630446654474774; n24 D30869,Rphi1.2846325063386645,R2+.8742440173314128,RJ.6040954259605442,Rfull−.9138483667316981; matches our independent values within~6e−13 rounding. Z actual7.832192218161072/10.509473441956604 vs flawed2.0056/1.8251.

**Exact checks/outcomes:**
- n21 candidate rank7,piv[0,1,2,3,4,5,9],hit823542bad0 valid but true full-kernel D7985 not873;actual Rphi1.053621,R2+.702756554 positive,RJ.489718,Rfull−.630447,Z7.832192;all worse current n21 .972639/R2.602260→REFUTED as record/negative-R2
- n24 candidate rank8,piv[0,1,2,3,4,5,6,9],hit5764800bad0 valid but true full-kernel D30869 not341;actual Rphi1.284633,R2+.874244017 positive,RJ.604095,Rfull−.913848,Z10.509473;all worse current n24 1.116996/R2.692963→REFUTED as record
- bug:D undercoverage separate d18 t·d=0×factor missing cross-cancellation;w4 interim D30855 off14 superseded;lead own+w1+our D7985/30869;PodS root retracted00:51:54;no negative-R2 counterexample/no record/no below n9

**Verdict:** REFUTED OVERCLAIM/UNDERCOVERAGE: PodS w2 .250971925 n21 D873 and .300947103 n24 D341 invalid; true full-kernel D7985/30869,Rphi1.053620755/1.284632506,R2 positive+.702756554/+.874244017,RJ.489718/.604095,Rfull−.630447/−.913848; both MUCH WORSE than current n21 .972639/n24 1.116996; NOT records, NOT negative R2, NOT counterexample; PodS root corrected retraction00:51:54.
**Proof gaps:** artifact only; true candidate matrices valid hitting/rank but non-record worse; no global/all-n proof;noΘ
**Prior art:** full-kernel MITM/brute audit;internal Phase72
**Receipts:** outputs/independent_phase72_lowerleft.json; outputs/verify_p72_lowerleft_output.txt; .../pod_v_verify/lead/outputs/own_p72_lowerleft_verify.json; .../pod_s_spectral/PHASE72_RESULTS.md

## P72-NO-VALID-LOWER-SNAPSHOT — CONDITIONAL/EVIDENCE-ONLY SNAPSHOT: no genuine valid lower n21/n24; only apparent lower refuted artifact; PodS w1 partial/PodE baseline only; no negative proof;no new record/no Rphi≤0/no proof/Θ

**Pod:** PodS w1/w4/w2 valid-order outputs, root corrected; PodE w2 baseline/w3 verify/w5 audit; lead; Pod V  
**Claim:** At snapshot00:51:58 no genuine valid lower n21/n24 candidate or Rphi≤0; searches partial/incomplete→evidence only,no negative proof.

**Checks:**
- `PodSw1`: n21 deep anneal seeded current n21_D6207_final .9726393666139064 plus old D6193 .984332 etc historical; three partial states main/b/c each chain0 frozen; total proposals1058,valid473,sum_unique479; best validated baseline D6207 .9726393666137119,rank7,hit823542bad0,Z7.832192218161072,R2.6022595675936238,RJ.4528014371596054,Rfull−.2848833361462906,target4.195111018013183; local order all210 swaps identity optimum; lower_found False,Rphi_le0 False. No lower.
- `PodSw4`: w4 orders/products output baseline n18 .8201487036600756,K6min order identity,best n18 identity;n21_final rank7,hit823542bad0,D6207;n24_final rank8,D22759;new_n21_record False,new_n24_record False,wall26.18s; no lower.
- `PodSw2_valid`: Baseline evaluator Rphi21 .9726393666160051 offset2.3e−12,Rphi24 1.1169961080094595 offset8.1e−12; signflip diff0;ORDER n21 unique329 bestRphi baseline (.6160051),bestR2 .31641102899704343 positive higherRphi;ORDER n24 unique335 bestRphi baseline,bestR2 .40711460785699316 positive higher;n21 edits60 best .9726393666160043 no improvement; initial 01_deep edits/ll crashed AxisError partial, corrected ll search saved. Lower-left claimed records invalid/refuted above. No valid lower.
- `PodE`: w2 baseline n24 rank8 bad0/5764800 D22759 Rphi1.1169961080013726/lib66 .0013522 diff2.04e−14,R2 fast .6929631464545434 diff7.8e−14; baseline_best_known current record. w1 only baseline scripts/no search outputs at snapshot. w3 baseline verify log in progress (an internal uniform-coordinate expected test failed but rank/hitting/D/metrics valid,not a record concern). w5 baseline audit/collect only baseline candidates; no genuine lower. Root E absent at poll.
- `verdict`: EVIDENCE-ONLY SNAPSHOT00:51:58: no genuine valid lower n21/n24 at snapshot; PodS w1 partial;PodE w1 search not launched/w2 baseline only;PodS root corrected no record;the only apparent lower (.25097/.300947) is refuted D-undercoverage artifact. Partial/incomplete→no negative proof;no new record/no Rphi≤0/no proof/Θ.

**Exact checks/outcomes:**
- PodS w1 props1058 valid473 sum_unique479 best baseline .9726393666137119;local210 swaps identity;lower_found False,Rphi_le0 False
- PodS w4 orders/products baseline;n21_final rank7 hit823542bad0 D6207,n24_final rank8 D22759;new records False;PodS w2 order329/335 baseline,valid edits no lower;claimed lower-left invalid/refuted
- PodE w2 baseline1.1169961080013726 diff2.04e−14;w1 scripts only/w3 verify/w5 baseline audit;root E absent;no genuine PodE candidate;searches incomplete→evidence only no negative proof

**Verdict:** CONDITIONAL/EVIDENCE-ONLY SNAPSHOT: no genuine valid lower n21/n24; only apparent lower refuted artifact; PodS w1 partial/PodE baseline only; no negative proof;no new record/no Rphi≤0/no proof/Θ
**Proof gaps:** partial/incomplete searches;no exhaustive/global/all-n proof;no negative evidence;noΘ
**Prior art:** deep n21/n24 search from current records;internal Phase72
**Receipts:** .../runs/phase72/pod_s_spectral/PHASE72_RESULTS.md; outputs/independent_phase72_lowerleft.json

## P72-STALE-ROUNDING-OVERFLOW-AUDIT — VALID AUDIT: no active stale factor; rounding flagged; raw pivots candidate differ from baseline; D undercoverage refuted; no overflow; no valid record/negative-R2 counterexample; no proof/Θ

**Pod:** c7-v-w5 adversarial audit  
**Claim:** Audit stale seeds,rounding,rawkey/order/pivots,int64 overflow; summary of true vs flawed candidate.

**Checks:**
- `stale`: All active seeds/bests current records: PodS w1 seed n21_D6207_final .972639; old n21 D6193 .984332/D6273 .988771/D5067 .992466 historical only; PodE w2 baseline current n24 .1169961080013726; no active stale old n21 .984332/old n24 1.117167/n18 D1689/D2101/D2099/n15D563. w2 candidate lower-left is non-product mutation, not stale seed; its invalid metrics were D undercoverage not stale factor.
- `rounding`: PodS w2 baseline offset2.3e−12 n21/8.1e−12 n24; PodE w2 baseline diff2.04e−14; PodS w1 seed .9726393666139064 diff~2e−12? ~2.1e−13 vs pinned; w4 baseline .9726393666136804/1.1169961080013877; all evaluator rounding. True lower-left values ours vs lead agree: n21 D7985,Rphi1.053620754891881 vs lead1.0536207548921839 diff3e−13; n24 D30869,Rphi1.2846325063392783 vs lead1.2846325063386645 diff6e−13; R2/RJ/Rfull agree≤~6e−13. w4 interim D30855 off14 superseded by v2/lead/our D30869.
- `order_overflow`: True candidate RREF pivots are [0,1,2,3,4,5,9] n21 and [0,1,2,3,4,5,6,9] n24—NOT baseline pivots[0,1,2,3,5,9,18]/[...,18,19]; report using baseline pivots for candidate would be wrong. Only t-subspace D873/341 flawed; full kernel D7985/30869. Our independent brute all823542/all5764800 and int64-safe MITM/trie no overflow; no raw-key hidden lower; the candidate matrices are valid rank/hitting but non-record worse metrics. No negative R2 from valid candidate (actual R2 positive), so no R2 counterexample; existing R2 positivity refutation Phase46/47 unchanged.
- `verdict`: VALID AUDIT: no active stale seed; rounding≤8.1e−12 flagged; raw order/pivots true candidate differ baseline and D undercoverage refuted; no overflow; no valid new record/no negative R2 counterexample; no proof/Θ.

**Exact checks/outcomes:**
- all active seeds/bests current records;old .984332/1.117167/D1689/D2101/D2099/n15D563 historical only;no active stale
- rounding offsets≤8.1e−12 flagged;true lower-left values our/lead agree≤6e−13;w4 interim D30855 off14 superseded D30869;true candidate pivots [0,1,2,3,4,5,9]/[0,1,2,3,4,5,6,9],D7985/30869;baseline pivots differ
- int64-safe no overflow;candidate valid rank7/8 hitbad0 but non-record worse actual Rphi/R2/RJ/Rfull;no negative R2 counterexample;evidence only no proof/Θ

**Verdict:** VALID AUDIT: no active stale factor; rounding flagged; raw pivots candidate differ from baseline; D undercoverage refuted; no overflow; no valid record/negative-R2 counterexample; no proof/Θ
**Proof gaps:** snapshot/partial searches;no global/all-n proof;no negative evidence;noΘ
**Prior art:** hygiene/rounding/raw-order audit;internal Phase72
**Receipts:** outputs/independent_phase72_lowerleft.json; .../pod_v_verify/lead/outputs/own_p72_lowerleft_verify.out

## P72-THEORY-STATUS — VALID THEORY/STATUS: false lower-left artifact retracted; no valid lower/negative-R2 counterexample; snapshot evidence only; no negative proof; no Θ proof/counterexample.

**Pod:** Pod E w3, Pod S corrected root, lead, Pod V + my audit  
**Claim:** Snapshot theory/status/proof/Θ; no overclaim.

**Checks:**
- `status`: No valid new n21/n24 record at snapshot; claimed .250971925/.300947103 retracted as D-undercoverage artifacts; true candidate Rphi1.053620755/1.284632506,R2 positive+.702756554/+.874244017,RJ.489718/.604095,Rfull−.630447/.913848 worse current n21 .972639/n24 1.116996. No Rphi≤0; no valid negative R2/counterexample; current records positive above n9; finite searches not global/all-n.
- `limits`: Snapshot evidence only;PodS w1 partial,PodE w1 no search outputs/PodE baseline only;no exhaustive rank7/8 search;the invalid artifact must not be cited as lower/counterexample;Rphi sole live relaxation all-n unproved;R2 positivity refutation Phase46/47 remains but not due this artifact;corridor unchanged;noΘ.
- `scope`: VALID THEORY/STATUS updated;evidence-only snapshot;noΘ.

**Exact checks/outcomes:**
- no valid new record;false .25097/.300947 refuted D7985/30869 true worse values;actual R2 positive;no negative R2 counterexample;no≤0
- searches partial/incomplete;finite not global/all-n;Rphi sole live unproved;no proof/Θ;corridor unchanged

**Verdict:** VALID THEORY/STATUS: false lower-left artifact retracted; no valid lower/negative-R2 counterexample; snapshot evidence only; no negative proof; no Θ proof/counterexample.
**Proof gaps:** partial/incomplete;no exhaustive/global/all-n;noΘ
**Prior art:** Phase72 snapshot;internal
**Receipts:** outputs/independent_phase72_lowerleft.json; .../pod_s_spectral/PHASE72_RESULTS.md

## P72-RECORDS-UNCHANGED — VALID RECORDS STATUS: n21 .9726393666136968 D6207/n24 1.1169961080014525 D22759 and n18/n15 unchanged; false lower-left claims not records; positive; no proof/Θ

**Pod:** current Phase70/69/68 records + my audits  
**Claim:** Current n15/n18/n21/n24 records unchanged at Phase72 snapshot; false lower-left candidates not records.

**Checks:**
- `records`: n21 current .9726393666136968 D6207 rank7,piv[0,1,2,3,5,9,18],hit823542bad0;n24 current1.1169961080014525 D22759 rank8,piv[0,1,2,3,5,9,18,19],hit5764800bad0;n18 final .8201487036600299 D2069;n15 final .6874849560509868 D563;n12 .5590882802896169;n9 .429682791149 lower absolute;all positive. False PodS w2 claims .250971925 D873/.300947103 D341 retracted; true candidate matrices D7985/30869 worse metrics not records. No new record at snapshot; no Rphi≤0/no valid negative R2/no proof/Θ.
- `status`: State records finite additive plus non-product candidate audit; searches partial; any later genuinely lower full-kernel candidate would require independent rank/hit/D/metrics verification. No global/all-n proof/no negative proof/noΘ.

**Exact checks/outcomes:**
- n21 .9726393666136968 D6207,n24 1.1169961080014525 D22759,n18 .8201487036600299 D2069,n15 .6874849560509868,n12 .559088,n9 .429682791149 lower;all positive
- false .25097/.300947 retracted not records;true non-product candidate worse D7985/30869;no new record/no≤0/no negative R2 counterexample/no proof/Θ

**Verdict:** VALID RECORDS STATUS: n21 .9726393666136968 D6207/n24 1.1169961080014525 D22759 and n18/n15 unchanged; false lower-left claims not records; positive; no proof/Θ
**Proof gaps:** snapshot only;later valid lower would supersede;no global/all-n proof;noΘ
**Prior art:** Phase70 records;internal Phase72
**Receipts:** outputs/independent_phase72_lowerleft.json

## P72-CARRIED-ALPHA — VALID CARRIED FINITE/STATE; false lower-left not records; Rphi unproved positivity; no Θ proof/counterexample

**Pod:** carried Phase9/13 + my audit  
**Claim:** carried alpha(C7^4),alpha(Q_H²)=21,m4,theta,bounds,B1/B2,c_H; records.

**Checks:**
- `alpha`: alpha(C7^4) authority ONLY108<=alpha<=112 Lean114;NEVER108 upper;alpha(Q_H²)=21 exact Phase9;alpha(C7²)=10,alpha(C7³)=33;alpha(G')=20,no22-set;m4 exact state1123=15,1112=15,1113=15,0123=14,1122=14,0113=14,0012=10;0112∈{14,15};theta(Q)=5.216754752740535 open;theta-tightness open;Theta(Q)>=sqrt21;no all-n theta rate;noTheta(C7) bound;corridor unchanged3.258840745<=Theta<=3.317667207.
- `records`: n21 current .9726393666136968 D6207;n24 current1.1169961080014525 D22759;n18 final .8201487036600299 D2069;n15 final .6874849560509868 D563;n12 .5590882802896169;n9 .429682791149 lower absolute;all positive. FALSE PodS w2 .250971925 D873/.300947103 D341 REFUTED as D-undercoverage; true full-kernel D7985/30869,Rphi1.053620755/1.284632506,R2 positive+.702756554/+.874244017,RJ.489718/.604095,Rfull−.630447/.913848, worse records; no negative R2 counterexample/no new record/noRphi≤0. R2 positivity refuted Phase46/47 most-negative−.098152577055 D149;Rphi sole live relaxation unproved all-n;finite searches not global proof. Phase64 Iq maxD13321.6182587<22;weakTRMI1/8 bridge fails C≤8. H u1 Rphi.15249066,R2=RJ=Rfull.08125121;B2 valid minH+.04705074;K2/TK only R2;B1 P2 new min.1703205175864;c_H.027083737 stands;corrected mixture Rfull.403201620267,Rrep.502365052926,per-n.067200270>c_H;c_cap.01915 retracted;Rfull valid/not ordered R2;Q baseline w4 vertex.159996678354<p2.161684483225;p2 min sampled P2 RJ/B2;n2 identity≤1.55e−15;no Pod T.

**Exact checks/outcomes:**
- alphaC74 only[108,112]Lean114 never108 upper;alphaQH2=21;alphaC7²=10,alphaC7³=33;theta open
- records n21 .9726393666136968 D6207,n24 1.1169961080014525 D22759,n18 .8201487036600299,n15 .6874849560509868 unchanged;false .25097/.300947 refuted D7985/30869 actual worse;positive;R2 positivity refuted Phase46/47;Rphi unproved;noΘ/no Pod T

**Verdict:** VALID CARRIED FINITE/STATE; false lower-left not records; Rphi unproved positivity; no Θ proof/counterexample
**Proof gaps:** partial searches/snapshot only;no global/all-n proof;noΘ
**Prior art:** Phase9/13 alpha/entropy + Phase46-71
**Receipts:** .../phase9/pod_v_verify/c7-v-w5/README.md §7; .../PHASE71_SYNTHESIS.md

## P72-PRIOR-HYGIENE — PRIOR_ART/HYGIENE

**Pod:** c7-v-w5 prior/hygiene  
**Claim:** Prior art/novelty/hygiene/errata.

**Checks:**
- `prior`: Deep multi-start search and lower-left shears on current n21/n24; full-kernel MITM/brute audit standard; false D-undercoverage artifact refuted;internal Phase72;no external prior hit.
- `hygiene`: Roots S present updated corrected00:51:54; E root absent our poll;no pycache phase72 poll;no npy from me;no PodT. PodS w2 reported .25097/.300947 and w5 initial verify were wrong due D undercoverage; root initially propagated at00:50:58 then retracted/corrected00:51:54. Our independent full audit + lead own + w4 v2 refute; true D7985/30869, actual worse metrics,R2 positive. w4 interim D30855 off14 superseded. Active seeds current baselines;old historical only. Rounding offsets≤8.1e−12 flagged. No int64 overflow our audits;true candidate pivots[0,1,2,3,4,5,9]/[0,1,2,3,4,5,6,9] not baseline. No valid new record/no negative R2 counterexample/no proof/Θ; evidence only partial/incomplete searches;no global/all-n no negative proof.

**Exact checks/outcomes:**
- prior standard/internal;roots S corrected;E absent;no pycache;w2/w5 invalid artifact refuted,root retracted;w4 interim D30855 off14 superseded;true D7985/30869,R2 positive worse records;no stale active seed;rounding≤8.1e−12;no overflow
- no valid new record/no≤0/no negative R2 counterexample;partial searches evidence only no negative proof/noΘ

**Verdict:** PRIOR_ART/HYGIENE
**Proof gaps:** none
**Prior art:** carried
**Receipts:** outputs/prior_art_phase72.txt

## Summary JSON
```json
{
 "n_candidates": 8,
 "complete_proof_exists": false,
 "answer": "PHASE72 SNAPSHOT00:51:58 \u2014 CRITICAL REFUTATION: PodS w2 claimed NEW n21 .2509719250035185 D873 (R2\u2212.321236) / NEW n24 .300947103094972 D341 are INVALID D-undercoverage artifacts, NOT records and NOT negative-R2 counterexamples. Undercoverage computed only separately constrained t-subspace kernel, missing cross-cancellation d18\u00b7t+d_line\u00b7L=0. My independent full-kernel audit (scripts/audit_p72_lowerleft.py outputs/independent_phase72_lowerleft.json) + lead own + w4 v2: n21 candidate rank7,RREF pivots[0,1,2,3,4,5,9],brute all823542 nonzero hittingbad0 valid, full-kernel D=7985 not873,hist{0:1,3:2,4:2,5:8,6:24,7:44,8:88,9:166,10:262,11:388,12:550,13:802,14:1116,15:1392,16:1430,17:1034,18:480,19:160,20:34,21:2},Z7.832192218161073,Ea7.830479360903055,target4.6110764808244245,Cfull.018673874335061073,Rphi1.053620754891881,R2+.7027565535646527 POSITIVE (not negative),RJ.4897175391877875,Rfull\u2212.6304466544747749,HminusL2.0582424475931655; all WORSE than current n21 .972639/R2.602260/RJ.452801/Rfull\u2212.284883. n24 candidate rank8,RREF pivots[0,1,2,3,4,5,6,9],brute ALL5764800 nonzero hittingbad0 valid, full-kernel D=30869 not341,hist{0:1,3:2,4:2,5:6,6:14,7:52,8:102,9:196,10:402,11:616,12:1022,13:1626,14:2230,15:3136,16:4212,17:5018,18:5064,19:3918,20:2126,21:830,22:250,23:42,24:2},Z10.509473441956604,Ea9.322012163178973,target5.489384373351641,Cfull.010300776413665568,Rphi1.2846325063392783,R2+.8742440173323756 positive,RJ.6040954259614217,Rfull\u2212.9138483667316981,HminusL2.352277082963618; all WORSE than current n24 1.116996/R2.692963/RJ.517441/Rfull\u2212.317963. Z actual equals current Z7.832192218161072/10.509473441956604 vs flawed2.0056/1.8251. Lead own agrees D7985/30869,Rphi1.0536207548921839/1.2846325063386645,R2+.7027565535650808/+.8742440173314128 within~6e\u221213; w4 interim D30855 off14 superseded. PodS root initially propagated .25097/.300947 at00:50:58 then corrected/retracted00:51:54. CURRENT RECORDS UNCHANGED at snapshot: n21 .9726393666136968 D6207 rank7,piv[0,1,2,3,5,9,18],hit823542bad0;n24 1.1169961080014525 D22759 rank8,piv[0,1,2,3,5,9,18,19],hit5764800bad0;n18 .8201487036600299 D2069;n15 .6874849560509868;n12 .559088;n9 .429682791149 lower absolute;all positive. No genuine valid lower n21/n24 at snapshot: PodS w1 partial props1058 valid473 sumunique479 best baseline .9726393666137119 local210 swaps identity;PodS w4 orders/products new records False wall26.18s;PodS w2 order329/335 baseline;valid edits no lower;PodE w2 baseline1.1169961080013726 diff2.04e\u221214;PodE w1 baseline scripts/no search outputs;PodE w3 baseline verify in progress;w5 baseline audit;root E absent poll. Active seeds current records; old .984332/1.117167/D1689/D2101/D2099/n15D563 historical only;no active stale. Rounding offsets\u22648.1e\u221212 flagged;int64-safe audits no overflow;true candidate pivots differ baseline. Searches partial/incomplete\u2192evidence only NOT negative proof. NO valid Rphi\u22640/no valid negative R2 counterexample/no proof/\u0398;Rphi sole live relaxation unproved;R2 positivity refuted Phase46/47 remains but not by false artifact;corridor unchanged;alpha(C7^4)=108 never upper;alpha(Q_H\u00b2)=21;theta open;no Pod T;no pycache from me.",
 "key_findings": [
  "REFUTED PodS w2/w5/root false .250971925 n21 D873/.300947103 n24 D341: undercoverage missing cross-cancellation;true full-kernel n21 D7985,Rphi1.053620754891881,R2+.7027565535656527,RJ.4897175,Rfull\u2212.6304467,Z7.8321922; true n24 D30869,Rphi1.2846325063392783,R2+.8742440173323756,RJ.6040954,Rfull\u2212.9138484,Z10.5094734; all worse current records,R2 positive not negative\u2192not records/not counterexample;lead own agrees;root corrected00:51:54",
  "Current n21 .9726393666136968 D6207 rank7,piv[0,1,2,3,5,9,18],hit823542bad0;n24 1.1169961080014525 D22759 rank8,piv[0,1,2,3,5,9,18,19],hit5764800bad0;n18 .8201487036600299;n15 .6874849560509868;n12 .559088;n9 .429682791149 lower absolute;all positive",
  "No genuine valid lower snapshot: PodS w1 partial props1058 valid473 unique479 best baseline .9726393666137119 local210 swaps identity;w4 orders/products new records False;w2 order329/335 baseline,valid edits no lower;PodE w2 baseline1.1169961080013726 diff2e\u221214;PodE w1 baseline only;w3 baseline verify;w5 baseline audit",
  "No active stale seed (old .984332/1.117167/D1689/D2101/D2099/n15D563 historical only);rounding\u22648.1e\u221212;int64-safe no overflow;true candidate pivots[0,1,2,3,4,5,9]/[0,1,2,3,4,5,6,9] not baseline;w4 interim D30855 off14 superseded",
  "partial/incomplete searches evidence only no negative proof;no valid Rphi\u22640/no negative R2 counterexample/no proof/\u0398;Rphi sole live unproved;R2 positivity refuted Phase46/47 remains independently;corridor unchanged;alpha(C7^4)=108 never upper;no PodT;no pycache from me"
 ],
 "receipts": [
  "README.md",
  "submission.json",
  "submission.md",
  "outputs/prior_art_phase72.txt",
  "outputs/independent_phase72_lowerleft.json",
  "outputs/verify_p72_lowerleft_output.txt",
  "scripts/audit_p72_lowerleft.py"
 ]
}
```
