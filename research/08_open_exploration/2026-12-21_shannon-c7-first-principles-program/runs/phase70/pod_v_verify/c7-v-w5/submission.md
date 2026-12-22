# c7-v-w5 Phase-70 submission — **NEW n21 record `.9726393666137003` D6207** (rank7,pivots[0,1,2,3,5,9,18],brute all823542 bad0,R₂.6022595675936238,R_J.4528014371596827,Rfull−.2848833361462906) and **NEW n24 record `1.1169961080013806` D22759** (rank8,pivots[0,1,2,3,5,9,18,19],brute all5764800 bad0,R₂.6929631464545203,R_J.5174412455223178,Rfull−.3179634361563961), both from independently verified FINAL n18 D2069 (rank6,piv[0,1,2,3,5,9],hit117648 bad0,D2069,Rφ.8201487036600326). n21 beats old `.9843323603923553` by `.011692993778655`; n24 beats old `1.1171677472000914` by `.000171639198711`; both positive above n9 `.429682791149`; R₂ positive. **TRADEOFF CORRECTED:** n21 R₂ regresses higher/R_J slightly improves/Rfull improves MORE NEGATIVE; n24 R₂/R_J regress higher/Rfull regresses LESS NEGATIVE (worse); Rfull improves only n21, not n24. All workers use correct D2069 factor; w2 evaluator offsets≤8.3e−12 flagged; D exact/no overflow. Finite additive products not global/all-n proof/no counterexample/Θ; Rφ sole live relaxation unproved; R₂ positivity refuted; α record

**No complete Θ(C7) proof; no Θ/H−L counterexample; R2 positivity refuted; Rφ positive tested but all-n unproved.** NO complete Θ(C7) proof/no Θ/H−L counterexample/no Rphi≤0. Phase70 independently verified FINAL n18 D2069 canonical RREF rows[[1,0,0,0,0,0,1,0,4,0,0,0,3,5,2,1,0,0],[0,1,0,0,0,0,3,0,0,0,0,3,2,0,0,6,0,0],[0,0,1,0,2,0,0,0,0,0,0,2,0,3,0,0,0,0],[0,0,0,1,0,0,0,5,0,0,3,0,0,0,0,0,0,5],[0,0,0,0,0,1,0,0,0,0,0,0,0,0,5,0,5,3],[0,0,0,0,0,0,0,0,0,1,0,3,0,0,0,5,0,0]]: rank6,piv[0,1,2,3,5,9],brute117648bad0,D2069,hist{0:1,3:2,4:4,5:12,6:16,7:38,8:68,9:100,10:152,11:184,12:274,13:412,14:414,15:262,16:104,17:24,18:2},Z5.836946568352741,Ea6.359843424194515,target3.7450739710074648,Cfull.03408358381113029,Rfull−.3661345472349433,HminusL1.7642078122227134;my Rphi.8201487036600326,R2.5210083565049728,RJ.3715502260713177. NEW n21=blockdiag n18D2069⊕line: rank7,pivots[0,1,2,3,5,9,18],brute all823542 nonzero hittingbad0,D6207=2069*3 independent factor-MITM product/full product D-trie;hist{0:1,3:4,4:4,5:12,6:20,7:46,8:92,9:132,10:228,11:320,12:474,13:716,14:782,15:810,16:928,17:852,18:526,19:208,20:48,21:4};direct Z7.832192218161072,Ea7.124091387305716,target4.195111018013183,Cfull.02003593872238951,Rphi=.9726393666137003,R2=.6022595675936238,RJ=.4528014371596827,Rfull−.2848833361462906,HminusL2.0582424475931655. Additive expected Rphi.972639366613683,R2.6022595675936258,RJ.45280143715997073,Rfull−.2848833361462903;diffs Rphi1.73e−14,R2−2.0e−15,RJ−2.88e−13,Rfull−2.8e−16. Brief predicted .9726393666136804 matches within~5.5e−13;lead own direct .972639366613893,w1 .9726393666137012,w2 .9726393666160051 offset2.3e−12,w4 .9726393666137092. NEW n21 beats old n21 .9843323603923553 by .011692993778655 (~1.188%);still above n9 .429682791149 by .542956575465;R2 positive. TRADEOFF CORRECTED vs brief: n21 R2 .6022595675936238 HIGHER/regresses positive (+.005269329581), RJ slightly LOWER/improves (.4528014371596827 vs old .45385486102425965,−.001053423865), Rfull MORE NEGATIVE/improves (−.2848833361462906 vs old−.22680386397920405,−.058079472167). NEW n24=blockdiag n18D2069⊕K6min: rank8,pivots[0,1,2,3,5,9,18,19],brute all5764800 nonzero hittingbad0,D22759=2069*11 independent factor-MITM product/full product D-trie;hist{0:1,3:4,4:6,5:16,6:22,7:50,8:108,9:176,10:316,11:484,12:794,13:1264,14:1622,15:1986,16:2516,17:3140,18:3550,19:3212,20:2132,21:992,22:308,23:56,24:4};direct Z10.509473441956604,Ea8.130234981800394,target4.7875913568377415,Cfull.011451575952486566,Rphi=1.1169961080013806,R2=.6929631464545203,RJ=.5174412455223178,Rfull−.3179634361563961,HminusL2.352277082963618. Additive expected1.1169961080013906/.6929631464545358/.5174412455213819/−.31796343615639655;diffs Rphi−9.99e−15,R2−1.55e−14,RJ9.36e−13,Rfull4.4e−16. Brief predicted1.1169961080013882 matches within~2.6e−13;lead own1.1169961080010014,w1 1.1169961080013922,w2 1.1169961080096842 offset8.3e−12,w4 1.1169961080013744. NEW n24 beats old n24 1.1171677472000914 by .0001716391987108 (~.01536%);above n9 .429682791149 by .687313316852;R2 positive. TRADEOFF: n24 R2 .6929631464545203 HIGHER/regresses positive (+.006476210740), RJ .5174412455223178 HIGHER/regresses (+.006847830808), Rfull LESS NEGATIVE/regresses worse (−.3179634361563961 vs old−.32211941757830775,+.004155981422). Thus Rfull improves only n21, not n24; RJ improves only n21; R2 regresses (still positive) both. R2 positive/no Rphi≤0/no negative R2 at new records; still above n9 absolute. Phase70 workers all use correct final D2069 factor; no stale D1689/D2101/D2099 in Phase70 product outputs; earlier Phase69 stale witnesses historical. No int64 overflow our audits;D6207/D22759 exact. Roots absent our poll;no lowering search beyond tensor at poll. Finite additive products not global/all-n proof/no counterexample/Θ;Rphi sole live positive relaxation unproved;R2 positivity refuted Phase46/47;corridor unchanged;alpha(C7^4)=108 never upper;alpha(Q_H²)=21;theta open;no Pod T;no pycache from me.


## P70-N18-D2069-FACTOR-VALID — VALID FINAL N18 D2069 FACTOR: rank6,piv[0,1,2,3,5,9],hit117648bad0,D2069,my Rphi .8201487036600326/R2.5210083565049728; line/K6 independently verified; no proof/Θ

**Pod:** Pod E w1/w2, Pod S w1/w2/w4, Pod V lead + my independent full audit  
**Claim:** Verify FINAL n18 .8201487036600299 D2069 canonical RREF as factor for n21/n24: rank6/hit117648bad0/D2069/metrics/hist; line/K6.

**Checks:**
- `n18`: Canonical RREF rows[[1,0,0,0,0,0,1,0,4,0,0,0,3,5,2,1,0,0],[0,1,0,0,0,0,3,0,0,0,0,3,2,0,0,6,0,0],[0,0,1,0,2,0,0,0,0,0,0,2,0,3,0,0,0,0],[0,0,0,1,0,0,0,5,0,0,3,0,0,0,0,0,0,5],[0,0,0,0,0,1,0,0,0,0,0,0,0,0,5,0,5,3],[0,0,0,0,0,0,0,0,0,1,0,3,0,0,0,5,0,0]]. My scripts/audit_p70_n21_n24.py outputs/independent_phase70_n21_n24.json: rank_F7=6,pivots[0,1,2,3,5,9],brute all117648 nonzero hitting_bad=0,D2069,hist{0:1,3:2,4:4,5:12,6:16,7:38,8:68,9:100,10:152,11:184,12:274,13:412,14:414,15:262,16:104,17:24,18:2},Z5.836946568352741,Ea6.359843424194515,target3.7450739710074648,Cfull.03408358381113029,Rfull−.3661345472349433,HminusL1.7642078122227134;my Rphi=.8201487036600326,R2=.5210083565049728,RJ=.3715502260713177. Brief final .8201487036600299 (Decimal .028165...); lead own .8201487036600756; w2 factor .8201487036631887 diff3.16e−12 evaluator offset; w1 .8201487036600317; all rounding.
- `line_K6`: Line L123 rank1,piv[0],brute6bad0,D3,Z1.341830377654359,Rphi.1524906629536505,R2/RJ/Rfull.08125121108865302,Ea.7642479631112005,target.4500370470057175,Cfull.5878471827791362,HminusL.29403463537045227. K6min rows[[1,0,3,4,6,2],[0,1,0,3,2,0]] rank2,piv[0,1],brute48bad0,D11,hist{0:1,3:2,4:2,5:4,6:2},Z1.8005087623960396,Rphi.29684740434135803,R2.17195478994956304,RJ.14589101945006422,Rfull.04817111107854677,Ea1.7703915576058784,target1.0425173858302763,Cfull.33598508935985066,HminusL.5880692707409045. All match brief/workers rounding.

**Exact checks/outcomes:**
- n18 final D2069 rank6,piv[0,1,2,3,5,9],brute117648bad0,D2069,hist,my Rphi.8201487036600326,R2.5210083565049728,RJ.3715502260713177;brief/lead/w1 match rounding;w2 offset3.16e−12
- line rank1,D3;K6 rank2,D11,brute48bad0;metrics match

**Verdict:** VALID FINAL N18 D2069 FACTOR: rank6,piv[0,1,2,3,5,9],hit117648bad0,D2069,my Rphi .8201487036600326/R2.5210083565049728; line/K6 independently verified; no proof/Θ
**Proof gaps:** finite factors;no global/all-n proof;noΘ
**Prior art:** final n18 Phase69 record as tensor factor;internal Phase70
**Receipts:** outputs/independent_phase70_n21_n24.json; scripts/audit_p70_n21_n24.py

## P70-N21-PRODUCT-NEW-RECORD-VALID — VALID NEW N21 PRODUCT RECORD .9726393666137003 D6207: rank7,piv[0,1,2,3,5,9,18],brute all823542 bad0,independent D6207/full product D-trie/additivity verified; beats old n21 .9843323603923553; above n9; positive Rphi/R2; no≤0/no proof/Θ

**Pod:** Pod E/Pod S/lead + my independent construction/full audit  
**Claim:** NEW n21 record = n18final(D2069)⊕line: rank7,D6207,brute all823542 bad0,full product D-trie/independent MITM factor D; beats old n21 .98433236039234.

**Checks:**
- `construction`: K21=blockdiag(K18 D2069 canonical,Kline): 7 rows×21 cols: n18 rows padded3 zeros + line [0^18|1,2,3].
- `independent`: My independent audit outputs/independent_phase70_n21_n24.json: rank_F7=7,RREF pivots[0,1,2,3,5,9,18]; vectorized brute all7^7−1=823542 nonzero codewords hitting_bad=0; independent MITM D each factor (n18 D2069,line D3), exact product D=6207=2069*3 Cartesian concatenation; full product D-trie over all6207 offsets: hist{0:1,3:4,4:4,5:12,6:20,7:46,8:92,9:132,10:228,11:320,12:474,13:716,14:782,15:810,16:928,17:852,18:526,19:208,20:48,21:4}; Z7.832192218161072,Ea7.124091387305716,target4.195111018013183,Cfull.02003593872238951,Rphi=.9726393666137003,R2=.6022595675936238,RJ=.4528014371596827,Rfull−.2848833361462906,HminusL2.0582424475931655; EC saved.
- `additivity`: Independent additive factor metrics Rphi.972639366613683,R2.6022595675936258,RJ.45280143715997073,Rfull−.2848833361462903,Ea7.1240913873057155,target4.195111018013182,Cfull.020035938722389512,Z7.832192218161073,HminusL2.0582424475931655; direct-additive diffs Z−8.9e−16,Ea8.9e−16,target8.9e−16,Cfull−3.5e−18,R2−2.0e−15,Rphi1.73e−14,RJ−2.88e−13,Rfull−2.8e−16,HminusL0. Brief predicted .9726393666136804/.6022595675936267/.4528014371602317/−.2848833361462899 matches within~5.5e−13; lead own direct .972639366613893/.602259567593932/.4528014371602964; PodS w1 .9726393666137012; w2 .9726393666160051 diff2.3e−12 evaluator offset; w4 .9726393666137092;all rounding.
- `comparison`: VALID NEW n21 record .9726393666137003 D6207 beats old n21 .9843323603923553 by .011692993778655 (~1.188%); beats old absolute .98877107143875 by .01613170482505; still ABOVE n9 .429682791149 by .542956575465; positive Rphi/R2. TRADEOFF vs old n21: R2 .6022595675936238 HIGHER (regresses positive +.005269329581); R_J .4528014371596827 slightly LOWER (improves −.001053423865); Rfull−.2848833361462906 MORE NEGATIVE (improves Rfull by .058079472167). No≤0/no negativeR2/no proof/Θ.

**Exact checks/outcomes:**
- K21 rank7,piv[0,1,2,3,5,9,18],brute823542bad0,D6207=2069*3 independent MITM product/full product D-trie hist;direct Rphi.9726393666137003,R2.6022595675936238,RJ.4528014371596827,Rfull−.2848833361462906,Ea7.124091387305716,target4.195111018013183,Cfull.02003593872238951,HminusL2.0582424475931655
- additive expected .972639366613683/.6022595675936258/.45280143715997073/−.2848833361462903 diffs≤2.9e−13;brief/lead/w1/w4 match rounding,w2 offset2.3e−12
- beats old n21 .9843323603923553 by.011692993778655;R2 regresses higher.602260;RJ improves slight.452801;Rfull improves more negative;above n9 .429682791149 by.542956575465;positive;no≤0/no proof/Θ

**Verdict:** VALID NEW N21 PRODUCT RECORD .9726393666137003 D6207: rank7,piv[0,1,2,3,5,9,18],brute all823542 bad0,independent D6207/full product D-trie/additivity verified; beats old n21 .9843323603923553; above n9; positive Rphi/R2; no≤0/no proof/Θ
**Proof gaps:** finite additive product;no global/all-n proof;noΘ
**Prior art:** final n18 D2069⊕line direct sum;internal Phase70
**Receipts:** outputs/independent_phase70_n21_n24.json; .../pod_v_verify/lead/outputs/own_n21_n24_p70_recheck.out

## P70-N24-PRODUCT-NEW-RECORD-VALID — VALID NEW N24 PRODUCT RECORD 1.1169961080013806 D22759: rank8,piv[0,1,2,3,5,9,18,19],brute all5764800 bad0,independent D22759/full product D-trie/additivity verified; beats old n24 1.1171677472000914; above n9; positive Rphi/R2; no≤0/no proof/Θ

**Pod:** Pod E/Pod S/lead + my independent construction/full audit  
**Claim:** NEW n24 record = n18final(D2069)⊕K6min: rank8,D22759,brute all5764800 bad0,full product D-trie/independent MITM factor D; beats old n24 1.11716774720009.

**Checks:**
- `construction`: K24=blockdiag(K18 D2069 canonical,K6min): 8 rows×24 cols: n18 rows padded6 zeros + K6 rows shifted18 cols.
- `independent`: My independent audit outputs/independent_phase70_n21_n24.json: rank_F7=8,RREF pivots[0,1,2,3,5,9,18,19]; vectorized brute all7^8−1=5764800 nonzero codewords hitting_bad=0; independent MITM D each factor (n18 D2069,K6 D11), exact product D=22759=2069*11 Cartesian concatenation; full product D-trie over all22759 offsets: hist{0:1,3:4,4:6,5:16,6:22,7:50,8:108,9:176,10:316,11:484,12:794,13:1264,14:1622,15:1986,16:2516,17:3140,18:3550,19:3212,20:2132,21:992,22:308,23:56,24:4}; Z10.509473441956604,Ea8.130234981800394,target4.7875913568377415,Cfull.011451575952486566,Rphi=1.1169961080013806,R2=.6929631464545203,RJ=.5174412455223178,Rfull−.3179634361563961,HminusL2.352277082963618;EC saved.
- `additivity`: Independent additive Rphi1.1169961080013906,R2.6929631464545358,RJ.5174412455213819,Rfull−.31796343615639655,Ea8.130234981800394,target4.787591356837741,Cfull.011451575952486569,Z10.509473441956604,HminusL2.352277082963618; diffs Z0,Ea0,target8.9e−16,Cfull−3.5e−18,R2−1.55e−14,Rphi−9.99e−15,RJ9.36e−13,Rfull4.4e−16. Brief predicted1.1169961080013882/.692963146454537/.5174412455216446/−.3179634361563961 matches within~2.6e−13; lead own direct1.1169961080010014/.6929631464539563/.5174412455214403;PodS w1 1.1169961080013922;w2 1.1169961080096842 diff8.3e−12 evaluator offset;w4 1.1169961080013744;all rounding.
- `comparison`: VALID NEW n24 record 1.1169961080013806 D22759 beats old n24 1.1171677472000914 by .0001716391987108 (~.01536%); beats older D153²1.11817656057923 by .00118045257785; still ABOVE n9 .429682791149 by .687313316852; positive Rphi/R2. TRADEOFF vs old n24: R2 .6929631464545203 HIGHER (regresses positive +.006476210740); R_J .5174412455223178 HIGHER (regresses +.006847830808); Rfull−.3179634361563961 LESS NEGATIVE (regresses Rfull by .004155981422 worse). No≤0/no negativeR2/no proof/Θ.

**Exact checks/outcomes:**
- K24 rank8,piv[0,1,2,3,5,9,18,19],brute5764800bad0,D22759=2069*11 independent MITM product/full product D-trie hist;direct Rphi1.1169961080013806,R2.6929631464545203,RJ.5174412455223178,Rfull−.3179634361563961,Ea8.130234981800394,target4.7875913568377415,Cfull.011451575952486566,HminusL2.352277082963618
- additive expected1.1169961080013906/.6929631464545358/.5174412455213819/−.31796343615639655 diffs≤9.4e−13;brief/lead/w1/w4 match rounding,w2 offset8.3e−12
- beats old n24 1.1171677472000914 by.000171639198711;R2 regresses higher.692963;RJ regresses higher.517441;Rfull regresses less negative;above n9 .429682791149 by.687313316852;positive;no≤0/no proof/Θ

**Verdict:** VALID NEW N24 PRODUCT RECORD 1.1169961080013806 D22759: rank8,piv[0,1,2,3,5,9,18,19],brute all5764800 bad0,independent D22759/full product D-trie/additivity verified; beats old n24 1.1171677472000914; above n9; positive Rphi/R2; no≤0/no proof/Θ
**Proof gaps:** finite additive product;no global/all-n proof;noΘ
**Prior art:** final n18 D2069⊕K6min direct sum;internal Phase70
**Receipts:** outputs/independent_phase70_n21_n24.json; .../pod_v_verify/lead/outputs/own_n21_n24_p70_recheck.out

## P70-TRADEOFF-AND-PRIOR-AUDIT — VALID AUDIT/CORRECTION: new n21/n24 records valid; brief Rfull tradeoff claim corrected (n21 Rfull improves, n24 Rfull regresses); no stale factor/overflow/order issue; w2 evaluator offsets flagged; no≤0/no proof/Θ

**Pod:** c7-v-w5 adversarial audit  
**Claim:** Correct tradeoff claim vs brief; stale factors/rounding/overflow/order/pivots/roots audit.

**Checks:**
- `tradeoff`: Brief said both products improve Rphi/Rfull but may regress some R2/RJ; corrected: n21 improves Rphi (.9726393666137003 vs old .9843323603923553, −.011692993778655) and RJ slightly (.4528014371596827 vs .45385486102425965, −.001053423865), but R2 regresses HIGHER (.6022595675936238 vs old .5969902380129808, +.005269329581) and Rfull IMPROVES MORE NEGATIVE (−.2848833361462906 vs old −.22680386397920405, −.058079472167). n24 improves Rphi (−.000171639198711) and Cfull, but Rfull REGRESSES (less negative −.3179634361563961 vs old −.32211941757830775, +.004155981422 worse), but R2 regresses higher (+.006476210740) and RJ regresses higher (+.006847830808). Thus Rfull improves only n21, not n24. All R2 positive; no Rphi≤0/no negative R2.
- `stale`: Phase70 workers w1/w2/w4/lead own outputs use CORRECT final n18 D2069 K; no stale D1689/D2101/D2099 factor observed in Phase70 product outputs. Earlier Phase69 stale old-D1689/D2101 witnesses are historical only. Phase68 old-D451 products invalid records not used. w2 factor n18 Rphi .8201487036631887 diff3.16e−12 from exact evaluator offset and w2 product offsets up to8.3e−12; flagged as evaluator rounding, not discrepancy; lead own/PodV/PodS w1/w4/our direct agree within~4e−13.
- `overflow_order`: Our independent int64-safe syndrome/D/MITM/trie computations (entries<7, n≤24, no overflow) confirm D6207=2069*3,D22759=2069*11 exactly; no overflow artifact. Pivots canonical n18[0,1,2,3,5,9],n21[0,1,2,3,5,9,18],n24[0,1,2,3,5,9,18,19]; all K canonical RREF identity order, no raw-key/order hidden lower. PodE/PodS roots absent our poll00:26:10; no lowering search outputs at poll beyond tensor products; evidence finite products only, no negative proof.
- `verdict`: VALID CORRECTION/AUDIT: both new records valid; brief Rfull tradeoff corrected; no stale factor in Phase70; rounding offsets≤8.3e−12 flagged; no overflow/order issue; no≤0/no proof/Θ.

**Exact checks/outcomes:**
- tradeoff corrected: n21 improves Rphi,RJ,Rfull,Cfull; regresses R2 upward(+.00526933),Ea/target upward; n24 improves Rphi,Cfull,D; regresses R2 upward(+.00647621),RJ upward(+.00684783),Rfull less negative(+.00415598 worse),Ea/target slight upward; Rfull improves only n21
- Phase70 all workers correct final D2069 factor;no stale D1689/D2101/D2099 in Phase70;w2 offsets3.16e−12/8.3e−12 flagged evaluator rounding;lead/w1/w4/our match
- int64-safe D6207/D22759 exact;canonical RREF identity pivots as stated;roots absent poll;no lowering outputs beyond products;finite additive no global/all-n/no negative proof/noΘ

**Verdict:** VALID AUDIT/CORRECTION: new n21/n24 records valid; brief Rfull tradeoff claim corrected (n21 Rfull improves, n24 Rfull regresses); no stale factor/overflow/order issue; w2 evaluator offsets flagged; no≤0/no proof/Θ
**Proof gaps:** finite products only;no global/all-n no negative proof;noΘ
**Prior art:** Phase70 product tradeoff/hygiene audit;internal
**Receipts:** outputs/independent_phase70_n21_n24.json; .../pod_s_spectral/w2_independent_products/outputs/02_summary.json

## P70-THEORY-STATUS — VALID THEORY/STATUS: additive relations verified; new n21/n24 records valid tradeoff positive above n9; finite products no global proof; no≤0/no counterexample/proof/Θ

**Pod:** Pod E w3, Pod S w2/w3, Pod V + my audit  
**Claim:** Contextualized/additivity n21/n24/comparison/proof/Θ status.

**Checks:**
- `theory`: Direct sum block diag K_A⊕K_B rank additive;Kperp product⇒D product;weights u^{wtA+wtB}⇒Z product,Cfull product,Ea/target additive;contiguous block order Rphi/R2/RJ/Rfull additive;hitting product structural. Independently direct full product D-tries confirm additive Rphi diffs1.73e−14 n21/−9.99e−15 n24;R2−2.0e−15/−1.55e−14;RJ−2.88e−13/9.36e−13;Rfull−2.8e−16/4.4e−16.
- `status`: Current records after Phase70: n15 final D563 .6874849560509868;n18 final D2069 .8201487036600299;n21 NEW .9726393666137003 D6207;n24 NEW 1.1169961080013806 D22759;n12 .5590882802896169;n9 .429682791149 lower absolute;n36 separate n18old²1.70887367171468 NOT n24;all positive. New products tradeoff metrics above; finite additive constructions, not global optimality/all-n proof;Rphi sole live positive relaxation all-n unproved;R2 positivity refuted Phase46/47;no Rphi≤0/no negative R2 at new records/no counterexample/proof/Θ;corridor unchanged.
- `scope`: VALID THEORY/STATUS; finite products only;no global/all-n proof/noΘ.

**Exact checks/outcomes:**
- additivity/hitting/rank/D/weights/Z/Cfull/Ea/target proof;direct D-trie confirms diffs≤9.4e−13 rounding
- current records n15 .6874849560509868,n18 .8201487036600299,n21 .9726393666137003 D6207,n24 1.1169961080013806 D22759;all positive above n9;tradeoff corrected
- finite additive products only;no global/all-n proof;no counterexample/Θ;Rphi sole live relaxation unproved;R2 positivity refuted;corridor unchanged

**Verdict:** VALID THEORY/STATUS: additive relations verified; new n21/n24 records valid tradeoff positive above n9; finite products no global proof; no≤0/no counterexample/proof/Θ
**Proof gaps:** finite products;no global/all-n proof;noΘ
**Prior art:** direct-sum entropy/tensor additivity;internal Phase70
**Receipts:** outputs/independent_phase70_n21_n24.json

## P70-CARRIED-ALPHA — VALID CARRIED FINITE/STATE; new n21/n24 records; Rphi unproved positivity; no Θ proof/counterexample

**Pod:** carried Phase9/13 + my audit  
**Claim:** carried alpha(C7^4),alpha(Q_H²)=21,m4,theta,bounds,B1/B2,c_H; records.

**Checks:**
- `alpha`: alpha(C7^4) authority ONLY108<=alpha<=112 Lean114;NEVER108 upper;alpha(Q_H²)=21 exact Phase9;alpha(C7²)=10,alpha(C7³)=33;alpha(G')=20,no22-set;m4 exact state1123=15,1112=15,1113=15,0123=14,1122=14,0113=14,0012=10;0112∈{14,15};theta(Q)=5.216754752740535 open;theta-tightness open;Theta(Q)>=sqrt21;no all-n theta rate;noTheta(C7) bound;corridor unchanged3.258840745<=Theta<=3.317667207.
- `records`: NEW n21 .9726393666137003 D6207 rank7,piv[0,1,2,3,5,9,18];NEW n24 1.1169961080013806 D22759 rank8,piv[0,1,2,3,5,9,18,19];supersede old n21 .9843323603923553 D6193 and old n24 1.1171677472000914 D23083. n18 final .8201487036600299 D2069;n15 final .6874849560509868 D563;n12 .5590882802896169;n9 .429682791149 lower absolute;all positive. R2 positivity REFUTED Phase46/47 most-negative−.098152577054815 D149;new R2 positive .602260/.692963 (higher than incumbents, positive only;not negative). Rphi sole live positive relaxation unproved all-n;finite products not global proof. Phase64 Iq maxD13321.6182587<22;weakTRMI1/8 bridge fails C≤8. H u1 Rphi.15249066,R2=RJ=Rfull.08125121;B2 valid minH+.04705074;K2/TK only R2;B1 P2 new min.1703205175864;c_H.027083737 stands;corrected mixture Rfull.403201620267,Rrep.502365052926,per-n.067200270>c_H;c_cap.01915 retracted;Rfull valid/not ordered R2;Q baseline w4 vertex.159996678354<p2.161684483225;p2 min sampled P2 RJ/B2;n2 identity≤1.55e−15;no Pod T.

**Exact checks/outcomes:**
- alphaC74 only[108,112]Lean114 never108 upper;alphaQH2=21;alphaC7²=10,alphaC7³=33;theta open
- NEW n21 .9726393666137003 D6207;NEW n24 1.1169961080013806 D22759;n18 .8201487036600299 D2069;n15 .6874849560509868;n12 .559088,n9 .429682791149 lower;positive;R2 positivity refuted;Rphi all-n unproved;noΘ/no Pod T

**Verdict:** VALID CARRIED FINITE/STATE; new n21/n24 records; Rphi unproved positivity; no Θ proof/counterexample
**Proof gaps:** finite products;no global/all-n proof;noΘ
**Prior art:** Phase9/13 alpha/entropy + Phase46-69
**Receipts:** .../phase9/pod_v_verify/c7-v-w5/README.md §7; .../phase69/PHASE69_SYNTHESIS.md

## P70-PRIOR-HYGIENE — PRIOR_ART/HYGIENE

**Pod:** c7-v-w5 prior/hygiene  
**Claim:** Prior art/novelty/hygiene/errata.

**Checks:**
- `prior`: Direct-sum tensor propagation from final n18 D2069 with line/K6min; full product D-trie/MITM/hitting/additivity standard;internal Phase70;no external prior hit.
- `hygiene`: Roots E/S absent our poll00:26:10;no pycache phase70 poll;no npy from me;no Pod T. Rounding flags: w2 factor n18 .8201487036631887 diff3.16e−12 from exact evaluator offset; w2 n21 .9726393666160051 diff2.3e−12,w2 n24 additive1.1169961080096842 diff8.3e−12; lead own direct n21 .972639366613893/n24 .1.1169961080010014 diff≤4e−13; w4 n21 .9726393666137092/n24 .1.1169961080013744; w1 n21 .9726393666137012/n24 1.1169961080013922; our direct .9726393666137003/1.1169961080013806;all rounding. Brief Rfull tradeoff corrected (n21 Rfull improves more negative). No stale factor in Phase70 outputs (all correct D2069); earlier Phase69 stale old-D1689/D2101 witnesses historical only;Phase68 old-D451 invalid records not used. No int64 overflow; D6207/D22759 exact. No lowering search beyond tensor outputs at poll; finite products only no global negative proof;no proof/Θ.

**Exact checks/outcomes:**
- prior standard/internal;roots absent poll;no pycache;rounding w2 offsets3.16e−12/8.3e−12 flagged;all workers correct D2069 factor;no stale;D exact/no overflow
- new records positive above n9;no≤0/no negativeR2/no proof/Θ

**Verdict:** PRIOR_ART/HYGIENE
**Proof gaps:** none
**Prior art:** carried
**Receipts:** outputs/prior_art_phase70.txt

## Summary JSON
```json
{
 "n_candidates": 7,
 "complete_proof_exists": false,
 "answer": "NO complete \u0398(C7) proof/no \u0398/H\u2212L counterexample/no Rphi\u22640. Phase70 independently verified FINAL n18 D2069 canonical RREF rows[[1,0,0,0,0,0,1,0,4,0,0,0,3,5,2,1,0,0],[0,1,0,0,0,0,3,0,0,0,0,3,2,0,0,6,0,0],[0,0,1,0,2,0,0,0,0,0,0,2,0,3,0,0,0,0],[0,0,0,1,0,0,0,5,0,0,3,0,0,0,0,0,0,5],[0,0,0,0,0,1,0,0,0,0,0,0,0,0,5,0,5,3],[0,0,0,0,0,0,0,0,0,1,0,3,0,0,0,5,0,0]]: rank6,piv[0,1,2,3,5,9],brute117648bad0,D2069,hist{0:1,3:2,4:4,5:12,6:16,7:38,8:68,9:100,10:152,11:184,12:274,13:412,14:414,15:262,16:104,17:24,18:2},Z5.836946568352741,Ea6.359843424194515,target3.7450739710074648,Cfull.03408358381113029,Rfull\u2212.3661345472349433,HminusL1.7642078122227134;my Rphi.8201487036600326,R2.5210083565049728,RJ.3715502260713177. NEW n21=blockdiag n18D2069\u2295line: rank7,pivots[0,1,2,3,5,9,18],brute all823542 nonzero hittingbad0,D6207=2069*3 independent factor-MITM product/full product D-trie;hist{0:1,3:4,4:4,5:12,6:20,7:46,8:92,9:132,10:228,11:320,12:474,13:716,14:782,15:810,16:928,17:852,18:526,19:208,20:48,21:4};direct Z7.832192218161072,Ea7.124091387305716,target4.195111018013183,Cfull.02003593872238951,Rphi=.9726393666137003,R2=.6022595675936238,RJ=.4528014371596827,Rfull\u2212.2848833361462906,HminusL2.0582424475931655. Additive expected Rphi.972639366613683,R2.6022595675936258,RJ.45280143715997073,Rfull\u2212.2848833361462903;diffs Rphi1.73e\u221214,R2\u22122.0e\u221215,RJ\u22122.88e\u221213,Rfull\u22122.8e\u221216. Brief predicted .9726393666136804 matches within~5.5e\u221213;lead own direct .972639366613893,w1 .9726393666137012,w2 .9726393666160051 offset2.3e\u221212,w4 .9726393666137092. NEW n21 beats old n21 .9843323603923553 by .011692993778655 (~1.188%);still above n9 .429682791149 by .542956575465;R2 positive. TRADEOFF CORRECTED vs brief: n21 R2 .6022595675936238 HIGHER/regresses positive (+.005269329581), RJ slightly LOWER/improves (.4528014371596827 vs old .45385486102425965,\u2212.001053423865), Rfull MORE NEGATIVE/improves (\u2212.2848833361462906 vs old\u2212.22680386397920405,\u2212.058079472167). NEW n24=blockdiag n18D2069\u2295K6min: rank8,pivots[0,1,2,3,5,9,18,19],brute all5764800 nonzero hittingbad0,D22759=2069*11 independent factor-MITM product/full product D-trie;hist{0:1,3:4,4:6,5:16,6:22,7:50,8:108,9:176,10:316,11:484,12:794,13:1264,14:1622,15:1986,16:2516,17:3140,18:3550,19:3212,20:2132,21:992,22:308,23:56,24:4};direct Z10.509473441956604,Ea8.130234981800394,target4.7875913568377415,Cfull.011451575952486566,Rphi=1.1169961080013806,R2=.6929631464545203,RJ=.5174412455223178,Rfull\u2212.3179634361563961,HminusL2.352277082963618. Additive expected1.1169961080013906/.6929631464545358/.5174412455213819/\u2212.31796343615639655;diffs Rphi\u22129.99e\u221215,R2\u22121.55e\u221214,RJ9.36e\u221213,Rfull4.4e\u221216. Brief predicted1.1169961080013882 matches within~2.6e\u221213;lead own1.1169961080010014,w1 1.1169961080013922,w2 1.1169961080096842 offset8.3e\u221212,w4 1.1169961080013744. NEW n24 beats old n24 1.1171677472000914 by .0001716391987108 (~.01536%);above n9 .429682791149 by .687313316852;R2 positive. TRADEOFF: n24 R2 .6929631464545203 HIGHER/regresses positive (+.006476210740), RJ .5174412455223178 HIGHER/regresses (+.006847830808), Rfull LESS NEGATIVE/regresses worse (\u2212.3179634361563961 vs old\u2212.32211941757830775,+.004155981422). Thus Rfull improves only n21, not n24; RJ improves only n21; R2 regresses (still positive) both. R2 positive/no Rphi\u22640/no negative R2 at new records; still above n9 absolute. Phase70 workers all use correct final D2069 factor; no stale D1689/D2101/D2099 in Phase70 product outputs; earlier Phase69 stale witnesses historical. No int64 overflow our audits;D6207/D22759 exact. Roots absent our poll;no lowering search beyond tensor at poll. Finite additive products not global/all-n proof/no counterexample/\u0398;Rphi sole live positive relaxation unproved;R2 positivity refuted Phase46/47;corridor unchanged;alpha(C7^4)=108 never upper;alpha(Q_H\u00b2)=21;theta open;no Pod T;no pycache from me.",
 "key_findings": [
  "final n18 D2069 rank6,piv[0,1,2,3,5,9],brute117648bad0,D2069,my Rphi.8201487036600326/R2.5210083565049728/RJ.3715502260713177;line/K6 verified",
  "NEW n21 .9726393666137003 D6207 rank7,piv[0,1,2,3,5,9,18],brute823542bad0,full product D-trie/additivity;beats old .9843323603923553 by.011692993778655;R2 regresses higher.602260,RJ improves slight.452801,Rfull improves more negative\u2212.284883336;above n9 .429682791149 by.542956575465",
  "NEW n24 1.1169961080013806 D22759 rank8,piv[0,1,2,3,5,9,18,19],brute5764800bad0,full product D-trie/additivity;beats old1.1171677472000914 by.000171639198711;R2 regresses higher.692963,RJ regresses higher.517441,Rfull regresses less negative\u2212.317963436;above n9 by.687313316852",
  "brief tradeoff corrected: n21 improves Rphi,RJ,Rfull,Cfull; regresses R2 upward(+.00526933),Ea/target upward; n24 improves Rphi,Cfull,D; regresses R2 upward(+.00647621),RJ upward(+.00684783),Rfull less negative(+.00415598 worse),Ea/target slight upward; Rfull improves only n21,not n24;RJ improves only n21;R2 regresses positive both;all R2 positive;no\u22640/no negativeR2",
  "no stale factor Phase70(all D2069);w2 offsets\u22648.3e\u221212 flagged;no overflow;D exact;roots absent poll;no lower beyond tensor;finite additive not global/all-n/no counterexample/\u0398;Rphi sole live relaxation unproved;R2 positivity refuted;corridor unchanged;alpha(C7^4)=108 never upper;no Pod T;no pycache from me"
 ],
 "receipts": [
  "README.md",
  "submission.json",
  "submission.md",
  "outputs/prior_art_phase70.txt",
  "outputs/independent_phase70_n21_n24.json",
  "scripts/audit_p70_n21_n24.py"
 ]
}
```
