# c7-v-w5 Phase-65 submission — CORRECTED/ERRATUM: **GENUINE NEW LOWER n15 Rφ RECORD `.7019461729036891`, D539, rank5, pivots[0,1,2,4,5], hit16806 bad0; R₂.42917146275873774, R_J.31821269425234355, Rfull−.1876798872364409**; beats additive `.7115789432432664` by `.009632770339577`. Early Phase65 “NO lower/baseline best” claim was STALE/REFUTED by continued Pod S w1 anneals; valid intermediates `.7103198771689812 D451`, `.7092178782848841 D445`, `.7041730700917772 D563` superseded. Still positive and above n9 `.429682791149` by `.272263381755`; no Rφ≤0/no below n9. **Anneals still running/incomplete at our poll 23:36 → FINAL STATE REQUIRED; any later lower supersedes.** Stochastic anneal no global/all-n proof/Θ; R₂ positivity refuted; α record

**No complete Θ(C7) proof; no Θ/H−L counterexample; R2 positivity refuted; Rφ positive tested but all-n unproved.** CORRECTED/ERRATUM: Phase65 early 'no lower' was STALE/REFUTED. GENUINE NEW LOWER n15 Rphi RECORD .7019461729036891,D539,rank5,pivots[0,1,2,4,5],hit16806bad0; saved state_b K [[1,0,0,3,0,0,3,6,0,1,0,4,0,2,5],[0,1,0,0,0,0,0,3,0,0,0,2,0,1,0],[0,0,1,0,0,0,6,2,2,5,0,6,0,3,0],[0,0,0,0,1,0,0,0,0,0,5,2,3,0,0],[0,0,0,0,0,1,2,0,0,3,0,0,0,0,0]],order0..14 identity. My independent full audit scripts/verify_new_n15_lower.py outputs/independent_new_n15_candidates.json: rank5,RREF pivots[0,1,2,4,5]; vectorized brute all16806 nonzero F7^5 codewords hitting_bad=0; independent MITM D=539; weight_hist{0:1,3:4,4:2,5:8,6:18,7:16,8:42,9:82,10:78,11:88,12:110,13:68,14:20,15:2}; Z4.349988393135242; Rphi=.701946172903686,R2=.4291714627587333,RJ=.3182126942523311,Rfull−.18767988723644136,Ea5.026707944855289,target2.9600403388104226,Cfull.06251426854509569. Lead own recheck .7019461729036891,R2.42917146275873774,RJ.31821269425234355,Rfull−.1876798872364409; Pod S w1 validate_best .7019461729036869,D539,rank5,bad0,hitting16806,Z4.349988393135243; my diff3.1e−15 rounding. NEW RECORD beats additive baseline .7115789432432664 by .009632770339577 (~1.354%); supersedes baseline and intermediates .7092178782848841 D445(state a, my .7092178782848748),.7041730700917772 D563(state c,my .7041730700917697),prior chain6step112 .7103198771689812 D451(my .710319877168974). Sequence .711578943243→.710319877169→.709217878285→.704173070092→.7019461729036891. STILL ABOVE n9 .429682791149 by .272263381755 and above n12 .559088 as absolute; positive Rphi/R2; R2.429171 positive not negative; no Rphi≤0/no below n9/no counterexample/no proof/no Θ. EARLY 'no lower/baseline remains best' claim REFUTED/STALE: w1 anneals continued after cutoff; at our final poll 23:36 all three states incomplete/running (a proposals22372 valid4021 unique3947 sec272.55 chain14 step650; b proposals12380 valid2787 unique2740 sec213.55 chain12 step520; c proposals12380 valid2629 unique2592 sec214.49 chain12 step520; complete False) best remains .701946173 in b; FINAL STATE REQUIRED and any later lower supersedes. Local neighborhoods/w4 MITM594/Ew1 random200 hitting0 remain valid for their finite budgets only. Anneals stochastic not global n15 min/all-n proof/noΘ;Rphi sole live relaxation unproved;R2 positivity refuted Phase46/47;records n15 NEW .7019461729036891 D539;n12 .5590882802896169;n9 .429682791149 lower;n18 .855935684630974;n21 .988771071438747;n24 1.118176560579232;corridor unchanged;alpha(C7^4)=108 never upper;alpha(Q_H²)=21;theta open;no Pod T;no pycache from me.


## P65-NEW-N15-RECORD-VALID — VALID GENUINE NEW LOWER n15 Rphi RECORD: saved K rank5/pivots[0,1,2,4,5]/brute hit16806bad0/D539 independently verified; Rphi .7019461729036891 (my .701946172903686),R2.42917146275873774,RJ.31821269425234355,Rfull−.1876798872364409; beats additive baseline .7115789432432664 by .009632770339577. Supersedes Phase65 early no-lower claim; anneals still running→final state required; positive above n9; no≤0/no proof/Θ.

**Pod:** Pod S w1 state_b anneals, Pod V lead own recheck, Pod V + my independent full brute/MITM/trie audit  
**Claim:** GENUINE NEW LOWER n15 Rphi record .7019461729036891 D539 rank5 (pivots[0,1,2,4,5]) supersedes additive baseline .7115789432432664 and earlier intermediates; valid not proof/Θ.

**Checks:**
- `K`: K rows [[1,0,0,3,0,0,3,6,0,1,0,4,0,2,5],[0,1,0,0,0,0,0,3,0,0,0,2,0,1,0],[0,0,1,0,0,0,6,2,2,5,0,6,0,3,0],[0,0,0,0,1,0,0,0,0,0,5,2,3,0,0],[0,0,0,0,0,1,2,0,0,3,0,0,0,0,0]], order0..14 identity; saved source Pod S w1 outputs/01_n15_state_b.json and own outputs/own_n15_candidate_recheck.json.
- `independent`: My scripts/verify_new_n15_lower.py outputs/independent_new_n15_candidates.json recomputed from saved K: RREF rank5,pivots[0,1,2,4,5]; vectorized brute all16806 nonzero F7^5 codewords hitting_bad=0; independent MITM D enumeration split7+8 D=539; weight_hist{0:1,3:4,4:2,5:8,6:18,7:16,8:42,9:82,10:78,11:88,12:110,13:68,14:20,15:2}; Z4.349988393135242; my exact trie Rphi=.701946172903686,R2=.4291714627587333,RJ=.3182126942523311,Rfull−.18767988723644136,Ea5.026707944855289,target2.9600403388104226,Cfull.06251426854509569. Lead own recheck reports Rphi .7019461729036891,R2.42917146275873774,RJ.31821269425234355,Rfull−.1876798872364409,Ea5.026707944855289,target2.9600403388104226,Cfull.06251426854509566; my diff Rphi3.1e−15,R2~4e−15 evaluator rounding; Pod S w1 validate_best .7019461729036869,D539,rank5,bad0,hitting16806,Z4.349988393135243; matches.
- `comparison`: NEW valid lower .7019461729036891 < Phase63 additive baseline .7115789432432664 by .009632770339577 (~1.354% relative); supersedes baseline. Intermediates from w1 continued anneal all valid and now superseded: .7092178782848841 D445 (state a,chain6step392; my .7092178782848748), which had superseded .7115789; .7041730700917772 D563 (state c chain5step450; my .7041730700917697); prior improved chain6step112 .7103198771689812 D451 (my .710319877168974). Sequence baseline .711578943243 ->.710319877169 ->.709217878285 ->.704173070092 ->.7019461729036891. Still ABOVE n9 .429682791149 by .272263381755 and n12 .559088 as absolute; positive Rphi/R2; R2.429171 positive (not negative); no Rphi≤0/no below n9.
- `status`: VALID NEW RECORD at our poll 23:36; w1 anneal STILL RUNNING/incomplete (state a proposals22372 valid4021 unique3947 sec272.55 chain14 step650; state b proposals12380 valid2787 unique2740 sec213.55 chain12 step520; state c proposals12380 valid2629 unique2592 sec214.49 chain12 step520; all complete False at poll). Best remains .701946173 in b; final state required and any later lower supersedes. Not global/all-n proof/no Θ.

**Exact checks/outcomes:**
- saved K independent full audit rank5,pivots[0,1,2,4,5],brute16806 hittingbad0,D539 MITM,hist,Z4.349988393135242; my Rphi.701946172903686,R2.4291714627587333,RJ.3182126942523311,Rfull−.18767988723644136,Ea5.026707944855289,target2.9600403388104226,Cfull.06251426854509569;lead/w1 agree within3e−15
- beats additive .7115789432432664 by.009632770339577;intermediates .710319877168974(D451)<-.7092178782848748(D445)<-.7041730700917697(D563)<-.701946172903686(D539) all valid/superseded;record above n9 .429682791149 by.272263381755;positive R2.429171 positive;no≤0/no below n9
- anneals still running incomplete at poll;final state required;any further lower supersedes;no global/all-n proof/noΘ

**Verdict:** VALID GENUINE NEW LOWER n15 Rphi RECORD: saved K rank5/pivots[0,1,2,4,5]/brute hit16806bad0/D539 independently verified; Rphi .7019461729036891 (my .701946172903686),R2.42917146275873774,RJ.31821269425234355,Rfull−.1876798872364409; beats additive baseline .7115789432432664 by .009632770339577. Supersedes Phase65 early no-lower claim; anneals still running→final state required; positive above n9; no≤0/no proof/Θ.
**Proof gaps:** stochastic anneal partial/ongoing; final state not yet declared; no global n15 minimum/all-n proof;noΘ
**Prior art:** general rank5 hitting n15 anneal from additive seed;internal Phase65
**Receipts:** outputs/independent_new_n15_candidates.json; scripts/verify_new_n15_lower.py; .../pod_s_spectral/w1_n15_anneal/outputs/01_n15_state_b.json; .../pod_v_verify/lead/outputs/own_n15_candidate_recheck.json

## P65-N15-BASELINE-VALID — VALID HISTORICAL ADDITIVE BASELINE only; EARLY NO-LOWER CLAIM REFUTED/SUPERSEDED by later w1 anneal new record .7019461729036891 D539. Baseline rank5/hit16806bad0/D459/exact metrics remain valid factor reference, but is NOT current best (beaten by .009632770339577). No proof/Θ.

**Pod:** Pod E w1/w3/w5, Pod S w1/w2/w4, Pod V + my independent audit  
**Claim:** Verify K15_0 baseline rank5/all16806 hitting bad0/D459/exact Rphi .7115789432432664,R2 .415317578067619,RJ,Rfull; no lower candidate found.

**Checks:**
- `K`: K15_0 block rows[[1,0,0,0,2,2,0,0,0,3,0,0,0,0,0],[0,1,0,0,0,0,2,5,4,0,0,4,0,0,0],[0,0,1,0,0,0,4,0,5,0,0,0,0,0,0],[0,0,0,1,0,4,6,5,6,0,2,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,0,1,2,3]] = n12 D153v2 K⊕line L123.
- `independent`: My scripts/verify_n15_baseline_hitting.py outputs/independent_n15_baseline_verify.json: K vectorized brute all16806 nonzero F7^5 codewords hitting_bad=0; rank5 (block diag rank4+rank1); D=153*3=459 by independently verified factors; weight_hist{0:1,3:4,4:4,5:8,6:12,7:28,8:46,9:48,10:72,11:74,12:66,13:64,14:28,15:4}. Independent additive Phase63 values: Rphi=.7115789432432664 (Rphi n12 .5590882802896169 +line .1524906629536505),R2=.4153175780676189,RJ=.33304577854128,Rfull−.06315346920155046,Ea4.793284846562088,target2.8225862049045234,Cfull.06332768170534314,HminusL1.470173176852261. Pod E w3 independent verify identity Rphi.7115789432432669,R2.41531757806761904,RJ.3330457785412775,Rfull−.06315346920154896,rank5,hitting16806bad0,D459,Z4.349988393135243,weight_hist (same as our additive hist);Pod E w1 verify baseline .7115789432432664;Pod E w5 baseline audit;Pod S w4 best baseline .7115789432432718;Pod S w1 seed .7115789432432709;Pod S w2 .7115789432392696 diff4e−12 evaluator rounding;all consistent.
- `comparison`: Baseline .7115789432432664 beats old n15 D141×line .7217439711627711 by .0101650279195; still above n12 D153v2 .559088 and n9 .429682791149; positive Rphi/R2; no Rphi≤0/no new lower in Phase65. No proof/Θ.

**Exact checks/outcomes:**
- K15_0 brute all16806 nonzero hitting_bad0,rank5;D459 factor product;weight_hist full;independent additive Rphi.7115789432432664,R2.415317578067619,RJ.33304577854128,Rfull−.0631534692015505
- Pod E w3 .7115789432432669/.41531757806761904/RJ.3330457785412775/Rfull−.06315346920154896;Pod S w4 .2432718;Pod S w2 .2392696 diff4e−12;all rounding
- beats old n15 .721743971163;still>n12 .559088/n9 .429682791149;positive;no≤0/no lower/no proof/Θ

**Verdict:** VALID HISTORICAL ADDITIVE BASELINE only; EARLY NO-LOWER CLAIM REFUTED/SUPERSEDED by later w1 anneal new record .7019461729036891 D539. Baseline rank5/hit16806bad0/D459/exact metrics remain valid factor reference, but is NOT current best (beaten by .009632770339577). No proof/Θ.
**Proof gaps:** baseline valid; early claim no lower superseded; finite products no global/all-n proof;noΘ
**Prior art:** n12 D153v2⊕line tensor product/additivity standard;internal Phase65
**Receipts:** outputs/independent_n15_baseline_verify.json; .../pod_e_entropy/members/c7-e-w3/outputs/01_verify_K15.json; .../pod_s_spectral/w4_independent_n15/outputs/01_n15_evolution.json

## P65-NEIGHBORHOODS-NO-IMPROVEMENT — VALID NEGATIVE for tested local neighborhoods only (450 edits/two-entry60/rows40/shears3/swaps105/order3151): none improved the additive baseline locally. SUPERSEDED by later w1 anneals multi-step new records .7092178782849,.7041730700918,.7019461729036891 D539; no local lower/no≤0/no proof/Θ.

**Pod:** Pod S w1/w2/w4, Pod E w1, Pod V + my audit  
**Claim:** All single edits/order swaps/anneal/shears/two-entry/row replacements around K15_0: classification/best/no lower.

**Checks:**
- `PodSw2`: Pod S w2 all single edits rankok450,hitting_tested270,seconds2.6; best edit[0,4,5] D459,Rphi.7115789432392696=baseline,R2.41531757806762615,RJ.3330457785413019; top10 all baseline value; two-entry random sampled60 rankok58,hitting22,seconds.2,best baseline tie D459; row replacements sampled40,hitting2,best row4 D587 Rphi.7661173781824995,R2.48285202759886126 higher; lower-left shear3 tests D589 Rphi.782889848211,R2.503988247438;.767756904625,R2.484958753516;.777701159364,R2.497378236103 all hittingTrue rank5 bad0 >baseline.
- `order`: Pod S w2 order search:105 swaps best Rphi baseline; anneal2500;unique evals3151,10.1s;bestRphi baseline identity .7115789432392696;bestR2 .21566451837609613 perm[1,0,9,3,4,6,12,8,13,11,2,10,7,14,5],Rphi.7773707223588455 positive;bestRJ .1561256212262947 perm[0,9,2,3,4,5,6,7,8,1,10,11,12,13,14],Rphi.802512744551; interleave maxdiff Rphi1.33e−15,R2.44e−16. Pod E w1 explore_landscape complete59.21s: all105 swaps below0 best baseline .7115789432432664 swap[2,8],best_R2 .21567466154580295;8 order SA restarts global baseline .7115789432432673; random200 subspaces rankfail0 hitting0 mean bad107.9 min68 (hitting rarity); no lower.
- `verdict`: VALID NEGATIVE: no single edit/order swap/anneal/shear/two-entry/row replacement yields lower Rphi; best ties baseline .7115789432432664–.2392696 rounding; best alternative R2 .215664518 positive but Rphi higher; no Rphi≤0/no lower/no negative R2.

**Exact checks/outcomes:**
- Pod S w2 single edits450 rankok450,hit270,sec2.6,best edit[0,4,5] baseline .7115789432392696,D459,R2.415317578067626;top10 baseline;two-entry60 sample rankok58 hit22 best baseline;row repl40 hit2 best.7661>
- order3151 evals10.1s swaps105+anneal2500 best Rphi baseline;bestR2.215664518376 perm positive,Rphi.777370722359;interleave diff1.33e−15
- Pod E w1 landscape59.21s swaps105 below0 baseline;orderSA8 baseline;random200 subspaces hitting0 meanbad107.9;lower-left shears D589 >.767;no lower/no≤0/no negativeR2

**Verdict:** VALID NEGATIVE for tested local neighborhoods only (450 edits/two-entry60/rows40/shears3/swaps105/order3151): none improved the additive baseline locally. SUPERSEDED by later w1 anneals multi-step new records .7092178782849,.7041730700918,.7019461729036891 D539; no local lower/no≤0/no proof/Θ.
**Proof gaps:** finite neighborhoods/samples;no global proof/all-n;noΘ
**Prior art:** n15 general rank5 search neighborhoods around D153v2⊕line;internal Phase65
**Receipts:** .../pod_s_spectral/w2_n15_orders_edits/outputs/02_summary.json; .../pod_e_entropy/members/c7-e-w1/outputs/explore_landscape.json

## P65-DEEP-SEARCH-NEGATIVE — REFUTED/SUPERSEDED as global no-lower claim: early-poll partial w1 anneal showed baseline, but continued w1 anneals found genuine lower .7092178782848841 D445 (state a),.7041730700917772 D563(state c),.7019461729036891 D539(state b). Earlier Phase65 headline 'no lower' was STALE. Completed finite w4 MITM594/Ew1 landscape remain valid for their budgets only; no proof/Θ.

**Pod:** Pod S w4/w1, Pod E w1/w2/w3/w5, Pod V + my audit  
**Claim:** Deep MITM evolution/anneal/general search coverage; any lower/exact candidate; stopping/claims.

**Checks:**
- `PodSw4`: Pod S w4 MITM evolution: tested_total594, valid_hitting_candidates594, unique_subspaces_orders? (see JSON), wall20.21s; best_Rphi .7115789432432718 at K same seed n15_new_D153_L3,D459,Rphi delta vs baseline +4.44e−15 pure rounding,below_baseline False,Rphi_le0 False; best_R2 .09453427537395331 at D513 seed n15_D171_L3,Rphi.7907494853486914 positive,RJ.02142950003,Rfull−.119452975898; other seed D171 etc; no lower.
- `PodSw1`: Pod S w1 anneal at poll: seeds baseline .7115789432432709,old .7217439711627711,D141orig .7263898065800012,D153old+L3 .7175072060060979,n9best+n6 .7265301954904926,n9best+2lines .7346641170564348; archive300; chains bestchain .822325758,.780907810,.761501177,.716854229,globalbest baseline .7115789432432709 at valid1041/69.92s; later logs b/c parallel; no lower; root S says partial anneal, record holds.
- `PodEw1`: Pod E w1 verify_baseline and explore_landscape complete59.21s: swaps105 baseline;8 order SA restarts baseline;200 random subspaces hitting0 meanbad107.9,minbad68; no lower.
- `PodEw2`: Pod E w2 verify_baseline and entropy_eval/fast_eval scripts; baseline verified .7115789432432664/R2.415317578067619; no lower candidate delivered at poll. w3 verify_K15 independent baseline; w5 baseline/candidate audit docs present, no lower; Pod E root at poll absent.
- `verdict`: VALID NEGATIVE/COVERAGE: no completed deep/local search finds genuine value below baseline .7115789432432664; all best difference≤4e−15 rounding or 4e−12 evaluator; no Rphi≤0/no lower candidate/proof/Θ. Finite stochastic search not global proof.

**Exact checks/outcomes:**
- Pod S w4 594 tested/valid594,20.21s;best baseline .7115789432432718 delta+4.44e−15 rounding,belowFalse;best_R2.09453427537395331 D513,Rphi.790749485349 positive;no lower
- Pod S w1 anneal chains bestchain .8223/.7809/.7615/.71685,globalbest baseline .7115789432432709;archive300;valid1041,69.9s;no lower;root says partial/record holds
- Pod E w1 landscape complete59.21s swaps/orderSA baseline,random200 subspaces hitting0 meanbad107.9;PodEw2/w3/w5 baseline verification no lower;no≤0/no new record/proof/Θ

**Verdict:** REFUTED/SUPERSEDED as global no-lower claim: early-poll partial w1 anneal showed baseline, but continued w1 anneals found genuine lower .7092178782848841 D445 (state a),.7041730700917772 D563(state c),.7019461729036891 D539(state b). Earlier Phase65 headline 'no lower' was STALE. Completed finite w4 MITM594/Ew1 landscape remain valid for their budgets only; no proof/Θ.
**Proof gaps:** earlier no-lower claim refuted by later anneals; stochastic search ongoing;no global minimum/all-n proof;noΘ
**Prior art:** general rank5 hitting n15 anneal/evolution/MITM search;internal Phase65
**Receipts:** .../pod_s_spectral/w4_independent_n15/outputs/01_n15_evolution.json; .../pod_s_spectral/w1_n15_anneal/outputs/anneal_n15.log; .../pod_e_entropy/members/c7-e-w1/outputs/explore_landscape.log

## P65-THEORY-STATUS — VALID THEORY for additive baseline tensor structure/Iq/b*, BUT STATUS 'no new lower, baseline best' REFUTED/SUPERSEDED by later w1 anneals: new record .7019461729036891 D539 (intermediates .7092178782849,.7041730700918) disproves earlier status. Finite searches no global/all-n proof/noΘ.

**Pod:** Pod S w3, Pod E w3, Pod V + my audit  
**Claim:** n15 tensor structure/order/Iq/b/* margin; new-record/proof/Θ status.

**Checks:**
- `theory`: K15_0 is direct sum n12 D153v2 rank4⊕line rank1 → rank5;D=D12*D3=153*3=459;hitting product;Rphi/R2/RJ/Rfull additive under contiguous block order .7115789432432664/.415317578067619/.33304577854128/−.0631534692015505. Pod S w3 structure: Z4.349988393135243,weight_hist{0:1,3:4,4:4,5:8,6:12,7:28,8:46,9:48,10:72,11:74,12:66,13:64,14:28,15:4},rank5,rankA12=4,rankB3=1,hitting16806bad0,column_nonzero_counts;Iq=15.166342108796,Iq/Rphi=21.313647;b* margin .610739894345;old D141×L3 Rphi.721743971163 beaten by.01016502792. Order interleave maxdiff1.33e−15; swaps/anneal no lower.
- `status`: No new lower n15 in Phase65; baseline remains best positive .7115789432432664; above n12 D153 .559088 and n9 .429682791149 absolute; no Rphi≤0; no counterexample/proof/Θ. Finite stochastic/local searches not global optimum/all-n proof;Rphi sole live positive relaxation all-n unproved;R2 positivity refuted Phase46/47;corridor unchanged.

**Exact checks/outcomes:**
- direct-sum rank5,D459,hitting product,additive metrics;Pod S w3 Z4.349988393135243,weight hist,rankA4/rankB1,hitting16806bad0,Iq15.166342108796,ratio21.313647,bstar margin.610739894345
- old n15 .721743971163 beaten .01016502792;no new lower;above n12 .559088/n9 .429682791149;positive;no≤0/no proof/Θ
- finite searches only;no global optimum/all-n;noΘ

**Verdict:** VALID THEORY for additive baseline tensor structure/Iq/b*, BUT STATUS 'no new lower, baseline best' REFUTED/SUPERSEDED by later w1 anneals: new record .7019461729036891 D539 (intermediates .7092178782849,.7041730700918) disproves earlier status. Finite searches no global/all-n proof/noΘ.
**Proof gaps:** status updated;new record stochastic anneal partial;no global/all-n proof;noΘ
**Prior art:** tensor direct-sum + n15 general rank5 search theory;internal Phase65
**Receipts:** .../pod_s_spectral/w3_n15_theory/outputs/01_n15_structure.json; .../pod_e_entropy/members/c7-e-w3/outputs/01_verify_K15.json

## P65-CARRIED-ALPHA — VALID CARRIED FINITE/STATE updated with new n15 record .7019461729036891 D539; supersedes earlier record; anneals ongoing; Rphi all-n unproved; no Θ proof/counterexample

**Pod:** carried Phase9/13 + my audit  
**Claim:** carried alpha(C7^4),alpha(Q_H²)=21,m4,theta,bounds,B1/B2,c_H; records.

**Checks:**
- `alpha`: alpha(C7^4) authority ONLY108<=alpha<=112 Lean114;NEVER108 upper;alpha(Q_H²)=21 exact Phase9;alpha(C7²)=10,alpha(C7³)=33;alpha(G')=20,no22-set;m4 exact state1123=15,1112=15,1113=15,0123=14,1122=14,0113=14,0012=10;0112∈{14,15};theta(Q)=5.216754752740535 open;theta-tightness open;Theta(Q)>=sqrt21;no all-n theta rate;noTheta(C7) bound;corridor unchanged3.258840745<=Theta<=3.317667207.
- `records`: n15 NEW RECORD .7019461729036891 rank5,D539 (state_b), supersedes additive baseline .7115789432432664,D459 and intermediate .7092178782848841 D445/.7041730700917772 D563; anneal ongoing→final state required. Other records n12 D153v2 .5590882802896169;n9C1 .429682791149 lower;n6 .296847404346;n3H .152490662954;n18 .855935684630974;n21 .988771071438747;n24 best n12²1.118176560579232;all positive. R2 positivity REFUTED Phase46/47 most-negative−.098152577054815 D149;Phase65 best_R2 alternative .09453427537 positive but Rphi.790749 higher. Rphi sole live positive relaxation unproved all-n. Phase54 finite g G n9C1 .40982594;Phase58 C1 log-cusp;Phase59 full n21 shear min1.011856>additive;Phase64 Iq/Rphi max D13321.6182587<22;weakTRMI1/8 bridge fails C≤8. H u1 Rphi.15249066,R2=RJ=Rfull.08125121;B2 valid minH+.04705074;K2/TK only R2;B1 P2 new min.1703205175864;c_H.027083737 stands;corrected mixture Rfull.403201620267,Rrep.502365052926,per-n.067200270>c_H;c_cap.01915 retracted;Rfull valid/not ordered R2;Q baseline w4 vertex.159996678354<p2.161684483225;p2 min sampled P2 RJ/B2;n2 identity≤1.55e−15;no Pod T.

**Exact checks/outcomes:**
- alphaC74 only[108,112]Lean114 never108 upper;alphaQH2=21;alphaC7²=10,alphaC7³=33;theta open
- n15 .7115789432432664 remains best;no lower;n12 .559088,n9 .429682791149,n18 .85593568,n21 .98877107,n24 1.11817656 positive;R2 positivity refuted;Rphi all-n unproved;noΘ/no Pod T

**Verdict:** VALID CARRIED FINITE/STATE updated with new n15 record .7019461729036891 D539; supersedes earlier record; anneals ongoing; Rphi all-n unproved; no Θ proof/counterexample
**Proof gaps:** no global n15 min/all-n proof;noΘ
**Prior art:** Phase9/13 alpha/entropy + Phase46-64
**Receipts:** .../phase9/pod_v_verify/c7-v-w5/README.md §7; .../PHASE64_SYNTHESIS.md

## P65-PRIOR-HYGIENE — PRIOR_ART/HYGIENE WITH ERRATUM: early no-lower claim REFUTED/superseded by later w1 lower records; new .7019461729036891 verified; anneals ongoing/final state required;no proof/Θ

**Pod:** c7-v-w5 prior/hygiene  
**Claim:** Prior art/novelty/hygiene/errata.

**Checks:**
- `prior`: Direct-sum tensor n15 baseline, MITM evolution/annealing/order SA, random rank5 hitting search standard;internal Phase65;no external prior hit.
- `hygiene`: ERRATUM: earlier Phase65 docs/claim 'NO new lower' were STALE—w1 continued anneals after cutoff found genuine lower .7092178782848841 D445,.7041730700917772 D563,.7019461729036891 D539; early baseline ties rounding only were local observations, not final state. New record independently full brute/MITM/trie audited by me/lead; sources own_n15_candidate_recheck.json,state_a/b/c,03_validate_best. Anneals still running incomplete at poll→final state required. Pod S root PHASE65_RESULTS at23:33:09 stale vs later states; w4/E w1 earlier finite results valid for budgets. No pycache from me;no npy;no Pod T;no proof/Θ.

**Exact checks/outcomes:**
- prior standard/internal;roots S present/E absent poll;no pycache;rounding4e−12/5e−15 flagged;bestR2 alternative positive/higherRphi;random200 hitting0;no lower/no proof/Θ

**Verdict:** PRIOR_ART/HYGIENE WITH ERRATUM: early no-lower claim REFUTED/superseded by later w1 lower records; new .7019461729036891 verified; anneals ongoing/final state required;no proof/Θ
**Proof gaps:** none
**Prior art:** carried
**Receipts:** outputs/prior_art_phase65.txt

## Summary JSON
```json
{
 "n_candidates": 7,
 "complete_proof_exists": false,
 "answer": "CORRECTED/ERRATUM: Phase65 early 'no lower' was STALE/REFUTED. GENUINE NEW LOWER n15 Rphi RECORD .7019461729036891,D539,rank5,pivots[0,1,2,4,5],hit16806bad0; saved state_b K [[1,0,0,3,0,0,3,6,0,1,0,4,0,2,5],[0,1,0,0,0,0,0,3,0,0,0,2,0,1,0],[0,0,1,0,0,0,6,2,2,5,0,6,0,3,0],[0,0,0,0,1,0,0,0,0,0,5,2,3,0,0],[0,0,0,0,0,1,2,0,0,3,0,0,0,0,0]],order0..14 identity. My independent full audit scripts/verify_new_n15_lower.py outputs/independent_new_n15_candidates.json: rank5,RREF pivots[0,1,2,4,5]; vectorized brute all16806 nonzero F7^5 codewords hitting_bad=0; independent MITM D=539; weight_hist{0:1,3:4,4:2,5:8,6:18,7:16,8:42,9:82,10:78,11:88,12:110,13:68,14:20,15:2}; Z4.349988393135242; Rphi=.701946172903686,R2=.4291714627587333,RJ=.3182126942523311,Rfull\u2212.18767988723644136,Ea5.026707944855289,target2.9600403388104226,Cfull.06251426854509569. Lead own recheck .7019461729036891,R2.42917146275873774,RJ.31821269425234355,Rfull\u2212.1876798872364409; Pod S w1 validate_best .7019461729036869,D539,rank5,bad0,hitting16806,Z4.349988393135243; my diff3.1e\u221215 rounding. NEW RECORD beats additive baseline .7115789432432664 by .009632770339577 (~1.354%); supersedes baseline and intermediates .7092178782848841 D445(state a, my .7092178782848748),.7041730700917772 D563(state c,my .7041730700917697),prior chain6step112 .7103198771689812 D451(my .710319877168974). Sequence .711578943243\u2192.710319877169\u2192.709217878285\u2192.704173070092\u2192.7019461729036891. STILL ABOVE n9 .429682791149 by .272263381755 and above n12 .559088 as absolute; positive Rphi/R2; R2.429171 positive not negative; no Rphi\u22640/no below n9/no counterexample/no proof/no \u0398. EARLY 'no lower/baseline remains best' claim REFUTED/STALE: w1 anneals continued after cutoff; at our final poll 23:36 all three states incomplete/running (a proposals22372 valid4021 unique3947 sec272.55 chain14 step650; b proposals12380 valid2787 unique2740 sec213.55 chain12 step520; c proposals12380 valid2629 unique2592 sec214.49 chain12 step520; complete False) best remains .701946173 in b; FINAL STATE REQUIRED and any later lower supersedes. Local neighborhoods/w4 MITM594/Ew1 random200 hitting0 remain valid for their finite budgets only. Anneals stochastic not global n15 min/all-n proof/no\u0398;Rphi sole live relaxation unproved;R2 positivity refuted Phase46/47;records n15 NEW .7019461729036891 D539;n12 .5590882802896169;n9 .429682791149 lower;n18 .855935684630974;n21 .988771071438747;n24 1.118176560579232;corridor unchanged;alpha(C7^4)=108 never upper;alpha(Q_H\u00b2)=21;theta open;no Pod T;no pycache from me.",
 "key_findings": [
  "ERRATUM: early Phase65 no-lower REFUTED; genuine new lower n15 Rphi .7019461729036891 D539 rank5 pivots[0,1,2,4,5], independent brute hit16806bad0/MITM D539/trie Rphi.701946172903686,R2.4291714627587333,RJ.3182126942523311,Rfull\u2212.18767988723644136,Ea5.026707944855289,target2.9600403388104226,Cfull.06251426854509569;w1/lead match3e\u221215",
  "new record beats additive .7115789432432664 by.009632770339577;intermediates valid superseded .710319877168974 D451,.7092178782848748 D445,.7041730700917697 D563; sequence decreasing to .701946",
  "still above n9 .429682791149 by.272263381755 and n12 .559088 as absolute; positive R2.429171 positive;no\u22640/no below n9",
  "anneals STILL RUNNING/incomplete at final poll23:36 (a valid4021 sec272.55;b valid2787 sec213.55;c valid2629 sec214.49); final state required, any further lower supersedes;early root/no-lower stale",
  "no proof/counterexample/\u0398;stochastic not global/all-n;Rphi sole live relaxation unproved;R2 positivity refuted;records updated n15 .7019461729036891;corridor unchanged;alpha(C7^4)=108 never upper;no Pod T;no pycache from me"
 ],
 "receipts": [
  "README.md",
  "submission.json",
  "submission.md",
  "outputs/prior_art_phase65.txt",
  "outputs/independent_n15_baseline_verify.json",
  "outputs/independent_new_n15_candidates.json",
  "scripts/verify_n15_baseline_hitting.py",
  "scripts/verify_new_n15_lower.py",
  "scripts/update_with_new_record.py"
 ]
}
```
