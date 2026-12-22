# c7-v-w5 Phase-61 submission — **MAJOR VALID NEW n12 Rφ RECORD `.5642481330892415`** via D153 coordinate-order permutation(s); R₂.33927419078881726, R_J.2557037819542396, Rfull−.1475734498964143; independently brute rank4/hitting_bad0/2400/full D153 both orders. Beats Phase60 D153 `.5650165430524434` by `.0007684099632` and old D141 `.5692533082091198` by `.0050051751198`; **still above n9 `.429682791149`**; positive Rφ/R₂, no Rφ≤0/no below n9. All66 swaps and all288 edits no improvement; new record needs multi-swap order. Other order searches reproduce same value (Pod E w2 second perm); finite no global/all-n proof/Θ; R₂ positivity refuted; α record

**No complete Θ(C7) proof; no Θ/H−L counterexample; R2 positivity refuted; Rφ positive tested but all-n unproved.** MAJOR VALID NEW n12 Rphi RECORD: coordinate-order permutation of D153 attains .5642481330892415, independently validated below Phase60 D153 baseline .5650165430524434 by .0007684099632 (~0.136%) and old D141 .5692533082091198 by .0050051751198 (~0.879%). Pod S w2 multistart permutation permS=[0,1,2,4,5,9,3,8,11,6,7,10] applied D[:,permS]/K[:,permS] to D153 base K RREF [[1,0,0,0,4,0,3,2,3,0,0,1],[0,1,0,0,2,0,3,1,6,2,0,4],[0,0,1,0,0,2,0,2,0,0,3,0],[0,0,0,1,0,0,5,0,3,0,0,0]] gives K_ordered rows (new coords) [[1,0,0,4,0,0,0,3,1,3,2,0],[0,1,0,2,0,2,0,6,4,3,1,0],[0,0,1,0,2,0,0,0,0,0,2,3],[0,0,0,0,0,0,1,3,0,5,0,0]]. Second independent order permE=[0,1,2,4,5,8,6,9,7,10,11,3] attains same exact value (Pod E w2 02_verify_new K_rref rows[[1,0,0,4,0,0,5,0,2,0,1,6],[0,1,0,2,0,0,0,2,1,0,4,5],[0,0,1,0,2,0,0,0,2,3,0,0],[0,0,0,0,0,1,4,0,0,0,0,5]]). My independent full audits scripts/verify_order_candidate.py outputs/independent_order_candidate.json and independent_order_candidate_PodEw2.json: BOTH rank_F7=4; all2400 nonzero F7^4 codewords brute hitting_bad=0; full box3^12 D153; Rphi=.5642481330892415,R2=.33927419078881726,RJ=.2557037819542396,Rfull−.14757344989641386. Pod S w2 reported Rphi .5642481330958686/R2 .33927419078882615/RJ .25570378195425425 diff Rphi6.63e−12 φ/evaluator rounding;Pod E w2 exact .5642481330892415/.3392741907888168/.2557037819542396;lead own .5642481330958686 agrees. STILL ABOVE n9 .429682791149 by .13456534194; positive Rphi/R2; no Rphi≤0/no below n9/no R2≤0. Single swaps all66: Pod S w2 best remains baseline .5650165430592486 identity, bestR2 .2194956745284884 perm[0,1,2,10,4,5,6,7,8,9,3,11] Rphi.5947637262065 positive; Pod E w2 final66 swaps min .5650165430524434 tie baseline swap[3,6],bestR2.219495674528479 positive. No single swap improves; new record requires multi-swap order. All288 single edits: Pod S w2 rankok288,hitting_tested105; Pod E w2/w4 total288 rankfail0 hitfail183 feasible105; best edits tie baseline .565016543052–.565023 (coarse φ high6.46e−6), no improvement/no Rphi≤0. Pod S w2 order search total_evals16337,unique perms16337,seconds29.9,budget; multistart found permS; best_R2 over orders .06668604284844148 at perm[2,10,4,7,0,9,5,3,6,11,1,8],Rphi.6818876320814118 positive. Pod E w2 independent SA10×180+hill restarts unique_orders2740,timing10.32s,best permE .5642481330892415,below_record True,any_Rphi_le0 False. Pod E w4 hill/SA coarse best .565023006 high6.46e−6; Pod S w4 evolution562 tested/549 unique best baseline within6.8e−12 genuine false; Pod S w1 snapshot baseline. Finite order searches not exhaustive S12/global proof; no all-n/noΘ/counterexample. New n12 record .5642481330892415;n9 .429682791149 lower;n15 .721743971163,n18 .859365582298,n21 absolute .998936099358. R2 positivity refuted Phase46/47;Rphi sole live relaxation all-n unproved;corridor unchanged;alpha(C7^4)=108 never upper;alpha(Q_H²)=21;theta open;no Pod T;no pycache from me.


## P61-NEW-ORDER-RECORD-VALID — VALID NEW n12 Rphi RECORD: D153 coordinate-order permutation(s) independently brute/rank/hitting/D verified; Rphi .5642481330892415,R2 .33927419078881726,RJ .2557037819542396; below D153 baseline .5650165430524434 by.0007684099632; still above n9 .429682791149; positive; no≤0/no below n9/noΘ

**Pod:** Pod S w2, Pod E w2, Pod V/lead, Pod V + my independent full audit  
**Claim:** NEW n12 Rphi record below Phase60 D153 baseline .5650165430524434 by coordinate order permutation of D153.

**Checks:**
- `candidate`: D153 base K RREF rows [[1,0,0,0,4,0,3,2,3,0,0,1],[0,1,0,0,2,0,3,1,6,2,0,4],[0,0,1,0,0,2,0,2,0,0,3,0],[0,0,0,1,0,0,5,0,3,0,0,0]]. Pod S w2 order_opt convention D[:,perm] equivalently K_ordered=K[:,perm], new column k=old perm[k]. Primary permS=[0,1,2,4,5,9,3,8,11,6,7,10]. K_ordered rows: [[1,0,0,4,0,0,0,3,1,3,2,0],[0,1,0,2,0,2,0,6,4,3,1,0],[0,0,1,0,2,0,0,0,0,0,2,3],[0,0,0,0,0,0,1,3,0,5,0,0]]. Second independent order permE=[0,1,2,4,5,8,6,9,7,10,11,3] attains same exact value (Pod E w2 02_verify_new K_rref rows[[1,0,0,4,0,0,5,0,2,0,1,6],[0,1,0,2,0,0,0,2,1,0,4,5],[0,0,1,0,2,0,0,0,2,3,0,0],[0,0,0,0,0,1,4,0,0,0,0,5]]).
- `independent`: My scripts/verify_order_candidate.py outputs/independent_order_candidate.json for permS and independent_order_candidate_PodEw2.json for permE. Both: rank_F7=4; all2400 nonzero F7^4 codewords brute hitting_bad=0; full box3^12 D153; Rphi=.5642481330892415,R2=.33927419078881726,RJ=.2557037819542396,Rfull=−.14757344989641386. Pod S w2 reported Rphi .5642481330958686/R2 .33927419078882615/RJ .25570378195425425 diff Rphi6.63e−12 evaluator rounding; Pod E w2 reported .5642481330892415/.3392741907888168/.2557037819542396 exact; lead own check .5642481330958686/.33927419078882615; all agree. Z/Ea/target/Cfull unchanged (D153 permutation): Z3.2418318034649185,Ea4.034708077850381,target2.3758887122106733,Cfull.10770974002124674.
- `comparison`: NEW VALID n12 Rphi low .5642481330892415 < Phase60 D153 baseline .5650165430524434 by .0007684099632 (~0.136% relative); < old D141 .5692533082091198 by .0050051751198 (~0.879%); STILL ABOVE n9 .429682791149 by .13456534194. Positive Rphi/R2; no Rphi≤0/no below n9/no R2≤0. Pure coordinate permutation/order optimization of D153; rank/hitting/D invariant.
- `scope`: VALID NEW n12 Rphi RECORD via two independent order perms; finite order search not global proof/all-n/Θ.

**Exact checks/outcomes:**
- permS primary K_ordered rows exact;permE second order same;independent rank4,brute hittingbad0/2400,D153 full box both
- independent Rphi .5642481330892415,R2 .33927419078881726,RJ .2557037819542396,Rfull−.14757344989641386 both perms;Pod S w2 diff6.63e−12 rounding;Pod E w2 exact;lead agrees
- beats Phase60 D153 baseline .5650165430524434 by.0007684099632 and old D141 .5692533082091198 by.0050051751198;above n9 .429682791149 by.134565342;positive/no≤0/no below n9/noΘ

**Verdict:** VALID NEW n12 Rphi RECORD: D153 coordinate-order permutation(s) independently brute/rank/hitting/D verified; Rphi .5642481330892415,R2 .33927419078881726,RJ .2557037819542396; below D153 baseline .5650165430524434 by.0007684099632; still above n9 .429682791149; positive; no≤0/no below n9/noΘ
**Proof gaps:** finite order search (16337 Pod S w2;2740 Pod E w2) not exhaustive S12/global; no all-n proof;noΘ
**Prior art:** coordinate order/permutation optimization of D153;internal Phase61
**Receipts:** .../pod_s_spectral/w2_order_opt/outputs/02_witness_verified.json; .../pod_e_entropy/members/c7-e-w2/outputs/02_verify_new.json; outputs/independent_order_candidate.json; outputs/independent_order_candidate_PodEw2.json

## P61-SWAPS-66-NO-IMPROVEMENT — VALID NEGATIVE: all66 single swaps no Rphi improvement; best remains baseline .5650165430524434 (or baseline tie), bestR2 positive .2195; no lower/≤0/negative R2

**Pod:** Pod S w2, Pod E w2/w4, Pod V + my audit  
**Claim:** All66 single coordinate swaps of D153 baseline; distribution/best; no lower than new order record/baseline?

**Checks:**
- `PodSw2`: All66 single swaps: evals66; best_Rphi .5650165430592486 perm identity (baseline), best_R2 .2194956745284884 perm[0,1,2,10,4,5,6,7,8,9,3,11] with Rphi .5947637262065144 (higher Rphi, positive). Greedy single best-improvement from identity steps0 Rphi baseline .5650165430592486; no single swap improves Rphi. Signflip col0 diff−4.44e−16 invariant.
- `PodEw2`: Pod E w2 final 01_d153_search: baseline correct .5650165430524434/.3432971489908172; all66 swaps count66,min_Rphi .5650165430524434 swap[3,6],order[0,1,2,6,4,5,3,7,8,9,10,11],D153,R2.3432971489908172 (tie baseline); min_R2 .21949567452847907 order[0,1,2,10,4,5,6,7,8,9,3,11],Rphi.5947637262020842 positive.
- `PodEw4`: Pod E w4 all66 swaps (coarse φ grid baseline .56502300602676 high by6.46e−6 vs exact): min Rphi .56502300602676 baseline; no lower; edit/SA same coarse baseline.
- `verdict`: VALID NEGATIVE: no single swap lowers Rphi below baseline .5650165430524434; all66 best remains baseline/identity (or baseline tie swap3,6); best R2 over swaps .2194956745 positive but Rphi higher .59476; no below new .564248 record/no Rphi≤0/no negative R2.

**Exact checks/outcomes:**
- Pod S w2 66 evals bestRphi baseline identity;bestR2.219495674528 positive at perm[2,10,4,7..];greedy steps0 no improve
- Pod E w2 final66 swaps min baseline .5650165430524434 tie swap[3,6],bestR2.2194956745 positive;w4 coarse min .565023006 high6.46e−6 no lower
- no single swap improves;no below .564248/no Rphi≤0/no negative R2

**Verdict:** VALID NEGATIVE: all66 single swaps no Rphi improvement; best remains baseline .5650165430524434 (or baseline tie), bestR2 positive .2195; no lower/≤0/negative R2
**Proof gaps:** single swaps only; multi-swap orders needed; finite;no global proof/Θ
**Prior art:** coordinate swap optimization/D153 order landscape;internal Phase61
**Receipts:** .../pod_s_spectral/w2_order_opt/outputs/01_search.json; .../pod_e_entropy/members/c7-e-w2/outputs/01_d153_search.json; .../pod_e_entropy/members/c7-e-w4/outputs/D153_search.json

## P61-EDITS-288-NO-IMPROVEMENT — VALID NEGATIVE: all288 edits classified rankfail0/hitfail183/feasible105; best edit ties baseline only; no edit improves/below new order record/no≤0

**Pod:** Pod S w2, Pod E w2/w4, Pod V + my audit  
**Claim:** All288 single-entry edits of D153 baseline: rank/hitting classification/feasible count/best values; no lower.

**Checks:**
- `counts`: Pod S w2 edits_base_order: rank_ok288,hitting_tested105,seconds.37; 288 raw=4×12×6 alternatives; rankfail0,hitfail183,feasible105. Pod E w4 edit_counts feasible105,rankfail0,hitfail183. Pod E w2 raw_counts total288,rank_fail0,hit_fail183,feasible105,unique_feasible105. All agree.
- `PodSw2`: best single edit [0,0,6] D153,Rphi .5650165430592482≈baseline,R2.34329714899082653,RJ.2573691867856249; top5 edits [0,0,6],[1,1,6] etc all baseline value .5650165430592482; edit_order_opt_top3 [0,0,6],[1,1,6],[2,2,6] baseline_Rphi .5650165430592482/best_swap same baseline/perm identity; no improvement below baseline/new order record.
- `PodEw4`: Pod E w4 edits105 feasible (coarse φ grid): best Rphi .56502300602676 high6.46e−6 vs exact, D153,R2.34329714899081676; no below baseline exact/coarse best .565023>new record; no negative Rphi. Pod E w2 final edits best edit [1,1,6],D153,Rphi.565016543052443,R2.3432971489908163=baseline; no improvement.
- `verdict`: VALID NEGATIVE: all288 raw classified rankfail0, hitfail183, feasible105; best feasible edit ties baseline .565016543052–.565023 depending φ evaluator; no edit below baseline or new order record .564248; no Rphi≤0/no negative R2 from feasible edits.

**Exact checks/outcomes:**
- counts288 raw,rankfail0,hitfail183,feasible105 (Pod S w2/Pod E w4/Pod E w2 agree)
- Pod S w2 best edit [0,0,6] D153 Rphi.565016543059≈baseline;top edits baseline;orderopt baseline;Pod E w4 coarse .565023006 high6.46e−6;Pod E w2 edit[1,1,6] baseline tie
- no edit below baseline/new record .564248;no Rphi≤0/no negative R2

**Verdict:** VALID NEGATIVE: all288 edits classified rankfail0/hitfail183/feasible105; best edit ties baseline only; no edit improves/below new order record/no≤0
**Proof gaps:** edits finite;coarse φ offsets flagged;no global proof/Θ
**Prior art:** single-entry edits/D153 trie order;internal Phase61
**Receipts:** .../pod_s_spectral/w2_order_opt/outputs/01_search.json; .../pod_e_entropy/members/c7-e-w2/outputs/01_d153_search.json; .../pod_e_entropy/members/c7-e-w4/outputs/D153_search.json

## P61-ORDER-SEARCH-COVERAGE — VALID ORDER-SEARCH COVERAGE: Pod S w2 multistart and Pod E w2 SA independently find same new record .5642481330892415 with distinct order perms; other searches no lower; finite budgets no global minimality/Θ proof

**Pod:** Pod S w2/w1/w4, Pod E w2/w4, Pod V + my audit  
**Claim:** Permutation hillclimb/SA/multi-start coverage/budgets, discovered new order record; other searches.

**Checks:**
- `PodSw2`: Pod S w2 order_opt final: total_evals16337,cache_unique_perms16337,seconds29.9; baseline .565016543059; all66 swaps best baseline; greedy single best steps0 baseline; multistart random permutations with swap hillclimb found best .5642481330958686 at permS[0,1,2,4,5,9,3,8,11,6,7,10],R2.33927419078882615,RJ.25570378195425425; multistart_Rphi_bests includes .5642481330958686 repeated, .5642634657076,.56504411799,.56506156 etc; best_R2 over orders .06668604284844148 at perm[2,10,4,7,0,9,5,3,6,11,1,8],Rphi.6818876320814118 positive; best_RJ .022767166016904206 same perm; annealing after search found no lower; seconds_total30.6; edits after order search baseline no lower.
- `PodEw2`: Pod E w2 independent SA10 runs×180 steps plus hillclimb baseline+random restarts: unique_orders_evaluated2740,timing10.32s; baseline .5650165430524434; all66 swaps min baseline tie; edits105 best baseline; SA best_Rphi .5642481330892415 order permE[0,1,2,4,5,8,6,9,7,10,11,3],D153,R2.3392741907888168,RJ.2557037819542396; below_record True;any_Rphi_le_0 False. Two distinct permutations permS/permE attain same exact Rphi .5642481330892415—independent corroboration.
- `others`: Pod S w4 evolution D153: tested562/549 unique,wall28.3s; best_Rphi .5650165430524434 equals baseline (difference−6.8e−12 rounding),genuine_below_D153_record False; best_R2 −.0918590784753 at D173,Rphi.626351 positive (negative R2 not new most-negative; prior−.0981526). Pod S w1 anneal snapshot valid_evaluated4685,best .5650165430524496 baseline no lower at poll. Pod E w4 hill/SA1210 trials coarse best .565023006 high vs exact,no lower.
- `verdict`: VALID COVERAGE: Pod S w2 multi-start swap hillclimb found new order record; Pod E w2 independent SA reproduces same value with different perm; no other search lower; stochastic finite budgets (16337 orders;2740 orders;562 tested) not exhaustive S12/global proof.

**Exact checks/outcomes:**
- Pod S w2 total16337 unique perms29.9s;66 swaps baseline,greedy steps0;multistart best .5642481330958686 permS;bestR2 order .066686 positive perm;edits baseline
- Pod E w2 SA10×180 unique orders2740,10.32s;best .5642481330892415 permE distinct;below True/any≤0 False;two perms same value corroborate
- Pod S w4 562/549 best baseline diff−6.8e−12 genuine False;Pod S w1 4685 valid baseline;Pod E w4 coarse .565023 high;no lower candidate;finite not exhaustive/global/noΘ

**Verdict:** VALID ORDER-SEARCH COVERAGE: Pod S w2 multistart and Pod E w2 SA independently find same new record .5642481330892415 with distinct order perms; other searches no lower; finite budgets no global minimality/Θ proof
**Proof gaps:** finite search;not exhaustive S12;no global proof/all-n;noΘ
**Prior art:** permutation hillclimb/SA multi-start;internal Phase61
**Receipts:** .../pod_s_spectral/w2_order_opt/outputs/01_search.json; .../pod_e_entropy/members/c7-e-w2/outputs/01_d153_search.json; .../pod_s_spectral/w4_independent_search_D153/outputs/01_evolution_D153.json

## P61-THEORY-STATUS — VALID THEORY/STATUS: order dependence/invariance correct; new valid n12 record .5642481330892415 but global minimum unproved; no Θ counterexample/proof

**Pod:** Pod S w3, Pod E w3, Pod V + my audit  
**Claim:** Coordinate permutation invariance/order landscape; new record comparison/proof/Θ status.

**Checks:**
- `theory`: D153 rowspace K rank4; coordinate permutation changes column order/prefix trie, preserves rank4/hitting all2400/D size153,weights,Z,Ea,target,Cfull,Rfull;Rphi,R2,RJ order-dependent. New order record .5642481330892415 from nonlocal multi-swap permutation (single swaps none improve); two distinct permutations attain same value. Rphi=.5642481330892415 positive;R2=.33927419078881726 positive;still above n9 .429682791149 by .13456534; below Phase60 D153 baseline .5650165430524434 by .00076840996; below old D141 .5692533082091198 by .00500517512. No Rphi≤0/no below n9/no negative R2 at candidate. Global permutation minimum unproved; no exhaustive S12; no all-n proof/counterexample/Θ.
- `records`: n12 NEW Rphi .5642481330892415; n9 .429682791149; n6 .296847404346;n3H .152490662954;n15 .721743971163;n18 .859365582298;n21 .998936099358;all positive. Rphi sole live relaxation unproved all-n;R2 positivity refuted Phase46/47.
- `scope`: valid theory/status; no proof/Θ.

**Exact checks/outcomes:**
- coordinate perm preserves rank/hitting/D/weights/Z/Ea/target/Cfull/Rfull, changes prefix order Rphi/R2/RJ;new record from multi-swap perm;two perms same value
- new record .5642481330892415>n9 .429682791149;below D153 baseline .5650165430524434 and old D141 .5692533082091198;positive R2.339274/no≤0/no below n9
- global permutation minimum unproved;no exhaustive S12/all-n/Θ;records listed

**Verdict:** VALID THEORY/STATUS: order dependence/invariance correct; new valid n12 record .5642481330892415 but global minimum unproved; no Θ counterexample/proof
**Proof gaps:** finite order search;no global minimum proof;no all-n;noΘ
**Prior art:** coordinate permutation/trie order optimization standard;internal Phase61
**Receipts:** .../pod_s_spectral/w3_D153_structure/outputs/01_d153_structure.json; .../pod_e_entropy/members/c7-e-w3/outputs/01_D153_theory.json

## P61-CARRIED-ALPHA — VALID CARRIED FINITE/STATE; n12 order record improved; Rphi unproved positivity; no Θ proof/counterexample

**Pod:** carried Phase9/13 + my audit  
**Claim:** carried alpha(C7^4),alpha(Q_H²)=21,m4,theta,bounds,B1/B2,c_H; records updated.

**Checks:**
- `alpha`: alpha(C7^4) authority ONLY108<=alpha<=112 Lean114;NEVER108 upper;alpha(Q_H²)=21 exact Phase9;alpha(C7²)=10,alpha(C7³)=33;alpha(G')=20,no22-set;m4 exact state1123=15,1112=15,1113=15,0123=14,1122=14,0113=14,0012=10;0112∈{14,15};theta(Q)=5.216754752740535 open;theta-tightness open;Theta(Q)>=sqrt21;no all-n theta rate;noTheta(C7) bound;corridor unchanged3.258840745<=Theta<=3.317667207.
- `records`: NEW n12 Rphi record .5642481330892415 D153 order permutation,R2.33927419078881726,RJ.2557037819542396,Rfull−.14757344989641386;supersedes Phase60 D153 baseline .5650165430524434 and old D141 .5692533082091198. n9 .429682791149 lower;n6 .296847404346;n3H .152490662954;n15 .721743971163;n18 .859365582298;n21 absolute .9989360993582488 additive D141opt⊕n9C1;all positive. R2 positivity REFUTED Phase46/47 most-negative−.098152577054815 D149;candidate R2 positive. Phase54 finite G n9C1 .40982594< Rphi;Phase58 C1 negative curvature no lower;Phase59 full n21 shear min1.011856>additive. Rphi sole live positive relaxation unproved all-n. H u1 Rphi.15249066,R2=RJ=Rfull.08125121;B2 valid minH+.04705074;K2/TK only R2;B1 P2 new min.1703205175864;c_H.027083737 stands;corrected mixture Rfull.403201620267,Rrep.502365052926,per-n.067200270>c_H;c_cap.01915 retracted;Rfull valid/not ordered R2;Q baseline w4 vertex.159996678354<p2.161684483225;p2 min sampled P2 RJ/B2;n2 identity≤1.55e−15;no Pod T.

**Exact checks/outcomes:**
- alphaC74 only[108,112]Lean114 never108 upper;alphaQH2=21;alphaC7²=10,alphaC7³=33;theta open
- NEW n12 .5642481330892415;n9 .429682791149 lower;n15 .721743971163,n18 .859365582298,n21 .998936099358;positive;R2 positivity refuted;Rphi all-n unproved;noΘ/no Pod T

**Verdict:** VALID CARRIED FINITE/STATE; n12 order record improved; Rphi unproved positivity; no Θ proof/counterexample
**Proof gaps:** no global permutation/n12 min/all-n proof;noΘ
**Prior art:** Phase9/13 alpha/entropy + Phase46-60
**Receipts:** .../phase9/pod_v_verify/c7-v-w5/README.md §7; .../PHASE60_SYNTHESIS.md

## P61-PRIOR-HYGIENE — PRIOR_ART/HYGIENE

**Pod:** c7-v-w5 prior/hygiene  
**Claim:** Prior art/novelty/hygiene/errata.

**Checks:**
- `prior`: Coordinate permutation/order landscape of trie entropy, swap/insertion hillclimb+SA, single-edit neighborhoods standard;internal Phase61;no external prior hit.
- `hygiene`: Roots absent our poll;no pycache phase61 poll;no npy from me;no Pod T. NEW order record independently validated: Pod S w2 witness .5642481330958686 (exact our .5642481330892415 diff6.63e−12 φ/evaluator rounding;R2/RJ/Rfull match),Pod E w2 independent SA exact .5642481330892415 with distinct permE,lead own check .5642481330958686. Pod E w2 initial mid-write partial output showed huge 2.5 values but final 01_d153_search.json corrected: baseline correct,swaps min baseline tie [3,6],edits baseline,SA best new record,below_record True;not a bug in final;only final read. Pod E w4 coarse φ-grid baseline .565023006 high by6.46e−6 flagged;Pod S w4 best baseline within6.8e−12 genuine_below False;Pod S w1 snapshot baseline;no lower candidate. Single swaps none improve; all288 edits rankfail0/hitfail183/feasible105 best baseline tie;new record requires multi-swap nonlocal permutation;two distinct perms same exact value. Finite search not global S12 proof;no all-n/noΘ.

**Exact checks/outcomes:**
- prior standard/internal;roots absent;no pycache;New order record validated by our full audit+Pod E w2+lead;Pod S w2 diff6.63e−12 rounding;Pod E w2 early partial huge values discarded, final corrected;w4 coarse high6.46e−6 flagged
- no lower;no Rphi≤0/no below n9/no proof/Θ

**Verdict:** PRIOR_ART/HYGIENE
**Proof gaps:** none
**Prior art:** carried
**Receipts:** outputs/prior_art_phase61.txt

## Summary JSON
```json
{
 "n_candidates": 7,
 "complete_proof_exists": false,
 "answer": "MAJOR VALID NEW n12 Rphi RECORD: coordinate-order permutation of D153 attains .5642481330892415, independently validated below Phase60 D153 baseline .5650165430524434 by .0007684099632 (~0.136%) and old D141 .5692533082091198 by .0050051751198 (~0.879%). Pod S w2 multistart permutation permS=[0,1,2,4,5,9,3,8,11,6,7,10] applied D[:,permS]/K[:,permS] to D153 base K RREF [[1,0,0,0,4,0,3,2,3,0,0,1],[0,1,0,0,2,0,3,1,6,2,0,4],[0,0,1,0,0,2,0,2,0,0,3,0],[0,0,0,1,0,0,5,0,3,0,0,0]] gives K_ordered rows (new coords) [[1,0,0,4,0,0,0,3,1,3,2,0],[0,1,0,2,0,2,0,6,4,3,1,0],[0,0,1,0,2,0,0,0,0,0,2,3],[0,0,0,0,0,0,1,3,0,5,0,0]]. Second independent order permE=[0,1,2,4,5,8,6,9,7,10,11,3] attains same exact value (Pod E w2 02_verify_new K_rref rows[[1,0,0,4,0,0,5,0,2,0,1,6],[0,1,0,2,0,0,0,2,1,0,4,5],[0,0,1,0,2,0,0,0,2,3,0,0],[0,0,0,0,0,1,4,0,0,0,0,5]]). My independent full audits scripts/verify_order_candidate.py outputs/independent_order_candidate.json and independent_order_candidate_PodEw2.json: BOTH rank_F7=4; all2400 nonzero F7^4 codewords brute hitting_bad=0; full box3^12 D153; Rphi=.5642481330892415,R2=.33927419078881726,RJ=.2557037819542396,Rfull\u2212.14757344989641386. Pod S w2 reported Rphi .5642481330958686/R2 .33927419078882615/RJ .25570378195425425 diff Rphi6.63e\u221212 \u03c6/evaluator rounding;Pod E w2 exact .5642481330892415/.3392741907888168/.2557037819542396;lead own .5642481330958686 agrees. STILL ABOVE n9 .429682791149 by .13456534194; positive Rphi/R2; no Rphi\u22640/no below n9/no R2\u22640. Single swaps all66: Pod S w2 best remains baseline .5650165430592486 identity, bestR2 .2194956745284884 perm[0,1,2,10,4,5,6,7,8,9,3,11] Rphi.5947637262065 positive; Pod E w2 final66 swaps min .5650165430524434 tie baseline swap[3,6],bestR2.219495674528479 positive. No single swap improves; new record requires multi-swap order. All288 single edits: Pod S w2 rankok288,hitting_tested105; Pod E w2/w4 total288 rankfail0 hitfail183 feasible105; best edits tie baseline .565016543052\u2013.565023 (coarse \u03c6 high6.46e\u22126), no improvement/no Rphi\u22640. Pod S w2 order search total_evals16337,unique perms16337,seconds29.9,budget; multistart found permS; best_R2 over orders .06668604284844148 at perm[2,10,4,7,0,9,5,3,6,11,1,8],Rphi.6818876320814118 positive. Pod E w2 independent SA10\u00d7180+hill restarts unique_orders2740,timing10.32s,best permE .5642481330892415,below_record True,any_Rphi_le0 False. Pod E w4 hill/SA coarse best .565023006 high6.46e\u22126; Pod S w4 evolution562 tested/549 unique best baseline within6.8e\u221212 genuine false; Pod S w1 snapshot baseline. Finite order searches not exhaustive S12/global proof; no all-n/no\u0398/counterexample. New n12 record .5642481330892415;n9 .429682791149 lower;n15 .721743971163,n18 .859365582298,n21 absolute .998936099358. R2 positivity refuted Phase46/47;Rphi sole live relaxation all-n unproved;corridor unchanged;alpha(C7^4)=108 never upper;alpha(Q_H\u00b2)=21;theta open;no Pod T;no pycache from me.",
 "key_findings": [
  "NEW VALID n12 order record .5642481330892415 via permS and second permE; rank4/brute hittingbad0/2400/full D153 both; R2 .33927419078881726,RJ .2557037819542396,Rfull\u2212.14757344989641386;Pod S w2 diff6.63e\u221212 rounding,Pod E w2 exact,lead agrees",
  "beats Phase60 D153 .5650165430524434 by.0007684099632 and old D141 .5692533082091198 by.0050051751198;still above n9 .429682791149 by.134565342;positive Rphi/R2;no\u22640/no below n9/no negative R2",
  "all66 single swaps no improvement: Pod S w2 best baseline identity,bestR2 positive .2194956745;Pod E w2 final tie baseline swap[3,6];all288 edits rankfail0,hitfail183,feasible105,best baseline tie only",
  "Pod S w2 order search16337 unique perms29.9s multistart;Pod E w2 independent SA2740 unique orders10.32s same exact record distinct permE;Pod E w4 coarse .565023006 high6.46e\u22126;Pod S w4 562/549 best baseline rounding;no lower",
  "finite order search not exhaustive S12/global proof;no all-n/no\u0398;records n12 .5642481330892415,n9 .429682791149,n15 .721743971163,n18 .859365582298,n21 .998936099358;Rphi sole live relaxation unproved;R2 positivity refuted;alpha(C7^4)=108 never upper;no Pod T;no pycache from me"
 ],
 "receipts": [
  "README.md",
  "submission.json",
  "submission.md",
  "outputs/prior_art_phase61.txt",
  "outputs/independent_order_candidate.json",
  "outputs/independent_order_candidate_PodEw2.json",
  "scripts/verify_order_candidate.py"
 ]
}
```
