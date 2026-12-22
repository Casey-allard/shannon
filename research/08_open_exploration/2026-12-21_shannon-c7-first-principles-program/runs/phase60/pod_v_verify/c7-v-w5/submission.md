# c7-v-w5 Phase-60 submission — **MAJOR VALID NEW n12 Rφ RECORD `.5650165430524434`** (general rank4 hitting K, RREF rows below, D153, R₂.34329714899081676, R_J.25736918678560894, Rfull−.1475734498964143). Independently brute-validated rank4/hitting_bad0/2400/full3¹² D153; beats old D141 `.5692533082091198` by `.0042367651567` (~0.744%); **still above n9 `.429682791149`**; positive Rφ/R₂, no Rφ≤0/no below n9. Other searches no lower; stochastic finite no global minimality/all-n proof/Θ; R₂ positivity refuted; α record

**No complete Θ(C7) proof; no Θ/H−L counterexample; R2 positivity refuted; Rφ positive tested but all-n unproved.** MAJOR VALID NEW n12 Rphi RECORD: general rank4 hitting K candidate D153 independently validated below old D141 record .5692533082091198. K rows RREF order0..11: [[1,0,0,0,4,0,3,2,3,0,0,1],[0,1,0,0,2,0,3,1,6,2,0,4],[0,0,1,0,0,2,0,2,0,0,3,0],[0,0,0,1,0,0,5,0,3,0,0,0]]. Independent full brute validation: rank_F7=4,pivots0,1,2,3; all2400 nonzero F7^4 codewords hitting bad0; full box3^12 D=153; weight_hist{0:1,3:2,4:4,5:8,6:8,7:18,8:34,9:34,10:26,11:16,12:2}; Z3.2418318034649185,Ea4.034708077850381,target2.3758887122106733,Cfull.10770974002124674; EC[.556706433843101,.5918465348337797,.5416174782452955,.9248320761911814,.5479046517551006,.7945015207451233,1,1,1,1,1,1]; independent Rphi=.5650165430524434,R2=.34329714899081676,RJ=.25736918678560894,Rfull−.1475734498964143. Pod S w2 reports Rphi.5650165430592486 (diff6.8e−12 evaluator rounding),R2.34329714899082653/RJ.25736918678560894/Rfull−.1475734498964143;Pod S w5 .5650165430524439;Pod V w4 .5650165430524434;lead .5650165430592486 agree. NEW RECORD .5650165430524434 beats old n12 .5692533082091198 by .0042367651567 (~0.744%); STILL ABOVE n9 .429682791149 by .135333751903 and n6/n3; positive Rphi/R2; no Rphi≤0/no below n9/no R2≤0. General rank4 hitting K not shear; found Pod S w2 anneal_mut evals11973 distinct11973, perms3500, random hits3,52.4s,budget78; intermediate .565061569590974,.565031875670976 superseded by final, intermediate K not archived. Other workers found no lower: Pod S w1 best .5692533082091233;Pod S w4 452/438 best .5692533082091193 genuine_below false,best_R2.000564545970349 positive;Pod E w1 best .5692533082081185,71gens1108 unique;Pod E w2 best .5692533082091193 below False;Pod E w4 coarse best .569258290646327 high by5e−6;Pod E root stale 'no new best' relative Pod S w2;Pod E w5 missed w2;Pod S root/w5 and lead updated new record. Stochastic searches finite—no global n12 minimality proof/all-n proof/Θ proof/counterexample; Rphi sole live relaxation all-n unproved; R2 positivity refuted Phase46/47; corridor unchanged;alpha(C7^4)=108 never upper;alpha(Q_H²)=21;theta open;no Pod T;no pycache from me.


## P60-NEW-N12-RECORD-VALID — VALID NEW n12 Rphi RECORD: general rank4 K RREF, hitting bad0/2400, D153, independent Rphi .5650165430524434,R2 .34329714899081676; beats old .5692533082091198 by .0042367651567; still above n9 .429682791149; no≤0/no proof/Θ

**Pod:** Pod S w2, Pod S w5, Pod V w4/lead, Pod V + my independent full audit  
**Claim:** NEW n12 Rphi record below old D141 .5692533082091198: general rank4 hitting K candidate D153.

**Checks:**
- `K`: Pod S w2 outputs/01_search.json best_Rphi, derivation anneal_mut; K rows RREF in coordinate order0..11: [[1,0,0,0,4,0,3,2,3,0,0,1],[0,1,0,0,2,0,3,1,6,2,0,4],[0,0,1,0,0,2,0,2,0,0,3,0],[0,0,0,1,0,0,5,0,3,0,0,0]].
- `independent`: My scripts/verify_n12_candidate.py outputs/independent_new_n12_candidate.json: rank_F7=4,pivots cols0,1,2,3; brute all2400 nonzero F7^4 codewords hitting bad=0; full box3^12 enumeration D153; weight_hist{0:1,3:2,4:4,5:8,6:8,7:18,8:34,9:34,10:26,11:16,12:2}; Z3.2418318034649185,Ea4.034708077850381,target2.3758887122106733,Cfull.10770974002124674. EC[.556706433843101,.5918465348337797,.5416174782452955,.9248320761911814,.5479046517551006,.7945015207451233,1,1,1,1,1,1]. Rphi=.5650165430524434 (Pod S .5650165430592486/.5650165430592464 diff~6.8e−12 evaluator rounding; Pod S w5 .5650165430524439; Pod V w4 .5650165430524434; lead .5650165430592486), R2=.34329714899081676 (Pod S .3432971489908172/.34329714899082653), RJ=.25736918678560894,Rfull=−.1475734498964143; independent Eneg/Ephi EC entries and weight hist match Pod S witness.
- `comparison`: NEW VALID n12 Rphi low .5650165430524434 < old D141 record .5692533082091198 by .004236765156676 (~0.744%); STILL ABOVE n9 .429682791149 by .135333751903; positive Rphi/R2; no Rphi≤0/no below n9/no Θ. General rank4 hitting K (not shear/extension); annnealing mutation found it. Intermediate w2 values .565061569590974,.565031875670976 were superseded by final .565016543059; intermediate K not archived, only final validated.
- `scope`: VALID NEW n12 Rphi RECORD; finite candidate only; no global min/all-n proof/Θ.

**Exact checks/outcomes:**
- K rows above;independent rank4,pivots0,1,2,3,hitting_bad0/2400,D153 full box;hist{0:1,3:2,4:4,5:8,6:8,7:18,8:34,9:34,10:26,11:16,12:2}
- independent Rphi .5650165430524434,R2 .34329714899081676,RJ .25736918678560894,Rfull−.1475734498964143;Pod S/lead/w5 agree within6.8e−12
- below old .5692533082091198 by.004236765157 (~0.744%);above n9 .429682791149 by.135333752;positive;no≤0/no below n9/noΘ

**Verdict:** VALID NEW n12 Rphi RECORD: general rank4 K RREF, hitting bad0/2400, D153, independent Rphi .5650165430524434,R2 .34329714899081676; beats old .5692533082091198 by .0042367651567; still above n9 .429682791149; no≤0/no proof/Θ
**Proof gaps:** single finite candidate; no global/exhaustive proof; no all-n;noΘ
**Prior art:** general RREF/evolutionary n12 search/new record;internal Phase60
**Receipts:** .../pod_s_spectral/w2_global_random/outputs/01_search.json; .../pod_s_spectral/w2_global_random/outputs/02_witness_verified.json; outputs/independent_new_n12_candidate.json

## P60-SEARCH-COVERAGE-AUDIT — VALID SEARCH COVERAGE: only w2 final candidate below old record; all other searches tie/above old record or coarse; no second lower candidate; finite stochastic coverage no global minimality proof/Θ

**Pod:** Pod S w2/w1/w4, Pod E w1/w2/w4, Pod V + my audit  
**Claim:** Search budgets/coverage and intermediate candidates; only final candidate lower; no other lower.

**Checks:**
- `PodSw2`: Pod S w2 global random/evolutionary: evals_valid_hitting11973, distinct_hitting_subspaces11973, perms_evaluated3500, random_anneal_hitting_hits3, budget78, seconds52.4, anneal reps3 on seeds D141,Kstar2,D149,D171,K6r2. Log NEW BEST .565061569590974 then .565031875670976 D153 evals3955 superseded by final .5650165430592486 D153,R2.34329714899082653 evals11973. Final K/Rhovfa validated independent; intermediate K not archived. best_R2 global seen .02766333635717766,D? candidate K rows [[1,0,3,6,0,5,6,0,6,4,6,4],[0,1,5,5,0,4,2,0,6,4,3,4],[0,0,0,0,1,0,0,0,2,0,3,6],[0,0,0,0,0,0,0,1,4,4,2,5]],Rphi.626078431842251 positive—not Rphi record.
- `other workers`: Pod S w1 evolutionary: proposals60075,valid_evaluated29986,unique_valid13385,seconds15.64,12000 iters; best D141 Rphi.5692533082091233,R2.34158923568117094 no lower. Pod S w4 452 tested/438 unique, wall18.51s; best Rphi.5692533082091193 diff−4.4e−16 rounding noise genuine_below false; best_R2 .0005645459703491618,D171,Rphi.5987458024 positive (not global R2 min; R2 positivity already refuted negative R2 elsewhere); no Rphi≤0. Pod E w1 71 generations,1108 unique exact evals,209787 bad calls,repairs1792 successes91, elapsed~81.75s? best D141 rows Rphi.5692533082081185,R2.341589235681164 no lower. Pod E w2 evo best .5692533082091193 below_record False,any_Rphi_le0 False,best_R2−.09165432488816005 D171 known witness positive Rphi.631184; no new Rphi. Pod E w4 completion evals1559? best evo .569258290646327 at D141 (high by5e−6 due coarse φ-grid), best_R2 .0005645? root says1559 evals; no below. Pod S w5 and lead recheck new record; Pod E w5 report only D141 baseline/claims (w2 missing at audit run), Pod E root stale 'no new best' relative Pod S w2—flag.
- `verdict`: VALID COVERAGE AUDIT: multiple stochastic searches; only Pod S w2 final candidate validates below old record; all others best ≥old record/tie roundoff or coarse; no second lower candidate; stochastic finite budget cannot prove global minimality; noΘ.

**Exact checks/outcomes:**
- Pod S w2 11973 valid/distinct,3500 perms,3 random hits,52.4s;intermediate .56506157,.56503188 superseded by final .565016543;final validated;best_R2.027663 positive
- PodS w1 60075 proposals/29986 valid/13385 unique best .5692533082091233;w4 452/438 best .5692533082091193 tie roundoff, genuine false,bestR2.0005645 positive;PodE w1 1108 unique/71 gens best .5692533082081185;w2 no below;w4 coarse .569258291
- only w2 final lower;Pod E root/w5 stale no w2;stochastic cannot prove global min;no second lower/noΘ

**Verdict:** VALID SEARCH COVERAGE: only w2 final candidate below old record; all other searches tie/above old record or coarse; no second lower candidate; finite stochastic coverage no global minimality proof/Θ
**Proof gaps:** finite sampled budgets;no exhaustive rank4 K/global proof;intermediate K unavailable;no all-n;noΘ
**Prior art:** general RREF evolutionary/annealing n12 search;internal Phase60
**Receipts:** .../pod_s_spectral/w2_global_random/outputs/run.log; .../pod_s_spectral/w1_evolutionary/outputs/01_evolution_state.json; .../pod_e_entropy/members/c7-e-w1/outputs/n12_evolution.json; .../pod_e_entropy/members/c7-e-w2/outputs/01_evo_search.json

## P60-THEORY-STATUS — VALID THEORY/STATUS: RREF/GL4 invariance and order dependence correct; new n12 record valid but global minimality unproved; no Θ counterexample/proof

**Pod:** Pod E w3, Pod S w3/w5, Pod V + my audit  
**Claim:** GL4/RREF/order invariance, search geometry, new record comparison; theorem/counterexample/Θ status.

**Checks:**
- `theory`: Rank4 K row space Kspace size7^4=2401; RREF canonical rowspace; GL4 row ops/row basis don't change rowspace/hitting/Rphi; coordinate column permutation changes order and can change Rphi/R2/RJ while D multiset/Z/Ea/target invariant; Rphi from prefix projections of rowspace coordinate order. General rank4 hitting K spaces huge; evolutionary/annealing explores non-shear spaces; D153 candidate has RREF pivots0,1,2,3; D weight hist etc; new record is genuine general-space improvement over old D141 optimized order by .004236765 (~0.744%), not proven optimum.
- `status`: NEW n12 Rphi record .5650165430524434; still above n9 .429682791149 and n6 .296847404346/n3H .152490662954; n18 .859365582298,n21 .998936099358; all positive; no Rphi≤0/no below n9/no R2≤0 for new candidate (R2.3433 positive). Global n12 minimality unproved; finite stochastic search; no counterexample to Θ; no proof; corridor unchanged. Rphi sole live positive relaxation unproved all-n; R2 positivity refuted Phase46/47.
- `scope`: theory valid; no global optimality/all-n/Θ claim.

**Exact checks/outcomes:**
- GL4/RREF rowspace invariant;coordinate permutation order-dependent;general rank4 hitspace search;D153 RREF pivots0,1,2,3
- new record .5650165430524434>n9 .429682791149/n6;positive R2.3433;no Rphi≤0/no below n9;no global minimality proof/counterexample/Θ

**Verdict:** VALID THEORY/STATUS: RREF/GL4 invariance and order dependence correct; new n12 record valid but global minimality unproved; no Θ counterexample/proof
**Proof gaps:** finite search only;no exhaustive rank4 classification;no all-n positivity;noΘ
**Prior art:** RREF/GL4/entropy trie standard;internal Phase60
**Receipts:** .../pod_e_entropy/members/c7-e-w3/outputs/01_search_theory.json; .../pod_s_spectral/w3_search_theory/outputs/01_search_theory.json

## P60-CARRIED-ALPHA — VALID CARRIED FINITE/STATE; n12 record improved; Rphi unproved positivity; no Θ proof/counterexample

**Pod:** carried Phase9/13 + my audit  
**Claim:** carried alpha(C7^4),alpha(Q_H²)=21,m4,theta,bounds,B1/B2,c_H; records updated.

**Checks:**
- `alpha`: alpha(C7^4) authority ONLY108<=alpha<=112 Lean114;NEVER108 upper;alpha(Q_H²)=21 exact Phase9;alpha(C7²)=10,alpha(C7³)=33;alpha(G')=20,no22-set;m4 exact state1123=15,1112=15,1113=15,0123=14,1122=14,0113=14,0012=10;0112∈{14,15};theta(Q)=5.216754752740535 open;theta-tightness open;Theta(Q)>=sqrt21;no all-n theta rate;noTheta(C7) bound;corridor unchanged3.258840745<=Theta<=3.317667207.
- `records`: NEW n12 Rphi record .5650165430524434 D153,R2.34329714899081676,RJ.25736918678560894,Rfull−.1475734498964143 (old n12 D141 .5692533082091198 superseded); n9 .429682791149 (lower),n6 .296847404346,n3H .152490662954;n15 .7217439711627711;n18 .859365582298;n21 absolute .9989360993582488 additive D141opt⊕n9C1;all positive. R2 positivity REFUTED Phase46/47 most-negative−.098152577054815 D149;new record R2 positive. Phase54 finite g G n9C1 .40982594 below Rphi;Phase58 C1 negative curvature no lower;Phase59 full n21 shear min1.011856>additive. Rphi sole live positive relaxation unproved all-n. H u1 Rphi.15249066,R2=RJ=Rfull.08125121;B2 valid minH+.04705074;K2/TK only R2;B1 P2 new min.1703205175864;c_H.027083737 stands;corrected mixture Rfull.403201620267,Rrep.502365052926,per-n.067200270>c_H;c_cap.01915 retracted;Rfull valid/not ordered R2;Q baseline w4 vertex.159996678354<p2.161684483225;p2 min sampled P2 RJ/B2;n2 identity≤1.55e−15;no Pod T.

**Exact checks/outcomes:**
- alphaC74 only[108,112]Lean114 never108 upper;alphaQH2=21;alphaC7²=10,alphaC7³=33;theta open
- NEW n12 .5650165430524434 supersedes D141 .5692533082091198;still>n9 .429682791149/n6;n15 .721743971163,n18 .859365582298,n21 .998936099358 positive;R2 positivity refuted;Rphi all-n unproved;noΘ/no Pod T

**Verdict:** VALID CARRIED FINITE/STATE; n12 record improved; Rphi unproved positivity; no Θ proof/counterexample
**Proof gaps:** no global n12 min/all-n proof;noΘ
**Prior art:** Phase9/13 alpha/entropy + Phase46-59
**Receipts:** .../phase9/pod_v_verify/c7-v-w5/README.md §7; .../PHASE59_SYNTHESIS.md

## P60-PRIOR-HYGIENE — PRIOR_ART/HYGIENE

**Pod:** c7-v-w5 prior/hygiene  
**Claim:** Prior art/novelty/hygiene/errata.

**Checks:**
- `prior`: General rank4 hitting subspace RREF/GL4 invariance, evolutionary/annealing search, coordinate order effects standard;internal Phase60;no external prior hit.
- `hygiene`: Roots S22:54:43,E22:54:49 present;no pycache phase60 poll;no npy from me;no Pod T. NEW record independently validated by our full brute3^12/trie (Rphi.5650165430524434,R2.34329714899081676,RJ.25736918678560894,Rfull−.1475734498964143),Pod S w5 clean .5650165430524439,Pod V w4 .5650165430524434,lead .5650165430592486;Pod S w2 .5650165430592486 diff6.8e−12 evaluator rounding;R2/RJ/Rfull match. Pod E root stale 'NO new best' because only Pod E workers;Pod E w5 report w2 missing at audit run;Pod S root/w5 updated new record. Pod E w4 best .569258290646327 high by~5e−6 due coarse φ grid;Pod E w1 snapshot running71gen/1108 eval;Pod S w1/w4 tie old record roundoff/no below. w2 intermediate .565061569590974,.565031875670976 superseded by final .565016543059;intermediate K not archived. Stochastic searches finite—no global n12 minimality proof/no all-n/noΘ;R2 positivity refuted Phase46/47;new candidate R2 positive;no Rphi≤0/no below n9.

**Exact checks/outcomes:**
- prior standard/internal;roots present;no pycache;w2 final validated by our full audit+Pod S w5+Pod V w4+lead;diff6.8e−12 rounding;Pod E root/w5 stale w2 missing;w4 coarse high5e−6 flagged
- new n12 record .5650165430524434 valid;still>n9;no Rphi≤0/no proof/Θ

**Verdict:** PRIOR_ART/HYGIENE
**Proof gaps:** none
**Prior art:** carried
**Receipts:** outputs/prior_art_phase60.txt

## Summary JSON
```json
{
 "n_candidates": 5,
 "complete_proof_exists": false,
 "answer": "MAJOR VALID NEW n12 Rphi RECORD: general rank4 hitting K candidate D153 independently validated below old D141 record .5692533082091198. K rows RREF order0..11: [[1,0,0,0,4,0,3,2,3,0,0,1],[0,1,0,0,2,0,3,1,6,2,0,4],[0,0,1,0,0,2,0,2,0,0,3,0],[0,0,0,1,0,0,5,0,3,0,0,0]]. Independent full brute validation: rank_F7=4,pivots0,1,2,3; all2400 nonzero F7^4 codewords hitting bad0; full box3^12 D=153; weight_hist{0:1,3:2,4:4,5:8,6:8,7:18,8:34,9:34,10:26,11:16,12:2}; Z3.2418318034649185,Ea4.034708077850381,target2.3758887122106733,Cfull.10770974002124674; EC[.556706433843101,.5918465348337797,.5416174782452955,.9248320761911814,.5479046517551006,.7945015207451233,1,1,1,1,1,1]; independent Rphi=.5650165430524434,R2=.34329714899081676,RJ=.25736918678560894,Rfull\u2212.1475734498964143. Pod S w2 reports Rphi.5650165430592486 (diff6.8e\u221212 evaluator rounding),R2.34329714899082653/RJ.25736918678560894/Rfull\u2212.1475734498964143;Pod S w5 .5650165430524439;Pod V w4 .5650165430524434;lead .5650165430592486 agree. NEW RECORD .5650165430524434 beats old n12 .5692533082091198 by .0042367651567 (~0.744%); STILL ABOVE n9 .429682791149 by .135333751903 and n6/n3; positive Rphi/R2; no Rphi\u22640/no below n9/no R2\u22640. General rank4 hitting K not shear; found Pod S w2 anneal_mut evals11973 distinct11973, perms3500, random hits3,52.4s,budget78; intermediate .565061569590974,.565031875670976 superseded by final, intermediate K not archived. Other workers found no lower: Pod S w1 best .5692533082091233;Pod S w4 452/438 best .5692533082091193 genuine_below false,best_R2.000564545970349 positive;Pod E w1 best .5692533082081185,71gens1108 unique;Pod E w2 best .5692533082091193 below False;Pod E w4 coarse best .569258290646327 high by5e\u22126;Pod E root stale 'no new best' relative Pod S w2;Pod E w5 missed w2;Pod S root/w5 and lead updated new record. Stochastic searches finite\u2014no global n12 minimality proof/all-n proof/\u0398 proof/counterexample; Rphi sole live relaxation all-n unproved; R2 positivity refuted Phase46/47; corridor unchanged;alpha(C7^4)=108 never upper;alpha(Q_H\u00b2)=21;theta open;no Pod T;no pycache from me.",
 "key_findings": [
  "NEW VALID n12 Rphi record .5650165430524434 general rank4 K D153,R2.34329714899081676,RJ.25736918678560894,Rfull\u2212.1475734498964143;old D141 .5692533082091198 beaten by.0042367651567 (~0.744%);still>n9 .429682791149 by.135333752;positive Rphi/R2/no\u22640/no below n9",
  "independent validation rank4,pivots0,1,2,3,all2400 hitting bad0,full3^12 D153,weight hist,Z,Ea,target,Cfull,EC;Pod S w2 .565016543059 diff6.8e\u221212;Pod S w5/Pod V w4/lead agree",
  "Pod S w2 evals11973/distinct11973,3500 perms,3 random hits,52.4s;intermediate .56506157/.56503188 superseded;final K archived/validated;other workers no lower (Pod S w1 .5692533082091233,w4 tie roundoff,Pod E w1 .5692533082081185,w2 no below,Pod E w4 coarse high5e\u22126)",
  "Pod E root/w5 stale w2 missing;Pod S root/w5+lead updated new record;finite stochastic no global n12 min proof/all-n/\u0398;no counterexample/proof",
  "n12 old record superseded;n9 .429682791149,n6 .296847404346,n3 .152490662954,n15 .721743971163,n18 .859365582298,n21 .998936099358;Rphi sole live relaxation all-n unproved;R2 positivity refuted;alpha(C7^4)=108 never upper;no Pod T;no pycache from me"
 ],
 "receipts": [
  "README.md",
  "submission.json",
  "submission.md",
  "outputs/prior_art_phase60.txt",
  "outputs/independent_new_n12_candidate.json",
  "scripts/verify_n12_candidate.py"
 ]
}
```
