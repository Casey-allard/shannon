# c7-v-w5 Phase-42 submission — P4 HiGHS vertices valid (support625) with honest R₂ .904–1.04/Rφ1.118–1.225 far above n3/n9; Pod E w4 P4 values REFUTED by D1 missing u1 (claimed Rφ .412<n9 is artifact; corrected1.1858); P5 no vertices (timeouts not infeasibility); no R₂/Rφ≤0; no proof/Θ; alpha record

**No complete proof or R2/Rphi counterexample for Theta(C7); corridor unchanged.** NO complete proof and NO R2/Rphi counterexample for Theta(C7); corridor unchanged3.258840745<=Theta(C7)<=3.317667207; Theta(C7) open. P4 HiGHS random-objective vertices ARE feasible and were sampled: Pod S w2 n4 16/16 success status0,Ares1e−15..e−13,support625 generic BFS; my independent evaluation matches Pod S w2 saved vertices: v0 gaussian R2.948095114326,Rphi1.160974094287,RJ.790910956591,Rfull.719440520557,Ea1.552975443377,target.914489166271; v1 sparse R2.904327573585,Rphi1.118161538302,RJ.739496757501,Rfull.581212110204,Ea1.464750095958,target.862536558295; known n4 line L[1,2,3,0] R2.784850621874,Rphi.892423554035,RJ=Rfull.784850621874. Pod S w2 all16 attempts minR2.9171255157615688 sparse_max,minRphi1.1277237199575116 sparse_min,minRJ.7359857948520945,minRfull.5489704151081127; all positive; vertices R2.904–1.04/Rphi1.118–1.225 all far above n3 H .081251211/.152490662 and n9 .006290759/.429682791; no R2/Rphi≤0/no drop. POD E W4 P4 VALUES INVALID/OVERCLAIM: their six P4 vertices reported R2.215188752169/Rphi.412254432700/RJ.072396293928 etc and README claimed Rphi below n9 .429682791; independent rerun same rng objective fun−1.1319590006659306/res1.266e−14/support625 gives Ea1.638070153959,target.964598259281,Eneg same1.953334755459,R2=.988736496178,Rphi1.185802176709,RJ.845944037936,Rfull.749517281845. Difference exactly target error .773547744009; script D1=Amat adjacency1 missing u1 factor; E=2.9517 vs correct1.63807 (=2.9517*u1); target=.964598/u1? correct target1.738146=.964598/u1. Sample1 correct R2.990679722612,Rphi1.191857275989,RJ.840401790760,Rfull.792237902170 vs claimed .222243306377/.4234208597546/.071965374525. So Rphi .412 below n9 is artifact; corrected1.1858/1.1919>n9. All six w4 P4 absolute values invalid; P5 w4 unaffected. P5 NO vertices at poll: Pod E w4 two Gaussian runs time_limit25 status1 'Time limit reached... primal_status Infeasible' at26.2/51.4s,fun/p None; solver time-limit failure NOT P5 infeasibility; Pod S w2 n5 only known_line, Pod S w1 n5 empty, Pod E w2 probe no output. Known P5 line L[1,2,3,0,0] support2401,Ares2.6e−18,R2=1.488450032658642,Rphi1.632356445115662,RJ=Rfull1.488450032658. No P5 vertex R2/Rphi/drop/counterexample. P4 dims vars2401,rank625,dim1776,A nnz50625;P5 vars16807,rank3125,dim13682,A nnz759375;W1 rank5. No proof/Θ;alpha(C7^4)=108 never upper;alpha(Q_H²)=21;theta open;no Pod T;roots absent poll;no pycache phase42;Pod S w1 early eval dividezero fixed w2;no npy from me.


## P42-P4-VERTICES-VALID — VALID P4 LP VERTICES/NUMERIC: feasible support625 HiGHS vertices; independent R2/Rphi values confirmed; all positive far above n3/n9; no drop/counterexample

**Pod:** Pod S w1/w2, Pod V + my audit  
**Claim:** P4 random-objective HiGHS vertices valid feasibility/support and correct R2/Rphi evaluation; any drop below n9/n3 or ≤0.

**Checks:**
- `setup`: P4 vars7^4=2401,constraints5^4=625,affine dim1776; A=R^{⊗4} nnz625*3^4=50,625; b=theta^-4 1; sum implied. Pod S w2 16 n4 attempts all success status0 HiGHS optimal; A residual ~1e−15..e−13; support625 generic BFS. Saved vertices npy u=1/(2cosπ/7),independent evaluating: vertex_n4_0_gaussian support625,sum1.0000000000000573,Ares2.45e−15,Ea1.552975443377,target.914489166271,Cfull.195161143096,EC[.500619470867,.578607325649,.704482080806,.890415110813],R2.948095114326,Rphi1.160974094287,RJ.790910956591,Rfull.719440520557. vertex_n4_1_sparse support625,sum1.0000000000000013,Ares6.90e−16,Ea1.464750095958,target.862536558295,Cfull.236041257694,EC[.516244580624,.592755968077,.752340180647,.875185418354],R2.904327573585,Rphi1.118161538302,RJ.739496757501,Rfull.581212110204. Our independent evaluator matches Pod S w2 saved_vertices to printed digits.
- `attempts`: Pod S w2 n4 attempts16/16 success status0, R2 range; minima among attempts: minR2 .9171255157615688 sparse_max (res1.724e−15,Ea1.425460199215,target?); minRphi1.1277237199575116 sparse_min (res1.422e−15,Ea1.414342192622); minRJ.7359857948520945; minRfull.5489704151081127; all positive; no R2/Rphi≤0. Known n4 line L[1,2,3,0] support343,Ares5.2e−18,R2.784850621873601,Rphi.892423554034596,RJ.78485062187361,Rfull.784850621873608 (Pod S w1/w2, our eval of vertex confirms lines).
- `scope`: Valid P4 vertices support625 have R2 .904–1.04,Rphi1.118–1.225; all far ABOVE n3 H .081251211/.152490662 and n9 .006290759/.429682791. No R2/Rphi≤0/no drop/counterexample. Pod S w1 early saved vertices eval failed log0 due zero-mass prefix bug; Pod S w2 fix digits_n mutation and our independent eval confirms values.

**Exact checks/outcomes:**
- P4 A625x2401 nnz50,625;16/16 HiGHS status0 vertices support625;Ares~e−15..e−13
- independent eval vertex0 R2.948095114326,Rphi1.160974094287,RJ.790910956591,Rfull.719440520557; vertex1 R2.904327573585,Rphi1.118161538302,RJ.739496757501,Rfull.581212110204 matches Pod S w2
- attempts minR2.917125515762,minRphi1.127723719958,minRJ.735985794852,minRfull.548970415108; known n4 line .784850621874/.892423554035; all positive far above n3/n9;no drop/no≤0

**Verdict:** VALID P4 LP VERTICES/NUMERIC: feasible support625 HiGHS vertices; independent R2/Rphi values confirmed; all positive far above n3/n9; no drop/counterexample
**Proof gaps:** P4 only;random objectives few;no P5 vertices;float64;no global proof;noΘ
**Prior art:** P4 face LP/HiGHS/conditional evaluator standard; internal Phase42
**Receipts:** .../pod_s_spectral/w2_vertex_sampling/outputs/01_lp_vertices.json; outputs/independent_p4_vertices.json; outputs/audit_p4_lp.json

## P42-W4-EVALUATOR-BUG-REFUTED — REFUTED/OVERCLAIM: Pod E w4 P4 R2/Rphi/RJ values invalid due D1 missing u1; Rphi .412254 below n9 is artifact; corrected Rphi1.1858/1.1919 >n9; no counterexample/drop

**Pod:** Pod E w4 + my adversarial audit  
**Claim:** Pod E w4 claim P4 vertices with R2 .21518875/Rphi .41225443, Rphi below n9 .429682791.

**Checks:**
- `claim`: Pod E w4 P4P5_lp.json/log reports 6 Gaussian HiGHS P4 vertices support625,status0,residualup to9.3e−14: sample0 R2.21518875216934985,Rphi.41225443269979967,RJ.07239629392787861,E2.9517004243140574,target1.7381460032894311,Eneg1.953334755458781,Ephi2.150400435989231; sample1 R2.2222433063774507,Rphi.42342085975446486,RJ.07196537452472129; others similar; README claims Rphi .412254 below n9 baseline .429682791 but above n3 .15249.
- `refutation`: Independent rerun same HiGHS objective rng seed20270805 gives identical fun−1.1319590006659306,status0,residual1.266e−14,support625,minp0,sum1.0000000000000755; my independent conditional evaluator (same as Pod S w2 validated) gives Ea1.6380701539589544,target.9645982592807055,Cfull.18012296163352837,Eneg1.95333475545878 (matches Pod E Eneg!),R2=.9887364961782178,Rphi=1.185802176708691,RJ=.8459440379363045,Rfull=.7495172818453412. Sample1 identical fun−1.1205582686658784,res1.384e−15 gives Ea1.6272463702443971,target.9582245377983505,Cfull.17369360201136794,R2=.9906797226120976,Rphi=1.191857275989091,RJ=.8404017907596653,Rfull=.7922379021708394. Difference exactly constant: Pod E R2/Rphi are LOW by target error .7735477440087256; target over by same; RJ low by same. Cause: script D1=Amat adjacency entries1; correct Ea operator should D1=u1*Amat (weighted adjacency u1 on ±1), missing factor u1=.554958132087; Pod E E=2.9517=1.63807/u1; target=.964598/u1? .964598/.554958=1.738146 yes. Eneg matches but target inconsistent.
- `scope`: Pod E w4 P4 R2/Rphi/RJ/target/E values are INVALID artifacts; Rphi .412254 is NOT below n9 .429682791; corrected Rphi1.185802/1.191857 >n9, and R2~.989>.n9/n3. No drop/≤0/counterexample from w4; README claim below n9 Rphi REFUTED. P5 w4 timeouts unaffected. Pod S w2 values independently correct.

**Exact checks/outcomes:**
- rerun same objective fun−1.131959/res1.266e−14/support625; my eval R2.988736496178,Rphi1.185802176709,RJ.845944037936,target.964598259281 vs Pod E claimed .215188752/.4122544327/.0723962939,target1.7381460033
- difference exact target error .773547744009; Eneg matches1.953334755459; script D1=Amat missing u1 factor; E=2.9517 vs correct1.63807=2.9517*u1
- sample1 correct R2.990679722612,Rphi1.191857275989,RJ.840401790760 vs .222243306377/.4234208597546/.071965374525; README below-n9-Rphi claim REFUTED

**Verdict:** REFUTED/OVERCLAIM: Pod E w4 P4 R2/Rphi/RJ values invalid due D1 missing u1; Rphi .412254 below n9 is artifact; corrected Rphi1.1858/1.1919 >n9; no counterexample/drop
**Proof gaps:** w4 evaluator bug misses u1; invalid all six P4 values; no P5 values; other workers valid; no proof;noΘ
**Prior art:** conditional D1=wt*W adjacency weight standard; internal Phase42 audit
**Receipts:** .../pod_e_entropy/members/c7-e-w4/outputs/P4P5_lp.json; outputs/audit_p4_lp.json

## P42-P5-NO-VERTICES — VALID NEGATIVE/STATUS: no P5 vertices returned at poll (two timeouts;known line feasible); time-limit not infeasibility; no P5 R2/Rphi/drop/counterexample/proof/Θ

**Pod:** Pod E w4/w2, Pod S w1/w2/w5, Pod V + my audit  
**Claim:** P5 random-objective HiGHS vertices/R2,Rphi claims and known P5 feasibility.

**Checks:**
- `status`: No P5 LP vertex returned/evaluated at poll. Pod E w4 P4P5_lp.json p5 two runs: success False,status1,message 'Time limit reached. (HiGHS Status 13: model_status is Time limit reached; primal_status is Infeasible)',time26.1985s and51.4151s,fun None,p None; log 'no x 5 0/1 Time limit...'. Solver time-limit/failure is NOT P5 infeasibility. Pod S w2 01_lp_vertices.json n5 only known_line, no attempts/vertices; Pod S w1 n5 known_crystals empty, attempts[]; Pod S w5 early baseline only; Pod E w2 P5 probe no output at poll.
- `known`: P5 setup: vars7^5=16807,constraints5^5=3125,affine dim13682,A nnz3125*3^5=759,375. Known P5 line L[1,2,3,0,0] support2401,Ares2.6e−18,sum1,R2=1.488450032658642,Rphi1.6323564451156616,RJ1.4884500326584769,Rfull1.4884500326585808 (Pod S w2/w1). Known line feasible; no P5 vertex R2/Rphi.
- `scope`: Zero P5 HiGHS vertices; no P5 R2/Rphi values; no drop/counterexample/proof/Θ. Targets n9 .006290759/.429682791,n3 .081251211/.152490662 unchanged.

**Exact checks/outcomes:**
- w4 P5 two runs status1 time limit26.2/51.4s primal_status Infeasible but message time limit not proof; fun/p None
- Pod S w2 n5 only known_line; Pod S w1 n5 empty; Pod E w2 probe no output; Pod S w5 early
- known P5 line feasible support2401 R21.488450033,Rphi1.632356445,RJ1.488450033,Rfull1.488450033; no vertices/no P5 R2,Rphi;no drop/no≤0

**Verdict:** VALID NEGATIVE/STATUS: no P5 vertices returned at poll (two timeouts;known line feasible); time-limit not infeasibility; no P5 R2/Rphi/drop/counterexample/proof/Θ
**Proof gaps:** P5 LP not solved;no vertices;failure not infeasibility;no all-n;noΘ
**Prior art:** P5 pose/HiGHS standard; internal Phase42
**Receipts:** .../pod_e_entropy/members/c7-e-w4/outputs/P4P5_lp.json; .../pod_s_spectral/w2_vertex_sampling/outputs/01_lp_vertices.json

## P42-P4P5-THEORY — VALID THEORY/SETUP: P4/P5 dims/rank/known line feasibility/values; no vertex minimum theorem; no drop/proof

**Pod:** Pod E w3, Pod S w3, Pod V + my audit  
**Claim:** P4/P5 polytope dims/rank/feasibility/known crystal values; vertex/sampling theory.

**Checks:**
- `dims`: W1 eigen [2.1099162641747427,1.6920214716300959,.753020396282533,~0,0,.7530203962825327,1.6920214716300959],rank5. P4 vars7^4=2401,constraints5^4=625,affine dim1776,A nnz625*3^4=50,625,b=theta^-4 1,sum implied. P5 vars7^5=16807,constraints5^5=3125,affine dim13682,A nnz3125*3^5=759,375,b=theta^-5 1. Vertex support≤rank625/3125 generic; known crystals support343/2401 degenerate.
- `known`: n4 line L[1,2,3,0] support343,Ares5.2e−18,R2.784850621873601,Rphi.892423554034596,RJ.78485062187361,Rfull.784850621873608. n5 line L[1,2,3,0,0] support2401,Ares2.6e−18,R2=1.488450032658642,Rphi1.632356445115662,RJ1.488450032658477,Rfull1.488450032658581. Both positive and high. Pod E w3 theory single W/R rank5, P4/P5 dims; Pod S w3 theory matches; no drop.
- `scope`: Theory/setup only; random objective samples generic high-support vertices nonuniform normal cone; no convexity/vertex-min theorem for nonlinear R2/Rphi; no P5 samples; no proof/Θ.

**Exact checks/outcomes:**
- W1 rank5;P4 vars2401 rank625 dim1776 A nnz50625;P5 vars16807 rank3125 dim13682 A nnz759375;sum implied
- known n4 line R2.784850622,Rphi.892423554; n5 line R21.488450033,Rphi1.632356445; positive high
- nonzero/known feasible;random sampling normal-cone not uniform; no vertex-min theorem; no P5 vertices; no proof/Θ

**Verdict:** VALID THEORY/SETUP: P4/P5 dims/rank/known line feasibility/values; no vertex minimum theorem; no drop/proof
**Proof gaps:** no global nonlinear min proof; no P5 samples; random sampling heuristic; no all-n;noΘ
**Prior art:** Fourier/Pn face LP/Chebyshev entropy standard;internal Phase42
**Receipts:** .../pod_e_entropy/members/c7-e-w3/README.md; .../pod_s_spectral/w3_P4P5_theory/README.md

## P42-CARRIED-ALPHA — VALID CARRIED FINITE/STATE; no asymptotic Theta claim; no complete proof

**Pod:** carried Phase9/13 + my audit  
**Claim:** carried alpha(C7^4),alpha(Q_H²)=21,m4,theta,bounds,B1/B2,c_H.

**Checks:**
- `alpha`: alpha(C7^4) authority ONLY108<=alpha<=112 Lean114;NEVER108 upper;alpha(Q_H²)=21 exact Phase9;alpha(C7²)=10,alpha(C7³)=33;alpha(G')=20,no22-set;m4 exact state1123=15,1112=15,1113=15,0123=14,1122=14,0113=14,0012=10;0112∈{14,15};theta(Q)=5.216754752740535 open;theta-tightness open;Theta(Q)>=sqrt21;no all-n theta rate;noTheta(C7) bound;corridor unchanged.
- `bounds`: R_J/Rfull positivity refuted P6–P21;R2/Rphi positive tested n4/n5/n6/n9/n21 incl G; P4 valid vertices R2.904–1.04,Rphi1.118–1.225; P5 no vertices; n6 R2min .021955432225,Rphimin .296847404346 other orbit/order;n21 bestR2.050201623218,Rphi1.011856245252;n9 bestR2.006290758767,global Rphi.429682791149 unchanged. Phase33 G3 local rigorous n9 interval RJ+G3∈[.006262318627346,.006262716117766]>0,c3≥.00069581318 not uniform. H u1 Rphi.15249066,R2=RJ=Rfull.08125121;B2 valid minH+.04705074;K2/TK only R2;B1 P2 new min.1703205175864;c_H.027083737 stands;corrected mixture Rfull.403201620267,Rrep.502365052926,per-n.067200270>c_H;c_cap.01915 retracted;Rfull valid/not ordered R2;Q baseline w4 vertex.159996678354<p2.161684483225;p2 min sampled P2 RJ/B2;no Pod T.

**Exact checks/outcomes:**
- alphaC74 only[108,112]Lean114 never108 upper;alphaQH2=21;alphaC7²=10,alphaC7³=33;theta open
- R2/Rphi positive tested incl P4 vertices/P5 line;n9/n21/n6 minima unchanged;P4 honest values>n9/n3;w4 Rphi artifact refuted;G3 local rigorous only;c_H stands;no Pod T

**Verdict:** VALID CARRIED FINITE/STATE; no asymptotic Theta claim; no complete proof
**Proof gaps:** theta-tightness/all-n rate open;no P5 vertices;no uniform R2/Rphi proof;noΘ
**Prior art:** Phase9/13 alpha/entropy
**Receipts:** .../phase9/pod_v_verify/c7-v-w5/README.md §7; .../PHASE41_SYNTHESIS.md

## P42-PRIOR-HYGIENE — PRIOR_ART/HYGIENE

**Pod:** c7-v-w5 prior/hygiene  
**Claim:** Prior art/novelty/hygiene/errata.

**Checks:**
- `prior`: P4/P5 face LP with A=R^{⊗n}/HiGHS basic vertices/conditional entropy evaluator normal-cone sampling standard;internal Phase42;no external prior hit.
- `hygiene`: Root E/S absent poll. No pycache phase42 at poll;no npy from me (only our independent JSON/scripts). Pod E w4 evaluator bug D1=Amat missing u1 factor: all six P4 R2/Rphi/RJ absolute values invalid; README below-n9 Rphi .412254 claim REFUTED by rerun (correct .1.1858/1.1919). Pod S w1 early vertex eval failed 'divide by zero in log' on zero-mass prefix; saved npy feasible; Pod S w2 fixed digits_n mutation and independently our eval matches values. Pod S w2 n4 attempts16/16 success support625; min values above. Pod E w4 P5 two timeouts status1 message time limit primal_status Infeasible—time-limit failure not infeasibility; no P5 vertices. Pod S w2 n5 only known_line; root absent; no Pod T; no LP vertex evidence beyond P4; binary npy prior flagged—Pod S saved npy in phase42, not by me.

**Exact checks/outcomes:**
- prior standard/internal;roots absent;no pycache from me;w4 D1 bug refuted;Pod S w1 early eval fail fixed w2 values match independent;P5 timeouts not infeasible/no vertices
- no P5 vertices;P4 valid vertices far above n3/n9;no drop/≤0;no proof/Θ

**Verdict:** PRIOR_ART/HYGIENE
**Proof gaps:** none
**Prior art:** carried
**Receipts:** outputs/prior_art_phase42.txt

## Summary JSON
```json
{
 "n_candidates": 6,
 "complete_proof_exists": false,
 "answer": "NO complete proof and NO R2/Rphi counterexample for Theta(C7); corridor unchanged3.258840745<=Theta(C7)<=3.317667207; Theta(C7) open. P4 HiGHS random-objective vertices ARE feasible and were sampled: Pod S w2 n4 16/16 success status0,Ares1e\u221215..e\u221213,support625 generic BFS; my independent evaluation matches Pod S w2 saved vertices: v0 gaussian R2.948095114326,Rphi1.160974094287,RJ.790910956591,Rfull.719440520557,Ea1.552975443377,target.914489166271; v1 sparse R2.904327573585,Rphi1.118161538302,RJ.739496757501,Rfull.581212110204,Ea1.464750095958,target.862536558295; known n4 line L[1,2,3,0] R2.784850621874,Rphi.892423554035,RJ=Rfull.784850621874. Pod S w2 all16 attempts minR2.9171255157615688 sparse_max,minRphi1.1277237199575116 sparse_min,minRJ.7359857948520945,minRfull.5489704151081127; all positive; vertices R2.904\u20131.04/Rphi1.118\u20131.225 all far above n3 H .081251211/.152490662 and n9 .006290759/.429682791; no R2/Rphi\u22640/no drop. POD E W4 P4 VALUES INVALID/OVERCLAIM: their six P4 vertices reported R2.215188752169/Rphi.412254432700/RJ.072396293928 etc and README claimed Rphi below n9 .429682791; independent rerun same rng objective fun\u22121.1319590006659306/res1.266e\u221214/support625 gives Ea1.638070153959,target.964598259281,Eneg same1.953334755459,R2=.988736496178,Rphi1.185802176709,RJ.845944037936,Rfull.749517281845. Difference exactly target error .773547744009; script D1=Amat adjacency1 missing u1 factor; E=2.9517 vs correct1.63807 (=2.9517*u1); target=.964598/u1? correct target1.738146=.964598/u1. Sample1 correct R2.990679722612,Rphi1.191857275989,RJ.840401790760,Rfull.792237902170 vs claimed .222243306377/.4234208597546/.071965374525. So Rphi .412 below n9 is artifact; corrected1.1858/1.1919>n9. All six w4 P4 absolute values invalid; P5 w4 unaffected. P5 NO vertices at poll: Pod E w4 two Gaussian runs time_limit25 status1 'Time limit reached... primal_status Infeasible' at26.2/51.4s,fun/p None; solver time-limit failure NOT P5 infeasibility; Pod S w2 n5 only known_line, Pod S w1 n5 empty, Pod E w2 probe no output. Known P5 line L[1,2,3,0,0] support2401,Ares2.6e\u221218,R2=1.488450032658642,Rphi1.632356445115662,RJ=Rfull1.488450032658. No P5 vertex R2/Rphi/drop/counterexample. P4 dims vars2401,rank625,dim1776,A nnz50625;P5 vars16807,rank3125,dim13682,A nnz759375;W1 rank5. No proof/\u0398;alpha(C7^4)=108 never upper;alpha(Q_H\u00b2)=21;theta open;no Pod T;roots absent poll;no pycache phase42;Pod S w1 early eval dividezero fixed w2;no npy from me.",
 "key_findings": [
  "P4 vertices valid:Pod S w2 16/16 success support625;independent eval v0 R2.948095114326,Rphi1.160974094287;v1 R2.904327573585,Rphi1.118161538302;matches;known n4 line .784850621874/.892423554035;all positive far above n3/n9",
  "min P4 attempts R2.917125515762,Rphi1.127723719958,RJ.735985794852,Rfull.548970415108;no drop/no\u22640",
  "Pod E w4 P4 R2/Rphi/RJ invalid: D1 missing u1;same objective vertex correct R2.988736496178,Rphi1.185802176709,RJ.845944037936 vs claimed .215188752/.4122544327/.0723962939;target error.773547744;below-n9-Rphi .412 claim REFUTED;sample1 corrected .990679722612/1.191857275989",
  "P5 no vertices: w4 two timeouts status1 time limit26.2/51.4s primal Infeasible message not proof;Pod S n5 only known line R21.488450033/Rphi1.632356445;no P5 R2/Rphi/drop/counterexample",
  "dims P4 2401/625/dim1776/nnz50625;P5 16807/3125/dim13682/nnz759375;W1 rank5;no proof/no\u0398;alphaC74 only[108,112]never108 upper;no Pod T;no pycache;no npy from me"
 ],
 "receipts": [
  "README.md",
  "submission.json",
  "submission.md",
  "outputs/prior_art_phase42.txt",
  "outputs/independent_p4_vertices.json",
  "outputs/audit_p4_lp.json"
 ]
}
```
