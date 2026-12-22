# c7-v-w5 Phase-43 submission — P5 setup/known line + structural product vertices valid (H×p2 R₂.392719957/Rφ.584176014 equal product minima, no drop); NO random P5 LP vertices (w4 timeout; highspy kModelEmpty bug; w1 singular invalid negative artifact); lines no lower; no R₂/Rφ≤0; no proof/Θ; alpha record

**No complete proof or R2/Rphi counterexample for Theta(C7); corridor unchanged.** NO complete proof and NO R2/Rphi counterexample for Theta(C7); corridor unchanged3.258840745<=Theta(C7)<=3.317667207; Theta(C7) open. P5 setup/known verified: A=R^{⊗5} shape(3125,16807),nnz3125*3^5=759,375,rank3125,affine dim13682,b=theta^-5=.0024879170669000715,sum implied; Pod E w4 Phase43 retry now correct D1=u1*Amat; known line support2401,res2.6e−18,Ea1.816343046713,target1.069576499444,Cfull.077457449500,R2=1.488450032658,Rphi1.632356445115,RJ=Rfull=1.488450032658; Pod S w1/w2 agree. Structural product vertices valid: H×p2 support1029,Ea1.152316174650,target.678555905266,Cfull.360334759551,R2=.392719957156914,Rphi=.584176013899459,RJ=.315947742545449,Rfull=.342165886701463; equals prior n5 product minima .392719957/.584176014 (NOT below targets); p1^5 support3125 R2=1.319815131038284,Rphi1.639784660981710; p1×H×p1 support1225 R2.609177263503966,Rphi.808404527346334. All positive; no drop/no R2/Rphi≤0. NO random-objective P5 LP vertex at poll: Pod E w4 retry highs-ipm time_limit28 status1 Time limit reached (HiGHS Status13 model_status Time limit reached; primal_status Feasible) time28.1896s successFalse,no p; lp_runs only that. Pod S w2 highspy four attempts all kModelEmpty successFalse,nit−1,A_resid null,seconds.08–.22s (presolve on/off,solver default/ipm) = empty-model/API bug NOT genuine timeout/infeasibility;vertices[]. Pod S w1 line_vertex 'Matrix is exactly singular'; its product_vertex singular pseudo-inverse candidate INVALID: x_min−15.29375,x_max13.28973,sum1.000000000000012,face_residual.0137366,maxrowres41.987; apparent R2.073664/Rphi.160790 are artifacts; discard. Pod S w4 all1360 hitting lines n5 D27–33: best R2 line[0,1,3,2,2] R2=1.286922578024,Rphi1.5010336798,RJ1.235223732407,Rfull1.406787399908; best Rphi line[1,3,2,2,2] R21.306001904161,Rphi1.486162931279,RJ1.244529935737,Rfull1.451641301183; coset mixtures142 best baseline; all far above product min. No random P5 LP vertices/no P5 random R2/Rphi/drop/counterexample; no proof/Θ; alpha(C7^4)=108 never upper;alpha(Q_H²)=21;theta open;no Pod T;roots absent poll;no pycache phase43;no npy from me.


## P43-P5-SETUP-KNOWN-VERTICES — VALID SETUP/KNOWN/PRODUCT VERTICES: P5 matrix/known feasibility correct; structural product vertices valid; H×p2 equals n5 product minima .392719957/.584176014; no lower/no≤0

**Pod:** Pod E w3/w4, Pod S w1/w2/w3/w5, Pod V + my audit  
**Claim:** P5 matrix/known feasibility; correct evaluator D1=u1*Amat; structural product vertices and values vs product minima.

**Checks:**
- `setup`: P5 A=R^{⊗5} shape(3125,16807),nnz3125*3^5=759,375,rank theorem5^5=3125,affine dim13682,b=theta^-5=.0024879170669000715,sum p=1 implied. W1 rank5; theta=3.317667207394095,u=.5549581320873712. Pod E w4 retry now uses correct D1=u1*Amat; known line support2401,res2.60e−18,Ea1.816343046713,target1.069576499444,Cfull.077457449500,R2=1.488450032658,Rphi1.632356445115,RJ=Rfull1.488450032658. Pod S w2 highspy known line same values; Pod S w1 known_line same. Our Phase42 independent evaluator convention matches this (correct target=Ea*ln1/u no missing u).
- `vertices`: Product vertex theorem: if p_i vertex of P_{n_i} (W restricted support injective), tensor product support∏|S_i| and W_n restricted product support=⊗W_i injective ⇒ vertex. Pod S w3 verifies p1 support5 rank5 min eig.10206,p2 support21 rank21 min eig.12810,H support49 rank49 min eig.69202. H×p2 n5 support1029 valid vertex: Ea1.1523161746497765,target.6785559052655981,Cfull.3603347595513356,EC[.587847182779137,1,1,.739722287782224,.850666652606242],R2=.39271995715691377,Rphi=.584176013899459,RJ=.31594774254544866,Rfull=.3421658867014634; matches prior product minima R2.392719957/Rphi.584176014 (not below). p1^5 support3125 vertex R2=1.3198151310382844,Rphi1.6397846609817102; p1×H×p1 support1225 R2.6091772635039662,Rphi.8084045273463342,RJ.49125101788865244. All positive; H×p2 is best known n5 product target but no lower found. Pod S w3 reports hitting_line_crystal support2401 not a vertex full P5 (crystal in face) — note; known line R2 etc valid P5 point.
- `scope`: Structural product vertices valid; no drop below n5 product minima .392719957/.584176014; no R2/Rphi≤0; line crystal high; no all-n proof/noΘ.

**Exact checks/outcomes:**
- P5 A3125x16807 nnz759375 rank3125 dim13682 b.002487917067;sum implied;Pod E w4 D1 corrected
- known line res2.6e−18 Ea1.816343047,target1.069576499,R21.488450033,Rphi1.632356445,RJ=Rfull1.488450033;Pod S agree
- H×p2 support1029 vertex R2.392719957157,Rphi.584176013899,RJ.315947742545,Rfull.342165886701,Ea1.152316175,target.678555905266;matches product target not below;p1^5 1.319815131/1.639784661;positive

**Verdict:** VALID SETUP/KNOWN/PRODUCT VERTICES: P5 matrix/known feasibility correct; structural product vertices valid; H×p2 equals n5 product minima .392719957/.584176014; no lower/no≤0
**Proof gaps:** no random LP vertex;product best not dropped;no global min proof;no all-n;noΘ
**Prior art:** Pn face LP/product vertex/injective restriction standard; internal Phase43
**Receipts:** .../pod_s_spectral/w1_P5_vertex_construct/outputs/01_basis_vertices.json; .../pod_s_spectral/w3_P5_vertex_methods/outputs/01_P5_vertex_methods.json; .../pod_e_entropy/members/c7-e-w4/outputs/P5_retry.json

## P43-P5-LP-NO-VERTICES — VALID NEGATIVE/STATUS: no random P5 HiGHS/highspy vertex returned at poll (w4 timeout primal feasible; w2 kModelEmpty artifact; w1 singular invalid); no P5 random R2/Rphi/drop/counterexample; no proof

**Pod:** Pod E w2/w4/w5, Pod S w1/w2/w5, Pod V + my audit  
**Claim:** P5 random-objective HiGHS/highspy retry; vertices returned/optimality/R2,Rphi claims.

**Checks:**
- `w4`: Pod E w4 retry P5_retry.json lp_runs one: method highs-ipm,time_limit28,presolve true,time28.189563s,success False,status1,message 'Time limit reached. (HiGHS Status 13: model_status is Time limit reached; primal_status is Feasible)'. No p/vertex returned; lp_runs only that; log only setup/known line. Feasible primal status is not optimal vertex; time limit not infeasibility; no vertex R2/Rphi.
- `w2`: Pod S w2 highspy P5 01_highspy_P5.json attempts4 all model_status kModelEmpty,success False,nit_simplex−1,nit_ipm−1,A_resid null,seconds.08–.22s (presolve on/off, solver default/ipm, time_limit45): empty model/API bug, NOT genuine P5 timeouts/infeasibility; vertices[]. run.log only A line+known line. No random P5 vertex.
- `w1`: Pod S w1 basis_vertices LP basis solve: line_vertex error 'Matrix is exactly singular'; product_vertex solve singular pseudo-inverse yielded infeasible invalid candidate (see P43-INVALID-BASIS-SOLVE). No valid random LP vertex. Pod E w2 scripts probe only; Pod S w5 early passfalse; roots absent poll.
- `scope`: No random-objective P5 LP vertex delivered at poll; only structural product vertices valid. Solver kModelEmpty/timeout/singular not P5 infeasibility; no P5 random vertex R2/Rphi; no drop below product min .392719957/.584176014; no R2/Rphi≤0; no counterexample/proof/Θ.

**Exact checks/outcomes:**
- w4 retry highs-ipm time_limit28 time28.19s successFalse status1 Time limit reached primal_status Feasible; no p/vertex
- Pod S w2 highspy 4 attempts kModelEmpty .08–.22s nit−1 A_resid null: empty model API bug not infeasibility; vertices[]
- w1 line_vertex singular/product_vertex invalid; w2 probe no output; w5 early; no random P5 LP vertices/R2/Rphi/drop/counterexample

**Verdict:** VALID NEGATIVE/STATUS: no random P5 HiGHS/highspy vertex returned at poll (w4 timeout primal feasible; w2 kModelEmpty artifact; w1 singular invalid); no P5 random R2/Rphi/drop/counterexample; no proof
**Proof gaps:** random P5 LP unsolved; highspy model-empty bug; timeout not infeasibility; no all-n;noΘ
**Prior art:** P5 LP/HiGHS/highspy standard; internal Phase43
**Receipts:** .../pod_e_entropy/members/c7-e-w4/outputs/P5_retry.json; .../pod_s_spectral/w2_P5_LP/outputs/01_highspy_P5.json

## P43-INVALID-BASIS-SOLVE-ARTIFACT — REFUTED/INVALID ARTIFACT: Pod S w1 singular basis product_vertex infeasible (negative values,face residual .0137,row residual42); low R2/Rphi artifacts; discard; valid product H×p2 separately

**Pod:** Pod S w1/w3 + my audit  
**Claim:** Pod S w1 LinAlg basis product_vertex candidate and its metrics.

**Checks:**
- `observed`: Pod S w1 01_basis_vertices.json product_vertex: tag product,support934,basis_size3125,spsolve_seconds2.03,basis_residual_max7.04e−16,x_min−15.293750926149752,x_max13.289725802625975,extra_abs_max15.293750926149752,vertex_support_gt1e−11 934,sum_x1.000000000000012,face_residual.013736594264303192; eval support934,maxrowres41.9872367464158,Ea.4120722308228977,target.24265392760439983,Cfull.7670445142065963,R2.07366436491677278,Rphi.16078978730308094,RJ.018765903863482508,Rfull.022556514919326226. line_vertex error Matrix is exactly singular.
- `invalidity`: x has negative entries magnitude15.29 (p not ≥0), face residual.0137 and Wp row residual41.987 huge; solve was singular pseudo-inverse/basis failure, not feasible P5 point, let alone vertex. Its apparent low R2 .07366/Rphi .16079 are ARTIFACTS; do not use. Product candidate valid evaluation in same file is H×p2 support1029 with face residual4.2e−15,R2.392719957,Rphi.584176014, not this invalid solve. Pod S w3 product theorem/valid product values replace invalid basis solve.
- `scope`: Invalid artifact refuted; no low P5 counterexample; valid structural product vertices only; no proof/Θ.

**Exact checks/outcomes:**
- product_vertex x_min−15.29,x_max13.29,face_residual.01374,maxrowres41.99 → not p≥0/feasible P5, not vertex
- R2.073664/Rphi.160790 from infeasible vector are artifacts; line_vertex Matrix exactly singular; discard invalid basis solve
- valid H×p2 separate support1029,res4.2e−15,R2.392719957,Rphi.584176014; no low counterexample

**Verdict:** REFUTED/INVALID ARTIFACT: Pod S w1 singular basis product_vertex infeasible (negative values,face residual .0137,row residual42); low R2/Rphi artifacts; discard; valid product H×p2 separately
**Proof gaps:** singular solve/pseudoinverse; invalid negative solution; not PA feasible; no proof;noΘ
**Prior art:** LP basis solve/pseudoinverse standard; internal Phase43
**Receipts:** .../pod_s_spectral/w1_P5_vertex_construct/outputs/01_basis_vertices.json

## P43-P5-LINES-LOCAL — VALID NEGATIVE/NUMERIC: P5 line crystals/cosets all R2≥1.2869,Rphi≥1.4862; no improvement over product vertices H×p2; no drop/counterexample

**Pod:** Pod S w4 + my audit  
**Claim:** P5 hitting-line crystals and coset mixtures: minima/drop vs product targets.

**Checks:**
- `lines`: Pod S w4 enumerated all1360 hitting lines n5: D_size27–33; line crystal values ~R2 1.48845003265855,Rphi1.63235644511554,RJ=Rfull1.48845003265855,Ea1.816343046713,target1.069576499444,Cfull.0774574495005. best_R2 line[0,1,3,2,2] D33,R2=1.2869225780238218,RJ1.2352237324067916,Rphi1.5010336797998387,Rfull1.406787399908458,E2.3158482141599332,target1.3637164139387505,Cfull.0626304427078328. best_R_phi line[1,3,2,2,2] D33,R2=1.3060019041612534,RJ1.2445299357365183,Rphi1.4861629312790992,Rfull1.4516413011825533,E2.4212081834284738,target1.4257589599851939,Cfull.05628088841879047.
- `mixtures`: Coset mixtures h3_line [1,2,3,0,0] tested142; best_R2 baseline support[0],weights[1],R2 1.4884500326585517,R_J1.4884500326585521,Rphi1.6323564451155392,Rfull1.4884500326585512 (no lower than vertex).
- `scope`: All1360 hitting line crystals D27–33 have R2≥1.2869,Rphi≥1.4862; far above product vertex minima .392719957/.584176014 and above n5 product target; coset mixtures no improvement; no R2/Rphi≤0; no drop/counterexample/proof/Θ.

**Exact checks/outcomes:**
- 1360 hitting lines D27–33; bestR2 line[0,1,3,2,2] R2=1.286922578024,Rphi1.5010336798,RJ1.235223732407,Rfull1.406787399908
- bestRphi line[1,3,2,2,2] R21.306001904161,Rphi1.486162931279,RJ1.244529935737,Rfull1.451641301183; cosets142 no lower baseline
- all far above product min .392719957/.584176014; no drop/no≤0/no proof/Θ

**Verdict:** VALID NEGATIVE/NUMERIC: P5 line crystals/cosets all R2≥1.2869,Rphi≥1.4862; no improvement over product vertices H×p2; no drop/counterexample
**Proof gaps:** line/coset scans only;no random LP vertices;no global min proof;no all-n;noΘ
**Prior art:** P5 line coset trie/scan standard; internal Phase43
**Receipts:** .../pod_s_spectral/w4_P5_local_search/outputs/01_p5_lines_cosets.json

## P43-CARRIED-ALPHA — VALID CARRIED FINITE/STATE; no asymptotic Theta claim; no complete proof

**Pod:** carried Phase9/13 + my audit  
**Claim:** carried alpha(C7^4),alpha(Q_H²)=21,m4,theta,bounds,B1/B2,c_H.

**Checks:**
- `alpha`: alpha(C7^4) authority ONLY108<=alpha<=112 Lean114;NEVER108 upper;alpha(Q_H²)=21 exact Phase9;alpha(C7²)=10,alpha(C7³)=33;alpha(G')=20,no22-set;m4 exact state1123=15,1112=15,1113=15,0123=14,1122=14,0113=14,0012=10;0112∈{14,15};theta(Q)=5.216754752740535 open;theta-tightness open;Theta(Q)>=sqrt21;no all-n theta rate;noTheta(C7) bound;corridor unchanged.
- `bounds`: R_J/Rfull positivity refuted P6–P21;R2/Rphi positive tested n4/n5/n6/n9/n21 incl G;P5 structural product vertices H×p2 R2.392719957,Rphi.584176014,p1^5 1.319815/1.639785;known P5 line1.48845/1.632356;line best1.286923/1.486163; no random P5 LP vertices; P4 valid vertices positive far above n3/n9;n6 R2min.021955432225,Rphimin.296847404346 other orbit/order;n21 bestR2.050201623218,Rphi1.011856245252;n9 bestR2.006290758767,global Rphi.429682791149 unchanged. Phase33 G3 local rigorous n9 interval RJ+G3∈[.006262318627346,.006262716117766]>0,c3≥.00069581318 not uniform. H u1 Rphi.15249066,R2=RJ=Rfull.08125121;B2 valid minH+.04705074;K2/TK only R2;B1 P2 new min.1703205175864;c_H.027083737 stands;corrected mixture Rfull.403201620267,Rrep.502365052926,per-n.067200270>c_H;c_cap.01915 retracted;Rfull valid/not ordered R2;Q baseline w4 vertex.159996678354<p2.161684483225;p2 min sampled P2 RJ/B2;no Pod T.

**Exact checks/outcomes:**
- alphaC74 only[108,112]Lean114 never108 upper;alphaQH2=21;alphaC7²=10,alphaC7³=33;theta open
- R2/Rphi positive tested n4/n5/n6/n9/n21;P5 product .39272/.584176 best;no random P5 vertices;n9/n21/n6 minima unchanged;G3 local rigorous only;c_H stands;no Pod T

**Verdict:** VALID CARRIED FINITE/STATE; no asymptotic Theta claim; no complete proof
**Proof gaps:** theta-tightness/all-n rate open;no random P5 LP;no uniform R2/Rphi proof;noΘ
**Prior art:** Phase9/13 alpha/entropy
**Receipts:** .../phase9/pod_v_verify/c7-v-w5/README.md §7; .../PHASE42_SYNTHESIS.md

## P43-PRIOR-HYGIENE — PRIOR_ART/HYGIENE

**Pod:** c7-v-w5 prior/hygiene  
**Claim:** Prior art/novelty/hygiene/errata.

**Checks:**
- `prior`: Pn face LP/product vertex injectivity/product R2-Rphi additivity/HiGHS-highspy options standard;internal Phase43;no external prior hit.
- `hygiene`: Root E/S absent poll. No pycache phase43 at poll;no npy from me (Pod S saved vertex_product.npy invalid artifact,not by me). Pod E w4 Phase42 D1 bug now corrected in retry (note D1=u1*Amat); retry highs-ipm time_limit28 status1 time limit primal_status Feasible,no vertex. Pod S w2 highspy four kModelEmpty .08–.22s empty model/API bug NOT genuine infeasibility/timeouts. Pod S w1 product_vertex singular basis solve gave infeasible negative vector with apparent low R2.07366/Rphi.16079; REFUTED artifact/discard; line_vertex singular. Valid structural products H×p2, p1^5 via w3 theorem/values. Pod S w4 lines1360 no lower. Pod S w5 early passfalse. No Pod T;binary npy prior flagged;Pod S npy invalid not used. n5 product targets .392719957/.584176014 unchanged;no drop/no≤0.

**Exact checks/outcomes:**
- prior standard/internal;roots absent;no pycache;w4 D1 corrected/retry timeout;w2 kModelEmpty API bug;w1 invalid negative pseudo-inverse artifact flagged;valid products/lines only
- no random P5 LP vertices;no drop/no≤0;no proof/Θ

**Verdict:** PRIOR_ART/HYGIENE
**Proof gaps:** none
**Prior art:** carried
**Receipts:** outputs/prior_art_phase43.txt

## Summary JSON
```json
{
 "n_candidates": 6,
 "complete_proof_exists": false,
 "answer": "NO complete proof and NO R2/Rphi counterexample for Theta(C7); corridor unchanged3.258840745<=Theta(C7)<=3.317667207; Theta(C7) open. P5 setup/known verified: A=R^{\u22975} shape(3125,16807),nnz3125*3^5=759,375,rank3125,affine dim13682,b=theta^-5=.0024879170669000715,sum implied; Pod E w4 Phase43 retry now correct D1=u1*Amat; known line support2401,res2.6e\u221218,Ea1.816343046713,target1.069576499444,Cfull.077457449500,R2=1.488450032658,Rphi1.632356445115,RJ=Rfull=1.488450032658; Pod S w1/w2 agree. Structural product vertices valid: H\u00d7p2 support1029,Ea1.152316174650,target.678555905266,Cfull.360334759551,R2=.392719957156914,Rphi=.584176013899459,RJ=.315947742545449,Rfull=.342165886701463; equals prior n5 product minima .392719957/.584176014 (NOT below targets); p1^5 support3125 R2=1.319815131038284,Rphi1.639784660981710; p1\u00d7H\u00d7p1 support1225 R2.609177263503966,Rphi.808404527346334. All positive; no drop/no R2/Rphi\u22640. NO random-objective P5 LP vertex at poll: Pod E w4 retry highs-ipm time_limit28 status1 Time limit reached (HiGHS Status13 model_status Time limit reached; primal_status Feasible) time28.1896s successFalse,no p; lp_runs only that. Pod S w2 highspy four attempts all kModelEmpty successFalse,nit\u22121,A_resid null,seconds.08\u2013.22s (presolve on/off,solver default/ipm) = empty-model/API bug NOT genuine timeout/infeasibility;vertices[]. Pod S w1 line_vertex 'Matrix is exactly singular'; its product_vertex singular pseudo-inverse candidate INVALID: x_min\u221215.29375,x_max13.28973,sum1.000000000000012,face_residual.0137366,maxrowres41.987; apparent R2.073664/Rphi.160790 are artifacts; discard. Pod S w4 all1360 hitting lines n5 D27\u201333: best R2 line[0,1,3,2,2] R2=1.286922578024,Rphi1.5010336798,RJ1.235223732407,Rfull1.406787399908; best Rphi line[1,3,2,2,2] R21.306001904161,Rphi1.486162931279,RJ1.244529935737,Rfull1.451641301183; coset mixtures142 best baseline; all far above product min. No random P5 LP vertices/no P5 random R2/Rphi/drop/counterexample; no proof/\u0398; alpha(C7^4)=108 never upper;alpha(Q_H\u00b2)=21;theta open;no Pod T;roots absent poll;no pycache phase43;no npy from me.",
 "key_findings": [
  "P5 A3125x16807 nnz759375 rank3125 dim13682 b.002487917067;known line R2 1.488450033,Rphi1.632356445;Pod E w4 retry D1 corrected",
  "valid structural product vertices H\u00d7p2 R2.392719957157,Rphi.584176013899,RJ.315947742545,Rfull.342165886701 equals product minima not below;p1^5 1.319815131/1.639784661;p1Hp1 .609177264/.808404527",
  "no random P5 LP vertices: w4 highs-ipm time_limit28 status1 time limit primal_status Feasible no p;Pod S w2 highspy4 all kModelEmpty .08\u2013.22s API bug not infeasibility;vertices[];w1 line_vertex singular",
  "Pod S w1 product_vertex singular pseudo-inverse invalid negative x_min\u221215.29,face_residual.0137,maxrowres41.99;low R2.073664/Rphi.160790 artifacts discard",
  "Pod S w4 1360 lines bestR2 1.286922578024 line[0,1,3,2,2],bestRphi1.486162931279 line[1,3,2,2,2],cosets142 baseline;far above product min;no drop/no\u22640/no proof/no\u0398;alphaC74 only[108,112]never108 upper;no Pod T"
 ],
 "receipts": [
  "README.md",
  "submission.json",
  "submission.md",
  "outputs/prior_art_phase43.txt"
 ]
}
```
