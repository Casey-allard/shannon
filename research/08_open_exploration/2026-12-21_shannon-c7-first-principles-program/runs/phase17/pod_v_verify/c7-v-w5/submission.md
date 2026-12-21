# c7-v-w5 Phase-17 submission — R_J valid positive tested; R_full valid lower bound (root misclassified); n6 nonproduct samples; alpha record

**No complete proof of Theta(C7); corridor unchanged.** NO complete proof of Theta(C7); corridor unchanged3.258840745<=Theta(C7)<=3.317667207; Theta(C7) open. Phase17 no uniform inductive/coordinate-chain proof or counterexample. New valid R_J=Σ−ln(E C_i)−target by per-level Jensen ≤R2; positive all tested min+.0812512111 H n3 u1 (E C=[.58784718,1,1],c=.02708374); w2 53 points any_R_J_le0 False, w4 22 rows, w1 23+9, w5 PASS; values p1.20499990,p2.23469653,p1².40999981,p1³.61499971,p1⊗p2.43969643,H.08125121,Hdef.16662106,uniform.70359941/1.40719882/2.11079823,S62.21074461,S65orig.23244166,p*.25273391,S20.19338871,BranchA.20850467,H².16250242=2H,p1⁴.81999961 etc; additive; not ordered vs Rrep (p2.23470<.25356;p*.25273>.22823). R_J per-coordinate delta H [+.381276,−.150012,−.150012] sum.081251; 6 individual negative drifts; prefix sums positive tested (H min.081251,p2.187221,S62.179926,S20.142777), grouping H levels2+3−.300024 negative; KKT residuals~1e−16; no potential/induction. R_full valid lower bound: H(K_x)≥−ln C_x (Rényi2 full row), H(Y|X)≥Σp_x(−ln C_x)≥−ln(Σp_x C_x)=−ln C_full (Jensen over x), C_full=E_qΣK_x(y)²=m^-2Σp_xp_y²W². Root §2 'empirical only NOT proved valid' is INCORRECT/overconservative; per-x test comparing sequential Σ−lnCi to −lnC_x irrelevant. Arbitrary-joint w3 q1(.9,.05,.05),c2(.9,.5,.5),C1.815 giving ElnZ−lnCfull−.056048 only shows R_full≤R2 not theorem (R_full>R2 possible); both can be valid below H−L. R_full values positive p1.20499990,p2.26091468,p1⊗p2.46591458,p2².52182935,H.08125121,uniform.70359941/1.40719882/2.11079823,S62.24157123,S65.259485,p*.23834819,S20.21028498,p1⁴.81999961,H².16250242; w1 all32 aggregate≤R2; no counterexample to R_full validity/positivity. n6 nonproduct: H×H baseline Rphi.3049813259076658,R2.1625024221773247; w1 5 exact values mix α.9/.1 Rphi.62249103356,R2.39815190874,α.5 1.08657318118/.91678989774; w2 HxH-Q t.1 .57084159373/.35386434671,t.5 .95564995933/.78130569605,QxQ1.08657318118/.91678989774; w3 4 exact baseline+3: two H_g⊗H_h mixes Rphi1.20124595368,R2 1.02918985045, H_dir124 self1.08657318118/.91678989774; w5 coset t.001 .31279794101/.16520327587,t.01 .36010745326/.18953441257,t.1 .62430450214/.42754130082. All >H×H and positive; smallest delta+.0078166; no lower/≤0. Samples only, no n6 gradient/global optimization; w4 H6 hyperplane p_outer ker(1,2,3,1,2,3) support16807 feasible tangent/nonproduct complement101588; H6 Rphi/R2 not evaluated at poll, open; no certified lower bound beyond baseline. alpha(C7^4) only108≤alpha≤112 Lean114 never108 upper; alpha(Q_H²)=21 carried; m4 state; theta open; no Pod T. No complete proof. LATE n6 outer evaluation17:50:58-17:51:07: H6 hyperplane p_outer=uniform ker(1,2,3,1,2,3),support16807,Rphi=2.46088730935,R2=2.30191148943,target1.85861835732,c.41014788489,c2.38365191491 (110.9s) >> H×H baseline .30498133/.16250242. Still no nonproduct sample lower/≤0; no n6 global optimization/lower bound. 


## P17-RJ-BOUND — VALID NEW INTERMEDIATE LOWER BOUND R_J; positive tested numerically, no uniform/induction proof; no counterexample

**Pod:** Pod E root/w1-w5 + Pod V w1/w2 + my audit  
**Claim:** New intermediate R_J=Σ−ln(E C_i)−target positivity/uniform proof/induction claims.

**Checks:**
- `validity`: R_J≤R2 by Jensen per level E[−ln C_i]≥−ln E C_i; R2 valid; no support-EL use. Not ordered vs R_rep (p2 RJ.23469653<Rrep.25355816; p* RJ.25273391>Rrep.22822529).
- `values`: All tested positive min H n3 u1+.0812512111 (E C=[.58784718,1,1],RJ/n.027083737); w2 53 points any_R_J_le0 False, all RJ≤R2, any R2/Rphi/Rrep≤0 False; w4 22 rows min same any<=0 []; w1 23 direct+9 products; w5 PASS. p1 .20499990;p2 .23469653;p1².40999981;p1³.61499971;p1⊗p2.43969643;H .08125121;Hdef .16662106;uniform .70359941/1.40719882/2.11079823;S62 .21074461;S65orig .23244166;p* .25273391;S20 .19338871;BranchA .20850467;p1⁴.81999961;p2².46939306;S20².38677742;H×H.16250242=2H;H³.24375363;H⁴.32500484;p1⁵1.02499952;p1⁶1.22999942;p2³.70408959;H⊗p1.28625111;H⊗p2.31594774. Product/tensor additive verified to≤1e−12.
- `induction_obstruction`: Per-coordinate delta_i=−ln(EC_i)−E[a_i]ln1/s: H deltas [+.381276,−.150012,−.150012] sum.081251; Hdef[.47483,−.15410,−.15410]; S62[.17993,+.03920,−.00838]; S65[.18942,+.05580,−.01279]; p2[.18722,+.04748]; p* .11786,.08566,.04921. 6 individual negative drifts; equal-share also negative late deterministic rows; prefix sums positive all tested (H minprefix.081251,p2.187221,S62.179926,S20.142777), grouping H levels2+3 drift−.300024 negative. KKT W^⊗n p≥m1 residuals ~1e−16. No pointwise/grouped/potential/induction inequality proved; no slicing induction; tensor additivity only products; nonlinear p2/S62/S65/p* exist. No certified counterexample to RJ; no uniform c>0 proof.

**Exact checks/outcomes:**
- RJ valid Jensen; positive all tested min+.0812512111 H; w2 53/w4 22/w1 32/w5
- 6 individual negative drifts, prefix positive empirical, H grouped drift-.300; no induction potential
- no RJ<=0; no uniform proof

**Verdict:** VALID NEW INTERMEDIATE LOWER BOUND R_J; positive tested numerically, no uniform/induction proof; no counterexample
**Proof gaps:** uniform RJ≥c n unproved; pointwise/potential negative drifts; no TRMI proof
**Prior art:** Jensen inequality/Rényi2/chain rule standard
**Receipts:** .../pod_e_entropy/PHASE17_RESULTS.md; .../pod_e_entropy/members/c7-e-w1/outputs/rj_bound.json; .../pod_e_entropy/members/c7-e-w2/outputs/01_rj_search.json; .../pod_e_entropy/members/c7-e-w4/outputs/rj_analysis.log

## P17-RFULL-BOUND — VALID NEW INTERMEDIATE LOWER BOUND R_full (proof verified by me); root §2 classification empirical/unproved is OVERCONSERVATIVE/incorrect, arbitrary-joint counterexample only breaks R_full≤R2 hierarchy

**Pod:** Pod E w1/w3/w5 root + my proof audit  
**Claim:** R_full:=−ln C_full−target, C_full=E_q[ΣK_x(y)²]=m^-2Σp_x p_y²W²; root says empirical/unproved; per-x sequential test fails11/21 at p2; arbitrary-joint R_full≤R2 counterexample.

**Checks:**
- `valid_proof`: For each x, H(K_x)≥−ln C_x where C_x:=Σ_yK_x(y)² (Rényi2 full-row); weights p_x sum1: H(Y|X)=Σp_xH(K_x)≥Σp_x(−ln C_x)≥−ln(Σp_xC_x)=−ln C_full (Jensen, −ln convex). C_full=Σp_xC_x. Hence H(Y|X)−target≥R_full: VALID lower bound on H−L. Per-x sequential test Σ_iE[−lnC_i|X=x] vs −ln C_x irrelevant. Root §2 claim 'empirical only, NOT proved valid' is incorrect.
- `ordering`: R_full≤R2 is NOT a theorem: root w3 arbitrary joint q1=(.9,.05,.05),c2=(.9,.5,.5),C1=.815 gives E lnZ−ln Cfull=.056048−? =−.056048 (R_full>R2) — only disproves hierarchy, not validity below H−L. For actual structured q tested R_full≤R2 all w1 32 rows. R_full not ordered vs RJ/Rrep: p2 Rfull.26091468>Rrep.25355816>RJ.23469653; p*.23834819>Rrep.22822529 but<RJ.25273391.
- `values`: All positive tested: p1 .20499990;p2 .26091468;p1⊗p2 .46591458;p2².52182935;H .08125121;uniform .70359941/1.40719882/2.11079823;S62.24157123;S65.25948500;p*.23834819;S20.21028498;p1⁴.81999961;H².16250242;p1⁵1.02499952;p2³.78274403. w1 aggregate Rfull≤R2 all32; w3 02_Rfull_check matches; w1 per-x sequential failure11/21 irrelevant. No uniform R_full≥c n proof; no counterexample to R_full positivity/H≥R_full. Root w3/w5 should record R_full valid intermediate, not empirical only; my two interim messages to lead.

**Exact checks/outcomes:**
- valid proof Rfull≤H−L via H(Kx)≥−lnCx + Jensen over x; per-x sequential test irrelevant
- arbitrary-joint counterexample only refutes Rfull≤R2 ordering; root 'unproved/empirical' misclassification
- positive all tested min+.08125121; no uniform proof

**Verdict:** VALID NEW INTERMEDIATE LOWER BOUND R_full (proof verified by me); root §2 classification empirical/unproved is OVERCONSERVATIVE/incorrect, arbitrary-joint counterexample only breaks R_full≤R2 hierarchy
**Proof gaps:** uniform Rfull≥c n unproved; not ordered with R2/RJ/Rrep; no counterexample to validity
**Prior art:** Rényi2/Jensen classical; Phase16 full-row collision
**Receipts:** .../pod_e_entropy/members/c7-e-w1/outputs/rfull_bound.json; .../pod_e_entropy/members/c7-e-w3/outputs/02_Rfull_check.json

## P17-N6-NONPRODUCT — VALID PARTIAL/NUMERIC: n6 nonproduct samples positive above H×H; no lower found; NO global optimum/certified lower bound; H6 outer evaluated: Rphi2.46088731,R2 2.30191149; OPEN

**Pod:** Pod S w1/w2/w3/w4/w5 + my audit  
**Claim:** Phase17 n6 non-product Rphi/R2 optimization/local optima/counterexamples/certified lower bound.

**Checks:**
- `baseline`: H×H n6 H=uniform on hyperplane x0+2x1+3x2=0 product: Rphi .3049813259076658,R2 .1625024221773247,target.9000740940114079,c.050830220984611,c2.027083737029554
- `mixes`: w1 01_n6_mixtures 5 values baseline + mix H1H2/H2H1 α.5 Rphi1.08657318118,R2.91678989774 support4753 (~20s); α.9/.1 Rphi.62249103356,R2.39815190874; symmetric. w2 HxH vs QxH t.1 Rphi.57084159373,R2.35386434671;t.5 Rphi.95564995933,R2.78130569605;QxQ1.08657318118/.91678989774. w3 01_scan_n6 4 exact base+3 mixes: H_g⊗H_h g=h=(1,0,0),(1,1,1):Rphi1.20124595368,R2 1.02918985045,support4802; H_dir124⊗ itself: Rphi1.08657318118,R2.91678989774,support4753. w5 sparse audit coset mix t.001 Rphi.31279794101,R2.16520327587,t.01 .36010745326/.18953441257,t.1 .62430450214/.42754130082. All positive and >baseline; smallest delta .0078166 at t.001; no lower/<=0 candidate found.
- `scope`: Only small set exact samples (w1 5,w3 4,w2 3,w5 3; overlaps); no exhaustive n6 optimization/SLSQP/gradient at n6; no certified lower bound beyond best-known baseline; w4 structure: H×H vertex, face dim102024, product tangent dim436, nonproduct complement101588; nonproduct H6 hyperplane p_outer=uniform ker(1,2,3,1,2,3) support16807,D6 coset counts105/104..., m=theta^-6, z feasible outside≥0; H6 Rphi/R2 NOT evaluated in outputs at poll (w1_n6 only P11/P22, w3 outer no output), so nonproduct behavior at H6 open. n3 P3 optimization Phase16 H best local; no global proof; ordinary Hessian at H does not exist (φ not C² at deterministic rows); no n6 proof. No theta-tightness/Θ implication. LATE EVAL: Pod S lead/w3 p_outer H6=ker(1,2,3,1,2,3) uniform support16807 evaluated17:50:58–17:51:07: Rphi2.460887309353969,R2 2.3019114894321,Ephi4.31950566667,EH4.39259777711,target1.85861835732,c.41014788489,c2.38365191491,110.9s. Far above baseline; no lower/≤0; samples only, no global optimum/lower proof.

**Exact checks/outcomes:**
- n6 samples all >H×H baseline; mix values .622,.571,.955,1.086,1.201; coset small t .3128; no <=0/lower
- only sparse sample, no gradient optim/global bound; H6 hyperplane nonproduct candidate evaluated at17:50:58: Rphi2.46088731,R2 2.30191149 >>baseline
- w4 structure tangent feasible; no candidate near drop
- late H6 outer p_outer Rphi2.46088731,R2 2.30191149 >> baseline .30498/.16250; still samples only no global bound

**Verdict:** VALID PARTIAL/NUMERIC: n6 nonproduct samples positive above H×H; no lower found; NO global optimum/certified lower bound; H6 outer evaluated: Rphi2.46088731,R2 2.30191149; OPEN
**Proof gaps:** n6 nonproduct global minimum unproved; sample set small; H6 hyperplane not evaluated; no gradient optimization; no counterexample to positivity
**Prior art:** sparse exact sequential evaluator internal; Rphi/R2 definitions standard
**Receipts:** .../pod_s_spectral/w1_n6_eval_face/outputs/01_n6_mixtures.json; .../pod_s_spectral/w3_sample_bounds/outputs/01_scan_n6.json; .../pod_s_spectral/w2_mixture_optim/outputs/01_hxh_q_mixtures.json; .../pod_s_spectral/w4_n6_tangent_theory/outputs/01_n6_structure.json

## P17-CARRIED-ALPHA — VALID CARRIED FINITE/STATE; no asymptotic Theta claim

**Pod:** carried Phase9/13 + my audit  
**Claim:** carried alpha(C7^4) record, alpha(Q_H²)=21, m4 state, theta status.

**Checks:**
- `alpha`: alpha(C7^4) authority ONLY108<=alpha<=112 (Lean114); NEVER108 upper; corrected upper via112 m<=16. alpha(Q_H²)=21 exact finite Phase9 (my independent normalized binary MILP kInfeasible204.55s/nodes18038; w3 402.92s/17697; w1 247.42s/18038; max-a kOptimal a3; fixedW a1-3 all kInfeasible); alpha(G')=20,no22-set. m4 exact:1123=15,1112=15,1113=15,0123=14,1122=14,0113=14,0012=10;0112 in{14,15} (my independent no16_0112 confirmed<=15); theta(Q)=5.216754752740535 open; theta-tightness open; finite Theta(Q)>=sqrt21=4.582575695,lift1029 rate3.1773805237,alpha(Q^3)>=84,alpha(Q^4)>=441,delta2=.2283533875; no all-n theta rate; no Theta(C7) bound; corridor unchanged.
- `podT`: No Pod T phase17 dir; carried E77_0,10,11,24 sealed remaining5 numeric; no Q=3/Q~<theta.

**Exact checks/outcomes:**
- alphaC74 only[108,112] Lean114 never108 upper; alphaQH2=21 carried; m4 exact state; theta open
- no Pod T; no complete proof

**Verdict:** VALID CARRIED FINITE/STATE; no asymptotic Theta claim
**Proof gaps:** theta-tightness/all-n rate open; no complete proof
**Prior art:** Phase9/13 alpha
**Receipts:** .../phase9/pod_v_verify/c7-v-w5/README.md §7; .../PHASE16_SYNTHESIS.md

## P17-PRIOR-HYGIENE — PRIOR_ART/HYGIENE

**Pod:** c7-v-w5 prior/hygiene  
**Claim:** Prior art/novelty/hygiene/errata.

**Checks:**
- `prior`: Jensen inequality per level R_J, Rényi-2 full-row collision R_full, chain rule and tensor additivity are standard; induction/potential proof internal unproved; no new external prior hit.
- `hygiene`: Root E PHASE17_RESULTS §2 misclassifies R_full as empirical/unproved based on per-x sequential test and arbitrary-joint R_full≤R2 failure; corrected by my two interim messages: R_full is a valid lower bound on H−L (H(K_x)≥−ln C_x + Jensen over x); arbitrary-joint only breaks ordering vs R2 (R_full>R2 possible); per-x sequential test irrelevant. Root E should update w3/w5 narrative. Root R_J is valid Jensen; values match; w4 6 individual negative drifts and prefix-positive empirical; no pointwise proof; H boundary ordinary Hessian not exist; Phase16 raw Hessian not certificate. w1_n6 appeared17:50:03; w3 outer scripts no output; w5 sparse audit PASS. Pod E root17:49:58 present (updated); Pod S root absent at poll; Pod E/V/S dirs; no Pod T; no pycache from me.

**Exact checks/outcomes:**
- prior standard/internal; R_full correctness correction to root; R_J valid; no induction proof
- H negative drift/prefix empirical; no n6 global; roots E present S absent poll; no Pod T
- no complete proof

**Verdict:** PRIOR_ART/HYGIENE
**Proof gaps:** none
**Prior art:** carried
**Receipts:** outputs/prior_art_phase17.txt

## Summary JSON
```json
{
 "n_candidates": 5,
 "complete_proof_exists": false,
 "answer": "NO complete proof of Theta(C7); corridor unchanged3.258840745<=Theta(C7)<=3.317667207; Theta(C7) open. Phase17 no uniform inductive/coordinate-chain proof or counterexample. New valid R_J=\u03a3\u2212ln(E C_i)\u2212target by per-level Jensen \u2264R2; positive all tested min+.0812512111 H n3 u1 (E C=[.58784718,1,1],c=.02708374); w2 53 points any_R_J_le0 False, w4 22 rows, w1 23+9, w5 PASS; values p1.20499990,p2.23469653,p1\u00b2.40999981,p1\u00b3.61499971,p1\u2297p2.43969643,H.08125121,Hdef.16662106,uniform.70359941/1.40719882/2.11079823,S62.21074461,S65orig.23244166,p*.25273391,S20.19338871,BranchA.20850467,H\u00b2.16250242=2H,p1\u2074.81999961 etc; additive; not ordered vs Rrep (p2.23470<.25356;p*.25273>.22823). R_J per-coordinate delta H [+.381276,\u2212.150012,\u2212.150012] sum.081251; 6 individual negative drifts; prefix sums positive tested (H min.081251,p2.187221,S62.179926,S20.142777), grouping H levels2+3\u2212.300024 negative; KKT residuals~1e\u221216; no potential/induction. R_full valid lower bound: H(K_x)\u2265\u2212ln C_x (R\u00e9nyi2 full row), H(Y|X)\u2265\u03a3p_x(\u2212ln C_x)\u2265\u2212ln(\u03a3p_x C_x)=\u2212ln C_full (Jensen over x), C_full=E_q\u03a3K_x(y)\u00b2=m^-2\u03a3p_xp_y\u00b2W\u00b2. Root \u00a72 'empirical only NOT proved valid' is INCORRECT/overconservative; per-x test comparing sequential \u03a3\u2212lnCi to \u2212lnC_x irrelevant. Arbitrary-joint w3 q1(.9,.05,.05),c2(.9,.5,.5),C1.815 giving ElnZ\u2212lnCfull\u2212.056048 only shows R_full\u2264R2 not theorem (R_full>R2 possible); both can be valid below H\u2212L. R_full values positive p1.20499990,p2.26091468,p1\u2297p2.46591458,p2\u00b2.52182935,H.08125121,uniform.70359941/1.40719882/2.11079823,S62.24157123,S65.259485,p*.23834819,S20.21028498,p1\u2074.81999961,H\u00b2.16250242; w1 all32 aggregate\u2264R2; no counterexample to R_full validity/positivity. n6 nonproduct: H\u00d7H baseline Rphi.3049813259076658,R2.1625024221773247; w1 5 exact values mix \u03b1.9/.1 Rphi.62249103356,R2.39815190874,\u03b1.5 1.08657318118/.91678989774; w2 HxH-Q t.1 .57084159373/.35386434671,t.5 .95564995933/.78130569605,QxQ1.08657318118/.91678989774; w3 4 exact baseline+3: two H_g\u2297H_h mixes Rphi1.20124595368,R2 1.02918985045, H_dir124 self1.08657318118/.91678989774; w5 coset t.001 .31279794101/.16520327587,t.01 .36010745326/.18953441257,t.1 .62430450214/.42754130082. All >H\u00d7H and positive; smallest delta+.0078166; no lower/\u22640. Samples only, no n6 gradient/global optimization; w4 H6 hyperplane p_outer ker(1,2,3,1,2,3) support16807 feasible tangent/nonproduct complement101588; H6 Rphi/R2 not evaluated at poll, open; no certified lower bound beyond baseline. alpha(C7^4) only108\u2264alpha\u2264112 Lean114 never108 upper; alpha(Q_H\u00b2)=21 carried; m4 state; theta open; no Pod T. No complete proof. LATE n6 outer evaluation17:50:58-17:51:07: H6 hyperplane p_outer=uniform ker(1,2,3,1,2,3),support16807,Rphi=2.46088730935,R2=2.30191148943,target1.85861835732,c.41014788489,c2.38365191491 (110.9s) >> H\u00d7H baseline .30498133/.16250242. Still no nonproduct sample lower/\u22640; no n6 global optimization/lower bound. ",
 "key_findings": [
  "R_J valid Jensen intermediate; positive all tested min+.0812512111 H; no RJ\u22640; not ordered vs Rrep; no uniform proof",
  "6 individual negative per-coordinate drifts; prefix positive empirical; grouping H2+3\u2212.3000; no induction/potential",
  "R_full valid lower bound via full-row R\u00e9nyi2+Jensen over x; root empirical/unproved classification incorrect; arbitrary-joint only breaks R_full\u2264R2 ordering",
  "n6 nonproduct samples all >H\u00d7H baseline; H6 hyperplane candidate evaluated later: Rphi2.46088731,R2 2.30191149 >> baseline; no n6 global optimization/lower bound",
  "alphaC74 only[108,112] never108 upper; alphaQH2=21; theta open; no Pod T",
  "LATE H6 p_outer evaluated Rphi2.46088731,R2 2.30191149 >>baseline; no n6 lower/negative sample; samples only"
 ],
 "receipts": [
  "README.md",
  "submission.json",
  "submission.md",
  "outputs/prior_art_phase17.txt"
 ]
}
```
