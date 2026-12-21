# c7-v-w5 Phase-18 submission — R_J/R_full valid bounds; no negative/below-H optimizer found; R_full ordering sign correction; alpha record

**No complete proof of Theta(C7); corridor unchanged.** NO complete proof of Theta(C7); corridor unchanged3.258840745<=Theta(C7)<=3.317667207; Theta(C7) open. Phase18 searches no R_J≤0/R_full≤0 and no below-H value; both valid lower bounds min H n3 u1+.081251211088653 (E C=[.58784718,1,1],Cfull.58784718,target.450037047,c.027083737); H×H .162502422177=2H; p1 n1 both.2049999034; p2 n2 RJ.2346965315,Rfull.2609146756,R2.3114687461; p1⊗p2 .4396964349/.4659145790; S62 .21074461/.24157123; S65orig .23244166/.25948500; p*.25273391/.23834819; S20 .19338871/.21028498; uniform both .70359941/1.40719882/2.11079823. My independent evaluator p1/p2/uniform n2 matches w5/Pod V: p1 both.2049999034,Cfull.7097372833; p2 RJ.234696531457,Rfull.260914675613,Cfull.612973524595; uniform n2 both1.40719882157. Optimization: Pod S w1 P3 SLSQP from H_eps returns H RJ.08125121104,Rfull.08125121109; one Rfull start failed nit1 .08243865>H; 12 random vertices min both.48490059; slopes H→vertices min RJ1.64067,Rfull1.04471; H→uniform2.19117/1.18632; gap finite/analytic match. Pod E w2 98 P3 points min both H any≤0 false; 7 slopes positive; projected gradient interior Rfull .093238→.081731238 >H. Pod E w1 n1 p1 both.2049999034; n2 best p2 RJ.23469653,Rfull.26091468; n3 500 mixtures/100 dirs min H. Pod E w4 192 rows any RJ≤0[]/Rfull≤0[] min H; n6 rays positive Rfull t.001 .163222/.163888,t.01 .16989/.17651,t.05 .20383>baseline.162502. Pod S w3 random n3 min RJ.50921/Rfull.47428; mixtures .5758/.49898; coset lines min H. Pod S w2 n6 p_outer RJ2.23911226,Rfull2.18475050,R2 2.30191149 far above; ray t.001 RJ.16465423,Rfull.16294622>HxH. All positive no below-H/no≤0; local/numeric finite only, no global/uniform proof; H boundary non-C²/deterministic rows, no Hessian certificate; interior negative gradients no contradiction. R_full validity: valid by full-row Rényi2+Jensen over x; R_full≤R2 not theorem: arbitrary joint q1(.9,.05,.05),c2(.9,.5,.5),C1.815 gives ElnZ−lnCfull−.056048 => R_full−R2+.056048>0, only ordering failure not invalidity; both valid below H−L. Phase17 synthesis/Pod E brief accept; earlier root empirical/unproved misclassification corrected. alpha(C7^4) only108≤alpha≤112 Lean114 never108 upper; alpha(Q_H²)=21 carried; m4 state; theta open; no Pod T. Root docs absent at poll. No complete proof. ORDERING SIGN CORRECTION: arbitrary joint q1=(.9,.05,.05),c2=(.9,.5,.5),C1=.815 has ElnZ=-.3687063479,lnCfull=-.3126580585; R2-Rfull=+.0560482894>0 => R_full=.3126580585<R2=.3687063479. The inequality HOLDS; Phase17 w3 'fails' label was a sign error retracted in Phase18 root E. No counterexample to R_full<=R2 known; universal unproved; all tested structured q satisfy it. R_full not ordered vs RJ/Rrep (p2 Rfull.26091468>Rrep.25355816>RJ.23469653). My Phase17 statement R_full>R2 possible was sign-reversed; erratum sent lead17:59; Phase17 read-only files retain error, this Phase18 corrects.


## P18-RJ-RFULL-OPTIMIZATION — VALID NUMERIC/PARTIAL: no negative or below-H candidate found; best known H .0812512111; global/uniform positivity OPEN

**Pod:** Pod E w1-w5, Pod S w1-w5, Pod V w1/w4 + my independent evaluator audit  
**Claim:** Phase18 direct optimization/search for R_J≤0/R_full≤0 or values below H (.08125121) / proof uniform positivity.

**Checks:**
- `results`: All searches positive, none below H. Min both remains H n3 u1 +.081251211088653. Pod S w1 P3 SLSQP returns H; 12 random vertices min both .48490059; min slopes from H RJ1.64067,Rfull1.04471; H→uniform slopes2.19117/1.18632. Pod E w2 98 points min both H any≤0 false; projected gradient interior .093238→.081731238 >H. Pod E w1 n1 p1 .2049999,n2 p2 RJ.23469653/Rfull.26091468,n3 500 mix/100 dir min H. Pod E w4 192 rows any≤0 [] min H; n6 rays positive. Pod S w3 random n3 min RJ.50921/Rfull.47428; mixtures .5758/.49898; coset lines min H. Pod S w2 n6 p_outer RJ2.23911/Rfull2.18475 far above; ray t.001 RJ.164654/Rfull.162946 >HxH. My independent p1/p2/uniform n2 evaluator matches w5 PASS: p1 both.2049999034; p2 RJ.234696531457,Rfull.260914675613,R2.311468746068; uniform n2 both1.40719882157.
- `scope`: Direct local/numeric optimization/multistart/random/rays/mixtures; no global proof uniform c>0; no certified Hessian/convexity at H boundary (ordinary Hessian nonexistent; deterministic rows C=1); interior negative gradients not contradiction; SLSQP failed nit1 at .08243865 >H. No R_J≤0/R_full≤0 counterexample; no below-H value found. R_J and R_full valid; R2/Rphi valid; Rfull not necessarily ordered R2. No TRMI proof.

**Exact checks/outcomes:**
- min both H .0812512111; no ≤0/no below-H in w1/w2/w3/w4/w5 and my independent p1/p2/uniform
- n6 rays/p_outer positive above HxH; all tested positive
- only local/numeric; no global/uniform/Hessian proof

**Verdict:** VALID NUMERIC/PARTIAL: no negative or below-H candidate found; best known H .0812512111; global/uniform positivity OPEN
**Proof gaps:** uniform RJ≥cn/Rfull≥cn unproved; H boundary nonsmooth; local optim/SLSQP/rays not global certificate; no counterexample
**Prior art:** Jensen/Rényi bounds and SLSQP/Powell internal; no new external prior hit
**Receipts:** outputs/rj_rfull_independent_check.txt; .../pod_e_entropy/members/c7-e-w2/outputs/01_face_opt.json; .../pod_s_spectral/w1_n3_rj_rfull/outputs/02_optimize_jfull.json; .../pod_s_spectral/w2_n6_rj_rfull/outputs/01_validate_ray.json

## P18-RFULL-ORDERING — VALID CORRECTION: R_full valid fourth intermediate lower bound; arbitrary-joint also satisfies R_full<R2 (sign error retracted; no counterexample to R_full<=R2); universal ordering unproved; earlier root empirical/unproved overclaim rejected; my Phase17 sign erratum corrected

**Pod:** Phase17 synthesis + Pod E w3/w5 + my proof audit  
**Claim:** R_full validity, ordering vs R2, arbitrary-joint sign and root status.

**Checks:**
- `validity`: R_full=-ln C_full-target valid lower bound H-L: H(K_x)>=-ln C_x (full-row Renyi2); average>=sum p_x(-ln C_x)>=-ln sum p_x C_x=-ln C_full (Jensen). C_full=E_q sum K_x(y)^2=m^-2 sum p_x p_y^2 W^2. Phase17 synthesis and Phase18 root E accept valid.
- `ordering`: R_full<=R2 NOT refuted; Phase17 w3 sign error retracted. q1=(.9,.05,.05),c2=(.9,.5,.5),C1=.815: E_lnZ=-.36870634788931256, ln C_full=-.312658058521958, ElnZ-lnCfull=-.056048289367. R2-R_full=-(ElnZ-lnCfull)=+.056048289367>0 => R_full=.3126580585 < R2=.3687063479; inequality HOLDS at this arbitrary joint. w3 Phase17 fails label was wrong; Phase18 root E correction correct. No counterexample to R_full<=R2 known; universal unproved; all tested structured q satisfy it. R_full not ordered vs R_J/R_rep (p2 Rfull.26091468>Rrep.25355816>RJ.23469653; p*.23834819>Rrep.22822529 but<RJ.25273391; H/uniform/p1 powers equal).
- `my_phase17_erratum`: I had mis-signed Phase17 as R_full>R2 possible from ElnZ-lnCfull=-.056; correct computation gives R2-Rfull=+.056 so R_full<R2. Erratum sent lead17:59; Phase17 read-only deliverable files retain the sign error; Phase18 supersedes. No effect on R_full validity or Phase18 optimizer/numeric results.

**Exact checks/outcomes:**
- valid proof full-row Renyi2+Jensen; arbitrary-joint gives R2-Rfull+.056048>0 so R_full<R2 (holds), not counterexample
- all tested satisfy R_full<=R2; universal unproved; R_full not ordered vs RJ/Rrep
- w3/Phase17 sign error retracted; Phase18 root E correct; my Phase17 erratum recorded

**Verdict:** VALID CORRECTION: R_full valid fourth intermediate lower bound; arbitrary-joint also satisfies R_full<R2 (sign error retracted; no counterexample to R_full<=R2); universal ordering unproved; earlier root empirical/unproved overclaim rejected; my Phase17 sign erratum corrected
**Proof gaps:** ['R_full uniform c>0 unproved; R_full<=R2 universal unproved but no counterexample known; R_full not ordered vs RJ/Rrep', 'R2/RJ<=H-L; Rrep<=R2<=Rphi']
**Prior art:** Phase17 synthesis/Pod E brief; Renyi/Jensen classical
**Receipts:** .../PHASE17_SYNTHESIS.md; .../pod_e_entropy/PHASE18_BRIEF.md; .../pod_s_spectral/w5_phase18_audit/outputs/rj_audit.log; .../phase17/pod_e_entropy/members/c7-e-w3/outputs/02_Rfull_check.json

## P18-CARRIED-ALPHA — VALID CARRIED FINITE/STATE; no asymptotic Theta claim

**Pod:** carried Phase9/13 + my audit  
**Claim:** carried alpha(C7^4) record, alpha(Q_H²)=21, m4 state, theta status.

**Checks:**
- `alpha`: alpha(C7^4) authority ONLY108<=alpha<=112 (Lean114); NEVER108 upper; corrected upper via112 m<=16. alpha(Q_H²)=21 exact finite Phase9 (my independent normalized binary MILP kInfeasible204.55s/nodes18038; w3 402.92s/17697; w1 247.42s/18038; max-a kOptimal a3; fixedW a1-3 all kInfeasible); alpha(G')=20,no22-set. m4 exact:1123=15,1112=15,1113=15,0123=14,1122=14,0113=14,0012=10;0112 in{14,15} (my independent no16_0112 confirmed<=15); theta(Q)=5.216754752740535 open; theta-tightness open; finite Theta(Q)>=sqrt21=4.582575695,lift1029 rate3.1773805237,alpha(Q^3)>=84,alpha(Q^4)>=441,delta2=.2283533875; no all-n theta rate; no Theta(C7) bound; corridor unchanged.
- `podT`: No Pod T phase18 dir; carried E77_0,10,11,24 sealed remaining5 numeric; no Q=3/Q~<theta.

**Exact checks/outcomes:**
- alphaC74 only[108,112] Lean114 never108 upper; alphaQH2=21 carried; m4 exact state; theta open
- no Pod T; no complete proof

**Verdict:** VALID CARRIED FINITE/STATE; no asymptotic Theta claim
**Proof gaps:** theta-tightness/all-n rate open; no complete proof
**Prior art:** Phase9/13 alpha
**Receipts:** .../phase9/pod_v_verify/c7-v-w5/README.md §7; .../PHASE17_SYNTHESIS.md

## P18-PRIOR-HYGIENE — PRIOR_ART/HYGIENE

**Pod:** c7-v-w5 prior/hygiene  
**Claim:** Prior art/novelty/hygiene/errata.

**Checks:**
- `prior`: Jensen per-level R_J, full-row Rényi2/Jensen R_full, SLSQP/Powell multistart, ray/mixture optimization internal/standard; no new external prior hit; no induction/potential proof.
- `hygiene`: Phase17 synthesis correctly restores R_full valid, not ordered vs R2; arbitrary-joint −.056 is R_full>R2 sign not invalidity. Pod E Phase18 brief agrees. Phase18 root docs absent at final poll (Pod E/S/V worker outputs present); my independent evaluator p1/p2/uniform matches w5 PASS and Pod V w1; w1 gradients finite-diff/analytic match; SLSQP failures/Rfull one failed nit1 at .08243865>H not hidden as success; interior gradients negative but H constrained/boundary; no Hessian certificate/H boundary φ kink; Pod S n6 p_outer/rays/pure samples all above HxH; no n6 global optimization; no .npy from me; no Pod T; no pycache from me.

**Exact checks/outcomes:**
- prior standard/internal; Rfull validity/ordering correction; roots absent at poll; no overclaim beyond local
- all optimization local/numeric; no global proof; no counterexample
- no complete proof

**Verdict:** PRIOR_ART/HYGIENE
**Proof gaps:** none
**Prior art:** carried
**Receipts:** outputs/prior_art_phase18.txt

## Summary JSON
```json
{
 "n_candidates": 4,
 "complete_proof_exists": false,
 "answer": "NO complete proof of Theta(C7); corridor unchanged3.258840745<=Theta(C7)<=3.317667207; Theta(C7) open. Phase18 searches no R_J\u22640/R_full\u22640 and no below-H value; both valid lower bounds min H n3 u1+.081251211088653 (E C=[.58784718,1,1],Cfull.58784718,target.450037047,c.027083737); H\u00d7H .162502422177=2H; p1 n1 both.2049999034; p2 n2 RJ.2346965315,Rfull.2609146756,R2.3114687461; p1\u2297p2 .4396964349/.4659145790; S62 .21074461/.24157123; S65orig .23244166/.25948500; p*.25273391/.23834819; S20 .19338871/.21028498; uniform both .70359941/1.40719882/2.11079823. My independent evaluator p1/p2/uniform n2 matches w5/Pod V: p1 both.2049999034,Cfull.7097372833; p2 RJ.234696531457,Rfull.260914675613,Cfull.612973524595; uniform n2 both1.40719882157. Optimization: Pod S w1 P3 SLSQP from H_eps returns H RJ.08125121104,Rfull.08125121109; one Rfull start failed nit1 .08243865>H; 12 random vertices min both.48490059; slopes H\u2192vertices min RJ1.64067,Rfull1.04471; H\u2192uniform2.19117/1.18632; gap finite/analytic match. Pod E w2 98 P3 points min both H any\u22640 false; 7 slopes positive; projected gradient interior Rfull .093238\u2192.081731238 >H. Pod E w1 n1 p1 both.2049999034; n2 best p2 RJ.23469653,Rfull.26091468; n3 500 mixtures/100 dirs min H. Pod E w4 192 rows any RJ\u22640[]/Rfull\u22640[] min H; n6 rays positive Rfull t.001 .163222/.163888,t.01 .16989/.17651,t.05 .20383>baseline.162502. Pod S w3 random n3 min RJ.50921/Rfull.47428; mixtures .5758/.49898; coset lines min H. Pod S w2 n6 p_outer RJ2.23911226,Rfull2.18475050,R2 2.30191149 far above; ray t.001 RJ.16465423,Rfull.16294622>HxH. All positive no below-H/no\u22640; local/numeric finite only, no global/uniform proof; H boundary non-C\u00b2/deterministic rows, no Hessian certificate; interior negative gradients no contradiction. R_full validity: valid by full-row R\u00e9nyi2+Jensen over x; R_full\u2264R2 not theorem: arbitrary joint q1(.9,.05,.05),c2(.9,.5,.5),C1.815 gives ElnZ\u2212lnCfull\u2212.056048 => R_full\u2212R2+.056048>0, only ordering failure not invalidity; both valid below H\u2212L. Phase17 synthesis/Pod E brief accept; earlier root empirical/unproved misclassification corrected. alpha(C7^4) only108\u2264alpha\u2264112 Lean114 never108 upper; alpha(Q_H\u00b2)=21 carried; m4 state; theta open; no Pod T. Root docs absent at poll. No complete proof. ORDERING SIGN CORRECTION: arbitrary joint q1=(.9,.05,.05),c2=(.9,.5,.5),C1=.815 has ElnZ=-.3687063479,lnCfull=-.3126580585; R2-Rfull=+.0560482894>0 => R_full=.3126580585<R2=.3687063479. The inequality HOLDS; Phase17 w3 'fails' label was a sign error retracted in Phase18 root E. No counterexample to R_full<=R2 known; universal unproved; all tested structured q satisfy it. R_full not ordered vs RJ/Rrep (p2 Rfull.26091468>Rrep.25355816>RJ.23469653). My Phase17 statement R_full>R2 possible was sign-reversed; erratum sent lead17:59; Phase17 read-only files retain error, this Phase18 corrects.",
 "key_findings": [
  "R_J/R_full valid; min both H+.0812512111; no\u22640/no below-H in w1/w2/w3/w4/w5, Pod V, my independent p1/p2/uniform",
  "SLSQP/multistart/random/rays/mixtures n1/n2/n3/n6 all >=HxH or positive; n6 p_outer/ray far above; local numeric only no global proof",
  "Hessian absent at H boundary; interior negative gradients no contradiction; failed SLSQP disclosed; no counterexample",
  "R_full valid; arbitrary-joint E lnZ\u2212ln Cfull\u2212.056 gives R_full>R2 not invalidity; not ordered; earlier root empirical/unproved correction accepted",
  "alphaC74 only[108,112] never108 upper; alphaQH2=21; theta open; no Pod T",
  "ORDERING SIGN ERRATUM: arbitrary joint gives R_full<R2 (R2-Rfull+.056), inequality holds, not counterexample; w3/Phase17 sign error retracted; all tested R_full<=R2; no counterexample; my Phase17 R_full>R2 possible was wrong, corrected here"
 ],
 "receipts": [
  "README.md",
  "submission.json",
  "submission.md",
  "outputs/rj_rfull_independent_check.txt",
  "outputs/prior_art_phase18.txt"
 ]
}
```
