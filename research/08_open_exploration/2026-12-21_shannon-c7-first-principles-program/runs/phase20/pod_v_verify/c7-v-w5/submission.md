# c7-v-w5 Phase-20 submission — mixture c_cap REFUTED/spurious; Bellman LP=harmonic; no SOS/Handelman certificate; alpha record

**No complete proof of Theta(C7); corridor unchanged.** NO complete proof of Theta(C7); corridor unchanged3.258840745<=Theta(C7)<=3.317667207; Theta(C7) open. CRITICAL correction: Phase20 brief's mixture R_full=.11489899/c_cap=.0191498317 is SPURIOUS. Correct 0.8HxH+0.2H2xH2 (H ker1,2,3; H2 ker1,2,4; support4753): Cfull=.19988563948796,target1.20680825826899,Lambda=.34156475168148,Rfull=.40320162026673,per-n=.06720027004445>c_H=.02708373702955; Rfull−6c_H=+.2406992; Rrep=.502365052926 (EZ.181015374163). My independent check + Pod V w1 confirm; Phase19 rowmix double-counted p_y; peer W^1 false negative Cfull.381298123/Rfull−.2426345 also invalid. Pod E w1/w3/w4 corrected; c_cap retracted; H remains tested tightest Rfull/n=.027083737. Bellman finite-DAG: backward V=rho^-3TV,terminal1 harmonic nonconstant root=e^{-(R−cn)} (B Rfull,A Rrep); w1 LP min root=harmonic root to1e−16. At c_H all tested roots<=1: H1,HxH1.00000002 tolerance(exact1),p1.83701259,p2 B.81322521/A.81922977,p1³.58640272,p1xp2 B.68067974/A.68570563,uniform.13139503,Hdef.91817265,S62 B.85187114/A.85917322,S65orig B.83674678/A.84344324,p* B.85462118/A.86331636,S20 B.85545867/A.86107036,p2²B.66133524/A.67113742,p1²⊗p2B.56973752/A.57394425,S20²B.73180953/A.74144216,p1⁴.49082646,nonproduct mix B.78607804/A.71186810. H/HxH saturate1; c>c_H H root>1 fails; c_H best tested cap; spurious .01915 roots<1 vacuous. Arbitrary-V LP equals backward harmonic; normalized super-solution root<=1 equivalent Cfull<=rho^n/EZ<=rho^n; Bellman LP not independent shortcut; no structural uniform V/rho proof/counterexample/cycle. SOS/Handelman: no certificate, no LP/SDP run, no PSD/rational matrices, no objective/gap/dual/separation. Tangent Q_C0*=.4048817487 covers known H .00222474,p_outer .00222481,HxH .15059173,uniform3 .85671841,uniform6 .03989162,p1 .01335018,p2 .16168446,p1³ .60757069,p1xp2 .46326921; H first-order tangent LP min∇Q·d=+2.514626657775>0 residual7.3e−13, along d_H Q rises .00222476→.11700703 at t.05; random P3/SLSQP positive no Q<0; one infeasible diverged ignored; no full Hessian/global/B&B. Handelman group16464 orbit counts deg0..3[1,1,20,564]=586 variables not assembled; nonsym6,843,880; Gram M59,340 dense1.76e9; invariant blocks342×173+174=5,162,667; w4 ambient orbits to d6. No SOS/Handelman proof/counterexample. alpha(C7^4) only108≤alpha≤112 Lean114 never108 upper; alpha(Q_H²)=21 carried; theta open; no Pod T. Root S present; root E absent poll. No complete proof.


## P20-BELLMAN-POTENTIAL — VALID NEGATIVE/LP AUDIT + CRITICAL CORRECTION: c_cap=.01915 spurious; correct mixture Rfull=.40320>H margin, H remains cap; finite-DAG Bellman LP replicates harmonic potential, no independent proof; no failure at c_H

**Pod:** Pod E w1-w5 (root E absent poll) + Pod V w1/w4 + my independent mixture audit  
**Claim:** Nonconstant Bellman potential LP/contraction certificate for B/A; Phase20 target update mixture R_full=.11489899,c_cap=.0191498317; roots/V at c_H and c_cap.

**Checks:**
- `mixture_correction`: CRITICAL: mixture R_full=.11489899/c_cap=.0191498317 SPURIOUS. Correct mixture (H=ker(1,2,3),H2=ker(1,2,4), big-endian blocks): Cfull=.19988563948796,target=1.20680825826899,Lambda=.34156475168148,Rfull=.40320162026673,per-n=.06720027004445>c_H=.02708373702955; Rfull−6c_H=+.24069919809. My independent check outputs/nonproduct_mix_Rfull_check.txt,debug; Pod V w1 confirms .19988563948795/.40320162026684. R_rep=.502365052926 (EZ .181015374163). Root cause Phase19 peer w2 rowmix lines233-244 includes p6[y] then analyze multiplies p[y] again → q∝p_y²W; their Cfull .266679625/Rfull .114898988 invalid. Peer Phase20 w2 W^1 bug Cfull .381298123,Rfull−.2426345 is a FALSE NEGATIVE (overestimates C); nothing to do. Corrected Pod E w1/w3/w4 all now use .40320162/.50236505/.78607804 roots and c_cap_exact=.06720027,c_H_only=True; stale c_cap .0191498317 fields must not be cited. H remains tightest tested R_full/n=.027083737; c_H NOT refuted.
- `finite_DAG`: For any finite acyclic tree and rho>0, terminal V=1 backward recursion V=rho^-3TV yields nonconstant harmonic TV=rho³V, root=e^{-(R−cn)} (B R_full; A R_rep). Pod E w1 LP min root equals harmonic root to~1e-16. At c_H roots all <=1: H1,HxH1.00000002 tolerance(exact1),p1 .83701259,p2 B.81322521/A.81922977,p1³.58640272,p1xp2 B.68067974/A.68570563,uniform.13139503,Hdef.91817265,S62 B.85187114/A.85917322,S65orig B.83674678/A.84344324,p* B.85462118/A.86331636,S20 B.85545867/A.86107036,p2² B.66133524/A.67113742,p1²⊗p2 B.56973752/A.57394425,S20² B.73180953/A.74144216,p1⁴.49082646; nonproduct mix B.78607804/A.71186810. H/HxH saturate1; c>c_H H root>1 fails; c_H is best tested per-coordinate cap of both Rfull and Rrep. At spurious .01915 roots<1 is vacuous.
- `scope`: Arbitrary-V LP min root exactly backward harmonic; normalized super-solution TV<=rho³V terminal>=1 root<=1 equivalent to C_full<=rho^n or E Z<=rho^n; Bellman LP is not independent shortcut; root normalization=e^{-(R−cn)} contains desired margin. No explicit structural/all-n V/rho proof; no strict c>c_H; no positive-prob cycle/negative R; no counterexample to R; no Theta claim.

**Exact checks/outcomes:**
- correct mixture Cfull.199885639488,Rfull.40320162,Rrep.50236505,per-n.06720>c_H; old .114899/.01915 invalid double-py bug; peer W^1 negative also false
- roots at c_H <=1 all tested; LP min root=harmonic root; H/HxH saturation1; c_H cap not refuted
- finite-DAG LP equivalent target; no uniform strict V proof; no counterexample

**Verdict:** VALID NEGATIVE/LP AUDIT + CRITICAL CORRECTION: c_cap=.01915 spurious; correct mixture Rfull=.40320>H margin, H remains cap; finite-DAG Bellman LP replicates harmonic potential, no independent proof; no failure at c_H
**Proof gaps:** arbitrary-V Bellman LP equivalent to target; no structural uniform V/rho; root normalization circular; no explicit counterexample to R; no Theta proof
**Prior art:** Bellman/DAG dynamic programming classical; wildcard V/rho unspecified; Phase20 target bug fixed
**Receipts:** outputs/nonproduct_mix_Rfull_check.txt; outputs/nonproduct_debug.txt; .../pod_v_verify/c7-v-w1/outputs/mixture_rfull_audit.json; .../pod_e_entropy/members/c7-e-w1/outputs/bellman_lp.json

## P20-SOS-HANDELMAN — VALID NEGATIVE/PARTIAL: no SOS/Handelman certificate or rigorous dual gap produced; H first-order local min only; Q_C0* known positive; no counterexample; route OPEN

**Pod:** Pod S w1-w5 + my audit  
**Claim:** Actual symmetry-reduced SOS/Handelman certificate for Q_C0*>=0 on P3; no certificate/counterexample claims.

**Checks:**
- `status`: NO SOS/Handelman certificate, no LP/SDP solver run, no PSD/rational matrices, no primal/dual objective/gap, no separating dual direction; no counterexample Q<0 found. Known values at C0*=.4048817487/.4048817699: H .00222474,p_outer .00222481,HxH .15059173,uniform3 .85671841,uniform6 .03989162,p1 .01335018,p2 .16168446,p1³ .60757069,p1⊗p2 .46326921. H first-order tangent LP min∇Q(H)·d=+2.514626657775>0 (HiGHS optimal, residual7.3e−13) on feasible P3 tangent cone; along minimizing d_H Q .00222476→.11700703 at t.05; w4 H→uniform rises; no first-order descent. Random P3/SLSQP: 30 vertices min .44569; SLSQP near H returns H status4 boundary; random starts positive; one infeasible diverged run ignored. No full Hessian/global/B&B proof; first-order only.
- `size`: Handelman degree3 group G=F7³⋊signed coordinate perms order16464; monomial orbits degree0..3 [1,1,20,564], cumulative586 nonnegative orbit variables; not assembled/solved. Nonsymmetric degree3 C(343+3,3)=6,843,880; homogenized quartic Gram M=59,340 in343 vars, dense symmetric entries1,760,647,470; translation invariant blocks342×173+174=5,162,667 invariant quadratic variables; coordinate hyperoct reduction not built; w4 ambient monomial orbit counts d0..d6=[1,1,20,564,38,276,2,501,992,143,834,916]. Positivity p_i>=0 multipliers for343 inequalities not built; Q cubic not homogeneous; simplex positivity essential; even P3 proof wouldn't cover nonproduct P6. No exact rational reconstruction/PSD certificate.
- `claims`: Pod S root verdict no certificate/no rigorous dual gap/no separating direction; w1 corrected earlier 'no fixed C0 works globally' too-strong statement: C0* covers H,p_outer,uniform6,HxH,uniform3,p1³ positive; certificate remains open. w2 notes no SDP run; w3 H tangent LP positive; w5 audit PASS with gaps flagged. No R_full counterexample/proof.

**Exact checks/outcomes:**
- no SOS/Handelman LP/SDP run; no PSD/rational/gap/dual/separation; no Q<0 found
- H first-order tangent min+2.51462666>0; local/random only; no second-order/global/B&B certificate
- orbit size counts586 Handelman vs6.84M monomials; Gram59,340/1.76B dense; no simplex multiplier certificate

**Verdict:** VALID NEGATIVE/PARTIAL: no SOS/Handelman certificate or rigorous dual gap produced; H first-order local min only; Q_C0* known positive; no counterexample; route OPEN
**Proof gaps:** no SDP/LP solved, no PSD/dual/rational proof; global nonnegativity Q<0 absent proof; second-order/global/B&B not run; nonproduct P6 not covered
**Prior art:** Handelman/SOS classical; symmetry Burnside; internal
**Receipts:** .../pod_s_spectral/PHASE20_RESULTS.md; .../pod_s_spectral/w1_sos_handelman/outputs/02_handelman_status.json; .../pod_s_spectral/w2_sparse_gram/README.md; .../pod_s_spectral/w3_counterexample/README.md

## P20-CARRIED-ALPHA — VALID CARRIED FINITE/STATE; no asymptotic Theta claim

**Pod:** carried Phase9/13 + my audit  
**Claim:** carried alpha(C7^4) record, alpha(Q_H²)=21, m4 state, theta status, four entropy lower bounds.

**Checks:**
- `alpha`: alpha(C7^4) authority ONLY108<=alpha<=112 (Lean114); NEVER108 upper; corrected upper via112 m<=16. alpha(Q_H²)=21 exact finite Phase9 (my independent normalized binary MILP kInfeasible204.55s/nodes18038; w3 402.92s/17697; w1 247.42s/18038; max-a kOptimal a3; fixedW a1-3 all kInfeasible); alpha(G')=20,no22-set. m4 exact:1123=15,1112=15,1113=15,0123=14,1122=14,0113=14,0012=10;0112 in{14,15} (my independent no16_0112<=15); theta(Q)=5.216754752740535 open; theta-tightness open; finite Theta(Q)>=sqrt21=4.582575695,lift1029 rate3.1773805237,alpha(Q^3)>=84,alpha(Q^4)>=441,delta2=.2283533875; no all-n theta rate; no Theta(C7) bound; corridor unchanged.
- `bounds`: Four valid entropy lower bounds Rphi/R2/RJ/Rfull positive all tested: H u1 Rphi .15249066,R2=RJ=Rfull=.08125121; HxH Rphi .30498133,R2=RJ=Rfull=.16250242. Rfull valid; normalized Rfull>R2 example Phase18 Rfull1.01614>R2.93996 valid; raw4.439 unnormalized invalid. Rfull/R2 not ordered in general; arbitrary-joint sign corrected (Rfull<R2 there). H remains tightest tested per-n Rfull/RJ; no uniform positivity proof.
- `podT`: No Pod T phase20 dir; carried E77_0,10,11,24 sealed remaining5 numeric; no Q=3/Q~<theta.

**Exact checks/outcomes:**
- alphaC74 only[108,112] Lean114 never108 upper; alphaQH2=21 carried; m4 exact state; theta open
- four bounds positive tested; Rfull valid; ordering normalized example; no Pod T

**Verdict:** VALID CARRIED FINITE/STATE; no asymptotic Theta claim
**Proof gaps:** theta-tightness/all-n rate open; no complete proof
**Prior art:** Phase9/13 alpha/entropy
**Receipts:** .../phase9/pod_v_verify/c7-v-w5/README.md §7; .../PHASE19_SYNTHESIS.md

## P20-PRIOR-HYGIENE — PRIOR_ART/HYGIENE

**Pod:** c7-v-w5 prior/hygiene  
**Claim:** Prior art/novelty/hygiene/errata.

**Checks:**
- `prior`: Bellman finite-DAG dynamic programming, Handelman/SOS, Burnside orbit counts, -ln tangent standard; wildcard V/rho unspecified; no external prior hit.
- `hygiene`: CRITICAL target bug: Phase19 peer rowmix double-p_y → spurious Cfull .266679625/Rfull .114898988/c_cap .0191498317; corrected mixture .199885639/.40320162/Rrep .50236505/per-n .06720027>c_H; c_cap retracted; lead alerted18:13 and root workers corrected w1/w3/w4; Pod V w1 audit confirms. Peer Phase20 w2 preliminary output collapsed H2 to HxH (Lambda .254749 instead of .341565) and Pod V w1 reports W^1 variant Cfull .381298123/Rfull−.2426345 false negative; neither may be cited. Stale c_cap fields in w1 bellman_lp remain but c_cap_used None/c_H_only True/c_cap_exact .06720027. Pod E w1 created scripts/__pycache__/entropy_lib.cpython-315.pyc during phase20 — pycache hygiene violation; Pod S w3 wrote outputs/d_H.npy binary — binary hygiene flag. w4 initial syntax error fixed. Pod S root17:11:51 present; Pod E root absent at poll. w5 audit PASS. No certificate/counterexample; no Python from me beyond -B. no Pod T.

**Exact checks/outcomes:**
- prior standard/internal; mixture bug c_cap retracted; peer W^1/early w2 false negative flagged
- roots S present E absent poll; __pycache__/d_H.npy hygiene flags
- no complete proof

**Verdict:** PRIOR_ART/HYGIENE
**Proof gaps:** none
**Prior art:** carried
**Receipts:** outputs/prior_art_phase20.txt

## Summary JSON
```json
{
 "n_candidates": 4,
 "complete_proof_exists": false,
 "answer": "NO complete proof of Theta(C7); corridor unchanged3.258840745<=Theta(C7)<=3.317667207; Theta(C7) open. CRITICAL correction: Phase20 brief's mixture R_full=.11489899/c_cap=.0191498317 is SPURIOUS. Correct 0.8HxH+0.2H2xH2 (H ker1,2,3; H2 ker1,2,4; support4753): Cfull=.19988563948796,target1.20680825826899,Lambda=.34156475168148,Rfull=.40320162026673,per-n=.06720027004445>c_H=.02708373702955; Rfull\u22126c_H=+.2406992; Rrep=.502365052926 (EZ.181015374163). My independent check + Pod V w1 confirm; Phase19 rowmix double-counted p_y; peer W^1 false negative Cfull.381298123/Rfull\u2212.2426345 also invalid. Pod E w1/w3/w4 corrected; c_cap retracted; H remains tested tightest Rfull/n=.027083737. Bellman finite-DAG: backward V=rho^-3TV,terminal1 harmonic nonconstant root=e^{-(R\u2212cn)} (B Rfull,A Rrep); w1 LP min root=harmonic root to1e\u221216. At c_H all tested roots<=1: H1,HxH1.00000002 tolerance(exact1),p1.83701259,p2 B.81322521/A.81922977,p1\u00b3.58640272,p1xp2 B.68067974/A.68570563,uniform.13139503,Hdef.91817265,S62 B.85187114/A.85917322,S65orig B.83674678/A.84344324,p* B.85462118/A.86331636,S20 B.85545867/A.86107036,p2\u00b2B.66133524/A.67113742,p1\u00b2\u2297p2B.56973752/A.57394425,S20\u00b2B.73180953/A.74144216,p1\u2074.49082646,nonproduct mix B.78607804/A.71186810. H/HxH saturate1; c>c_H H root>1 fails; c_H best tested cap; spurious .01915 roots<1 vacuous. Arbitrary-V LP equals backward harmonic; normalized super-solution root<=1 equivalent Cfull<=rho^n/EZ<=rho^n; Bellman LP not independent shortcut; no structural uniform V/rho proof/counterexample/cycle. SOS/Handelman: no certificate, no LP/SDP run, no PSD/rational matrices, no objective/gap/dual/separation. Tangent Q_C0*=.4048817487 covers known H .00222474,p_outer .00222481,HxH .15059173,uniform3 .85671841,uniform6 .03989162,p1 .01335018,p2 .16168446,p1\u00b3 .60757069,p1xp2 .46326921; H first-order tangent LP min\u2207Q\u00b7d=+2.514626657775>0 residual7.3e\u221213, along d_H Q rises .00222476\u2192.11700703 at t.05; random P3/SLSQP positive no Q<0; one infeasible diverged ignored; no full Hessian/global/B&B. Handelman group16464 orbit counts deg0..3[1,1,20,564]=586 variables not assembled; nonsym6,843,880; Gram M59,340 dense1.76e9; invariant blocks342\u00d7173+174=5,162,667; w4 ambient orbits to d6. No SOS/Handelman proof/counterexample. alpha(C7^4) only108\u2264alpha\u2264112 Lean114 never108 upper; alpha(Q_H\u00b2)=21 carried; theta open; no Pod T. Root S present; root E absent poll. No complete proof.",
 "key_findings": [
  "mixture c_cap bug corrected: Cfull.199885639488,Rfull.40320162,Rrep.50236505,per-n.06720027>c_H; old .114899/.01915 spurious; peer W^1 negative also invalid; H remains cap",
  "Bellman finite-DAG roots=exp(-(R-cn)); LP min root=harmonic; all roots<=1 at c_H,H/HxH saturation; arbitrary V equivalent target; no uniform strict V proof",
  "SOS/Handelman no certificate/PSD/dual/gap; Q_C0* known positive incl uniform6; H first-order tangent min+2.51462666; no Q<0; H not global proof",
  "no counterexample to R; no Theta proof; alphaC74 only[108,112] never108 upper; alphaQH2=21; theta open; no Pod T",
  "hygiene mixture bug/peer W^1 false negative; __pycache__/d_H.npy flags"
 ],
 "receipts": [
  "README.md",
  "submission.json",
  "submission.md",
  "outputs/nonproduct_mix_Rfull_check.txt",
  "outputs/nonproduct_debug.txt",
  "outputs/prior_art_phase20.txt"
 ]
}
```
